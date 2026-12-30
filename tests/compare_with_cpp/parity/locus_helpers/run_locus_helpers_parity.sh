#!/bin/bash
# Differential check of the Rust port (RepeatTractEdges, IrrPairFinder, AlignmentBuffer, off-target region building,
# strand-bias phred, PositionVotes/AlleleConsensus, shouldPlotReadVisualization) against the C++ oracle.
#
# Builds locus_helpers_harness.cpp against the patched oracle library (oracle/build_oracle.sh, built with
# -ffp-contract=off) and the Rust example crates/ehunter/examples/locus_helpers_parity.rs (release-checked profile, so
# integer overflow panics), runs both on the same seeded pseudo-random inputs and counts differing output lines per
# component. Outputs are compared as streams, so nothing large is written to disk. Exits with an error if a line
# differs, a program fails or a component gives no output.
#
# The strand-bias phred calls htslib's kf_betai. The oracle links Homebrew's libhts.a, whose kfunc.o was compiled with
# clang -Os and Apple clang's default -ffp-contract=on, so it fuses three multiply-adds in kf_betai_aux and one in
# kf_lgamma. The port, like an x86-64 build, does not fuse. So the strand component is compared against two harness
# builds: `harness` (the oracle as linked) and `harness_nofma`, the same harness with htslib's kfunc.c (from the
# hts-sys package the Rust build uses) compiled with -Os -ffp-contract=off and linked ahead of libhts.a. The script also
# checks that compiling that source with -Os and default contraction reproduces Homebrew's kfunc.o instruction for
# instruction, i.e. that the two differ only in contraction, and counts the values that the contraction changes after
# rounding to 3 decimals (JsonWriter's round3 and the genotype-quality features' roundLikeJson3, the only consumers).
# Those must be none; that the unrounded values of the oracle as linked differ (differing1) is expected.
#
# Usage: tests/compare_with_cpp/parity/locus_helpers/run_locus_helpers_parity.sh [seed] [work_dir]
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
seed="${1:-20261220}"
workDir="${2:-/tmp/locus_helpers_parity}"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
mkdir -p "$workDir/kfunc"
source "$scriptDir/../build_oracle_harness.sh"

kfuncDir="$workDir/kfunc"
buildUnfusedKfunc "$kfuncDir"
htslibSrc="$(htslibSource)"
(cd "$kfuncDir" && ar x /opt/homebrew/lib/libhts.a kfunc.o && mv kfunc.o kfunc_homebrew.o)
/usr/bin/cc -Os -I"$kfuncDir" -I"$htslibSrc" -c "$htslibSrc/kfunc.c" -o "$kfuncDir/kfunc_contract_on.o"
disassemble() { otool -tv "$1" | tail -n +3 | sed -E 's/^[0-9a-f]+[[:space:]]+//'; }
if diff <(disassemble "$kfuncDir/kfunc_homebrew.o") <(disassemble "$kfuncDir/kfunc_contract_on.o") > /dev/null; then
    echo "kfunc.o: Homebrew libhts == htslib kfunc.c compiled with -Os (default contraction), instruction for instruction"
else
    echo "kfunc.o: Homebrew libhts differs from htslib kfunc.c compiled with -Os"
fi
echo "kfunc.o: fused multiply-adds in kf_lgamma/kf_betai/kf_betai_aux: Homebrew $(countFusedOps "$kfuncDir/kfunc_homebrew.o"), without contraction $(countFusedOps "$kfuncDir/kfunc_nofma.o")"

buildOracleHarness "$scriptDir/locus_helpers_harness.cpp" "$workDir/harness"
buildOracleHarness "$scriptDir/locus_helpers_harness.cpp" "$workDir/harness_nofma" "$kfuncDir/kfunc_nofma.o"

(cd "$repo" && cargo build --quiet --profile release-checked -p ehunter --example locus_helpers_parity)
rust="$repo/build/release-checked/examples/locus_helpers_parity"

# streamOf <program and arguments>: the program's output, with a last line if it fails, since the exit statuses of the
# process substitutions below are lost
streamOf() {
    "$@" || echo "PROGRAM FAILED with exit status $?"
}

# Counts the lines where each of the first streams differs from the last one. Fails if there are none, the last two
# streams differ or a program failed.
compareStreams() {
    paste -d'|' "$@" | awk -F'|' -v n=$# '
        { lines++; for (i = 1; i < n; i++) if ($i != $n) differing[i]++ }
        /PROGRAM FAILED/ { failed = 1 }
        END {
            printf "lines=%d", lines
            for (i = 1; i < n; i++) printf " differing%d=%d", i, differing[i] + 0
            print failed ? " PROGRAM FAILED" : ""
            exit failed || lines == 0 || differing[n - 1] > 0
        }'
}

numFailed=0
echo "strand (grid 2001 x 2001 + 200000 random; differing1 = oracle as linked, differing2 = unfused kf_betai):"
compareStreams <(streamOf "$workDir/harness" strand "$seed" 200000) \
    <(streamOf "$workDir/harness_nofma" strand "$seed" 200000) <(streamOf "$rust" strand "$seed" 200000) \
    || numFailed=$((numFailed + 1))
echo "strand, oracle as linked vs unfused kf_betai, after rounding to 3 decimals as every output does:"
paste -d'|' <(streamOf "$workDir/harness" strand "$seed" 200000) \
    <(streamOf "$workDir/harness_nofma" strand "$seed" 200000) \
    | python3 -I "$scriptDir/compare_round3.py" || numFailed=$((numFailed + 1))

for spec in consensus:50000 plot:50000 tract:100000 irr:50000 discovery:50000 buffer:20000; do
    component=${spec%%:*}
    numCases=${spec##*:}
    echo -n "$component: "
    compareStreams <(streamOf "$workDir/harness" "$component" "$seed" "$numCases") \
        <(streamOf "$rust" "$component" "$seed" "$numCases") || numFailed=$((numFailed + 1))
done

echo "failed comparisons: $numFailed"
[ "$numFailed" -eq 0 ]
