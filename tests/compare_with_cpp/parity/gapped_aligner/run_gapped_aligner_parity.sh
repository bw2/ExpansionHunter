#!/bin/bash
# Differential check of the graph aligner port against C++ graph-tools.
#
# Builds gapped_aligner_diff_driver.cpp against the oracle's graph-tools library (oracle/build_oracle.sh; the oracle
# patches leave graph-tools unchanged, and the C++ version's vendored graph-tools has not changed since b694ffc)
# and the Rust example crates/graphtools/examples/gapped_aligner_diff.rs (release and release-checked profiles). Both
# generate the same STR-like graphs and reads from each seed and print every alignment; the outputs must be
# byte-identical. On a difference the differing lines are saved to <work dir>/seed_<seed>.diff.
#
# Usage: tests/compare_with_cpp/parity/gapped_aligner/run_gapped_aligner_parity.sh [options]
#   --work-dir DIR        where the driver binary and outputs go (default /tmp/gapped_aligner_parity)
#   --seeds "S1 S2 ..."   seeds (default "20261220 1 2 3 4")
#   --graphs N            graphs per seed (default 1000)
#   --reads N             reads per graph (default 30)
#   --write-test-data     instead, rewrite crates/graphtools/tests/data/gapped_aligner_cpp_seed7_100x5.txt (the
#                         per-graph fingerprint of the C++ output for seed 7, 100 graphs x 5 reads that
#                         crates/graphtools/tests/gapped_aligner_cpp_parity.rs checks)
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
workDir=/tmp/gapped_aligner_parity
seeds="20261220 1 2 3 4"
numGraphs=1000
readsPerGraph=30
writeTestData=false
while [ $# -gt 0 ]; do
    case "$1" in
        --work-dir) workDir="$2"; shift 2 ;;
        --seeds) seeds="$2"; shift 2 ;;
        --graphs) numGraphs="$2"; shift 2 ;;
        --reads) readsPerGraph="$2"; shift 2 ;;
        --write-test-data) writeTestData=true; shift ;;
        *) echo "unknown option $1" >&2; exit 2 ;;
    esac
done
mkdir -p "$workDir"

graphTools="$oracle/src/ehunter/thirdparty/graph-tools-master-0cd9399"
driver="$workDir/gapped_aligner_diff_driver"
/usr/bin/c++ -std=gnu++17 -O2 -ffp-contract=off -arch arm64 -I"$scriptDir/.." -I"$graphTools/include" \
    -isystem /opt/homebrew/include \
    "$scriptDir/gapped_aligner_diff_driver.cpp" -o "$driver" \
    "$oracle/ehunter/thirdparty/graph-tools-master-0cd9399/libgraphtools.a"

if [ "$writeTestData" = true ]; then
    "$driver" 7 100 5 > "$workDir/cpp_7_100_5.txt"
    python3 "$scriptDir/fingerprint.py" "$workDir/cpp_7_100_5.txt" 7 100 5 \
        > "$repo/crates/graphtools/tests/data/gapped_aligner_cpp_seed7_100x5.txt"
    exit 0
fi

source "$scriptDir/../runner_common.sh"
buildRustExample gapped_aligner_diff graphtools

# (compareOutputs needs it; the programs count what they cover themselves)
countOutput() {
    cat
}

for seed in $seeds; do
    label="seed_$seed"
    compareOutputs "$label" "$driver" "$seed" "$numGraphs" "$readsPerGraph" -- "$seed" "$numGraphs" "$readsPerGraph"
    echo "seed $seed (C++, Rust release, Rust release-checked):"
    sed 's/^/  /' "$workDir/$label.err"
    reportRun "$label" "seed $seed:"
done

reportVerdict
