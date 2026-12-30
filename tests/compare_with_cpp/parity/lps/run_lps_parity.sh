#!/bin/bash
# Runs the longest pure segments of the Rust port and of the C++ oracle on the same calls.
#
# Rust estimates them differently on purpose, to be more accurate, so different estimates are counted but don't fail the
# check: it fails if a program fails or doesn't analyze every call.
#
# Builds lps_harness.cpp against the patched oracle library (oracle/build_oracle.sh) and the Rust example
# crates/ehunter/examples/lps_parity.rs (release and release-checked profiles). The harness writes each input set once
# as a text dump (see the harness's header for the format):
#   - real reads (dump mode): for every locus without a RareRepeat at which the oracle's own seeking-mode genotyping
#     estimates the longest pure segments, the oracle's consensus sequences, read support, parts missing from the
#     consensus, genotype, mean read length and the motif composition with the fields the JSON leaves out (read-run
#     evidence included); while dumping, the harness checks the recomputed composition and that the record as read back
#     gives the oracle's own longest pure segments;
#   - pseudo-random calls (random mode).
# The oracle (harness analyze mode) and both Rust builds then compute every record, as given and with the fast-path flag
# flipped. The calls they analyzed are compared by SHA-1 as they stream; on a difference the differing lines are saved
# to <work dir>/<input set>.diff. "changed_by_rust" is the number of the oracle's estimates (one per call and motif)
# that differ from Rust's. An input set that cannot be dumped or gives no output counts as a difference, unless the
# oracle genotyped its loci without estimating the longest pure segments of any (as in the example set: REViewer rejects
# the small variant of its only locus). Dumps of private inputs are deleted after they are compared.
#
# Usage: tests/compare_with_cpp/parity/lps/run_lps_parity.sh [options]
#   --work-dir DIR           where dumps and the harness binary go (default /tmp/lps_parity)
#   --seeds "S1 S2 ..."      random seeds (default "20261220 7")
#   --random-cases N         random calls per seed (default 20000)
#   --minicrams DIR          also check every DIR/*.cram (hg38, input sets minicram_1, minicram_2, ... in glob order),
#                            which needs:
#   --minicram-reference FA  the hg38 FASTA
#   --minicram-catalog JSON  a catalog the oracle accepts (e.g. catalogs/known_disease_loci.hg38.json)
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
workDir=/tmp/lps_parity
seeds="20261220 7"
randomCases=20000
source "$scriptDir/../runner_common.sh"
parseRunnerOptions --seeds=seeds --random-cases=randomCases -- "$@"
mkdir -p "$workDir/dumps"

source "$scriptDir/../build_oracle_harness.sh"
buildOracleHarness "$scriptDir/lps_harness.cpp" "$workDir/harness"
harness="$workDir/harness"

buildRustExample lps_parity

# Passes the oracle's lines through and writes to file $1 counts of what they cover: calls (each record twice: as
# given and with the fast-path flag flipped), calls with motifs written, motifs written, diploid ones, those with an
# unknown LPS, and those whose LPS lies outside [lowest, highest] for some allele
countOutput() {
    awk -F'\t' -v countsFile="$1" '
        { print }
        $1 == "l" { calls++; if ($4 > 0) withMotifs++ }
        $1 == "s" { motifs++; if ($3 ~ /\//) diploid++; if ($3 ~ /\./) unknown++
                    n = split($3, lps, "/"); split($4, ranges, "/"); outside = 0
                    for (i = 1; i <= n; i++) { split(ranges[i], bounds, "-")
                        if (lps[i] != "." && (lps[i] + 0 < bounds[1] + 0 || lps[i] + 0 > bounds[2] + 0)) outside = 1 }
                    lpsOutsideRange += outside }
        END {
            printf "calls=%d with_motifs=%d motifs=%d diploid=%d unknown_lps=%d lps_outside_range=%d", calls, withMotifs, motifs, diploid, unknown, lpsOutsideRange > countsFile
            close(countsFile)
        }'
}

# Keeps the id and the fast-path flag of each call, without its longest pure segments
comparedOutput() {
    awk -F'\t' '$1 == "l" { print $1, $2, $3 }'
}

oracleOutput="$workDir/oracle_lps.txt"
checkedOutput="$workDir/rust_lps.txt"
# Dumps an input set with the harness's arguments, compares the calls analyzed and counts the estimates Rust changes
checkInput() {
    local name="$1" dump="$workDir/dumps/$1.txt"
    shift
    if dumpInput "$name" "$harness" "$@"; then
        if [ ! -s "$dump" ] && grep -q ' [1-9][0-9]* without an estimate' "$workDir/dumps/$name.err"; then
            echo "$name: skipped, no locus with an estimate"
            return
        fi
        compareOutputs "$name" "$harness" analyze "$dump" -- "$dump"
        reportRun "$name" \
            "$name: $(cat "$counts") changed_by_rust=$(diff "$oracleOutput" "$checkedOutput" | grep -c '^< s')"
        rm -f "$oracleOutput" "$checkedOutput"
    fi
}

while IFS=$'\t' read -r -u 3 name reads reference catalog; do
    checkInput "$name" dump "$catalog" "$reference" "$reads"
done 3< <(fixtureSets; rfc1FixtureSets)

if [ -n "$minicrams" ]; then
    # Private data: the differing lines stay in the work directory, and each dump is deleted once compared.
    while IFS=$'\t' read -r -u 3 name reads reference catalog; do
        checkInput "$name" dump "$catalog" "$reference" "$reads"
        rm -f "$workDir/dumps/$name".*
    done 3< <(minicramSets)
fi

for seed in $seeds; do
    checkInput "random_seed_$seed" random "$seed" "$randomCases"
    rm -f "$workDir/dumps/random_seed_$seed".*
done

reportVerdict
