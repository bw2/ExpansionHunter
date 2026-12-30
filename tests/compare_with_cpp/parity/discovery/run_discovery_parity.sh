#!/bin/bash
# Differential check of off-target region discovery against the C++ oracle, region by region and pair by pair.
#
# Builds discovery_harness.cpp against the patched oracle library (oracle/build_oracle.sh) and the Rust example
# crates/ehunter/examples/discovery_parity.rs (release and release-checked profiles). Both run discovery as seeking mode
# does at every locus with discovery, from the candidate read pairs seeking mode collects there, and print the number of
# candidate pairs, every discovery log line (the summary, and for each discovered region, in order: its coordinates and
# seed count, and whether it was dropped by the cap of 25 regions, skipped as too deep with its read count, or kept with
# its read and in-repeat pair counts), the fragment id and bases of each in-repeat pair counted, in order, and their
# number. The outputs must be identical; they are compared by SHA-1, and on a difference the differing lines are saved
# to <work dir>/<input set>.diff. An input without a locus with discovery counts as a difference. Optimized-streaming
# mode runs the same function on its cached pairs; its discovery log lines are compared by the end-to-end runners
# (parity/end_to_end).
#
# Inputs: the fixture sets (parity/fixture_sets.tsv) with --discover (offtarget_discovery with its catalog's
# discovery instead), and with --minicrams every DIR/*.cram (hg38, input sets minicram_1, minicram_2, ... in glob order)
# with --discover. The minicrams are private data: only counts are printed.
#
# Usage: tests/compare_with_cpp/parity/discovery/run_discovery_parity.sh [--work-dir DIR]
#        [--minicrams DIR --minicram-reference FA --minicram-catalog JSON]
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
workDir=/tmp/discovery_parity
source "$scriptDir/../runner_common.sh"
parseRunnerOptions -- "$@"
mkdir -p "$workDir"

source "$scriptDir/../build_oracle_harness.sh"
buildOracleHarness "$scriptDir/discovery_harness.cpp" "$workDir/harness"
buildRustExample discovery_parity

countNames="loci candidate_pairs region_lines in_repeat_pairs"
# Passes the oracle's lines through and writes to file $1 the counts of what they cover (tab-separated, in the order of
# countNames)
countOutput() {
    awk -F'\t' -v countsFile="$1" '
        { print }
        $1 == "L" { loci++; candidatePairs += $3 }
        $1 == "P" { pairs++ }
        /: discovered region / { regionLines++ }
        END {
            printf "%d\t%d\t%d\t%d\n", loci, candidatePairs, regionLines, pairs > countsFile
            close(countsFile)
        }'
}

# The input sets, with the --discover option as a fifth field
discoverySets() {
    fixtureSets | awk -F'\t' '$1 == "offtarget_discovery"'
    switchedDiscoverySets | awk -F'\t' '$5 == "--discover"'
    minicramSets | awk '{ print $0 "\t--discover" }'
}

summaryFile="$workDir/summary.tsv"
: > "$summaryFile"
while IFS=$'\t' read -r -u 3 name reads reference catalog option; do
    compareOutputs "$name" "$workDir/harness" "$catalog" "$reference" "$reads" $option \
        -- "$catalog" "$reference" "$reads" $option
    reportRun "$name" "$name: $(describeCounts "$countNames" "$counts")"
    summarizeRun inputs -   # (no configurations)
done 3< <(discoverySets)

echo "--- totals"
summarizeCounts "$countNames" "$summaryFile" 0
reportVerdict
