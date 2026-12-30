#!/bin/bash
# Differential check of the genotyping port against the C++ oracle.
#
# Builds genotyping_harness.cpp against the patched oracle library (oracle/build_oracle.sh, built with
# -ffp-contract=off) and the Rust example crates/ehunter/examples/genotyping_parity.rs (release-checked profile, so
# integer overflow panics), runs both on the same seeded pseudo-random inputs and counts differing output lines per
# component. Every line must match; the script exits with status 1 otherwise.
#
# Usage: tests/compare_with_cpp/parity/genotyping/run_genotyping_parity.sh [seed] [work_dir]
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
seed="${1:-20261220}"
workDir="${2:-/tmp/genotyping_parity}"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
mkdir -p "$workDir"

source "$scriptDir/../build_oracle_harness.sh"
buildOracleHarness "$scriptDir/genotyping_harness.cpp" "$workDir/harness"

(cd "$repo" && cargo build --quiet --profile release-checked -p ehunter --example genotyping_parity)
rust="$repo/build/release-checked/examples/genotyping_parity"

numDifferent=0
for spec in str:25000 svg:50000 allele:50000 lgamma:100000 pdf:100000 stats:25000; do
    component=${spec%%:*}
    numCases=${spec##*:}
    "$workDir/harness" "$component" "$seed" "$numCases" > "$workDir/cpp_$component.txt"
    "$rust" "$component" "$seed" "$numCases" > "$workDir/rs_$component.txt"
    # Lines of either output that the other does not have
    differing=$(diff "$workDir/cpp_$component.txt" "$workDir/rs_$component.txt" | grep -c '^[<>]' || true)
    echo "$component: cases=$numCases differing_lines=$differing"
    [ "$differing" -eq 0 ] || numDifferent=$((numDifferent + 1))
done
echo "differing components: $numDifferent"
[ "$numDifferent" -eq 0 ]
