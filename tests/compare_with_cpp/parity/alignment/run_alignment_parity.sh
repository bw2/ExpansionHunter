#!/bin/bash
# Differential check of the alignment port against the C++ oracle.
#
# Builds alignment_harness.cpp against the patched oracle library (oracle/build_oracle.sh) and the Rust example
# crates/ehunter/examples/alignment_parity.rs (release and release-checked profiles). The harness writes each input
# set once as a text dump of loci and fragments: real reads from the e2e fixture BAM/CRAM files and the example BAM
# (and, optionally, a directory of private minicrams), and pseudo-random loci and reads from splitmix64 seeds. The
# oracle and both Rust builds then align every dump and their outputs must be byte-identical. Outputs are compared
# by SHA-1 as they stream, so nothing large is written; on a difference the differing lines are saved to
# <work dir>/<input set>.diff. An input set that cannot be dumped or gives no output counts as a difference.
#
# Usage: tests/compare_with_cpp/parity/alignment/run_alignment_parity.sh [options]
#   --work-dir DIR           where dumps and the harness binary go (default /tmp/alignment_parity)
#   --seeds "S1 S2 ..."      random seeds (default "20261220 1 2 3 4")
#   --random-loci N          random loci per seed (default 1000)
#   --minicrams DIR          also check every DIR/*.cram (hg38, input sets minicram_1, minicram_2, ... in glob order),
#                            which needs:
#   --minicram-reference FA  the hg38 FASTA
#   --minicram-catalog JSON  a catalog the oracle accepts (e.g. catalogs/known_disease_loci.hg38.json)
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
workDir=/tmp/alignment_parity
seeds="20261220 1 2 3 4"
randomLoci=1000
source "$scriptDir/../runner_common.sh"
parseRunnerOptions --seeds=seeds --random-loci=randomLoci -- "$@"
mkdir -p "$workDir/dumps"

source "$scriptDir/../build_oracle_harness.sh"
buildOracleHarness "$scriptDir/alignment_harness.cpp" "$workDir/harness"
harness="$workDir/harness"

buildRustExample alignment_parity

# Passes the oracle's lines through and writes to file $1 counts of what they cover (see the line kinds in
# alignment_harness.cpp)
countOutput() {
    awk -F'\t' -v countsFile="$1" '
        { print }
        $1 == "L" { loci++; if ($3 == "ERR") locusErrors++ }
        $1 == "F" { fragments++ }
        $1 == "R" { reads++; if ($3 == "kAlignsInReverseComplementOrientation") reverseComplemented++ }
        $1 == "A" && NF == 5 { alignments++ }
        $1 == "A" && $3 == "ERR" { alignerErrors++ }
        $1 == "C" && $3 != "ERR" { canonical++ }
        $1 == "I" || $1 == "X" { intersections++ }
        $1 == "P" && $2 == 1 { locallyPlaced++ }
        $1 == "Q" && $2 == "ERR" { pairErrors++ }
        $1 == "Q" && NF == 6 { finalAligned++ }
        $1 == "K" { classifications++ }
        END {
            printf "loci=%d locus_errors=%d fragments=%d reads=%d reverse_complemented=%d alignments=%d", loci, locusErrors, fragments, reads, reverseComplemented, alignments > countsFile
            printf " aligner_errors=%d canonical=%d intersections=%d locally_placed=%d final_aligned_reads=%d", alignerErrors, canonical, intersections, locallyPlaced, finalAligned > countsFile
            printf " pair_errors=%d classifications=%d", pairErrors, classifications > countsFile
            close(countsFile)
        }'
}

# Dumps an input set with the harness's arguments and compares the alignments of the dump
checkInput() {
    local name="$1"
    shift
    if dumpInput "$name" "$harness" "$@"; then
        compareOutputs "$name" "$harness" align "$workDir/dumps/$name.txt" -- "$workDir/dumps/$name.txt"
        reportRun "$name" "$name: $(cat "$counts")"
    fi
}

# (the dumps and differing lines of the private minicrams stay in the work directory)
while IFS=$'\t' read -r -u 3 name reads reference catalog; do
    checkInput "$name" dump "$catalog" "$reference" "$reads"
done 3< <(fixtureSets; minicramSets)

for seed in $seeds; do
    checkInput "random_seed_$seed" random "$seed" "$randomLoci"
done

reportVerdict
