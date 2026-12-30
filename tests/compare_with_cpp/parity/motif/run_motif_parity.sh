#!/bin/bash
# Differential check of the Rust port (motif composition and the RFC1 motif analysis) against the C++ oracle.
#
# Builds motif_harness.cpp against the patched oracle library (oracle/build_oracle.sh) and the Rust example
# crates/ehunter/examples/motif_parity.rs (release and release-checked profiles). The harness writes each input set once
# as a text dump (see the harness's header for the format):
#   - real reads (dump mode): for every locus without a RareRepeat that gets a motif composition, the reads seeking mode
#     collects for it as motif composition sees them, the oracle's genotype and mean fragment length and the locus's
#     reference sequences; while dumping, the harness checks that each record gives the composition of the oracle's own
#     genotypeLocusWithSeekingModeReads under --output-motif-composition all-loci;
#   - pseudo-random motif composition cases, RFC1 alignment buffers and Poisson tails (random-* modes).
# The oracle (harness analyze mode) and both Rust builds then compute every record: computeMotifComposition with
# onlyLociWithNonRefMotifs off and on (all-loci and loci-with-known-motifs vs loci-with-non-ref-motifs) and with
# collectReadRunEvidence off and on; validateKnownMotifs; runRFC1MotifAnalysis's call and description;
# computePoissonUpperTail as bits. Every field is compared but the counts of each allele (has allele blocks, allele 1
# and allele 2), as Rust assigns more reads to the alleles on purpose. Outputs are compared by SHA-1 as they stream; on
# a difference the differing lines are saved to <work dir>/<input set>.diff. An input set that cannot be dumped or gives
# no output counts as a difference. Dumps of private inputs are deleted after they are compared.
#
# Usage: tests/compare_with_cpp/parity/motif/run_motif_parity.sh [options]
#   --work-dir DIR           where dumps and the harness binary go (default /tmp/motif_parity)
#   --seeds "S1 S2 ..."      random seeds (default "20261220 7")
#   --random-cases N         random cases of each kind per seed (default 2000)
#   --minicrams DIR          also check every DIR/*.cram (hg38, input sets minicram_1, minicram_2, ... in glob order),
#                            which needs:
#   --minicram-reference FA  the hg38 FASTA
#   --minicram-catalog JSON  a catalog the oracle accepts (e.g. catalogs/known_disease_loci.hg38.json)
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
workDir=/tmp/motif_parity
seeds="20261220 7"
randomCases=2000
source "$scriptDir/../runner_common.sh"
parseRunnerOptions --seeds=seeds --random-cases=randomCases -- "$@"
mkdir -p "$workDir/dumps"

source "$scriptDir/../build_oracle_harness.sh"
buildOracleHarness "$scriptDir/motif_harness.cpp" "$workDir/harness"
harness="$workDir/harness"

buildRustExample motif_parity

# Passes the oracle's lines through and writes to file $1 counts of what they cover
countOutput() {
    awk -F'\t' -v countsFile="$1" '
        { print }
        $1 == "C" { compositions++; if ($5 == "NONE") none++; else { if ($5 != "") withMotifs++; if ($6 == 1) alleleBlocks++;
                    n = split($5, motifs, ","); if (n > 1) multiMotif++ } }
        $1 == "e" { evidence++ }
        $1 == "g" && $5 != "" { withPairsIntoGap++ }
        $1 == "r" { rfc1++; calls[$3]++ }
        $1 == "q" { poisson++ }
        END {
            printf "compositions=%d none=%d with_motifs=%d several_motifs=%d allele_blocks=%d groups_with_gaps=%d evidence_entries=%d", compositions, none, withMotifs, multiMotif, alleleBlocks, withPairsIntoGap, evidence > countsFile
            if (rfc1 > 0) {
                printf " rfc1=%d", rfc1 > countsFile
                for (call in calls) printf " [%s]=%d", call, calls[call] > countsFile
            }
            if (poisson > 0) printf " poisson=%d", poisson > countsFile
            close(countsFile)
        }'
}

# Leaves out the counts of each allele: the "has allele blocks" flag at the end of the C lines, and groups 1 and 2
comparedOutput() {
    awk -F'\t' '$1 == "C" { sub(/\t[01]$/, "") } !(($1 == "g" || $1 == "e") && $2 != 0)'
}

# Dumps an input set with the harness's arguments and compares the motif analyses of the dump
checkInput() {
    local name="$1"
    shift
    if dumpInput "$name" "$harness" "$@"; then
        compareOutputs "$name" "$harness" analyze "$workDir/dumps/$name.txt" -- "$workDir/dumps/$name.txt"
        reportRun "$name" "$name: $(cat "$counts")"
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
    for kind in motif rfc1 poisson; do
        checkInput "random_${kind}_seed_$seed" "random-$kind" "$seed" "$randomCases"
        rm -f "$workDir/dumps/random_${kind}_seed_$seed".*
    done
done

reportVerdict
