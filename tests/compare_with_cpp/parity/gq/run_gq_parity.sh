#!/bin/bash
# Differential check of the Rust port (the genotype-quality features, annotator and JSON fields) against the C++ oracle.
#
# Builds gq_harness.cpp against the patched oracle library (oracle/build_oracle.sh), with htslib's kfunc.c compiled
# without floating-point contraction linked ahead of libhts.a (the strand-bias phred is a model feature; see
# parity/locus_helpers/run_locus_helpers_parity.sh), and the Rust example crates/ehunter/examples/gq_parity.rs (release
# and release-checked profiles). Each input set becomes a case dump of every repeat variant: real ones, of the loci
# without a RareRepeat, genotyped by the oracle's seeking-mode pipeline (REViewer outputs on), or pseudo-random ones.
# The oracle and both Rust builds then evaluate every dump with the embedded model, printing each allele's regime,
# canonical features, model input and prediction as bit patterns (also under the Quick regime for full-genotyper calls)
# and the four JSON fields; the outputs are compared by SHA-1, and on a difference the differing lines are saved to
# <work dir>/<input set>.diff. An input set that cannot be dumped or gives no output counts as a difference. For real
# inputs, the JSON fields the oracle evaluates from the dump must also equal those its buildLocusRecord wrote for the
# real locus. Dumps of private inputs are deleted after they are compared.
#
# Usage: tests/compare_with_cpp/parity/gq/run_gq_parity.sh [options]
#   --work-dir DIR           where dumps and the harness binary go (default /tmp/gq_parity/component)
#   --seeds "S1 S2 ..."      random seeds (default "20261220 1 2")
#   --random-cases N         random cases per seed (default 20000)
#   --minicrams DIR          also check every DIR/*.cram (hg38, input sets minicram_1, minicram_2, ... in glob order),
#                            with --hg38 (or --minicram-reference) and --minicram-catalog
#   --minicram-catalog JSON  a catalog the oracle accepts (e.g. catalogs/known_disease_loci.hg38.json)
#   --spiked-list FILE       also check the reads.bam of every sample directory listed in FILE (input sets spiked_1,
#                            spiked_2, ... in list order), with --hg38 and --spiked-catalog
#   --spiked-catalog JSON    the catalog of the spiked samples
#   --hg38 FA                the hg38 FASTA (of the minicrams and the spiked samples)
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
workDir=/tmp/gq_parity/component
seeds="20261220 1 2"
randomCases=20000
spikedList=""
spikedCatalog=""
# --hg38 sets minicramReference, the hg38 FASTA of the minicrams and of the spiked samples
source "$scriptDir/../runner_common.sh"
parseRunnerOptions --seeds=seeds --random-cases=randomCases --spiked-list=spikedList --spiked-catalog=spikedCatalog \
    --hg38=minicramReference -- "$@"
if [ -n "$spikedList" ] && { [ -z "$minicramReference" ] || [ -z "$spikedCatalog" ]; }; then
    echo "--spiked-list needs --hg38 and --spiked-catalog" >&2
    exit 2
fi
if [ -n "$spikedList" ] && ! grep -q . "$spikedList"; then
    echo "--spiked-list: no sample directory in $spikedList" >&2
    exit 2
fi
mkdir -p "$workDir/dumps" "$workDir/kfunc" "$workDir/run"

source "$scriptDir/../build_oracle_harness.sh"
kfuncDir="$workDir/kfunc"
buildUnfusedKfunc "$kfuncDir"

buildOracleHarness "$scriptDir/gq_harness.cpp" "$workDir/harness" -std=gnu++20 "$kfuncDir/kfunc_nofma.o"
harness="$workDir/harness"
echo "harness: fused multiply-adds in kf_lgamma/kf_betai/kf_betai_aux: $(countFusedOps "$harness")"

buildRustExample gq_parity

countNames="cases alleles quick full_spanning full_nonspanning quick_flips json_alleles json_with_gq json_without_gq"
# Passes the oracle's lines through and writes to file $1 the counts of what they cover (tab-separated, in the order of
# countNames)
countOutput() {
    LC_ALL=C awk -F'\t' -v countsFile="$1" '
        { print }
        $1 == "C" { cases++ }
        $1 == "R" { alleles++; regime[$3]++ }
        $1 == "Q" { flips++ }
        $1 == "J" { json++; if ($6 == "pOk=absent") without++; else with++ }
        END {
            printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n", cases, alleles, regime["quick"], regime["full_spanning"],
                regime["full_nonspanning"], flips, json, with, without > countsFile
            close(countsFile)
        }'
}

summaryFile="$workDir/summary.tsv"
: > "$summaryFile"
# Dumps an input set with the harness's arguments and compares the evaluation of the dump on all three sides. For a set
# genotyped by the oracle's seeking mode, whose harness command writes the JSON fields of the real loci to $realFields,
# also checks that the dump holds everything the annotation reads.
realFields="$workDir/run/real_fields.txt"
checkInput() {
    local group="$1" name="$2" dump="$workDir/dumps/$2.txt"
    shift 2
    rm -f "$realFields"
    if dumpInput "$name" "$harness" "$@"; then
        oracleOutput="$workDir/run/oracle_eval.txt"
        compareOutputs "$name" "$harness" eval "$dump" -- "$dump"
        if [ "$1" = seeking ] && ! cmp -s <(grep '^J' "$oracleOutput") "$realFields"; then
            markDifferent "DUMP INCOMPLETE, the oracle's fields from the dump differ from its real records"
        fi
        reportRun "$name" "$name: $(describeCounts "$countNames" "$counts")"
        summarizeRun "$group" -   # (no configurations)
        rm -f "$oracleOutput"
    fi
}

while IFS=$'\t' read -r -u 3 name reads reference catalog; do
    checkInput fixtures "$name" seeking "$catalog" "$reference" "$reads" female "$workDir/run/out" "$realFields"
done 3< <(fixtureSets; rfc1FixtureSets)

# The sex only matters on chrX and chrY, which no fixture has
chrXDir="$workDir/chrx_fixture"
python3 "$scriptDir/make_chrx_fixture.py" "$repo/tests/e2e/data/parallel_processing_fixtures" "$chrXDir"
checkInput fixtures parallel_processing_chrx_male seeking "$chrXDir/variant_catalog.json" "$chrXDir/reference.fa" \
    "$chrXDir/reads.bam" male "$workDir/run/out" "$realFields"

if [ -n "$minicrams" ]; then
    # Private data: the differing lines stay in the work directory, and each dump is deleted once compared.
    while IFS=$'\t' read -r -u 3 name reads reference catalog; do
        checkInput minicrams "$name" seeking "$catalog" "$reference" "$reads" female "$workDir/run/out" "$realFields"
        rm -f "$workDir/dumps/$name".*
    done 3< <(minicramSets)
fi

if [ -n "$spikedList" ]; then
    # Private data, like the minicrams
    numSpiked=0
    while read -r -u 3 sampleDir; do
        numSpiked=$((numSpiked + 1))
        name="spiked_$numSpiked"
        checkInput spiked "$name" seeking "$spikedCatalog" "$minicramReference" "$sampleDir/reads.bam" female \
            "$workDir/run/out" "$realFields"
        rm -f "$workDir/dumps/$name".*
    done 3< "$spikedList"
fi

for seed in $seeds; do
    checkInput random "random_seed_$seed" random "$seed" "$randomCases"
    rm -f "$workDir/dumps/random_seed_$seed".*
done

echo "--- totals by input group"
summarizeCounts "$countNames" "$summaryFile" 1
reportVerdict
