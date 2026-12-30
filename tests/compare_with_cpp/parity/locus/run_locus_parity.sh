#!/bin/bash
# Differential check of the Rust port (LocusAnalyzer up to the REViewer step, RepeatAnalyzer, SmallVariantAnalyzer,
# VariantFindings, LocusFindings) against the C++ oracle.
#
# Builds locus_harness.cpp against the patched oracle library (oracle/build_oracle.sh) and the Rust example
# crates/ehunter/examples/locus_parity.rs (release and release-checked profiles). The harness writes each input set once
# as a text dump: for every locus without a RareRepeat, the specification fields the analyzers read and the fragments
# seeking mode gives the locus's analyzer (real reads, collected and routed as seeking mode does, in fragment-id order),
# the pairs off-target region discovery finds there, and synthetic in-repeat pairs; or pseudo-random loci and fragments.
# While dumping a real input set, the harness checks that the dumped fragments give the findings of the oracle's own
# genotypeLocusWithSeekingModeReads. The oracle and both Rust builds then genotype every dump under each configuration
# below, and their outputs (locus statistics, read counts, genotypes and confidence intervals, filters, allele statuses,
# the off-target pair count and genotype with off-target reads, the alignment buffer and the off-target pairs kept for
# REViewer, or the error) must be byte-identical. Outputs are compared by SHA-1 as they stream; on a difference the
# differing lines are saved to <work dir>/<input set>.<configuration>.diff. An input set that cannot be dumped or gives
# no output counts as a difference. Dumps of private inputs are deleted after they are compared.
#
# Configurations (sex, streaming tract cap, discovery, compact read visualization):
#   female,os0,asis,crv0    seeking mode as dumped, REViewer outputs off
#   female,os1,asis,crv0    the same with the optimized-streaming tract cap
#   male,os0,none,crv1      haploid chrX, discovery not run, alignment buffer kept at every locus
#   female,os1,forced,crv1  discovery forced for every locus's first repeat with 0, 3 or 20 synthetic in-repeat pairs
#
# Usage: tests/compare_with_cpp/parity/locus/run_locus_parity.sh [options]
#   --work-dir DIR           where dumps and the harness binary go (default /tmp/locus_parity)
#   --seeds "S1 S2 ..."      random seeds (default "20261220 1 2")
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
workDir=/tmp/locus_parity
seeds="20261220 1 2"
randomLoci=1000
source "$scriptDir/../runner_common.sh"
parseRunnerOptions --seeds=seeds --random-loci=randomLoci -- "$@"
mkdir -p "$workDir/dumps"

source "$scriptDir/../build_oracle_harness.sh"
buildOracleHarness "$scriptDir/locus_harness.cpp" "$workDir/harness"
harness="$workDir/harness"

buildRustExample locus_parity

configs="female,os0,asis,crv0 female,os1,asis,crv0 male,os0,none,crv1 female,os1,forced,crv1"

# Passes the oracle's lines through and writes to file $1 counts of what they cover
countOutput() {
    awk -F'\t' -v countsFile="$1" '
        { print }
        $1 == "L" { loci++; if ($3 == "ERR") errors++ }
        $1 == "R" { repeats++; if ($8 != "-") genotyped++; if ($9 != "-") withCount++;
                    if ($10 != "-" && $10 != $8) secondGenotypeDiffers++ }
        $1 == "V" { smallVariants++; if ($11 != "-") smallGenotyped++ }
        $1 == "b" { buffered++ }
        $1 == "t" { offtargetPairs++ }
        END {
            printf "loci=%d errors=%d repeats=%d genotyped=%d with_count=%d second_genotype_differs=%d", loci, errors, repeats, genotyped, withCount, secondGenotypeDiffers > countsFile
            printf " small_variants=%d small_genotyped=%d buffered=%d offtarget_pairs=%d", smallVariants, smallGenotyped, buffered, offtargetPairs > countsFile
            close(countsFile)
        }'
}

# Dumps an input set with the harness's arguments and compares the genotyping of the dump under each configuration
checkInput() {
    local name="$1" dump="$workDir/dumps/$1.txt" config
    shift
    if dumpInput "$name" "$harness" "$@"; then
        for config in $configs; do
            compareOutputs "$name.$config" "$harness" analyze "$dump" "$config" -- "$dump" "$config"
            reportRun "$name.$config" "$name [$config]: $(cat "$counts")"
        done
    fi
}

while IFS=$'\t' read -r -u 3 name reads reference catalog option; do
    checkInput "$name" dump "$catalog" "$reference" "$reads" $option
done 3< <(fixtureSets; switchedDiscoverySets)

if [ -n "$minicrams" ]; then
    # Each minicram is genotyped with off-target region discovery at every eligible locus. Private data: the differing
    # lines stay in the work directory, and each dump is deleted once compared.
    while IFS=$'\t' read -r -u 3 name reads reference catalog; do
        checkInput "$name" dump "$catalog" "$reference" "$reads" --discover
        rm -f "$workDir/dumps/$name".*
    done 3< <(minicramSets)
fi

for seed in $seeds; do
    checkInput "random_seed_$seed" random "$seed" "$randomLoci"
done

reportVerdict
