#!/bin/bash
# Differential check of the Rust port (the REViewer step of the locus analyzer with Metrics, Phasing, ConsensusSequence
# and ReviewerWorkflow) against the C++ oracle.
#
# Builds reviewer_locus_harness.cpp against the patched oracle library (oracle/build_oracle.sh) with htslib's kfunc.c
# compiled without contraction (-ffp-contract=off) linked ahead of libhts.a, so that the strand-bias phred of the allele
# quality metrics compares unrounded (see tests/compare_with_cpp/parity/locus_helpers/run_locus_helpers_parity.sh:
# Homebrew's kfunc.o fuses multiply-adds, the Rust port does not), and the Rust example
# crates/ehunter/examples/reviewer_locus_parity.rs (release and release-checked profiles). The harness writes each input
# set once as a text dump of loci without a RareRepeat, with the fragments seeking mode gives each locus's analyzer (as
# tests/compare_with_cpp/parity/locus does), the reference regions of the nodes, the reference bases next to the flanks
# and plot conditions (synthetic ones, by locus ordinal, where the catalog has none), or pseudo-random loci. The oracle
# and both Rust builds then genotype every dump under each configuration below with the REViewer outputs on, and their
# outputs must be byte-identical: the locus findings, every REViewer-derived field (allele quality metrics with doubles
# as bit patterns, high-quality unambiguous read counts, repeat allele phasing, CompressedReadViz and the one with
# off-target reads), the text of every SVG file written (the image and the one with off-target reads) and the messages
# the REViewer step logs at debug level and above (the SVG files go to one directory, so the paths in the messages
# agree). The flanking variants and the consensus sequences, with their read support, missing parts and log messages,
# are not compared, as Rust computes them differently on purpose. Outputs are compared by SHA-1 as they stream; on a
# difference the differing lines are saved to <work dir>/<input set>.<configuration>.diff. An input set that cannot be
# dumped or gives no output counts as a difference. Dumps of private inputs are deleted after they are compared.
#
# Configurations (sex, discovery, plot policy, REViewer outputs as o<AQM><consensus><flanking variants><CRV>):
#   female,asis,catalog,o1111    seeking mode as dumped, every output, images per the plot conditions
#   male,none,all,o1001          haploid chrX, no discovery, --plot-all, consensus and flanking variants off
#   female,forced,catalog,o0111  discovery forced for the first repeat with 0, 3 or 20 synthetic in-repeat pairs,
#                                metrics off
#   female,forced,all,o1110      the same with --plot-all and CompressedReadViz off
#
# Usage: tests/compare_with_cpp/parity/reviewer_locus/run_reviewer_locus_parity.sh [options]
#   --work-dir DIR           where dumps, SVG scratch files and binaries go (default /tmp/reviewer_locus_parity)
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
workDir=/tmp/reviewer_locus_parity
seeds="20261220 1 2"
randomLoci=1000
source "$scriptDir/../runner_common.sh"
parseRunnerOptions --seeds=seeds --random-loci=randomLoci -- "$@"
mkdir -p "$workDir/dumps" "$workDir/kfunc" "$workDir/svg"

source "$scriptDir/../build_oracle_harness.sh"
# htslib's kfunc.c (from the hts-sys package the Rust build uses) without contraction, linked ahead of libhts.a
kfuncDir="$workDir/kfunc"
buildUnfusedKfunc "$kfuncDir"

buildOracleHarness "$scriptDir/reviewer_locus_harness.cpp" "$workDir/harness" "$kfuncDir/kfunc_nofma.o"
harness="$workDir/harness"
# The harness's kf_betai must be the unfused one
echo "harness: fused multiply-adds in kf_lgamma/kf_betai/kf_betai_aux: $(countFusedOps "$harness")"

buildRustExample reviewer_locus_parity

configs="female,asis,catalog,o1111 male,none,all,o1001 female,forced,catalog,o0111 female,forced,all,o1110"

# The counted kinds, in the order of the counts line
countNames="loci errors repeats aqm aqm_alleles hq_tables phasing crv crv_offtarget svgs svgs_offtarget svg_bytes"
countNames="$countNames log_debug log_info log_warning log_error"

# Passes the oracle's lines through and writes to file $1 the counts of what they cover (tab-separated, in the order of
# countNames). The SVG text lines never start with one of the counted kinds followed by a tab.
countOutput() {
    LC_ALL=C awk -F'\t' -v countsFile="$1" '
        { print }
        $1 == "L" { loci++; if ($3 == "ERR") errors++ }
        $1 == "R" { repeats++ }
        $1 == "Q" && $3 != "-" { aqm++ }
        $1 == "q" { aqmAlleles++ }
        $1 == "H" && $3 != "-" { hqTables++ }
        $1 == "P" && $2 != "-" { phasing++ }
        $1 == "Z" && $2 != "-" { crv++ }
        $1 == "Z2" && $2 != "-" { crvOfftarget++ }
        $1 == "SVG" && $2 == ".svg" { svgs++; svgBytes += $3 }
        $1 == "SVG" && $2 == ".with_offtarget_reads.svg" { svgsOfftarget++; svgBytes += $3 }
        $1 == "W" { logs[$2]++ }
        END {
            printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d", loci, errors, repeats, aqm,
                aqmAlleles, hqTables, phasing, crv, crvOfftarget, svgs, svgsOfftarget, svgBytes > countsFile
            printf "\t%d\t%d\t%d\t%d\n", logs["debug"], logs["info"], logs["warning"], logs["error"] > countsFile
            close(countsFile)
        }'
}

# Leaves out the log messages about the consensus sequences and the flanking variants (C++ computes neither at a locus
# with several repeats)
comparedOutput() {
    LC_ALL=C awk -F'\t' '!($1 == "W" && $3 ~ /^Consensus sequences for locus |: Allele [0-9]+ consensus: |: Built consensus from |; skipping consensus building|^Skipping flanking variants/)'
}

summaryFile="$workDir/summary.tsv"
: > "$summaryFile"
# Dumps an input set with the harness's arguments and compares the REViewer outputs of the dump under each configuration
checkInput() {
    local group="$1" name="$2" dump="$workDir/dumps/$2.txt" config
    shift 2
    if dumpInput "$name" "$harness" "$@"; then
        for config in $configs; do
            compareOutputs "$name.$config" "$harness" analyze "$dump" "$config" "$workDir/svg" \
                -- "$dump" "$config" "$workDir/svg"
            reportRun "$name.$config" "$name [$config]: $(describeCounts "$countNames" "$counts")"
            summarizeRun "$group" "$config"
        done
    fi
}

while IFS=$'\t' read -r -u 3 name reads reference catalog option; do
    checkInput fixtures "$name" dump "$catalog" "$reference" "$reads" $option
done 3< <(fixtureSets; switchedDiscoverySets)

if [ -n "$minicrams" ]; then
    # Each minicram is genotyped with off-target region discovery at every eligible locus. Private data: the differing
    # lines stay in the work directory, and each dump is deleted once compared.
    while IFS=$'\t' read -r -u 3 name reads reference catalog; do
        checkInput minicrams "$name" dump "$catalog" "$reference" "$reads" --discover
        rm -f "$workDir/dumps/$name".*
    done 3< <(minicramSets)
fi

for seed in $seeds; do
    checkInput random "random_seed_$seed" random "$seed" "$randomLoci"
done

echo "--- totals by input group and configuration"
summarizeCounts "$countNames" "$summaryFile" 2
echo "--- totals by input group"
summarizeCounts "$countNames" "$summaryFile" 1
echo "--- totals"
summarizeCounts "$countNames" "$summaryFile" 0
reportVerdict
