#!/bin/bash
# Differential check of the Rust port (the optimized-streaming quick genotyper) against the C++ oracle.
#
# Builds quick_harness.cpp against the patched oracle library (oracle/build_oracle.sh), with htslib's kfunc.c compiled
# without floating-point contraction linked ahead of libhts.a (the quick path's allele quality metrics use the
# strand-bias phred; see tests/compare_with_cpp/parity/locus_helpers/run_locus_helpers_parity.sh), and the Rust example
# crates/ehunter/examples/quick_parity.rs (release and release-checked profiles). The harness writes each input set
# once as a text dump of the read pairs an optimized-streaming locus cache holds (real reads collected around every
# catalog locus, or simulated reads at pseudo-random loci); the oracle's processLocusFast, writing through real
# IterativeJsonWriter / IterativeVcfWriter instances, and both Rust builds then genotype every dump under each
# configuration, and their outputs (the outcome of each locus and the JSON and VCF text written for it) must be
# byte-identical once the JSON records of both versions are in a common layout (with_common_layout_in_text in
# compare_eh_outputs.py), without the fields that Rust computes differently on purpose (the longest pure segments, the
# consensus sequences, the motif counts of each allele and the flanking variants). Outputs are compared by SHA-1 as they
# stream; on a difference the differing lines are saved to <work dir>/<input set>.<configuration>.diff. An input set
# that cannot be dumped or gives no output counts as a difference. Dumps of private inputs are deleted after they are
# compared.
#
# Rust's quick genotyper ignores the minimum coverage on purpose, so the oracle runs with a minimum of 0. A locus
# without any coverage, for which the oracle still writes a no-call under only-quick, counts as declined, as in Rust.
#
# Usage: tests/compare_with_cpp/parity/quick/run_quick_parity.sh [options]
#   --work-dir DIR           where dumps and the harness binary go (default /tmp/quick_parity)
#   --seeds "S1 S2 ..."      random seeds (default "20261220 1 2 3")
#   --random-loci N          random loci per seed (default 400)
#   --minicrams DIR          also check every DIR/*.cram (hg38, input sets minicram_1, minicram_2, ... in glob order),
#                            which needs:
#   --minicram-reference FA  the hg38 FASTA
#   --minicram-catalog JSON  a catalog the oracle accepts (e.g. catalogs/known_disease_loci.hg38.json)
#   --configs "C1 C2 ..."    the configurations to run (default: the ten below; see the harness for the items, e.g.
#                            "auto,female,motif" adds --output-motif-composition all-loci)
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
workDir=/tmp/quick_parity
seeds="20261220 1 2 3"
randomLoci=400
configs="auto,female onlyquick,female auto,female,plotall onlyquick,female,plotall auto,male,skiphomref
onlyquick,male,skiphomref,skipmissing auto,female,disableplots,noaqm,noconsensus,copyfields auto,female,gq
onlyquick,male,skiphomref,gq auto,female,plotall,gq"
source "$scriptDir/../runner_common.sh"
parseRunnerOptions --configs=configs --seeds=seeds --random-loci=randomLoci -- "$@"
mkdir -p "$workDir/dumps" "$workDir/kfunc" "$workDir/run"

source "$scriptDir/../build_oracle_harness.sh"
buildUnfusedKfunc "$workDir/kfunc"

buildOracleHarness "$scriptDir/quick_harness.cpp" "$workDir/harness" "$workDir/kfunc/kfunc_nofma.o"
harness="$workDir/harness"
for config in $configs; do
    if ! "$harness" check-config "$config"; then
        echo "--configs: $config is not a configuration" >&2
        exit 2
    fi
done

buildRustExample quick_parity

# Passes the oracle's lines through and writes to file $1 counts of the outcomes: loci, declined, records written,
# LowDepth VCF records, ReservoirSampling, MotifComposition records, skipped records with a decode error, and exceptions
countOutput() {
    awk -F'\t' -v countsFile="$1" '
        { print }
        $1 == "L" { loci++; if ($3 == "declined") declined++; else if ($3 != "done") errors++ }
        $1 == "E" { decodeErrors++ }
        /^    "[^"]+": \{$/ { records++ }
        /"QuickGenotype": true/ { quick++ }
        /\tLowDepth\t/ { lowDepth++ }
        /"ReservoirSampling": true/ { reservoir++ }
        /"Status": "skipped"/ { skipped++ }
        /"MotifComposition": \{/ { motifCompositions++ }
        END {
            printf "loci=%d declined=%d records=%d quick_genotypes=%d low_depth=%d reservoir=%d motif_compositions=%d skipped=%d decode_errors=%d exceptions=%d", loci, declined, records, quick, lowDepth, reservoir, motifCompositions, skipped, decodeErrors, errors > countsFile
            close(countsFile)
        }'
}

# Writes the loci in a common layout, without the JSON fields that Rust computes differently on purpose
comparedOutput() {
    python3 -I -c 'import sys; sys.path.insert(0, sys.argv[1]); import compare_eh_outputs
sys.stdout.write(compare_eh_outputs.with_common_layout_in_text(sys.stdin.read()))' \
        "$repo/tests/compare_with_cpp"
}

# Compares the quick genotyping of a dump under each configuration
checkDump() {
    local name="$1" dump="$2" catalog="$3" reference="$4" config
    for config in $configs; do
        compareOutputs "$name.$config" "$harness" run "$dump" "$catalog" "$reference" "$config" "$workDir/run" \
            -- "$dump" "$catalog" "$reference" "$config"
        reportRun "$name.$config" "$name [$config]: $(cat "$counts")"
    done
    rm -f "$workDir/run/run.json" "$workDir/run/run.vcf"
}

while IFS=$'\t' read -r -u 3 name reads reference catalog; do
    if dumpInput "$name" "$harness" dump "$catalog" "$reference" "$reads"; then
        checkDump "$name" "$workDir/dumps/$name.txt" "$catalog" "$reference"
    fi
done 3< <(fixtureSets)
rm -f "$workDir"/dumps/*

# Private data: the differing lines stay in the work directory, and each dump is deleted once compared
while IFS=$'\t' read -r -u 3 name reads reference catalog; do
    if dumpInput "$name" "$harness" dump "$catalog" "$reference" "$reads"; then
        checkDump "$name" "$workDir/dumps/$name.txt" "$catalog" "$reference"
        rm -f "$workDir/dumps/$name".*
    fi
done 3< <(minicramSets)

for seed in $seeds; do
    name="random_seed_$seed"
    randomDir="$workDir/random_$seed"
    mkdir -p "$randomDir"
    if dumpInput "$name" "$harness" random "$seed" "$randomLoci" "$randomDir"; then
        checkDump "$name" "$workDir/dumps/$name.txt" "$randomDir/catalog.json" "$randomDir/reference.fa"
        rm -f "$workDir/dumps/$name".*
    fi
    rm -f "$randomDir"/*
    rmdir "$randomDir"
done

reportVerdict
