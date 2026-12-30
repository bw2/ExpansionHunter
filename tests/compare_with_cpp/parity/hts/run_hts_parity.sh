#!/bin/bash
# Differential check of the HTS read layer against the C++ oracle.
#
# Builds hts_harness.cpp against the oracle library (oracle/build_oracle.sh) and the Rust example
# crates/ehunter/examples/hts_parity.rs (release-checked profile), runs both on the same inputs and compares their
# outputs byte for byte: decoded reads of whole-file streams and per-contig region streams, region queries at every
# catalog locus window and extraction region, mate recovery (extractMate with and without --cache-mates,
# extractMates, the merged prepass cache), AnalyzerFinder/GenomeMask routing of every read pair at every locus and of
# random alignments near catalog loci, and the same reads on truncated copies of the inputs (read-failure
# decisions). Only a hash and per-record line counts of each output are kept; differing outputs are rerun and kept in
# <work_dir>/out (KEEP=1 keeps every output). A check whose programs print nothing, one that meets a read error in a
# file that is not truncated, an input without an index and a check that did not finish count as differences too.
#
# Usage: tests/compare_with_cpp/parity/hts/run_hts_parity.sh [work_dir]
#        [minicram_dir hg38_fasta hg38_catalog [large_catalog]]
#   The optional arguments add the CRAM minicrams of a directory (read with the hg38 reference and catalog; inputs
#   minicram_1, minicram_2, ... in glob order), and random routing over a large catalog. They are private data: outputs
#   stay in work_dir.
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build)
#   JOBS sets the parallelism (8)
set -euo pipefail

scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
workDir="${1:-/tmp/hts_parity}"
minicrams="${2:-}"
minicramReference="${3:-}"
minicramCatalog="${4:-}"
largeCatalog="${5:-}"
oracle="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}"
maxJobs="${JOBS:-8}"
source "$scriptDir/../runner_common.sh"
checkMinicramOptions
mkdir -p "$workDir/out" "$workDir/trunc"
summary="$workDir/summary.tsv"
: > "$summary"

cpp="$workDir/hts_harness"
source "$scriptDir/../build_oracle_harness.sh"
buildOracleHarness "$scriptDir/hts_harness.cpp" "$cpp"

(cd "$repo" && cargo build --quiet --profile release-checked -p ehunter --example hts_parity)
rs="$repo/build/release-checked/examples/hts_parity"

# run_side <binary> <base> <args...>: runs one side, keeping only a SHA-256 of its output, its line count per record
# type (the first field; END lines by outcome, END_OK or END_ERR) and its stderr; with KEEP set, also the output
run_side() {
    local binary="$1" base="$2"
    shift 2
    local keep=/dev/null
    [[ -n "${KEEP:-}" ]] && keep="$base.txt"
    rm -f "$base.txt" "$base.counts"
    "$binary" "$@" 2> "$base.err" | tee "$keep" \
        | awk -F'\t' -v counts="$base.counts" '{n[$1 == "END" ? $1 "_" $2 : $1]++; print}
            END {for (k in n) printf "%s=%d\n", k, n[k] > counts; close(counts)}' \
        | shasum -a 256 > "$base.sha" || echo "exit status ${PIPESTATUS[0]}" >> "$base.err"
    touch "$base.counts"
}

# check <label> <command> <args...>: runs both sides and records the comparison in the summary. A difference is rerun
# with the outputs kept, for inspection. Routing outputs that differ only in the order of the loci in bundle lists
# (see compare_bundle_sets.py, which cannot check that the reordered loci have equal window starts) are recorded as
# TIE_ORDER and, unless KEEP is set, not kept.
check() {
    local label="$1"
    shift
    local base="$workDir/out/$label.$1"
    run_side "$cpp" "$base.cpp" "$@"
    run_side "$rs" "$base.rs" "$@"
    local status=identical
    if ! cmp -s "$base.cpp.sha" "$base.rs.sha" || grep -q "exit status" "$base.cpp.err" "$base.rs.err"; then
        status=DIFFERENT
        KEEP=1 run_side "$cpp" "$base.cpp" "$@"
        KEEP=1 run_side "$rs" "$base.rs" "$@"
        if [[ $1 == route* ]] && ! grep -q "exit status" "$base.cpp.err" "$base.rs.err" \
            && python3 "$scriptDir/compare_bundle_sets.py" "$base.cpp.txt" "$base.rs.txt" > "$base.sets"; then
            status="TIE_ORDER($(tail -1 "$base.sets" | grep -o 'reordered_only=[0-9]*'))"
            [[ -n "${KEEP:-}" ]] || rm -f "$base.cpp.txt" "$base.rs.txt"
        fi
    fi
    local counts numLines
    counts=$(sort "$base.rs.counts" | paste -sd' ' -)
    numLines=$(awk -F= '{n += $2} END {print n + 0}' "$base.rs.counts")
    if [[ $numLines == 0 ]]; then
        status="DIFFERENT (no output)"
    elif [[ $status == identical && $label != trunc.* && $counts == *END_ERR=* ]]; then
        status="DIFFERENT (both programs met a read error)"
    fi
    printf '%s\t%s\t%s\t%s\t%s\n' "$label" "$1" "$status" "$numLines" "$counts" >> "$summary"
}

# Runs `check` in the background, at most $maxJobs at a time
numChecks=0
spawn() {
    numChecks=$((numChecks + 1))
    while (( $(jobs -rp | wc -l) >= maxJobs )); do
        sleep 0.2
    done
    check "$@" &
}

# truncate_copies <label> <reads> <index>: copies cut inside the data and without the EOF marker, with the index
truncate_copies() {
    local label="$1" reads="$2" index="$3"
    local size extension eof
    size=$(wc -c < "$reads" | tr -d " ")
    extension="${reads##*.}"
    eof=28
    [[ $extension == cram ]] && eof=38
    for cut in quarter half three_quarters no_eof; do
        local length
        case $cut in
            quarter) length=$((size / 4)) ;;
            half) length=$((size / 2)) ;;
            three_quarters) length=$((size * 3 / 4)) ;;
            no_eof) length=$((size - eof)) ;;
        esac
        local copy="$workDir/trunc/$label.$cut.$extension"
        head -c "$length" "$reads" > "$copy"
        cp "$index" "$copy.${index##*.}"
        touch "$copy.${index##*.}"
        echo "$copy"
    done
}

# check_input <label> <reads> <reference> <catalog> <mate sampling> <truncate: 0/1>
check_input() {
    local label="$1" reads="$2" reference="$3" catalog="$4" every="$5" truncate="$6"
    spawn "$label" stream "$reads" "$reference"
    local index="$reads.bai"
    [[ $reads == *.cram ]] && index="$reads.crai"
    if [[ ! -e $index ]]; then
        numChecks=$((numChecks + 1))
        printf '%s\tindex\tDIFFERENT (missing)\t0\t\n' "$label" >> "$summary"
        return
    fi
    spawn "$label" regions "$reads" "$reference"
    spawn "$label" mates "$reads" "$reference" "$every"
    spawn "$label" seek "$reads" "$reference" "$catalog"
    spawn "$label" route "$reads" "$reference" "$catalog"
    if [[ $truncate == 1 ]]; then
        local copy
        while read -r copy; do
            local copyLabel
            copyLabel="trunc.$(basename "$copy")"
            spawn "$copyLabel" stream "$copy" "$reference"
            spawn "$copyLabel" regions "$copy" "$reference"
            spawn "$copyLabel" seek "$copy" "$reference" "$catalog"
        done < <(truncate_copies "$label" "$reads" "$index")
    fi
}

while IFS=$'\t' read -r -u 3 name reads reference catalog; do
    check_input "$name" "$reads" "$reference" "$catalog" 1 1
done 3< <(fixtureSets)
data="$repo/tests/e2e/data"
pp="$data/parallel_processing_fixtures"
# Without an index, these can only be streamed
for reads in "$data"/unsorted_input_fixtures/*.bam; do
    spawn "unsorted.$(basename "$reads")" stream "$reads" "$pp/reference.fa"
done
for catalog in "$pp/variant_catalog.json" "$data/offtarget_regions_fixtures/variant_catalog.json"; do
    reads="$(dirname "$catalog")/reads.bam"
    spawn "random.$(basename "$(dirname "$catalog")")" route-random "$reads" "$(dirname "$catalog")/reference.fa" \
        "$catalog" 20261220 100000 specs
done

if [[ -n $minicrams ]]; then
    firstMinicram=""
    numTruncated=0
    while IFS=$'\t' read -r -u 3 name reads reference catalog; do
        truncate=0
        if (( numTruncated < 4 )); then
            truncate=1
            numTruncated=$((numTruncated + 1))
        fi
        check_input "$name" "$reads" "$reference" "$catalog" 5 "$truncate"
        firstMinicram="${firstMinicram:-$reads}"
    done 3< <(minicramSets)
    spawn random.hg38_catalog route-random "$firstMinicram" "$minicramReference" "$minicramCatalog" 7 200000 specs
    if [[ -n $largeCatalog ]]; then
        spawn random.large_catalog route-random "$firstMinicram" "$minicramReference" "$largeCatalog" 20261220 2000000
    fi
fi
wait

sort -o "$summary" "$summary"
echo "label	command	status	lines	records"
cat "$summary"
echo
awk -F'\t' '{n[$2]++; lines[$2] += $4; if ($3 ~ /^DIFFERENT/) bad[$2]++; if ($3 ~ /^TIE_ORDER/) ties[$2]++}
    END {for (c in n) printf "%-12s runs=%d lines=%d different=%d tie_order=%d\n", c, n[c], lines[c], bad[c] + 0,
        ties[c] + 0}' "$summary"
numFinished=$(wc -l < "$summary" | tr -d ' ')
echo "checks: $numChecks"
if [[ $numFinished != "$numChecks" ]]; then
    echo "ONLY $numFinished CHECKS FINISHED"
    exit 1
fi
if grep -q DIFFERENT "$summary"; then
    echo "SOME CHECKS FAILED (differing outputs are kept in $workDir/out)"
    exit 1
fi
if grep -q TIE_ORDER "$summary"; then
    echo "ALL OUTPUTS IDENTICAL, apart from the order of loci in bundle lists in TIE_ORDER routing runs"
else
    echo "ALL OUTPUTS IDENTICAL"
fi
