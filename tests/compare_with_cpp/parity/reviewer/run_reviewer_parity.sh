#!/bin/bash
# Differential check of the REViewer core port against the C++ oracle.
#
# Builds reviewer_harness.cpp against the patched oracle library (oracle/build_oracle.sh) and the Rust example
# crates/ehunter/examples/reviewer_parity.rs (release and release-checked profiles). The harness writes each input set
# once as a text dump of cases (locus, genotypes, mean fragment length, the oracle's top diplotype and the alignment
# buffer that the oracle's own LocusAnalyzer filled): from the loci without a RareRepeat of the e2e fixture BAM/CRAM
# files and the example BAM (and, optionally, a directory of private minicrams), and from pseudo-random STR loci and
# reads (splitmix64 seeds). The oracle and both Rust builds then run the REViewer steps on every dump and their outputs
# must be byte-identical. Outputs are compared by SHA-1 as they stream; only counts are printed. On a difference the
# differing lines are saved to <work dir>/<input set>.diff. An input set that cannot be dumped or gives no output counts
# as a difference. Each case also checks that it reproduces the oracle's production CompressedReadViz (YCRV lines) and
# the oracle's own runReviewerWorkflow (a WORKFLOW_MISMATCH line, which only the oracle could print). A case where the
# release-checked build panics (a failed debug assertion) differs; such cases and their panic messages are saved to
# <work dir>/<input set>.panics.txt. Finally check_crv_with_js.js decodes every Rust CompressedReadViz with
# utils/compressed_read_viz.js and compares its SVG with the Rust SVG, as tests/e2e/compressed_read_viz_tests.js does
# with the ExpansionHunter program; a failed check is a difference too, whose messages are saved to <work dir>/<input
# set>.js.txt. (The example set has no CompressedReadViz to decode: REViewer rejects the small variant of its only
# locus.)
#
# Usage: tests/compare_with_cpp/parity/reviewer/run_reviewer_parity.sh [options]
#   --work-dir DIR           where dumps and the harness binary go (default /tmp/reviewer_parity)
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
workDir=/tmp/reviewer_parity
seeds="20261220 1 2 3 4"
randomLoci=1000
source "$scriptDir/../runner_common.sh"
parseRunnerOptions --seeds=seeds --random-loci=randomLoci -- "$@"
mkdir -p "$workDir/dumps"

source "$scriptDir/../build_oracle_harness.sh"
buildOracleHarness "$scriptDir/reviewer_harness.cpp" "$workDir/harness"
harness="$workDir/harness"

buildRustExample reviewer_parity

# Passes the oracle's lines through and writes to file $1 counts of what they cover (see the line kinds in
# reviewer_harness.cpp). SVG text lines (which start with '<') are not counted.
countOutput() {
    LC_ALL=C awk -F'\t' -v countsFile="$1" '
        { print }
        $1 == "C" { cases++ }
        $1 == "D" && $2 == "ERR" { diplotypeErrors++ }
        $1 == "DP" { diplotypes++ }
        $1 == "ML" && $2 != "ERR" { meanFragLens++ }
        $1 == "ML" && $2 == "ERR" { meanFragLenErrors++ }
        $1 == "TOP" && $2 != "ERR" { workflows++ }
        $1 == "PJ" { projected++ }
        $1 == "RF" { resolved++ }
        $1 == "AS" { assigned++ }
        $1 == "IR" { inrepeatPlaced++ }
        $1 == "SVG" && $2 != "ERR" { svgs++; svgBytes += $2 }
        $1 == "SVG" && $2 == "ERR" { svgErrors++ }
        $1 == "CRV" && $2 != "ERR" && $2 != "none" { crvs++ }
        $1 == "CRV" && ($2 == "ERR" || $2 == "none") { noCrv++ }
        $1 == "YCRV" && $2 == "same" { productionSame++ }
        $1 == "YCRV" && $2 == "differs" { productionDiffers++ }
        $1 == "ERR" { caseErrors++ }
        $1 == "WORKFLOW_MISMATCH" { workflowMismatches++ }
        END {
            printf "cases=%d diplotypes=%d diplotype_errors=%d mean_frag_lens=%d mean_frag_len_errors=%d workflows=%d", cases, diplotypes, diplotypeErrors, meanFragLens, meanFragLenErrors, workflows > countsFile
            printf " projected_frags=%d resolved_frags=%d assigned_frags=%d inrepeat_placed=%d", projected, resolved, assigned, inrepeatPlaced > countsFile
            printf " svgs=%d svg_bytes=%d svg_errors=%d crvs=%d no_crv=%d production_crv_same=%d production_crv_differs=%d", svgs, svgBytes, svgErrors, crvs, noCrv, productionSame, productionDiffers > countsFile
            printf " case_errors=%d workflow_mismatches=%d", caseErrors, workflowMismatches > countsFile
            close(countsFile)
        }'
}

numPanics=0
# Dumps an input set with the harness's arguments and compares the REViewer steps on the dump
checkInput() {
    local name="$1" dump="$workDir/dumps/$1.txt" panicsFile="$workDir/$1.panics.txt" jsFile="$workDir/$1.js.txt"
    local panics jsSummary
    shift
    rm -f "$panicsFile" "$jsFile"
    if ! dumpInput "$name" "$harness" "$@"; then
        return
    fi
    checkedOutput="$workDir/rust_out.txt"
    compareOutputs "$name" "$harness" run "$dump" "$workDir/scratch.svg" -- "$dump"
    # The cases where the release-checked build panicked (a failed debug assertion), with the panic messages
    LC_ALL=C awk -F'\t' '$1 == "C" { id = $2 } $1 == "PANIC" { print id "\t" substr($0, 7) }' "$checkedOutput" \
        > "$panicsFile"
    panics=$(wc -l < "$panicsFile" | tr -d ' ')
    numPanics=$((numPanics + panics))
    if node "$scriptDir/check_crv_with_js.js" "$checkedOutput" > "$jsFile" 2>&1; then
        jsSummary=$(tail -1 "$jsFile")
    else
        jsSummary=failed
        markDifferent "js decoder failed"
    fi
    reportRun "$name" "$name: $(cat "$counts") release_checked_panics=$panics js_decoder: $jsSummary"
    if [ "$result" = identical ]; then
        rm -f "$jsFile"
    fi
    if [ "$panics" -eq 0 ]; then
        rm -f "$panicsFile"
    fi
    rm -f "$checkedOutput" "$workDir/dumps/$name".*
}

# (the private minicrams are deleted after the comparison like the others, and only counts are printed)
while IFS=$'\t' read -r -u 3 name reads reference catalog; do
    checkInput "$name" dump "$catalog" "$reference" "$reads"
done 3< <(fixtureSets; minicramSets)

for seed in $seeds; do
    checkInput "random_seed_$seed" random "$seed" "$randomLoci"
done

echo "release-checked cases with a failed debug assertion: $numPanics"
reportVerdict
