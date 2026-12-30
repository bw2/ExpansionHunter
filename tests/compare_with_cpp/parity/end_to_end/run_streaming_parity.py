"""Compares the optimized-streaming outputs (--genotyping-approach only-full, or the one given) of the Rust
ExpansionHunter with the C++ oracle's, run by run, as tests/compare_with_cpp/parity/end_to_end/run_seeking_parity.py
does in seeking mode.

Both binaries run on the same inputs with the same options. Each run's JSON outputs are compared with
compare_eh_outputs.py (semantically) and byte for byte after masking RunInfo's run-specific fields and RunStats; the
VCFs are compared byte for byte (decompressed with -z), but for the fields that only Rust writes. The JSON texts are
also compared byte for byte with only the RunInfo and RunStats records masked, which covers the layout of
optimized-streaming JSON (the ", " record separators, the empty LocusResults). Neither comparison of the JSON includes
the fields that Rust computes differently on purpose (the longest pure segments, the consensus sequences, the motif
counts of each allele and the flanking variants). The last one leaves out the loci with a RareRepeat, and the others
compare only the genotype with off-target reads there and what doesn't depend on those reads (see
compare_eh_outputs.py). The SVG files written under the output prefix must be the same files, byte for byte, and no
per-contig temp file may be left. A run where either binary fails is different. Determinism: the Rust outputs of the
--threads 1, 2 and 4 runs of each set must be identical after masking (the oracle's --threads 1 run takes its
single-pass path, the others the per-contig path).

Usage:
    python3 tests/compare_with_cpp/parity/end_to_end/run_streaming_parity.py WORK_DIR
        [--minicrams DIR HG38_FASTA HG38_CATALOG] [--jobs N]
        [--genotyping-approach auto|only-quick|only-full] [--configs C1,C2,...] [--keep] [--no-fixtures]

With --minicrams (every .cram or .bam file in DIR), the private minicrams also run with a RareRepeat copy of the
catalog (made by parity/end_to_end/make_rare_repeat_catalog.py), whose loci are always genotyped with the reads of their
off-target regions. The outputs of a run stay in WORK_DIR and are deleted if they are identical (unless --keep). Those
of the other runs are kept, also for the private data. Prints a summary and writes WORK_DIR/summary.json.
"""

import os
import re

import run_seeking_parity as seeking


def make_configs(approach):
    """The (name, options) configurations of the fixture sets, the minicrams and the minicrams' RareRepeat catalog. The
    REViewer outputs are on (the defaults) except in "no_reviewer"."""
    base = ["--analysis-mode", "optimized-streaming", "--genotyping-approach", approach]
    fixture_configs = [(name, base + options) for name, options in [
        ("base", []),
        ("threads2", ["--threads", "2"]),
        ("threads4", ["--threads", "4"]),
        ("z", ["-z"]),
        ("z_threads4", ["-z", "--threads", "4"]),
        ("max_depth_5", ["--max-depth", "5"]),
        ("max_depth_2_threads4", ["--max-depth", "2", "--threads", "4"]),
        ("max_depth_0", ["--max-depth", "0"]),
        ("skip_hom_ref", ["--skip-hom-ref"]),
        ("skip_missing", ["--skip-missing-genotypes"]),
        ("skip_both", ["--skip-hom-ref", "--skip-missing-genotypes"]),
        ("copy_catalog_fields", ["--copy-catalog-fields"]),
        ("male", ["--sex", "male"]),
        ("cache_mates", ["--cache-mates", "--threads", "3"]),
        ("no_discovery", ["--disable-offtarget-discovery"]),
        ("discover", ["--discover-offtarget-regions"]),
        ("discover_threads3", ["--discover-offtarget-regions", "--threads", "3"]),
        ("plot_all", ["--plot-all"]),
        ("flanking_variants", ["--output-flanking-variants"]),
        ("plot_all_flanking_male_threads4", ["--plot-all", "--output-flanking-variants", "--sex", "male", "--threads",
                                             "4"]),
        ("no_reviewer", seeking.NO_REVIEWER_OUTPUTS),
        ("gq_model_file", ["--genotype-quality-model", seeking.GQ_MODEL_FILE]),
    ]]
    minicram_configs = [(name, base + ["--disable-offtarget-discovery"] + options) for name, options in [
        ("base", []),
        ("threads2", ["--threads", "2"]),
        ("threads4", ["--threads", "4"]),
        ("z_threads4", ["-z", "--threads", "4"]),
        ("max_depth_5", ["--max-depth", "5"]),
        ("max_depth_0", ["--max-depth", "0"]),
        ("skip_hom_ref", ["--skip-hom-ref"]),
        ("skip_missing", ["--skip-missing-genotypes"]),
        ("plot_all_flanking", ["--plot-all", "--output-flanking-variants"]),
        ("no_reviewer", seeking.NO_REVIEWER_OUTPUTS),
        ("gq_model_file", ["--genotype-quality-model", seeking.GQ_MODEL_FILE]),
    ]] + [("discover", base), ("discover_threads3", base + ["--threads", "3"])]
    return fixture_configs, minicram_configs, [(name, base + options) for name, options in seeking.RARE_REPEAT_CONFIGS]


DETERMINISM_CONFIGS = ["base", "threads2", "threads4", "rare_base", "rare_threads4_cache_mates"]
# The counts of a result that the summary totals besides seeking.COUNTED_FIELDS
COUNTED_FIELDS = ["raw_json_identical", "reservoir_sampled_loci", "quick_genotyped_loci"]
VOLATILE_RECORDS = re.compile(r'("RunInfo"|"RunStats"): \{\n.*?\n  \}', re.DOTALL)


def mask_volatile_records(text):
    """The JSON text with the RunInfo and RunStats records replaced by a placeholder."""
    return VOLATILE_RECORDS.sub(lambda match: match.group(1) + ": MASKED", text)


def with_cpp_missing_genotype_text(text):
    """The JSON text of either version with the lines that the C++ version writes in place of MissingGenotypeReason and
    LocusSkippedReason, and without the CountOfOfftargetReadPairs of the loci without coverage, which C++ writes only if
    they have reads, as compare_eh_outputs.with_cpp_missing_genotype_fields does for the parsed JSON."""
    text = re.sub(
        r'(?:, )?\n {4}"[^\n]*": \{\n {6}"LocusId": [^\n]*,\n {6}"LocusSkippedReason": "(?:%s)"\n {4}\}'
        % "|".join(sorted(seeking.compare_eh_outputs.REASONS_WITHOUT_CPP_RECORD)), "", text)
    text = re.sub(r'\n {10}"MissingGenotypeReason": "\w+",', "", text)
    text = re.sub(r'(\n {6}"Coverage": 0\.0,(?:\n {6}[^\n]*)*?)\n {10}"CountOfOfftargetReadPairs": 0,', r"\1", text)
    return re.sub(
        r'"LocusSkippedReason": "(\w+)"',
        lambda match: '"Reason": "%s",\n      "Status": "skipped"'
        % seeking.compare_eh_outputs.CPP_REASONS[match.group(1)],
        text)


def without_rare_repeat_loci(text):
    """The JSON text of either version without the records of the loci with a RareRepeat."""
    return re.sub(
        r'\n {4}"[^\n]*": \{\n(?: {5}[^\n]*\n)*? {10}"VariantSubtype": "RareRepeat",\n(?: {5}[^\n]*\n)*? {4}\}',
        "", text)


def check_streaming_outputs(result, run_dir, oracle_json, rust_json):
    """The optimized-streaming checks of compare_run: the JSON texts are identical with only the RunInfo and RunStats
    records masked, MissingGenotypeReason and LocusSkippedReason in their C++ form, the loci in a common layout without
    the fields that Rust computes differently on purpose, and without the loci with a RareRepeat, and no per-contig temp
    file is left. Also counts the oracle's reservoir-sampled and quick-genotyped loci."""
    result["reservoir_sampled_loci"] = oracle_json.count('"ReservoirSampling": true')
    result["quick_genotyped_loci"] = oracle_json.count('"QuickGenotype": true')
    oracle_json, rust_json = (
        with_cpp_missing_genotype_text(
            without_rare_repeat_loci(seeking.compare_eh_outputs.with_common_layout_in_text(text)))
        for text in (oracle_json, rust_json))
    result["raw_json_identical"] = mask_volatile_records(oracle_json) == mask_volatile_records(rust_json)
    result["temp_files_removed"] = not [f for f in os.listdir(run_dir) if ".contig" in f]
    return result["raw_json_identical"] and result["temp_files_removed"]


def compare_run(work_dir, set_name, config, reads, reference, catalog, keep):
    """Runs both binaries for one set and configuration (whose options give the mode) and compares their outputs."""
    return seeking.compare_run(work_dir, set_name, config, reads, reference, catalog, keep, [], check_streaming_outputs)


def main():
    parser = seeking.argument_parser(__doc__)
    parser.add_argument("--genotyping-approach", choices=["auto", "only-quick", "only-full"], default="only-full")
    parser.add_argument("--configs", help="comma-separated names of the only configurations to run")
    args = parser.parse_args()
    seeking.compare_configurations(args, seeking.configured_inputs(args, *make_configs(args.genotyping_approach)),
                                   compare_run, DETERMINISM_CONFIGS, COUNTED_FIELDS)


if __name__ == "__main__":
    main()
