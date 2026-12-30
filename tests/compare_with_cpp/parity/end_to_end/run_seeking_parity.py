"""Compares the seeking-mode outputs of the Rust ExpansionHunter with the C++ oracle's, run by run.

Both binaries run on the same inputs with the same options. For each run, the JSON outputs are compared with
compare_eh_outputs.py (semantically) and byte for byte after masking RunInfo's run-specific fields and RunStats, both in
a common layout and without the fields that Rust computes differently on purpose (the longest pure segments, the
consensus sequences, the motif counts of each allele and the flanking variants); the VCFs are compared byte for byte
(decompressed), but for the fields that only Rust writes. At a RareRepeat, only the genotype with off-target reads and
what doesn't depend on those reads is compared (see compare_eh_outputs.py). Each run also checks that the Rust JSON text
is laid out exactly as re-serializing it in nlohmann's dump(2) style gives (so the byte comparison covers its layout),
and that the SVG files written under the output prefix (read visualizations) are the same files, byte for byte. A run
where either binary fails, or whose outputs hold no variant although no option leaves variants out, is different.
Determinism: the Rust outputs of --threads 1 and --threads 4 runs must be identical after masking.

Usage:
    python3 tests/compare_with_cpp/parity/end_to_end/run_seeking_parity.py WORK_DIR
        [--minicrams DIR HG38_FASTA HG38_CATALOG] [--jobs N]
        [--configs C1,C2,...] [--keep] [--no-fixtures]

The minicrams (every .cram or .bam file in DIR) are private data: they are numbered in name order (the sets minicram_1,
minicram_2, ...). They also run with a RareRepeat copy of the catalog (made by make_rare_repeat_catalog.py), as the sets
minicram_1_rare, minicram_2_rare, ... The outputs of a run stay in WORK_DIR and are deleted if they are identical
(unless --keep). Those of the other runs are kept, also for the private data.
Each run starts with an empty directory WORK_DIR/<set>/<configuration>: what an earlier run left there is deleted.
Prints a summary and writes WORK_DIR/summary.json; exits with an error if a run is different or nothing is selected. The
other runners in this directory reuse this module's comparison and helpers.
"""

import argparse
import collections
import concurrent.futures
import glob
import json
import os
import re
import shutil
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "tests", "compare_with_cpp"))
import compare_eh_outputs  # noqa: E402

RUST = os.path.join(REPO, "build", "release", "ExpansionHunter")
ORACLE = os.environ.get("ORACLE_BINARY", os.path.join(
    REPO, "tests", "compare_with_cpp", "oracle", "build", "bin", "ExpansionHunter-oracle"))
FIXTURES = os.path.join(REPO, "tests", "e2e", "data")
# (set name, reads, reference, catalog) of the example and the e2e fixture sets (parity/fixture_sets.tsv, which
# the shell runners read too)
with open(os.path.join(REPO, "tests", "compare_with_cpp", "parity", "fixture_sets.tsv")) as fixture_sets_file:
    FIXTURE_SETS = [(fields[0],) + tuple(os.path.join(REPO, path) for path in fields[1:])
                    for fields in (line.rstrip("\n").split("\t") for line in fixture_sets_file)
                    if fields[0] and not fields[0].startswith("#")]
GOLDEN_DIR = os.path.join(REPO, "tests", "golden")


def golden_runs(golden_dir):
    """The (set name, run name, options) of each run of a golden matrix, from the table in its MATRIX.md, which
    save_cpp_outputs_to_golden.sh writes: the options are the first code span of the third column. Fails unless the
    table lists exactly the runs that have a directory, so that a table cut short can't leave runs out of the
    comparison"""
    with open(os.path.join(golden_dir, "MATRIX.md")) as matrix:
        rows = [re.match(r"\| (\w+) \| (\w+) \| `([^`]+)`", line) for line in matrix]
    runs = [(row[1], row[2], row[3].split()) for row in rows if row]
    if not runs or (sorted(os.path.join(golden_dir, set_name, run_name) for set_name, run_name, _ in runs)
                    != sorted(glob.glob(os.path.join(golden_dir, "*", "*")))):
        sys.exit(f"ERROR: the runs listed in {golden_dir}/MATRIX.md are not those with a directory in {golden_dir}")
    return runs


# The fixture sets of the golden matrix, in its order, which the golden, bamlet and resume runners use too
GOLDEN_SETS = list(dict.fromkeys(set_name for set_name, _, _ in golden_runs(GOLDEN_DIR)))
SEEKING = ["--analysis-mode", "seeking"]


def same_min_coverage(options):
    """The option that gives both programs the same minimum coverage in a run with the given options, since the default
    is 10 in C++ and 4 in Rust. There is no minimum where the quick genotyper is used, since only the C++ version's
    applies it."""
    uses_quick_genotyper = "optimized-streaming" in options and "only-full" not in options
    return ["--min-locus-coverage", "0" if uses_quick_genotyper else "4"]


# The REViewer outputs, all of which are on by default but the flanking variants, turned off with the option names that
# the C++ version takes too
NO_REVIEWER_OUTPUTS = ["--dont-output-quality-metrics", "--dont-output-consensus-sequences",
                       "--disable-compressed-readviz-output", "--disable-all-plots"]
# Off-target region discovery, incl. the read visualization of its genotype: compared, and counted
DISCOVERY_FIELDS = ["CountOfOfftargetReadPairs", "GenotypeWithOfftargetReads",
                    "GenotypeConfidenceIntervalWithOfftargetReads", "CompressedReadVizWithOfftargetReads"]
# The log lines of off-target region discovery: the summary of each locus where it ran (debug, but info in C++ where
# regions were found), and the decision about each discovered region (debug: the region, its seeds, dropped by the cap,
# skipped as too deep with its read count, or kept with its read and in-repeat pair counts)
DISCOVERY_LOG_LINE = re.compile(r",\[(Locus .*?: (?:off-target region discovery found|discovered region) .*)\]$")
# The REViewer-derived fields and the genotype-quality fields (pOk stands for the four per-allele
# predictions), compared and counted
REVIEWER_FIELDS = ["AlleleQualityMetrics", "CountsOfHighQualityUnambiguousReads", "CompressedReadViz",
                   "RepeatAllelePhasing", "pOk", "GenotypeQualityModelVersion"]
# The embedded genotype-quality model's file, for the runs that load it with --genotype-quality-model
GQ_MODEL_FILE = os.path.join(REPO, "crates", "gqmodel", "data",
                             "genotype_quality_model_from_HG002_and_CHM1_CHM13_plus50.20261221.json.gz")
MASKED_PATHS = sorted(compare_eh_outputs.MASKED_TOP_LEVEL_FIELDS) + [
    "RunInfo." + name for name in sorted(compare_eh_outputs.MASKED_RUN_INFO_FIELDS)]
# The options that leave variants out of the outputs, with which a run may rightly have none
SKIP_OPTIONS = {"--skip-hom-ref", "--skip-missing-genotypes"}
# The counts of a result that the summary totals (a dict of counts adds each of its counts)
COUNTED_FIELDS = ["keys", "called_by_both", "vcf_records", "svgs", "svg_bytes", "discovery_loci",
                  "discovery_region_lines", "reviewer_field_counts", "discovery_field_counts"]

# (name, options). The REViewer outputs are on (the defaults) except in "no_reviewer".
FIXTURE_CONFIGS = [
    ("base", []),
    ("threads4", ["--threads", "4"]),
    ("z", ["-z"]),
    ("skip_hom_ref", ["--skip-hom-ref"]),
    ("skip_missing", ["--skip-missing-genotypes"]),
    ("skip_both", ["--skip-hom-ref", "--skip-missing-genotypes"]),
    ("cache_mates", ["--cache-mates"]),
    ("copy_catalog_fields", ["--copy-catalog-fields"]),
    ("male", ["--sex", "male"]),
    ("discover", ["--discover-offtarget-regions"]),
    ("no_discovery", ["--disable-offtarget-discovery"]),
    ("all_options", ["--threads", "3", "-z", "--cache-mates", "--copy-catalog-fields", "--skip-hom-ref"]),
    ("plot_all", ["--plot-all"]),
    ("flanking_variants", ["--output-flanking-variants"]),
    ("plot_all_flanking_male", ["--plot-all", "--output-flanking-variants", "--sex", "male"]),
    ("no_reviewer", NO_REVIEWER_OUTPUTS),
    ("gq_model_file", ["--genotype-quality-model", GQ_MODEL_FILE]),
]
MINICRAM_CONFIGS = [
    ("base", ["--disable-offtarget-discovery"]),
    ("threads4", ["--disable-offtarget-discovery", "--threads", "4"]),
    ("discover", []),
    ("discover_threads3", ["--threads", "3"]),
    ("cache_mates_threads4", ["--disable-offtarget-discovery", "--cache-mates", "--threads", "4"]),
    ("z_copy_skip_hom_ref", ["--disable-offtarget-discovery", "-z", "--copy-catalog-fields", "--skip-hom-ref"]),
    ("skip_missing", ["--disable-offtarget-discovery", "--skip-missing-genotypes"]),
    ("male", ["--disable-offtarget-discovery", "--sex", "male"]),
    ("plot_all_flanking", ["--disable-offtarget-discovery", "--plot-all", "--output-flanking-variants"]),
    ("no_reviewer", ["--disable-offtarget-discovery"] + NO_REVIEWER_OUTPUTS),
    ("gq_model_file", ["--disable-offtarget-discovery", "--genotype-quality-model", GQ_MODEL_FILE]),
]
# The configurations of the minicrams with the RareRepeat copy of the catalog, here and in run_streaming_parity.py
RARE_REPEAT_CONFIGS = [
    ("rare_base", []),
    ("rare_threads4_cache_mates", ["--threads", "4", "--cache-mates"]),
    ("rare_plot_all_flanking", ["--plot-all", "--output-flanking-variants"]),
]


def discovery_log_lines(log_path):
    """The discovery log lines of each locus, in the order the locus logged them"""
    lines = collections.defaultdict(list)
    with open(log_path, errors="replace") as log:
        for line in log:
            match = DISCOVERY_LOG_LINE.search(line.rstrip("\n"))
            if match:
                lines[match.group(1).split(":")[0]].append(match.group(1))
    return dict(lines)


def compare_discovery_logs(oracle_prefix, rust_prefix):
    """Whether both logs have the same discovery lines for each locus; the number of loci and of region lines"""
    oracle, rust = discovery_log_lines(oracle_prefix + ".log"), discovery_log_lines(rust_prefix + ".log")
    region_lines = sum(1 for lines in oracle.values() for line in lines if ": discovered region " in line)
    return oracle == rust, len(oracle), region_lines


def svg_files(run_dir, side):
    """The SVG files a run wrote under <run_dir>/<side>, by their name after the prefix"""
    return {name[len(side):]: os.path.join(run_dir, name) for name in os.listdir(run_dir)
            if name.startswith(side + ".") and name.endswith(".svg")}


def with_cpp_svg_names(files, output):
    """The SVG files of a Rust run (see svg_files) by the names C++ gives them: the image that C++ writes for a locus
    with a RareRepeat is the one with off-target reads, if Rust writes one. The JSON output of either version tells
    the RareRepeats."""
    files = dict(files)
    for locus_id, _ in compare_eh_outputs.rare_repeats(output):
        if f".{locus_id}.with_offtarget_reads.svg" in files:
            files[f".{locus_id}.svg"] = files.pop(f".{locus_id}.with_offtarget_reads.svg")
    return files


def compare_svgs(run_dir, output):
    """Whether both sides wrote the same SVG files with the same bytes, with their count and bytes. The JSON output of
    either version tells the RareRepeats."""
    files = {"oracle": svg_files(run_dir, "oracle"), "rust": with_cpp_svg_names(svg_files(run_dir, "rust"), output)}
    identical = set(files["oracle"]) == set(files["rust"])
    num_bytes = 0
    for name, path in files["oracle"].items():
        with open(path, "rb") as f:
            oracle_bytes = f.read()
        num_bytes += len(oracle_bytes)
        if name in files["rust"]:
            with open(files["rust"][name], "rb") as f:
                identical &= oracle_bytes == f.read()
    return identical, len(files["oracle"]), num_bytes


def count_fields(value, names, counts):
    """Counts, by name, the fields of `value` (at any depth) whose name is in `names`."""
    if isinstance(value, dict):
        for k, v in value.items():
            if k in names:
                counts[k] += 1
            count_fields(v, names, counts)
    elif isinstance(value, list):
        for v in value:
            count_fields(v, names, counts)


def read_text(path):
    """Returns the text of a file, decompressed if its name ends in .gz."""
    with compare_eh_outputs.open_text(path) as f:
        return f.read()


def new_run_dir(work_dir, *names):
    """Makes the directory of a run about to start, WORK_DIR/<names>, and returns its path. The outputs of an earlier
    run there are deleted: they would be compared as if this run had written them."""
    run_dir = os.path.join(work_dir, *names)
    if os.path.isdir(run_dir):
        shutil.rmtree(run_dir)
    os.makedirs(run_dir)
    return run_dir


def run_binary(binary, prefix, reads, reference, catalog, options, log_path=None):
    """Runs one binary and returns its exit code; its log goes to log_path (default <prefix>.log)."""
    command = [binary, "--reads", reads, "--reference", reference, "--catalog", catalog,
               "--output-prefix", prefix] + options
    with open(log_path or prefix + ".log", "w") as log:
        return subprocess.run(command, stdout=log, stderr=subprocess.STDOUT).returncode


def remove_reference_repeat_purity(json_path):
    """Removes the ReferenceRepeatPurity fields, none of which is the last field of its record, from the text of a JSON
    output."""
    with open(json_path) as f:
        text = f.read()
    with open(json_path, "w") as f:
        f.write(re.sub(r'\n *"ReferenceRepeatPurity": [^\n]*,', "", text))


def masked_json(prefix, suffix):
    """The JSON output, parsed by parse_keeping_text, without its volatile fields."""
    return compare_eh_outputs.remove_ignored_fields(
        compare_eh_outputs.parse_keeping_text(read_text(prefix + ".json" + suffix)), MASKED_PATHS)


def comparable_json_texts(expected_prefix, actual_prefix, suffix):
    """The C++ and Rust JSON outputs re-serialized without their volatile fields and what differs on purpose (see
    compare_eh_outputs.py)."""
    outputs = [compare_eh_outputs.with_common_layout(masked_json(prefix, suffix))
               for prefix in (expected_prefix, actual_prefix)]
    return [compare_eh_outputs.dump_like_nlohmann(output) for output in compare_eh_outputs.with_cpp_fields(*outputs)]


def compare_outputs(expected_prefix, actual_prefix, options, catalog):
    """Compares the JSON and VCF outputs of two runs with the same options: what all end-to-end runners call identical.

    Returns:
        The fields for the run's result: its numbers of variants, of those called by both and of VCF records; whether
        the outputs are the same semantically (compare_eh_outputs.py), and as text (the JSON after masking its volatile
        fields, and the VCF), both without what differs on purpose (see compare_eh_outputs.py); whether anything was
        compared (outputs without any variant count only with an option that leaves variants out); outputs_identical,
        which is all of these; and the differences, if there are semantic ones. Then the expected JSON without its
        volatile fields, the actual one's masked text, and the actual VCF's text.
    """
    suffix = ".gz" if "-z" in options else ""
    expected, actual = compare_eh_outputs.load_outputs(
        expected_prefix + ".json" + suffix, actual_prefix + ".json" + suffix)
    rare_repeat_intervals = compare_eh_outputs.rare_repeat_intervals(expected, actual)
    vcf_paths = [prefix + ".vcf" + suffix for prefix in (expected_prefix, actual_prefix)]
    summary = {
        "locus_results": compare_eh_outputs.compare_locus_results(
            expected, actual, compare_eh_outputs.load_catalog_variant_ids(catalog)),
        "outside_locus_results": compare_eh_outputs.compare_json_outside_locus_results(expected, actual),
        "vcf": compare_eh_outputs.compare_vcfs(*vcf_paths, rare_repeat_intervals)}
    locus = summary["locus_results"]
    expected_text, actual_text = comparable_json_texts(expected_prefix, actual_prefix, suffix)
    actual_vcf = read_text(vcf_paths[1])
    expected_vcf_lines, actual_vcf_lines = (
        compare_eh_outputs.comparable_vcf_lines(path, rare_repeat_intervals) for path in vcf_paths)
    fields = {
        "keys": locus["keys"],
        "called_by_both": locus["called_by_both"],
        "vcf_records": sum(1 for line in actual_vcf.splitlines() if not line.startswith("#")),
        "semantically_identical": compare_eh_outputs.is_identical(summary),
        "json_bytes_identical": expected_text == actual_text,
        "vcf_bytes_identical": expected_vcf_lines == actual_vcf_lines,
        "has_variants": locus["keys"] > 0 or not SKIP_OPTIONS.isdisjoint(options),
    }
    fields["outputs_identical"] = (fields["semantically_identical"] and fields["json_bytes_identical"]
                                   and fields["vcf_bytes_identical"] and fields["has_variants"])
    if not fields["semantically_identical"]:
        fields["differences"] = {
            "state_changes": locus["state_changes"][:20],
            "field_differences": dict(list(locus["field_differences"].items())[:20]),
            "outside": summary["outside_locus_results"],
            "vcf": {name: value[:20] if isinstance(value, list) else value for name, value in summary["vcf"].items()}}
    return fields, expected, compare_eh_outputs.dump_like_nlohmann(masked_json(actual_prefix, suffix)), actual_vcf


def check_nlohmann_layout(result, run_dir, oracle_json, rust_json):
    """The seeking-mode check of compare_run: the Rust JSON text is laid out exactly as re-serializing it in nlohmann's
    dump(2) style gives, so the byte comparison of the masked JSON covers its layout."""
    result["rust_json_layout_is_nlohmann"] = compare_eh_outputs.dump_like_nlohmann(
        compare_eh_outputs.parse_keeping_text(rust_json)) + "\n" == rust_json
    return result["rust_json_layout_is_nlohmann"]


def compare_run(work_dir, set_name, config, reads, reference, catalog, keep, mode_options=SEEKING,
                mode_checks=check_nlohmann_layout):
    """Runs both binaries for one set and configuration (with mode_options ahead of its options) and compares their
    outputs, and the log lines of off-target region discovery, which Rust writes only at debug level.
    mode_checks(result, run_dir, oracle JSON text, Rust JSON text) adds the mode's own checks to the result and returns
    whether they pass. A run where either binary fails is different.

    Without quality metrics, Rust leaves out ReferenceRepeatPurity too, so it is removed from the C++ output."""
    name, options = config
    options = mode_options + options + ["--log-level", "debug"]
    options += same_min_coverage(options)
    run_dir = new_run_dir(work_dir, set_name, name)
    result = {"set": set_name, "config": name}
    suffix = ".gz" if "-z" in options else ""
    oracle_prefix, rust_prefix = os.path.join(run_dir, "oracle"), os.path.join(run_dir, "rust")
    result["exit_codes"] = {"oracle": run_binary(ORACLE, oracle_prefix, reads, reference, catalog, options),
                            "rust": run_binary(RUST, rust_prefix, reads, reference, catalog, options)}
    if result["exit_codes"] != {"oracle": 0, "rust": 0}:
        result["identical"] = False
        return result

    if "--dont-output-quality-metrics" in options:
        remove_reference_repeat_purity(oracle_prefix + ".json")
    output_fields, expected, result["masked_rust_json"], result["rust_vcf"] = compare_outputs(
        oracle_prefix, rust_prefix, options, catalog)
    result.update(output_fields)
    reviewer_counts, discovery_counts = collections.Counter(), collections.Counter()
    count_fields(expected, set(REVIEWER_FIELDS), reviewer_counts)
    count_fields(expected, set(DISCOVERY_FIELDS), discovery_counts)
    result["reviewer_field_counts"] = dict(reviewer_counts)
    result["discovery_field_counts"] = dict(discovery_counts)
    result["svgs_identical"], result["svgs"], result["svg_bytes"] = compare_svgs(run_dir, expected)
    (result["discovery_logs_identical"], result["discovery_loci"],
     result["discovery_region_lines"]) = compare_discovery_logs(oracle_prefix, rust_prefix)
    mode_checks_pass = mode_checks(result, run_dir, read_text(oracle_prefix + ".json" + suffix),
                                   read_text(rust_prefix + ".json" + suffix))
    result["identical"] = (mode_checks_pass and result["outputs_identical"] and result["svgs_identical"]
                           and result["discovery_logs_identical"])
    if result["identical"] and not keep:
        shutil.rmtree(run_dir)
    return result


def argument_parser(description):
    """The options of the end-to-end runners: WORK_DIR, --minicrams, --jobs, --keep and --no-fixtures"""
    parser = argparse.ArgumentParser(description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("work_dir")
    parser.add_argument("--minicrams", nargs=3, metavar=("DIR", "HG38_FASTA", "HG38_CATALOG"))
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--keep", action="store_true", help="keep the outputs of identical runs")
    parser.add_argument("--no-fixtures", action="store_true", help="run only the minicrams")
    return parser


def input_group(set_name):
    """The group of an input set: the private minicrams or spiked samples (run_gq_parity.py), or the fixtures"""
    return next((group for group, prefix in (("minicrams", "minicram_"), ("spiked", "spiked_"))
                 if set_name.startswith(prefix)), "fixtures")


def is_private(set_name):
    """Whether a set is private data (a minicram or a spiked sample)"""
    return input_group(set_name) != "fixtures"


def input_sets(args, fixture_set_names=None):
    """The (set name, reads, reference, catalog) of the fixture sets (all of FIXTURE_SETS or the named ones; none with
    --no-fixtures), then of every .cram or .bam file of the --minicrams directory (the private sets minicram_1,
    minicram_2, ... in the order of the file names)."""
    sets = [] if args.no_fixtures else [input_set for input_set in FIXTURE_SETS
                                        if fixture_set_names is None or input_set[0] in fixture_set_names]
    if args.minicrams:
        minicram_dir, hg38, hg38_catalog = args.minicrams
        names = sorted(name for name in os.listdir(minicram_dir) if name.endswith((".cram", ".bam")))
        if not names:
            sys.exit(f"ERROR: no .cram or .bam file in {minicram_dir}")
        sets += [(f"minicram_{number}", os.path.join(minicram_dir, name), hg38, hg38_catalog)
                 for number, name in enumerate(names, 1)]
    return sets


def configured_inputs(args, fixture_configs, minicram_configs, rare_repeat_configs):
    """The input sets (see input_sets), each with its configurations, for compare_configurations. Each minicram is
    followed by the same reads with a RareRepeat copy of the catalog, which is written to WORK_DIR."""
    rare_repeat_catalog = os.path.join(args.work_dir, "rare_repeat_catalog.json")
    if args.minicrams:
        os.makedirs(args.work_dir, exist_ok=True)
        subprocess.run([sys.executable, os.path.join(SCRIPT_DIR, "make_rare_repeat_catalog.py"),
                        args.minicrams[2], rare_repeat_catalog], check=True)
    inputs = []
    for set_name, reads, reference, catalog in input_sets(args):
        if is_private(set_name):
            inputs += [(set_name, reads, reference, catalog, minicram_configs),
                       (set_name + "_rare", reads, reference, rare_repeat_catalog, rare_repeat_configs)]
        else:
            inputs.append((set_name, reads, reference, catalog, fixture_configs))
    return inputs


def selected_configs(configs_option, configs):
    """Those of the (name, options) configurations of the selected input sets that --configs names, or all of them
    without the option. Exits if a name is none of theirs."""
    if configs_option is None or not configs:
        return configs
    names = configs_option.split(",")
    unknown = sorted(set(names) - {config[0] for config in configs})
    if unknown:
        sys.exit(f"ERROR: --configs names no configuration of the selected input sets: {', '.join(map(repr, unknown))} "
                 f"(they have: {', '.join(dict.fromkeys(config[0] for config in configs))})")
    return [config for config in configs if config[0] in names]


def run_in_parallel(function, jobs, num_threads):
    """function(*job) for every job, num_threads at a time, in the order of the jobs. Exits if there is no job, so that
    a run that selects nothing doesn't pass."""
    if not jobs:
        sys.exit("ERROR: nothing to compare: no input set is selected")
    with concurrent.futures.ThreadPoolExecutor(num_threads) as executor:
        return list(executor.map(lambda job: function(*job), jobs))


def report(results, counted_fields):
    """Prints each result that is not identical (a private one without its differences) and the totals of each input
    group: runs, identical runs and the sums of the counted fields. Drops the output texts that compare_run keeps in a
    result. Returns the totals."""
    totals = collections.Counter()
    for result in results:
        result.pop("masked_rust_json", None)
        result.pop("rust_vcf", None)
        group = input_group(result["set"])
        totals[group + "_runs"] += 1
        totals[group + "_identical"] += bool(result.get("identical"))
        for field in counted_fields:
            value = result.get(field, 0)
            for name, count in value.items() if isinstance(value, dict) else [(field, value)]:
                totals[group + "_" + name] += count
        if not result.get("identical"):
            print("DIFFERENT:", json.dumps(result, indent=1) if not is_private(result["set"])
                  else json.dumps({k: v for k, v in result.items() if k != "differences"}))
    print(json.dumps(dict(totals), indent=1))
    return dict(totals)


def compare_configurations(args, inputs, compare, determinism_configs, counted_fields):
    """The driver of the seeking and optimized-streaming runners. Runs compare(work dir, set name, configuration,
    reads, reference, catalog, keep) for every configuration of every input (set name, reads, reference, catalog,
    configurations), or with --configs for the named ones only, and checks that the masked Rust outputs of those of
    determinism_configs that ran for a set are identical. Prints the summary (with the totals of COUNTED_FIELDS and
    counted_fields), writes WORK_DIR/summary.json (without the identical private runs) and exits 1 on any
    difference."""
    selected = selected_configs(args.configs, [config for *_, configs in inputs for config in configs])
    jobs = [(args.work_dir, set_name, config, reads, reference, catalog, args.keep)
            for set_name, reads, reference, catalog, configs in inputs for config in configs if config in selected]
    results = run_in_parallel(compare, jobs, args.jobs)

    by_key = {(r["set"], r["config"]): r for r in results}
    determinism = []
    for set_name in sorted({r["set"] for r in results}):
        runs = [by_key[set_name, config] for config in determinism_configs if (set_name, config) in by_key]
        if len(runs) > 1 and all("masked_rust_json" in run for run in runs):
            determinism.append({"set": set_name, "identical": all(
                run["masked_rust_json"] == runs[0]["masked_rust_json"] and run["rust_vcf"] == runs[0]["rust_vcf"]
                for run in runs)})

    totals = report(results, COUNTED_FIELDS + counted_fields)
    print(f"Determinism ({', '.join(determinism_configs)}):", sum(d["identical"] for d in determinism), "of",
          len(determinism), "sets identical")
    with open(os.path.join(args.work_dir, "summary.json"), "w") as f:
        json.dump({"results": [r for r in results if not is_private(r["set"]) or not r.get("identical")],
                   "determinism": determinism, "totals": totals}, f, indent=1)
    sys.exit(0 if all(r.get("identical") for r in results) and all(d["identical"] for d in determinism) else 1)


def main():
    parser = argument_parser(__doc__)
    parser.add_argument("--configs", help="comma-separated names of the only configurations to run")
    args = parser.parse_args()
    compare_configurations(args, configured_inputs(args, FIXTURE_CONFIGS, MINICRAM_CONFIGS, RARE_REPEAT_CONFIGS),
                           compare_run, ["base", "threads4", "rare_base", "rare_threads4_cache_mates"], [])


if __name__ == "__main__":
    main()
