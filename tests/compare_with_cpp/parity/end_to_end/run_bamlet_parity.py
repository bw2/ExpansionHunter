"""Compares the bamlets (--enable-bamlet-output) of the Rust ExpansionHunter with the C++ oracle's, run by run.

Both binaries run on the same inputs with the same options plus --enable-bamlet-output. Each bamlet is decoded (every
field of every record, and the header as samtools prints it) and the records are compared sorted by
(locus index in the position-sorted catalog, fragment id, read 1 before read 2): the oracle writes them in no set
order when it runs several threads. The Rust bamlet must also come in this order, be the same at every thread count, and
leave no temp bamlet behind. The JSON outputs are checked to be the same as well (the bamlet must not change them), but
for the fields that Rust computes differently on purpose (see compare_eh_outputs.py).

Usage:
    python3 tests/compare_with_cpp/parity/end_to_end/run_bamlet_parity.py WORK_DIR
        [--minicrams DIR HG38_FASTA HG38_CATALOG] [--jobs N]
        [--configs C1,C2,...] [--keep] [--no-fixtures]

The outputs of a set stay in WORK_DIR and are deleted if all its runs are identical (unless --keep). Those of the other
sets are kept, also for the private data. Each run starts with an empty directory WORK_DIR/<set>/<configuration>: what
an earlier run left there is deleted. Prints a summary and exits with an error on any difference or if nothing is
selected.
"""

import glob
import os
import shutil
import sys

import compare_golden
import run_seeking_parity as seeking

SEEKING = ["--analysis-mode", "seeking", "--enable-bamlet-output"]
STREAMING = ["--analysis-mode", "optimized-streaming", "--enable-bamlet-output"]
# (name, options); the Rust runs of a set at several thread counts must give the same bamlet
CONFIGS = [
    ("seeking", SEEKING),
    ("seeking_threads3", SEEKING + ["--threads", "3"]),
    ("streaming_auto", STREAMING),
    ("streaming_auto_threads3", STREAMING + ["--threads", "3"]),
    ("streaming_only_full_threads2", STREAMING + ["--genotyping-approach", "only-full", "--threads", "2"]),
]
SAME_BAMLET_PAIRS = [("seeking", "seeking_threads3"), ("streaming_auto", "streaming_auto_threads3")]


def compare(work_dir, set_name, reads, reference, catalog, configs, keep):
    locus_order = compare_golden.catalog_order(catalog, reads)
    results = []
    rust_records = {}
    for name, options in configs:
        result = {"set": set_name, "config": name}
        run_dir = seeking.new_run_dir(work_dir, set_name, name)
        prefixes = {side: os.path.join(run_dir, side) for side in ("oracle", "rust")}
        codes = {side: seeking.run_binary(binary, prefixes[side], reads, reference, catalog,
                                          options + seeking.same_min_coverage(options))
                 for side, binary in (("oracle", seeking.ORACLE), ("rust", seeking.RUST))}
        result["exit_codes"] = codes
        if codes != {"oracle": 0, "rust": 0}:
            result["identical"] = False
            results.append(result)
            continue
        bamlet_fields, rust_records[name] = compare_golden.compare_bamlets(
            prefixes["oracle"] + "_realigned.bam", prefixes["rust"] + "_realigned.bam", locus_order)
        result.update(bamlet_fields)
        oracle_json, rust_json = seeking.comparable_json_texts(prefixes["oracle"], prefixes["rust"], "")
        result["json_identical"] = oracle_json == rust_json
        result["no_temp_bamlets"] = not [p for p in glob.glob(prefixes["rust"] + ".*.bam")]
        result["identical"] = result["records"] > 0 and all(
            result[field] for field in ("header_identical", "records_identical", "rust_in_sorted_order", "json_identical",
                                        "no_temp_bamlets"))
        results.append(result)
    for first, second in SAME_BAMLET_PAIRS:
        if first in rust_records and second in rust_records:
            same_across_threads = rust_records[first] == rust_records[second]
            for result in results:
                if result["config"] in (first, second):
                    result["same_across_thread_counts"] = same_across_threads
                    result["identical"] = result["identical"] and same_across_threads
    if all(result["identical"] for result in results) and not keep:
        for name, _ in configs:
            shutil.rmtree(os.path.join(work_dir, set_name, name))
    return results


def main():
    parser = seeking.argument_parser(__doc__)
    parser.add_argument("--configs", help="comma-separated names of the only configurations to run")
    args = parser.parse_args()
    configs = seeking.selected_configs(args.configs, CONFIGS)
    jobs = [(args.work_dir, *input_set, configs, args.keep)
            for input_set in seeking.input_sets(args, seeking.GOLDEN_SETS)]
    results = [result for set_results in seeking.run_in_parallel(compare, jobs, args.jobs) for result in set_results]
    seeking.report(results, ["records"])
    sys.exit(0 if all(result["identical"] for result in results) else 1)


if __name__ == "__main__":
    main()
