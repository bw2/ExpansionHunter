"""Checks --resume end to end: for each input set, a run interrupted after k checkpointed loci (the
--internal-abort-after-loci test hook, exit code 137) and then resumed, possibly with another thread count, must give
the same output as an uninterrupted run of the Rust binary (JSON text apart from RunInfo and RunStats, VCF text) and as
the C++ oracle's uninterrupted run (compared as run_seeking_parity.py does), and leave no checkpoint or temp
files.

Usage:
    python3 tests/compare_with_cpp/parity/end_to_end/run_resume_parity.py WORK_DIR
        [--minicrams DIR HG38_FASTA HG38_CATALOG] [--jobs N]

Each set runs in optimized-streaming mode (--genotyping-approach auto, the catalog's discovery). The interruptions are
after 1 locus and after half of the loci, each with --threads 1 then 3 and with --threads 3 then 1 (with --quick, only
after half of the loci, --threads 1 then 3). The outputs of a set stay in WORK_DIR and are deleted if all its runs are
identical (unless --keep). Those of the other sets are kept, also for the private data. Each run starts with an empty
directory WORK_DIR/<set>/<run>: what an earlier run left there is deleted. Prints a summary and exits with an error on
any difference or if nothing is selected.
"""

import glob
import json
import os
import re
import shutil
import sys

import run_seeking_parity as seeking

STREAMING = ["--analysis-mode", "optimized-streaming"]
STREAMING += seeking.same_min_coverage(STREAMING)
THREAD_CHANGES = [(1, 3), (3, 1)]


def body(prefix):
    """The JSON without RunInfo and RunStats (as resume_tests.py cuts it), and the VCF"""
    with open(prefix + ".json") as f:
        text = f.read().split('\n  "RunStats"')[0]
    with open(prefix + ".vcf") as f:
        vcf = f.read()
    return re.sub(r'\n  "RunInfo": \{.*?\n  \},', "", text, count=1, flags=re.S), vcf


def compare(work_dir, set_name, reads, reference, catalog, quick, keep):
    uninterrupted_dir = seeking.new_run_dir(work_dir, set_name, "uninterrupted")
    oracle_prefix, baseline_prefix = (os.path.join(uninterrupted_dir, side) for side in ("oracle", "rust"))
    codes = (seeking.run_binary(seeking.ORACLE, oracle_prefix, reads, reference, catalog, STREAMING),
             seeking.run_binary(seeking.RUST, baseline_prefix, reads, reference, catalog, STREAMING))
    if codes != (0, 0):
        return [{"set": set_name, "identical": False, "exit_codes": codes}]
    baseline = body(baseline_prefix)
    with open(baseline_prefix + ".json") as f:
        num_records = len(json.load(f)["LocusResults"])
    results = []
    abort_points = [max(1, num_records // 2)] if quick else sorted({1, max(1, num_records // 2)})
    for abort_after in abort_points:
        for first_threads, second_threads in THREAD_CHANGES[:1] if quick else THREAD_CHANGES:
            name = f"abort{abort_after}_t{first_threads}_t{second_threads}"
            prefix = os.path.join(seeking.new_run_dir(work_dir, set_name, name), "rust")
            result = {"set": set_name, "run": name}
            result["interrupted_exit_code"] = seeking.run_binary(
                seeking.RUST, prefix, reads, reference, catalog,
                STREAMING + ["--resume", "--threads", str(first_threads), "--internal-abort-after-loci",
                             str(abort_after)], prefix + ".interrupted.log")
            with open(prefix + ".processed_loci.txt") as f:
                result["checkpointed"] = len(f.read().splitlines()) - 1
            result["resumed_exit_code"] = seeking.run_binary(
                seeking.RUST, prefix, reads, reference, catalog,
                STREAMING + ["--resume", "--threads", str(second_threads)])
            if result["resumed_exit_code"] != 0:
                result["identical"] = False
                results.append(result)
                continue
            result["same_as_uninterrupted"] = body(prefix) == baseline
            output_fields, *_ = seeking.compare_outputs(oracle_prefix, prefix, STREAMING, catalog)
            result["keys"] = output_fields["keys"]
            result["same_as_oracle"] = output_fields["outputs_identical"]
            result["leftovers"] = [os.path.basename(p) for p in glob.glob(prefix + ".*")
                                   if ".processed_loci" in p or ".contig" in p]
            result["identical"] = (result["interrupted_exit_code"] == 137 and result["checkpointed"] == abort_after
                                   and result["same_as_uninterrupted"] and result["same_as_oracle"]
                                   and not result["leftovers"])
            results.append(result)
    if all(result["identical"] for result in results) and not keep:
        for name in ["uninterrupted"] + [result["run"] for result in results]:
            shutil.rmtree(os.path.join(work_dir, set_name, name))
    return results


def main():
    parser = seeking.argument_parser(__doc__)
    parser.add_argument("--quick", action="store_true",
                        help="one interruption per set: after half of the loci, --threads 1 then 3")
    args = parser.parse_args()
    jobs = [(args.work_dir, *input_set, args.quick, args.keep)
            for input_set in seeking.input_sets(args, seeking.GOLDEN_SETS)]
    results = [result for set_results in seeking.run_in_parallel(compare, jobs, args.jobs) for result in set_results]
    seeking.report(results, ["keys"])
    sys.exit(0 if all(result["identical"] for result in results) else 1)


if __name__ == "__main__":
    main()
