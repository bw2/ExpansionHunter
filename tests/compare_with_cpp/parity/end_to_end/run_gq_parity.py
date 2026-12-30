"""Compares the Rust ExpansionHunter with the C++ oracle with the genotype-quality model on (the default) and the same
minimum coverage (see run_seeking_parity.same_min_coverage), and checks that the model's own consumer reads the Rust
JSON as it reads the oracle's.

Both binaries run on each input set (the fixture sets of tests/compare_with_cpp/parity/fixture_sets.tsv, the minicrams
and the spiked samples) in seeking, optimized-streaming auto and optimized-streaming only-full mode. Their outputs must
be identical as parity/end_to_end/run_seeking_parity.py (seeking) and
tests/compare_with_cpp/parity/end_to_end/run_streaming_parity.py (optimized-streaming) compare them
(compare_eh_outputs.py semantics, the JSON bytes after masking RunInfo's run-specific fields and RunStats, the JSON
layout, the VCF bytes, the SVG files, the discovery log lines), but for the fields that Rust computes differently on
purpose (see compare_eh_outputs.py). Then both JSON outputs are read with the model repository's reader,
eh_json.extract_rows, but for the loci with a RareRepeat, whose Genotype and read counts include the off-target reads
only in C++, and each branch's feature matrix is built with features.build_matrix (the quick and full feature lists,
from the called alleles, as training does). The per-allele rows must be identical (None and NaN matched), and so must
the matrices, bit for bit with NaN matched. The model repository is only read. Outputs are deleted after each identical
comparison (unless --keep). The minicrams and the spiked samples are private data, numbered in name and list order.

Usage:
    python3 tests/compare_with_cpp/parity/end_to_end/run_gq_parity.py WORK_DIR --gqm-repo DIR
        [--minicrams DIR HG38 CATALOG] [--spiked-list FILE --spiked-catalog JSON --hg38 FA] [--jobs N] [--keep]
        [--no-fixtures]
The oracle binary is ORACLE_BINARY, or <repo>/tests/compare_with_cpp/oracle/build/bin/ExpansionHunter-oracle.
"""

import functools
import math
import os
import sys

import numpy as np
import pandas as pd

import run_seeking_parity as seeking
import run_streaming_parity as streaming

# The options of each mode and its own checks of the outputs, among them that of the JSON layout
MODES = {
    "seeking": (["--analysis-mode", "seeking"], seeking.check_nlohmann_layout),
    "streaming_auto": (["--analysis-mode", "optimized-streaming"], streaming.check_streaming_outputs),
    "streaming_only_full": (["--analysis-mode", "optimized-streaming", "--genotyping-approach", "only-full"],
                            streaming.check_streaming_outputs),
}


def same_value(a, b):
    """Equality with NaN equal to NaN and None to None."""
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return True
    return type(a) is type(b) and a == b


def same_rows(rows_a, rows_b):
    return len(rows_a) == len(rows_b) and all(
        row_a.keys() == row_b.keys() and all(same_value(row_a[k], row_b[k]) for k in row_a)
        for row_a, row_b in zip(rows_a, rows_b))


def feature_matrices(rows, eh_json, features):
    """Each branch's feature matrix from the called alleles' rows."""
    called = pd.DataFrame([row for row in rows if row["eh"] is not None])
    matrices = {}
    for branch in (eh_json.BRANCH_QUICK, eh_json.BRANCH_FULL):
        branch_rows = called[called["genotyping_branch"] == branch] if len(called) else called
        if len(branch_rows):
            matrix, _ = features.build_matrix(branch_rows, branch)
            matrices[branch] = matrix.to_numpy(dtype=np.float64)
    return matrices


def same_bits(a, b):
    """Bit-identical arrays, with every NaN equal to every NaN."""
    if a.shape != b.shape:
        return False
    nan_a, nan_b = np.isnan(a), np.isnan(b)
    return np.array_equal(nan_a, nan_b) and np.array_equal(a[~nan_a].view(np.uint64), b[~nan_b].view(np.uint64))


def has_no_rare_repeat(locus):
    return not seeking.compare_eh_outputs.rare_repeats({"LocusResults": {locus["LocusId"]: locus}})


def check_model_consumer(output_checks, eh_json, features, result, run_dir, oracle_json, rust_json):
    """The checks seeking.compare_run adds here: the mode's own output_checks, and that the model's consumer reads the
    same rows and feature matrices from both JSON outputs, without the loci with a RareRepeat. Counts what it reads."""
    oracle_rows, rust_rows = (
        list(eh_json.extract_rows(os.path.join(run_dir, side + ".json"), locus_filter=has_no_rare_repeat))
        for side in ("oracle", "rust"))
    oracle_matrices, rust_matrices = (feature_matrices(rows, eh_json, features) for rows in (oracle_rows, rust_rows))
    counts = {"rows": len(oracle_rows), "no_call_rows": sum(row["eh"] is None for row in oracle_rows)}
    for branch, matrix in oracle_matrices.items():
        counts[branch + "_rows"] = matrix.shape[0]
        counts[branch + "_values"] = matrix.size
        counts[branch + "_nan_values"] = int(np.isnan(matrix).sum())
    result["consumer_counts"] = counts
    result["rows_identical"] = bool(oracle_rows) and same_rows(oracle_rows, rust_rows)
    result["matrices_identical"] = oracle_matrices.keys() == rust_matrices.keys() and all(
        same_bits(matrix, rust_matrices[branch]) for branch, matrix in oracle_matrices.items())
    output_checks_pass = output_checks(result, run_dir, oracle_json, rust_json)
    return output_checks_pass and result["rows_identical"] and result["matrices_identical"]


def main():
    parser = seeking.argument_parser(__doc__)
    parser.add_argument("--gqm-repo", required=True, help="the ExpansionHunterGenotypeQualityModel checkout")
    parser.add_argument("--spiked-list", help="a file listing spiked sample directories, each with reads.bam")
    parser.add_argument("--spiked-catalog")
    parser.add_argument("--hg38")
    args = parser.parse_args()
    # Read the repository without writing its bytecode cache
    sys.dont_write_bytecode = True
    sys.path.insert(0, args.gqm_repo)
    import eh_json  # noqa: E402
    import features  # noqa: E402

    inputs = seeking.input_sets(args)
    if args.spiked_list:
        with open(args.spiked_list) as f:
            sample_dirs = f.read().split()
        if not sample_dirs:
            sys.exit(f"ERROR: no sample directory in {args.spiked_list}")
        inputs += [(f"spiked_{number}", os.path.join(sample_dir, "reads.bam"), args.hg38, args.spiked_catalog)
                   for number, sample_dir in enumerate(sample_dirs, 1)]
    results = seeking.run_in_parallel(
        seeking.compare_run,
        [(args.work_dir, set_name, (mode, []), reads, reference, catalog, args.keep, options,
          functools.partial(check_model_consumer, output_checks, eh_json, features))
         for set_name, reads, reference, catalog in inputs for mode, (options, output_checks) in MODES.items()],
        args.jobs)
    for mode in MODES:
        print(f"{mode}:")
        seeking.report([result for result in results if result["config"] == mode],
                       ["keys", "called_by_both", "reviewer_field_counts", "consumer_counts"])
    sys.exit(0 if all(result["identical"] for result in results) else 1)


if __name__ == "__main__":
    main()
