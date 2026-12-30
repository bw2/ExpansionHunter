"""Runs the Rust ExpansionHunter on every run of the golden matrix (tests/golden/MATRIX.md) and compares each output
with the stored oracle output: the JSON (semantically, and re-serialized after masking RunInfo's run-specific fields and
RunStats), the VCF record by record (both without the fields that Rust computes differently on purpose, among them those
of the genotype of a RareRepeat without off-target reads, see compare_eh_outputs.py), every SVG file byte for byte
(including the images of the genotype with off-target reads), the bamlet of the bamlet runs as decoded records (sorted
by locus, fragment id and read number; whether the records also come in the oracle's order is reported), and the resume
runs: an interrupted run (exit code 137 after one checkpointed locus) then a resumed one, whose output must equal the
oracle's resumed output, with no checkpoint or temp files left. The expected failures of MATRIX.md are checked too. Each
run starts with an empty directory WORK_DIR/<set>/<run>: what an earlier run left there is deleted.

Usage: python3 tests/compare_with_cpp/parity/end_to_end/compare_golden.py WORK_DIR [--golden DIR]
"""

import argparse
import collections
import glob
import json
import os
import sys

import pysam

import run_seeking_parity as seeking

DATA = seeking.FIXTURES
STREAMING = ["--analysis-mode", "optimized-streaming"]
FIXTURE_PATHS = {input_set[0]: input_set[1:] for input_set in seeking.FIXTURE_SETS}


def compare_svgs(golden_dir, rust_dir, expected):
    """The SVG files that are identical, differ, or are written by one side only. The golden JSON output tells the
    RareRepeats."""
    golden = seeking.svg_files(golden_dir, "out")
    rust = seeking.with_cpp_svg_names(seeking.svg_files(rust_dir, "out"), expected)
    result = {"identical": 0, "with_offtarget_reads": 0, "differing": [],
              "golden_only": sorted(set(golden) - set(rust)), "rust_only": sorted(set(rust) - set(golden))}
    for name in sorted(set(golden) & set(rust)):
        with open(golden[name], "rb") as g, open(rust[name], "rb") as r:
            if g.read() == r.read():
                result["identical"] += 1
                result["with_offtarget_reads"] += rust[name].endswith(".with_offtarget_reads.svg")
            else:
                result["differing"].append(name)
    return result


def decoded_bamlet(path):
    """The bamlet's header (as samtools would print it, without @PG) and its records, each a tuple of every field"""
    with pysam.AlignmentFile(path, "rb", check_sq=False) as bamlet:
        header = str(bamlet.header)
        records = [(r.query_name, r.flag, r.reference_id, r.reference_start, r.mapping_quality, r.cigarstring,
                    r.next_reference_id, r.next_reference_start, r.template_length, r.query_sequence,
                    tuple(r.query_qualities) if r.query_qualities is not None else None,
                    tuple(sorted(r.get_tags()))) for r in bamlet]
    return header, records


def bamlet_sort_key(record, locus_order):
    """(locus index, fragment id, mate): the locus is the graph id of the XG tag"""
    tags = dict(record[11])
    return locus_order[tags["XG"].split(",")[0]], record[0], record[1] & 128 != 0


def catalog_order(catalog_path, reads_path):
    """The index of each LocusId in the catalog sorted by position (the default --sort-catalog-by): by the contig of
    the first reference region (in the reads header's order), its start, the last region's end, then LocusId"""
    with pysam.AlignmentFile(reads_path, check_sq=False) as reads:
        contig_index = {name: index for index, name in enumerate(reads.references)}
    keys = []
    with seeking.compare_eh_outputs.open_text(catalog_path) as f:
        catalog = json.load(f)
    for record in catalog:
        regions = record["ReferenceRegion"]
        regions = regions if isinstance(regions, list) else [regions]
        first_contig, first_range = regions[0].rsplit(":", 1)
        if first_contig not in contig_index:
            continue  # skipped by the loader
        last_range = regions[-1].rsplit(":", 1)[1]
        keys.append((contig_index[first_contig], int(first_range.split("-")[0]), int(last_range.split("-")[1]),
                     record["LocusId"]))
    return {key[3]: index for index, key in enumerate(sorted(keys))}


def compare_bamlets(expected_path, rust_path, locus_order):
    """Compares two bamlets, their records sorted by locus, fragment id and read number. Returns the fields for the
    run's result and the Rust records"""
    expected_header, expected_records = decoded_bamlet(expected_path)
    rust_header, rust_records = decoded_bamlet(rust_path)
    sorted_rust_records = sorted(rust_records, key=lambda r: bamlet_sort_key(r, locus_order))
    return {
        "records": len(expected_records),
        "header_identical": expected_header == rust_header,
        "records_identical": sorted(expected_records, key=lambda r: bamlet_sort_key(r, locus_order)) == sorted_rust_records,
        "rust_in_sorted_order": rust_records == sorted_rust_records,
        "same_order_as_oracle": expected_records == rust_records,
    }, rust_records


def compare_run(work_dir, golden_root, set_name, run_name, options):
    golden_dir = os.path.join(golden_root, set_name, run_name)
    golden = os.path.join(golden_dir, "out")
    rust_dir = seeking.new_run_dir(work_dir, set_name, run_name)
    prefix = os.path.join(rust_dir, "out")
    reads, reference, catalog = FIXTURE_PATHS[set_name + "_cram31" if run_name == "seeking_cram31" else set_name]
    result = {"run": f"{set_name}/{run_name}"}
    if run_name == "streaming_resume":
        code = seeking.run_binary(seeking.RUST, prefix, reads, reference, catalog,
                                  options + ["--internal-abort-after-loci", "1"], prefix + ".interrupted.log")
        result["interrupted_exit_code"] = code
        with open(prefix + ".processed_loci.txt") as f:
            result["checkpointed_loci"] = len(f.read().splitlines()) - 1
    code = seeking.run_binary(seeking.RUST, prefix, reads, reference, catalog, options)
    result["exit_code"] = code
    if code != 0:
        result["identical"] = False
        return result
    output_fields, expected, *_ = seeking.compare_outputs(golden, prefix, options, catalog)
    result.update(output_fields)
    discovery_counts = collections.Counter()
    seeking.count_fields(expected, seeking.DISCOVERY_FIELDS, discovery_counts)
    result["discovery_fields"] = dict(discovery_counts)
    svgs = compare_svgs(golden_dir, rust_dir, expected)
    result["svgs"] = svgs["identical"]
    result["svgs_with_offtarget_reads"] = svgs["with_offtarget_reads"]
    result["svgs_identical"] = not (svgs["differing"] or svgs["golden_only"] or svgs["rust_only"])
    identical = result["outputs_identical"] and result["svgs_identical"]
    if run_name == "seeking_bamlet":
        result["bamlet"], _ = compare_bamlets(golden + "_realigned.bam", prefix + "_realigned.bam",
                                              catalog_order(catalog, reads))
        identical &= (result["bamlet"]["header_identical"] and result["bamlet"]["records_identical"]
                      and result["bamlet"]["rust_in_sorted_order"])
    leftovers = [os.path.basename(p) for p in glob.glob(prefix + ".*")
                 if ".processed_loci" in p or ".contig" in p or ".worker" in p]
    result["leftover_files"] = leftovers
    identical &= not leftovers
    if run_name == "streaming_resume":
        identical &= result["interrupted_exit_code"] == 137 and result["checkpointed_loci"] == 1
    result["identical"] = identical
    if not identical:
        result["differences"] = {"outputs": result.get("differences"), "svgs": svgs}
    return result


def check_expected_failures(work_dir):
    """The expected failures of MATRIX.md: exit code 1 with the message, and no output"""
    directory = os.path.join(DATA, "parallel_processing_fixtures")
    cases = [
        ("resume_with_bamlet", os.path.join(directory, "reads.bam"),
         STREAMING + ["--resume", "--enable-bamlet-output"], "--resume and --enable-bamlet-output cannot be used together"),
        ("unsorted_input", os.path.join(DATA, "unsorted_input_fixtures", "reads.bam"), seeking.SEEKING,
         "Could not find index of"),
    ]
    results = []
    for name, reads, options, message in cases:
        prefix = os.path.join(seeking.new_run_dir(work_dir, "expected_failures", name), "out")
        reference = os.path.join(os.path.dirname(reads), "reference.fa")
        catalog = os.path.join(directory, "variant_catalog.json")
        code = seeking.run_binary(seeking.RUST, prefix, reads, reference, catalog, options)
        with open(prefix + ".log") as f:
            log = f.read()
        outputs = [p for p in glob.glob(prefix + "*") if not p.endswith(".log")]
        results.append({"case": name, "ok": code == 1 and message in log and not outputs})
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("work_dir")
    parser.add_argument("--golden", default=seeking.GOLDEN_DIR)
    args = parser.parse_args()
    if os.path.realpath(args.work_dir) == os.path.realpath(args.golden):
        parser.error("WORK_DIR is the golden directory, whose outputs the runs would replace")
    all_identical = True
    totals = {"runs": 0, "identical": 0, "svgs": 0, "svgs_with_offtarget_reads": 0, "bamlet_records": 0}
    discovery_totals = {}
    for set_name, run_name, options in seeking.golden_runs(args.golden):
        result = compare_run(args.work_dir, args.golden, set_name, run_name, options)
        totals["runs"] += 1
        totals["identical"] += result["identical"]
        totals["svgs"] += result.get("svgs", 0)
        totals["svgs_with_offtarget_reads"] += result.get("svgs_with_offtarget_reads", 0)
        totals["bamlet_records"] += result.get("bamlet", {}).get("records", 0)
        for field, count in result.get("discovery_fields", {}).items():
            discovery_totals[field] = discovery_totals.get(field, 0) + count
        all_identical &= result["identical"]
        print(json.dumps({k: v for k, v in result.items() if k != "differences"}))
        if not result["identical"]:
            print(json.dumps(result.get("differences"), indent=1)[:20000])
    failures = check_expected_failures(args.work_dir)
    print("Expected failures:", json.dumps(failures))
    all_identical &= all(case["ok"] for case in failures)
    print("Totals:", json.dumps(totals), "Discovery fields compared:", json.dumps(discovery_totals))
    sys.exit(0 if all_identical else 1)


if __name__ == "__main__":
    main()
