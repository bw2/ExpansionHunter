"""Compares the outputs of the Rust ExpansionHunter with the C++ oracle's under --output-motif-composition and for the
RFC1 motif analysis, in seeking or optimized-streaming mode.

Reuses the comparison of tests/compare_with_cpp/parity/end_to_end/run_seeking_parity.py (seeking) or
tests/compare_with_cpp/parity/end_to_end/run_streaming_parity.py (optimized-streaming): compare_eh_outputs.py semantics,
byte-identical masked JSON and VCF, the JSON layout, the SVG files and the off-target discovery log lines. The compared
fields include the motif counts of the whole locus in MotifComposition, the RFC1MotifAnalysis records, the REViewer
outputs (on by default), the genotype-quality fields and the off-target discovery fields, but not those that Rust
computes differently on purpose: the motif counts of each allele (Allele1 and Allele2 in MotifComposition),
LongestPureSegments, the consensus sequences, and at a RareRepeat, whatever depends on the off-target reads but the
genotype and its read visualization.

Each fixture set (parity/fixture_sets.tsv) runs with every --output-motif-composition mode, and with a copy of its
catalog that gives KnownMotifs lists to some loci (written to WORK_DIR; see add_known_motifs), so that
loci-with-known-motifs has loci to report and the KnownMotifs rules (validation, trusted rotations, the in-frame test
they replace) are exercised. The public RFC1 fixture (tests/e2e/data/rfc1_fixtures, seven samples) runs as well; the
private minicrams run with the given catalog (HG38_CATALOG) and its KnownMotifs copy. The outputs of a run are deleted if
they are identical (unless --keep). Those of the other runs are kept, also for the private data.

Usage:
    python3 tests/compare_with_cpp/parity/end_to_end/run_motif_parity.py WORK_DIR
        [--analysis-mode seeking|optimized-streaming]
        [--genotyping-approach auto|only-quick|only-full] [--minicrams DIR HG38_FASTA HG38_CATALOG] [--jobs N] [--keep]
        [--no-fixtures]
The oracle binary is ORACLE_BINARY, or <repo>/tests/compare_with_cpp/oracle/build/bin/ExpansionHunter-oracle.
"""

import collections
import json
import os
import re
import shutil
import sys

import run_seeking_parity as seeking
import run_streaming_parity as streaming

MODES = ["all-loci", "loci-with-non-ref-motifs", "loci-with-known-motifs"]


def make_configs(mode_options):
    """The (name, options) configurations of the fixture sets, the RFC1 fixture and the minicrams."""
    fixture_configs = [(name, mode_options + options) for name, options in [
        ("base", []),
        ("no_reviewer_all_loci", seeking.NO_REVIEWER_OUTPUTS + ["--output-motif-composition", "all-loci"]),
        ("all_loci_threads4_z", ["--output-motif-composition", "all-loci", "--threads", "4", "-z"]),
        ("all_loci_male_cache_mates", ["--output-motif-composition", "all-loci", "--sex", "male", "--cache-mates"]),
        ("all_loci_skip_missing", ["--output-motif-composition", "all-loci", "--skip-missing-genotypes"]),
    ] + [(mode, ["--output-motif-composition", mode]) for mode in MODES]]
    rfc1_configs = [config for config in fixture_configs if config[0] in ("base", "all-loci", "no_reviewer_all_loci")]
    minicram_configs = [(name, options + ["--disable-offtarget-discovery"]) for name, options in fixture_configs
                        if name in ["base"] + MODES]
    return fixture_configs, rfc1_configs, minicram_configs


def rotations(motif):
    return [motif[shift:] + motif[:shift] for shift in range(len(motif))]


def add_known_motifs(catalog_path, output_path):
    """Writes a copy of the catalog in which two of every three loci with exactly one repeat, whatever small variants
    they have besides, list KnownMotifs: a rotation of a one-base variant of the motif, a lower-case rotation of the
    motif, an entry of another length and one with an N (which validation skips), and for RFC1 the pathogenic motifs."""
    with seeking.compare_eh_outputs.open_text(catalog_path) as f:
        catalog = json.load(f)
    repeat_motifs = [re.findall(r"\(([^()|]+)\)[*+]", locus["LocusStructure"]) for locus in catalog]
    one_repeat_loci = [(locus, motifs[0]) for locus, motifs in zip(catalog, repeat_motifs) if len(motifs) == 1]
    for index, (locus, motif) in enumerate(one_repeat_loci):
        if index % 3 == 2:
            continue
        concrete = "".join(base if base in "ACGT" else "A" for base in motif)
        variant = concrete[:-1] + ("A" if concrete[-1] != "A" else "C")
        known = [rotations(variant)[index % len(variant)], rotations(concrete)[-1].lower(), concrete + "A",
                 "N" + concrete[1:]]
        if motif == "AARRG":
            known = ["AAGGG", "ACAGG", "AAAGG", "GAAAA"]
        locus["KnownMotifs"] = known if index % 3 == 0 else known[:1]
    with open(output_path, "w") as f:
        json.dump(catalog, f, indent=2)


def count_oracle_records(work_dir, result, options, catalog_path):
    """Counts the MotifComposition records (all of them, the empty ones and those with several motifs), the RFC1 calls
    and the genotyped loci with KnownMotifs of the oracle's output of a run."""
    suffix = ".gz" if "-z" in options else ""
    path = os.path.join(work_dir, result["set"], result["config"], "oracle.json" + suffix)
    counts = collections.Counter()
    if not os.path.exists(path):
        return counts
    with seeking.compare_eh_outputs.open_text(catalog_path) as f:
        loci_with_known_motifs = {locus["LocusId"] for locus in json.load(f) if "KnownMotifs" in locus}
    for locus_id, locus in json.loads(seeking.read_text(path)).get("LocusResults", {}).items():
        counts["genotyped_loci_with_known_motifs"] += locus_id in loci_with_known_motifs and "Variants" in locus
        for variant in locus.get("Variants", {}).values():
            composition = variant.get("MotifComposition")
            if composition is not None:
                counts["motif_composition_records"] += 1
                counts["motif_composition_empty"] += composition == {}
                counts["motif_composition_several_motifs"] += len(composition.get("Motifs", {})) > 1
            if "RFC1MotifAnalysis" in variant:
                counts["rfc1 " + variant["RFC1MotifAnalysis"]["Call"]] += 1
    return counts


def run_job(compare_run, work_dir, job, keep):
    """Runs and compares one job; keeps the outputs only if they differ or --keep is given. A KnownMotifs copy whose
    loci-with-known-motifs run gives no motif composition is different, unless its loci with KnownMotifs are all skipped
    (as the quick genotyper does with some)."""
    set_name, config = job[0], job[1]
    result = compare_run(work_dir, *job, True)
    result["record_counts"] = dict(count_oracle_records(work_dir, result, config[1], job[4]))
    if set_name.endswith("_known_motifs") and config[0] == "loci-with-known-motifs":
        result["has_known_motifs_records"] = (
            result["record_counts"].get("motif_composition_records", 0) > 0
            or result["record_counts"].get("genotyped_loci_with_known_motifs", 0) == 0)
        result["identical"] = result["identical"] and result["has_known_motifs_records"]
    run_dir = os.path.join(work_dir, set_name, config[0])
    if result.get("identical") and not keep and os.path.isdir(run_dir):
        shutil.rmtree(run_dir)
    return result


def main():
    parser = seeking.argument_parser(__doc__)
    parser.add_argument("--analysis-mode", choices=["seeking", "optimized-streaming"], default="seeking")
    parser.add_argument("--genotyping-approach", choices=["auto", "only-quick", "only-full"], default="auto")
    args = parser.parse_args()
    os.makedirs(args.work_dir, exist_ok=True)
    if args.analysis_mode == "seeking":
        # seeking.compare_run adds --analysis-mode seeking (its default mode_options)
        compare_run, mode_options = seeking.compare_run, []
    else:
        compare_run = streaming.compare_run
        mode_options = ["--analysis-mode", "optimized-streaming", "--genotyping-approach", args.genotyping_approach]
    fixture_configs, rfc1_configs, minicram_configs = make_configs(mode_options)

    rfc1_dir = os.path.join(seeking.FIXTURES, "rfc1_fixtures")
    input_sets = seeking.input_sets(args) + ([] if args.no_fixtures else [
        ("rfc1_" + bam[len("rfc1_"):-len(".bam")], os.path.join(rfc1_dir, bam),
         os.path.join(rfc1_dir, "reference.fa.gz"), os.path.join(rfc1_dir, "variant_catalog.json"))
        for bam in sorted(f for f in os.listdir(rfc1_dir) if f.endswith(".bam"))])
    # Each input set with its catalog and with the catalog's KnownMotifs copy, written once per catalog
    inputs = []
    known_catalogs = {}
    for set_name, reads, reference, catalog in input_sets:
        if catalog not in known_catalogs:
            known_catalogs[catalog] = os.path.join(args.work_dir,
                                                   f"catalog_{len(known_catalogs) + 1}.known_motifs.json")
            add_known_motifs(catalog, known_catalogs[catalog])
        configs = (minicram_configs if seeking.is_private(set_name)
                   else rfc1_configs if set_name.startswith("rfc1_") else fixture_configs)
        inputs += [(set_name, reads, reference, catalog, configs),
                   (set_name + "_known_motifs", reads, reference, known_catalogs[catalog], configs)]

    jobs = [(set_name, config, reads, reference, catalog)
            for set_name, reads, reference, catalog, configs in inputs for config in configs]
    results = seeking.run_in_parallel(run_job, [(compare_run, args.work_dir, job, args.keep) for job in jobs],
                                      args.jobs)
    totals = seeking.report(results, ["keys", "called_by_both", "vcf_records", "svgs", "record_counts"])
    with open(os.path.join(args.work_dir, "summary.json"), "w") as f:
        json.dump({"results": results, "totals": totals}, f, indent=1)
    sys.exit(0 if all(r.get("identical") for r in results) else 1)


if __name__ == "__main__":
    main()
