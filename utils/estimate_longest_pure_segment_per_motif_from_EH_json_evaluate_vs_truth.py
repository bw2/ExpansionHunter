"""Scores the output of estimate_longest_pure_segment_per_motif_from_EH_json.py against truth haplotype sequences.

For each ExpansionHunter JSON given, the matching LPS JSON is looked up in --lps-dir (named the way the LPS script
names it). Each per-allele LPS value of a two-allele call is paired with the truth haplotype of the same length rank
(the shorter allele with the shorter haplotype), and the truth LPS of the motif is its longest run of exact repeat
units in that haplotype, in any frame.

Values are grouped by:
    - whether the ExpansionHunter call came from the optimized-streaming fast path (QuickGenotype) or the full genotyper;
    - whether the allele is "contradicted": its MotifComposition counts hold a motif with at least
      --min-occurrences-for-contradiction occurrences in at least --min-reads-for-contradiction reads that is not a
      repeat unit of its consensus sequence in any frame (nor, when the counts are the whole locus's, of the other
      allele's consensus), the same test the LPS script uses. The consensus then misses part of the allele (on HG002 the
      counts, not the consensus, are right in about 98% of such cases).

For each group, it prints how many values there are, how often the LPS is exactly the truth LPS, how often the truth
LPS lies in LPSRange, the mean absolute error, how often the LPS is below or above the truth, and the mean width of
LPSRange. A second table prints the same figures by call source and by how much longer the truth allele is than the
reference: (truth allele length - reference region length) / catalog motif length, rounded to whole repeat units.

The truth table is a TSV (gzipped or not) with the columns LocusId (with or without a "chr" prefix), Allele1Sequence
and Allele2Sequence (Allele2Sequence empty for a one-allele call), such as
gs://str-truth-set-v2/filter_vcf_v2/HG002/combined_321_catalog_genotypes/HG002.tandem_repeat_genotypes.tsv.gz.
One-allele calls are skipped.

Usage:
    python3 estimate_longest_pure_segment_per_motif_from_EH_json_evaluate_vs_truth.py --truth TRUTH.tsv.gz \\
        --lps-dir LPS_OUTPUT_DIR [--output-tsv PER_VALUE.tsv] EH_JSON [EH_JSON ...]
"""

import argparse
import collections
import csv
import gzip
import json
import sys

import estimate_longest_pure_segment_per_motif_from_EH_json as lps_script
import expansion_hunter_json_streaming_utils as streaming_utils

PER_VALUE_COLUMNS = [
    "LocusId", "Motif", "Allele", "CallSource", "Contradicted", "LPS", "LPSRangeLow", "LPSRangeHigh", "TruthLPS",
    "CalledSizeInRepeatUnits", "TruthSizeInRepeatUnits", "TruthMinusReferenceSizeInRepeatUnits", "UsesMotifCounts",
]

# (label, lowest, highest) bins of TruthMinusReferenceSizeInRepeatUnits for the second summary table
SIZE_DIFFERENCE_BINS = [
    ("<= -6", float("-inf"), -6), ("-5 to -2", -5, -2), ("-1", -1, -1), ("0", 0, 0), ("+1", 1, 1),
    ("+2 to +5", 2, 5), ("+6 to +20", 6, 20), (">= +21", 21, float("inf")),
]


def get_size_difference_bin(truth_minus_reference_size):
    """Returns the SIZE_DIFFERENCE_BINS label that holds the given whole number of repeat units."""
    return next(label for label, lowest, highest in SIZE_DIFFERENCE_BINS
                if lowest <= truth_minus_reference_size <= highest)


def get_reference_region_length(variant_record):
    """Returns the length in base pairs of the variant's ReferenceRegion (eg. "chr22:10513666-10513674" gives 8)."""
    start, end = variant_record["ReferenceRegion"].rsplit(":", 1)[1].split("-")
    return int(end) - int(start)


def normalize_locus_id(locus_id):
    return locus_id[3:] if locus_id.startswith("chr") else locus_id


def load_truth_haplotypes(truth_path, locus_ids):
    """Returns {locus ID: [shorter truth haplotype, longer truth haplotype]} for the given loci (two-allele calls only)."""
    csv.field_size_limit(sys.maxsize)
    haplotypes = {}
    open_truth = gzip.open if truth_path.endswith(".gz") else open
    with open_truth(truth_path, "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            locus_id = normalize_locus_id(row["LocusId"])
            if locus_id in locus_ids and row["Allele1Sequence"] and row["Allele2Sequence"]:
                haplotypes[locus_id] = sorted([row["Allele1Sequence"], row["Allele2Sequence"]], key=len)
    return haplotypes


def compute_longest_run_of_motif(sequence, motif):
    """Returns the longest run of consecutive exact copies of the motif in the sequence, in any frame."""
    motif_size = len(motif)
    longest_run = 0
    for offset in range(motif_size):
        current_run = 0
        for start in range(offset, len(sequence) - motif_size + 1, motif_size):
            current_run = current_run + 1 if sequence[start:start + motif_size] == motif else 0
            longest_run = max(longest_run, current_run)
    return longest_run


def find_contradicted_alleles(locus_record, variant_record, min_occurrences, min_reads):
    """Returns the indexes (0 or 1) of the alleles of a two-allele call whose MotifComposition counts hold a motif with
    at least min_occurrences occurrences in at least min_reads reads that is not a repeat unit of their consensus
    sequence in any frame. The alleles, their consensuses and their counts are chosen by the LPS script's own functions
    (iterate_alleles_with_a_consensus, select_motif_counts_and_the_consensuses_they_cover and
    has_counted_motif_missing_from_consensus), so an allele is contradicted exactly when the LPS script treated its
    consensus as incomplete."""
    contradicted = set()
    fragment_length = int(locus_record.get("FragmentLength") or 0)
    for alleles, consensus, _, group, _, _ in lps_script.iterate_alleles_with_a_consensus(variant_record, fragment_length):
        counts, consensuses_the_counts_cover = lps_script.select_motif_counts_and_the_consensuses_they_cover(
            variant_record, group, consensus)
        if lps_script.has_counted_motif_missing_from_consensus(
                counts, consensuses_the_counts_cover, min_occurrences, min_reads):
            contradicted.update(alleles)
    return contradicted


def iterate_scored_values(eh_json_path, lps_json_path, truth_haplotypes, min_occurrences, min_reads):
    """Yields a dict keyed by PER_VALUE_COLUMNS for each per-allele LPS value of a two-allele call that has truth."""
    with streaming_utils.open_text(lps_json_path) as f:
        lps_records = json.load(f)["LocusResults"]
    # The ExpansionHunter JSON is streamed, since a whole-genome one is too big to load
    for locus_id, variant_id, locus, variant in streaming_utils.iterate_repeat_records_of_json(
            eh_json_path, run_info_comes_after_the_loci=False, handle_run_info_after_the_loci=None):
        # A locus's LPS record is scored once (a JSON can list a locus twice), against its last repeat variant
        repeat_variant_ids = [
            other_id for other_id, other in locus["Variants"].items() if other.get("VariantType") == "Repeat"]
        haplotypes = truth_haplotypes.get(normalize_locus_id(locus_id))
        if variant_id != repeat_variant_ids[-1] or haplotypes is None:
            continue
        lps_record = lps_records.pop(locus_id, None)
        if lps_record is None:
            continue
        called_sizes = variant["Genotype"].split("/")
        if len(called_sizes) != 2:
            continue
        contradicted = find_contradicted_alleles(locus, variant, min_occurrences, min_reads)
        motif_size = len(variant["RepeatUnit"])
        reference_region_length = get_reference_region_length(variant)
        for motif, values in lps_record["LongestPureSegments"].items():
            for allele, (lps, lps_range, uses_counts) in enumerate(zip(
                    values["LPS"].split("/"), values["LPSRange"].split("/"), values["UsesMotifCounts"].split("/"))):
                if lps == ".":
                    continue
                low, high = lps_range.split("-")
                yield {
                    "LocusId": locus_id,
                    "Motif": motif,
                    "Allele": allele + 1,
                    "CallSource": "fast path" if variant.get("QuickGenotype") else "full genotyper",
                    "Contradicted": allele in contradicted,
                    "LPS": int(lps),
                    "LPSRangeLow": int(low),
                    "LPSRangeHigh": int(high),
                    "TruthLPS": compute_longest_run_of_motif(haplotypes[allele], motif),
                    "CalledSizeInRepeatUnits": int(called_sizes[allele]),
                    "TruthSizeInRepeatUnits": len(haplotypes[allele]) // motif_size,
                    "TruthMinusReferenceSizeInRepeatUnits": round(
                        (len(haplotypes[allele]) - reference_region_length) / motif_size),
                    "UsesMotifCounts": uses_counts,
                }


def summarize(scored_values, get_group, group_sort_key=None):
    """Prints one line of accuracy figures per group, where get_group(value) returns a tuple of strings naming the
    value's group, and groups are printed in order of group_sort_key (or of the group tuples)."""
    totals = collections.defaultdict(collections.Counter)
    for value in scored_values:
        group = get_group(value)
        error = value["LPS"] - value["TruthLPS"]
        totals[group]["values"] += 1
        totals[group]["exact"] += error == 0
        totals[group]["in range"] += value["LPSRangeLow"] <= value["TruthLPS"] <= value["LPSRangeHigh"]
        totals[group]["absolute error"] += abs(error)
        totals[group]["below truth"] += error < 0
        totals[group]["above truth"] += error > 0
        totals[group]["range width"] += value["LPSRangeHigh"] - value["LPSRangeLow"]
    print(f"{'group':32} {'values':>8} {'exact':>7} {'in range':>9} {'mean |error|':>13} {'below':>7} {'above':>7} "
          f"{'mean width':>11}")
    for group in sorted(totals, key=group_sort_key):
        counts = totals[group]
        n = counts["values"]
        print(f"{' / '.join(group):32} {n:8} {100 * counts['exact'] / n:6.1f}% {100 * counts['in range'] / n:8.1f}% "
              f"{counts['absolute error'] / n:13.2f} {100 * counts['below truth'] / n:6.1f}% "
              f"{100 * counts['above truth'] / n:6.1f}% {counts['range width'] / n:11.2f}")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--truth", required=True, help="Truth TSV with LocusId, Allele1Sequence and Allele2Sequence.")
    parser.add_argument("--lps-dir", required=True,
                        help="Directory with the LPS script's output for each ExpansionHunter JSON.")
    parser.add_argument("--output-tsv", help="Also write every scored value to this TSV.")
    parser.add_argument("--min-occurrences-for-contradiction", type=int, default=10)
    parser.add_argument("--min-reads-for-contradiction", type=int, default=3)
    parser.add_argument("eh_json_paths", nargs="+", help="The ExpansionHunter JSONs the LPS script was run on.")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    lps_paths = [lps_script.get_output_path(path, args.lps_dir) for path in args.eh_json_paths]
    locus_ids = set()
    for lps_path in lps_paths:
        with streaming_utils.open_text(lps_path) as f:
            locus_ids.update(normalize_locus_id(locus_id) for locus_id in json.load(f)["LocusResults"])
    truth_haplotypes = load_truth_haplotypes(args.truth, locus_ids)
    print(f"Loaded truth haplotypes for {len(truth_haplotypes):,} of the {len(locus_ids):,} loci in the LPS output")
    scored_values = []
    for eh_json_path, lps_path in zip(args.eh_json_paths, lps_paths):
        scored_values.extend(iterate_scored_values(
            eh_json_path, lps_path, truth_haplotypes, args.min_occurrences_for_contradiction,
            args.min_reads_for_contradiction))
    if args.output_tsv:
        with open(args.output_tsv, "w") as f:
            f.write("\t".join(PER_VALUE_COLUMNS) + "\n")
            for value in scored_values:
                f.write("\t".join(str(value[column]) for column in PER_VALUE_COLUMNS) + "\n")
    summarize(scored_values, lambda value: (
        value["CallSource"], "contradicted" if value["Contradicted"] else "consistent"))
    print()
    print("By truth allele size minus reference size, in repeat units:")
    bin_labels = [label for label, _, _ in SIZE_DIFFERENCE_BINS]
    summarize(
        scored_values,
        lambda value: (value["CallSource"], get_size_difference_bin(value["TruthMinusReferenceSizeInRepeatUnits"])),
        group_sort_key=lambda group: (group[0], bin_labels.index(group[1])))


if __name__ == "__main__":
    main()
