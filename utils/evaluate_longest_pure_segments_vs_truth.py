"""Scores the LongestPureSegments field of ExpansionHunter JSONs against truth haplotype sequences.

Each per-allele LPS value of a two-allele call is paired with the truth haplotype of the same length rank
(the shorter allele with the shorter haplotype). When the two truth haplotypes or the two called sizes are equal in
length (so length rank does not order them), the two possible bijections between called alleles and truth haplotypes are scored across all
motifs of the locus and the better-matching one is used. The truth LPS of a motif is its longest run of exact repeat
units in that haplotype, in any frame.

Values are grouped by:
    - whether the ExpansionHunter call came from the optimized-streaming fast path (QuickGenotype) or the full genotyper;
    - whether the allele is "contradicted": its MotifComposition counts hold a motif with at least
      --min-occurrences-for-contradiction occurrences in at least --min-reads-for-contradiction reads that its consensus
      sequence does not contain (nor, when the counts are the whole locus's, the other allele's consensus), the same
      test ExpansionHunter uses to treat a consensus as incomplete. The consensus then misses part of the allele (on
      HG002 the counts, not the consensus, are right in about 98% of such cases).

For each group, it prints how many values there are, how many of them have no LPS (".", while their LPSRange is still
scored), how often the LPS is exactly the truth LPS, how often the truth LPS lies in LPSRange, the mean absolute error,
how often the LPS is below or above the truth, and the mean width of LPSRange. The exact, error, below and above figures
are over the values with an LPS; the in-range and width figures are over all values. A second table prints the same figures by call source and by how much longer the truth allele is than the
reference: (truth allele length - reference region length) / catalog motif length, rounded to whole repeat units.

The truth table is a TSV (gzipped or not) with the columns LocusId (with or without a "chr" prefix), Allele1Sequence
and Allele2Sequence (Allele2Sequence empty for a one-allele call), such as
gs://str-truth-set-v2/filter_vcf_v2/HG002/combined_321_catalog_genotypes/HG002.tandem_repeat_genotypes.tsv.gz.
When it also has a Zygosity column, a HOM or HET row is a two-allele call even if an allele sequence is empty (an
allele of 0 bp); otherwise a row is a two-allele call when both allele sequences are non-empty. One-allele calls are
skipped.

Usage:
    python3 evaluate_longest_pure_segments_vs_truth.py --truth TRUTH.tsv.gz [--output-tsv PER_VALUE.tsv] \\
        EH_JSON [EH_JSON ...]
"""

import argparse
import collections
import csv
import sys

import expansion_hunter_json_streaming_utils as streaming_utils

PER_VALUE_COLUMNS = [
    "LocusId", "Motif", "Allele", "CallSource", "Contradicted", "LPS", "LPSRangeLow", "LPSRangeHigh", "TruthLPS",
    "CalledSizeInRepeatUnits", "TruthSizeInRepeatUnits", "TruthMinusReferenceSizeInRepeatUnits",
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
    with streaming_utils.open_text(truth_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            locus_id = normalize_locus_id(row["LocusId"])
            is_two_allele_call = (
                row["Zygosity"] in ("HOM", "HET") if "Zygosity" in row
                else bool(row["Allele1Sequence"] and row["Allele2Sequence"]))
            if locus_id in locus_ids and is_two_allele_call:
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


def find_contradicted_alleles(variant_record, min_occurrences, min_reads):
    """Returns the indexes (0 or 1) of the alleles of a two-allele call whose MotifComposition counts hold a motif with
    at least min_occurrences occurrences in at least min_reads reads that none of the consensuses those counts cover
    contains, as in ExpansionHunter's hasCountedMotifMissingFromConsensus: an allele's own counts (Allele1, Allele2)
    cover only its consensus, and the whole locus's counts cover both consensuses."""
    consensuses = variant_record.get("ConsensusSequences", [])
    motif_composition = variant_record.get("MotifComposition", {})
    if len(consensuses) != 2:
        return set()
    has_allele_groups = "Allele1" in motif_composition
    contradicted = set()
    for allele, consensus in enumerate(consensuses):
        counts = motif_composition.get(f"Allele{allele + 1}", {}) if has_allele_groups else motif_composition
        consensuses_the_counts_cover = [consensus] if has_allele_groups else consensuses
        if any(value["count"] >= min_occurrences and value["reads"] >= min_reads
               and all(key.split(":", 1)[1] not in covered for covered in consensuses_the_counts_cover)
               for key, value in counts.get("Motifs", {}).items()):
            contradicted.add(allele)
    return contradicted


def iterate_repeat_records_of_json(eh_json_path):
    """Streams the ExpansionHunter JSON (a whole-genome one is too big to load) and yields (LocusId, VariantId, locus
    record, variant record) for each of its repeat variants."""
    return streaming_utils.iterate_repeat_records_of_json(
        eh_json_path, run_info_comes_after_the_loci=False, handle_run_info_after_the_loci=None)


def choose_truth_haplotype_order(haplotypes, called_sizes, lps_by_motif):
    """Returns the truth haplotype index order (0, 1) or (1, 0) for pairing with called alleles 0 and 1.

    When both the two truth haplotypes and the two called sizes differ in length, length rank uniquely orders them as
    (0, 1). When either pair is equal in length and the haplotypes differ in sequence, length rank does not tell which
    called allele goes with which haplotype (the fast path orders equal-size alleles by consensus sequence), so this
    picks the single bijection across all motifs of the locus that minimizes total |LPS - TruthLPS| (breaking ties by
    more in-range calls, then more exact calls, then (0, 1))."""
    if haplotypes[0] == haplotypes[1] or (
            len(haplotypes[0]) != len(haplotypes[1]) and called_sizes[0] != called_sizes[1]):
        return (0, 1)

    parsed_by_motif = []
    for motif, values in lps_by_motif.items():
        truth_lps = (
            compute_longest_run_of_motif(haplotypes[0], motif),
            compute_longest_run_of_motif(haplotypes[1], motif),
        )
        lps_parts = values["LPS"].split("/")
        range_parts = values["LPSRange"].split("/")
        parsed_by_motif.append((truth_lps, lps_parts, range_parts))

    def bijection_cost(order):
        total_abs_error = 0
        total_in_range = 0
        total_exact = 0
        for truth_lps, lps_parts, range_parts in parsed_by_motif:
            for allele in range(min(2, len(lps_parts))):
                low, high = map(int, range_parts[allele].split("-"))
                truth = truth_lps[order[allele]]
                total_in_range += (low <= truth <= high)
                if lps_parts[allele] != ".":
                    pred = int(lps_parts[allele])
                    total_abs_error += abs(pred - truth)
                    total_exact += (pred == truth)
        return (total_abs_error, -total_in_range, -total_exact)

    return (0, 1) if bijection_cost((0, 1)) <= bijection_cost((1, 0)) else (1, 0)


def iterate_scored_values(eh_json_path, truth_haplotypes, min_occurrences, min_reads):
    """Yields a dict keyed by PER_VALUE_COLUMNS for each per-allele LPS value of a two-allele call that has truth, with
    LPS None where it is "." (no point estimate)."""
    scored_locus_ids = set()
    for locus_id, variant_id, locus, variant in iterate_repeat_records_of_json(eh_json_path):
        # A locus is scored once (a JSON can list a locus twice), against its last repeat variant
        repeat_variant_ids = [
            other_id for other_id, other in locus["Variants"].items() if other.get("VariantType") == "Repeat"]
        haplotypes = truth_haplotypes.get(normalize_locus_id(locus_id))
        if variant_id != repeat_variant_ids[-1] or haplotypes is None or locus_id in scored_locus_ids:
            continue
        scored_locus_ids.add(locus_id)
        if "LongestPureSegments" not in variant:
            continue
        called_sizes = variant["Genotype"].split("/")
        if len(called_sizes) != 2:
            continue
        contradicted = find_contradicted_alleles(variant, min_occurrences, min_reads)
        motif_size = len(variant["RepeatUnit"])
        reference_region_length = get_reference_region_length(variant)
        truth_order = choose_truth_haplotype_order(haplotypes, called_sizes, variant["LongestPureSegments"])
        for motif, values in variant["LongestPureSegments"].items():
            for allele, (lps, lps_range) in enumerate(zip(values["LPS"].split("/"), values["LPSRange"].split("/"))):
                low, high = lps_range.split("-")
                truth_hap = haplotypes[truth_order[allele]]
                yield {
                    "LocusId": locus_id,
                    "Motif": motif,
                    "Allele": allele + 1,
                    "CallSource": "fast path" if variant.get("QuickGenotype") else "full genotyper",
                    "Contradicted": allele in contradicted,
                    "LPS": None if lps == "." else int(lps),
                    "LPSRangeLow": int(low),
                    "LPSRangeHigh": int(high),
                    "TruthLPS": compute_longest_run_of_motif(truth_hap, motif),
                    "CalledSizeInRepeatUnits": int(called_sizes[allele]),
                    "TruthSizeInRepeatUnits": len(truth_hap) // motif_size,
                    "TruthMinusReferenceSizeInRepeatUnits": round(
                        (len(truth_hap) - reference_region_length) / motif_size),
                }


def summarize(scored_values, get_group, group_sort_key=None):
    """Prints one line of accuracy figures per group, where get_group(value) returns a tuple of strings naming the
    value's group, and groups are printed in order of group_sort_key (or of the group tuples)."""
    totals = collections.defaultdict(collections.Counter)
    for value in scored_values:
        group = get_group(value)
        totals[group]["values"] += 1
        totals[group]["in range"] += value["LPSRangeLow"] <= value["TruthLPS"] <= value["LPSRangeHigh"]
        totals[group]["range width"] += value["LPSRangeHigh"] - value["LPSRangeLow"]
        if value["LPS"] is None:
            totals[group]["no LPS"] += 1
            continue
        error = value["LPS"] - value["TruthLPS"]
        totals[group]["exact"] += error == 0
        totals[group]["absolute error"] += abs(error)
        totals[group]["below truth"] += error < 0
        totals[group]["above truth"] += error > 0
    print(f"{'group':32} {'values':>8} {'no LPS':>7} {'exact':>7} {'in range':>9} {'mean |error|':>13} {'below':>7} "
          f"{'above':>7} {'mean width':>11}")
    for group in sorted(totals, key=group_sort_key):
        counts = totals[group]
        n = counts["values"]
        # max(1, ...) leaves the point-estimate figures at 0 for a group whose values all lack an LPS
        n_with_lps = max(1, n - counts["no LPS"])
        print(f"{' / '.join(group):32} {n:8} {counts['no LPS']:7} {100 * counts['exact'] / n_with_lps:6.1f}% "
              f"{100 * counts['in range'] / n:8.1f}% {counts['absolute error'] / n_with_lps:13.2f} "
              f"{100 * counts['below truth'] / n_with_lps:6.1f}% {100 * counts['above truth'] / n_with_lps:6.1f}% "
              f"{counts['range width'] / n:11.2f}")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--truth", required=True, help="Truth TSV with LocusId, Allele1Sequence and Allele2Sequence.")
    parser.add_argument("--output-tsv", help="Also write every scored value to this TSV.")
    parser.add_argument("--min-occurrences-for-contradiction", type=int, default=10)
    parser.add_argument("--min-reads-for-contradiction", type=int, default=3)
    parser.add_argument("eh_json_paths", nargs="+", help="ExpansionHunter JSONs with the LongestPureSegments field.")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    locus_ids = set()
    for eh_json_path in args.eh_json_paths:
        locus_ids.update(
            normalize_locus_id(locus_id) for locus_id, _, _, variant in iterate_repeat_records_of_json(eh_json_path)
            if "LongestPureSegments" in variant)
    truth_haplotypes = load_truth_haplotypes(args.truth, locus_ids)
    print(f"Loaded truth haplotypes for {len(truth_haplotypes):,} of the {len(locus_ids):,} loci with LPS values")
    scored_values = []
    for eh_json_path in args.eh_json_paths:
        scored_values.extend(iterate_scored_values(
            eh_json_path, truth_haplotypes, args.min_occurrences_for_contradiction, args.min_reads_for_contradiction))
    if args.output_tsv:
        with open(args.output_tsv, "w") as f:
            f.write("\t".join(PER_VALUE_COLUMNS) + "\n")
            for value in scored_values:
                f.write("\t".join("." if value[column] is None else str(value[column])
                                   for column in PER_VALUE_COLUMNS) + "\n")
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
