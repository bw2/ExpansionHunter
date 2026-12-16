"""This script detects candidate pathogenic expansions at the RFC1 locus by scanning ExpansionHunter JSON output files
from one or more samples that included the standard RFC1 locus definition in their input catalogs. It outputs a JSON
file listing sample(s) that show evidence of biallelic expansions of pathogenic RFC1 motifs (as annotated by STRchive),
implying candidate diagnoses, as well as all samples that may be carriers of a single expanded allele with any
non-reference motif, or that have biallelic expansions of non-reference motifs with uncertain significance.

The standard RFC1 locus definition is the one in Illumina's catalog: RepeatUnit AARRG at chr4:39348424-39348479 on
hg38 (or its hg19 or CHM13 v2.0 equivalent, with or without the "chr" prefix). The JSONs must come from this fork of
ExpansionHunter run with --output-motif-composition, since the calls rest on the motif counts in the RFC1 record's
MotifComposition field.

Motif classes come from STRchive's CANVAS_RFC1 record (reference orientation), and motifs are compared regardless of
rotation (AAGGG = AGGGA):
    reference:  AAAAG (also benign)
    pathogenic: AAGGG, ACAGG, AAAGG, CAGGG
    uncertain:  STRchive's motifs of unknown significance, and any motif STRchive doesn't list

How a sample is called (default thresholds in parentheses):
1. An allele counts as expanded if ExpansionHunter sized it at --min-expanded-allele-size repeat units or more (by
   default the read length / 5, as in ExpansionHunter's own RFC1 caller: a 150 bp read can't span it). ACAGG, ACGGG
   and CAGGG reads don't fit the catalog's AARRG motif, so ExpansionHunter can size their alleles as short; if no
   allele is long enough but the non-reference motif counts divided by the locus coverage reach
   --min-non-reference-motif-units-per-coverage (5), one allele counts as expanded anyway. If one allele is expanded
   and at most --max-spanning-reads-for-biallelic-expansion (1) reads span the locus, both are (no short allele was
   seen).
2. One expanded allele: its motif counts are those ExpansionHunter assigned to the long allele (MotifComposition's
   Allele2) when that allele's size made it count as expanded, and all the locus's counts otherwise (no split, or the
   expansion was found from motif counts). If at least
   --min-non-reference-share-of-one-expanded-allele (0.3) of them are non-reference motifs, the sample is listed as a
   carrier. The expanded allele is labeled pathogenic if at least --min-motif-share (0.8) of its non-reference motif
   counts are pathogenic motifs, and of uncertain significance otherwise.
3. Both alleles expanded: all reads at the locus come from the expanded alleles, so the locus's motif counts are used.
   - At least --min-pathogenic-share-for-diagnosis (0.75) of the motif counts are pathogenic motifs: candidate
     diagnosis.
   - Otherwise, if less than --min-non-reference-share-with-both-alleles-expanded (0.1) of them are non-reference
     motifs, the expansions are of the reference motif and the sample is not listed.
   - Otherwise, if at least --min-motif-share (0.8) of them are non-reference motifs: biallelic expansion of uncertain
     significance.
   - Otherwise, if ExpansionHunter wrote two different consensus sequences (ConsensusSequences, one per allele of a
     heterozygous call) and both have a run of at least 5 non-reference units, each base supported by at least 2
     reads: biallelic expansion of uncertain significance.
   - Otherwise, if at least --min-pathogenic-share-for-carrier-with-both-alleles-expanded (0.1) of them are pathogenic
     motifs, and pathogenic motifs rarely sit next to other motifs in the reads (at most
     --max-mixed-motif-pair-fraction (0.2) of the adjacent motif pairs that include a pathogenic motif also include
     another motif), the pathogenic motifs are taken to be on one allele: carrier, with both alleles expanded.
   - Otherwise, if non-reference motifs rarely sit next to the reference motif, they are taken to be on one allele:
     carrier, with both alleles expanded. If they are mixed in with it, the sample is listed as a biallelic
     expansion of uncertain significance.

Calls rest on motif shares rather than on allele sizes because ExpansionHunter's allele sizes stop growing at about
the fragment length, and reads of long pathogenic alleles are partly lost. Each entry still reports the estimated pure
repeat units of each non-reference motif (allele size x the motif's share of the counts x the fraction of its adjacent
motif pairs that continue it), for information.

The defaults come from comparing calls on 185 GREGoR genomes (this fork at commit 8db1bd6, optimized-streaming mode)
with the same participants' ONT TRGT RFC1 alleles, labeled from the allele sequences (an allele of at least 30 units
is pathogenic if at least 80% of its 5-mers are pathogenic motifs, reference if at least 80% are AAAAG, and
non-reference otherwise). Of the 43 participants ONT lists, 42 were listed (41 in the same list), with 1 false
positive among the other 142. The thresholds were set on these same participants.

Calls that rely on AAAGG are flagged (DependsOnAAAGG): STRchive counts AAAGG as pathogenic only at 600 repeat units or
more, while 100-380 units are seen in unaffected people. Short reads can't size an allele that long, so neither that
cutoff nor the 400-unit pathogenic minimum of the other motifs can be checked. 6 bp repeats can't be told apart from
AAAGG in 5 bp motif counts either: reads of the benign AAAGGG repeat (and of AAAAGG, of unknown significance) are
counted mostly as AAAGG units, which count as pathogenic. So a DependsOnAAAGG call may also be a 6 bp AAAGGG or AAAAGG
repeat; in GREGoR genomes with such repeats, AAAGG made up 13-37% of the motif counts.

Each listed sample's entry also has the call of ExpansionHunter's own RFC1 caller (RFC1MotifAnalysis), which counts
only AAGGG and ACAGG as pathogenic, for comparison.
"""

import argparse
import json
import os
import re
import time

from expansion_hunter_json_streaming_utils import (
    JSON_SUFFIXES,
    format_count_with_noun,
    is_gcs_path,
    iterate_repeat_records_of_json,
    map_in_threads,
    map_in_worker_processes,
    parse_genotype,
    read_expansion_hunter_json_header,
    read_input_paths,
    set_up_command_line_run,
)

# The repeat region of the RFC1 locus in Illumina's hg38 catalog, and its liftover to hg19 and CHM13 v2.0, each with
# and without the "chr" prefix. The same regions turn on ExpansionHunter's own RFC1 caller (ehunter/io/CatalogLoading.cpp).
STANDARD_RFC1_REFERENCE_REGIONS = frozenset({
    "chr4:39348424-39348479", "4:39348424-39348479",  # hg38, GRCh38
    "chr4:39350044-39350099", "4:39350044-39350099",  # hg19, GRCh37
    "chr4:39318077-39318132", "4:39318077-39318132",  # CHM13 v2.0
})
STANDARD_RFC1_REPEAT_UNIT = "AARRG"

# From STRchive's CANVAS_RFC1 record in data/STRchive-loci.json (https://github.com/dashnowlab/STRchive, commit
# 213b602, 2026-11-24), reference orientation
STRCHIVE_REFERENCE_MOTIFS = ("AAAAG",)
STRCHIVE_PATHOGENIC_MOTIFS = ("AAGGG", "ACAGG", "AAAGG", "CAGGG")
STRCHIVE_BENIGN_MOTIFS = ("AAAAG", "AAAGGG")
STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS = (
    "AAAAA", "AAAAC", "AACGG", "ACAAG", "AAGGT", "AGGGG", "AAGAG", "AAAAGG", "AAACG", "AACAG", "GAGGT", "ACGGG",
    "AAAAAG", "CAAGG",
)
STRCHIVE_PATHOGENIC_MIN_REPEAT_UNITS = 400
AAAGG_MOTIF = "AAAGG"
AAAGG_PATHOGENIC_MIN_REPEAT_UNITS = 600

REFERENCE_MOTIF_CLASS = "reference"
PATHOGENIC_MOTIF_CLASS = "pathogenic"
UNKNOWN_SIGNIFICANCE_MOTIF_CLASS = "unknown significance in STRchive"
NOT_IN_STRCHIVE_MOTIF_CLASS = "not in STRchive"

CANDIDATE_DIAGNOSES = "CandidateDiagnoses"
CARRIERS = "Carriers"
BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE = "BiallelicExpansionsOfUncertainSignificance"
SAMPLES_WITHOUT_RFC1_CALL = "SamplesWithoutRFC1Call"

# Reading a gs:// file can time out when many are read at once; each file is tried this many times (pausing 10, 20
# and 40 s) before it is listed under SamplesWithoutRFC1Call instead of stopping the run
MAX_READ_ATTEMPTS_PER_FILE = 4

# Defaults chosen by comparing calls on 185 GREGoR genomes with the same participants' ONT TRGT RFC1 alleles (see the
# module docstring)
DEFAULT_THRESHOLDS = {
    "min_expanded_allele_size": None,
    "min_non_reference_motif_units_per_coverage": 5.0,
    "min_non_reference_share_of_one_expanded_allele": 0.3,
    "min_pathogenic_share_for_diagnosis": 0.75,
    "min_non_reference_share_with_both_alleles_expanded": 0.1,
    "min_motif_share": 0.8,
    "min_pathogenic_share_for_carrier_with_both_alleles_expanded": 0.1,
    "max_mixed_motif_pair_fraction": 0.2,
    "max_spanning_reads_for_biallelic_expansion": 1,
}


def get_rotation_insensitive_key(motif):
    """Returns the alphabetically first rotation of a motif, so that rotations of the same motif get the same key."""
    return min(motif[i:] + motif[:i] for i in range(len(motif)))


MOTIF_CLASS_BY_ROTATION_INSENSITIVE_KEY = {
    **{get_rotation_insensitive_key(m): UNKNOWN_SIGNIFICANCE_MOTIF_CLASS for m in STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS},
    **{get_rotation_insensitive_key(m): PATHOGENIC_MOTIF_CLASS for m in STRCHIVE_PATHOGENIC_MOTIFS},
    **{get_rotation_insensitive_key(m): REFERENCE_MOTIF_CLASS for m in STRCHIVE_REFERENCE_MOTIFS},
}


def classify_motif(motif):
    """Returns the STRchive class of an RFC1 motif (reference orientation): REFERENCE_MOTIF_CLASS,
    PATHOGENIC_MOTIF_CLASS, UNKNOWN_SIGNIFICANCE_MOTIF_CLASS or NOT_IN_STRCHIVE_MOTIF_CLASS."""
    return MOTIF_CLASS_BY_ROTATION_INSENSITIVE_KEY.get(get_rotation_insensitive_key(motif), NOT_IN_STRCHIVE_MOTIF_CLASS)


def is_aaagg(motif):
    return get_rotation_insensitive_key(motif) == get_rotation_insensitive_key(AAAGG_MOTIF)


def parse_motif_counts(motif_composition_section):
    """Parses the Motifs of a MotifComposition section (the locus totals, Allele1 or Allele2).

    Args:
        motif_composition_section (dict): e.g. {"Motifs": {"1:AAAAG": {"count": 220, "reads": 27}}, "MotifPairs": ...}

    Returns:
        tuple: ({motif: count}, {motif id: motif}). Motifs with bases other than A, C, G and T are left out.
    """
    motif_counts = {}
    motif_by_id = {}
    for key, value in motif_composition_section.get("Motifs", {}).items():
        motif_id, motif = key.split(":", 1)
        if not re.fullmatch("[ACGT]+", motif):
            continue
        motif_by_id[motif_id] = motif
        motif_counts[motif] = motif_counts.get(motif, 0) + value["count"]
    return motif_counts, motif_by_id


def parse_motif_pair_counts(motif_composition_section, motif_by_id):
    """Parses the MotifPairs of a MotifComposition section into {(motif, next motif): count}, leaving out pairs with a
    motif that isn't in motif_by_id."""
    pair_counts = {}
    for key, value in motif_composition_section.get("MotifPairs", {}).items():
        match = re.fullmatch(r"\[(\d+)\]\[(\d+)\]", key)
        if not match or match.group(1) not in motif_by_id or match.group(2) not in motif_by_id:
            continue
        pair = (motif_by_id[match.group(1)], motif_by_id[match.group(2)])
        pair_counts[pair] = pair_counts.get(pair, 0) + value["count"]
    return pair_counts


def sum_read_counts(read_counts_string):
    """Returns the total number of reads in an ExpansionHunter read count field such as "(10, 30), (9, 1)" (31) or
    "()" (0)."""
    return sum(int(count) for count in re.findall(r"\(\s*\d+\s*,\s*(\d+)\s*\)", read_counts_string or ""))


def sum_motif_counts_by_class(motif_counts):
    """Returns {"pathogenic": n, "uncertain": n, "reference": n, "non-reference": n, "total": n} from {motif: count}."""
    sums = {"pathogenic": 0, "uncertain": 0, "reference": 0}
    for motif, count in motif_counts.items():
        motif_class = classify_motif(motif)
        if motif_class == PATHOGENIC_MOTIF_CLASS:
            sums["pathogenic"] += count
        elif motif_class == REFERENCE_MOTIF_CLASS:
            sums["reference"] += count
        else:
            sums["uncertain"] += count
    sums["non-reference"] = sums["pathogenic"] + sums["uncertain"]
    sums["total"] = sums["non-reference"] + sums["reference"]
    return sums


def compute_mixed_motif_pair_fraction(pair_counts, is_in_group):
    """Returns the fraction of adjacent motif pairs that include a motif of a group and also a motif outside it, out of
    all pairs that include a motif of the group, or None if no pair does. A low fraction means the group's motifs form
    long uninterrupted stretches, as on an allele of their own.

    Args:
        pair_counts (dict): {(motif, next motif): count}.
        is_in_group: function(motif) that returns whether a motif is in the group.
    """
    pairs_with_group_motif = 0
    mixed_pairs = 0
    for (motif1, motif2), count in pair_counts.items():
        in_group1, in_group2 = is_in_group(motif1), is_in_group(motif2)
        if in_group1 or in_group2:
            pairs_with_group_motif += count
            if in_group1 != in_group2:
                mixed_pairs += count
    return mixed_pairs / pairs_with_group_motif if pairs_with_group_motif else None


def estimate_pure_repeat_units_of_non_reference_motifs(motif_counts, pair_counts, allele_size_in_repeat_units):
    """Estimates how many repeat units of each non-reference motif sit in pure runs: the allele size times the motif's
    share of the motif counts times the fraction of the adjacent motif pairs starting with the motif that continue it.
    Reported for information only. ExpansionHunter's allele sizes stop growing at about the fragment length (allele
    sizes of 40-80 units were seen for 500-860-unit ONT alleles), so the estimates can't be compared with STRchive's
    400-unit pathogenic minimum.

    Args:
        motif_counts (dict): {motif: count} of the reads used.
        pair_counts (dict): {(motif, next motif): count} of the same reads.
        allele_size_in_repeat_units (int): the size of the allele the counts come from, or the sum of both alleles'
            sizes when the counts are pooled.

    Returns:
        dict: {motif: estimated units}, rounded to whole units, most units first.
    """
    total = sum(motif_counts.values())
    estimates = {}
    for motif, count in motif_counts.items():
        if not total or not is_non_reference_motif(motif):
            continue
        pairs_starting_with_motif = sum(c for (first, _), c in pair_counts.items() if first == motif)
        pairs_continuing_motif = pair_counts.get((motif, motif), 0)
        continuation = pairs_continuing_motif / pairs_starting_with_motif if pairs_starting_with_motif else 0.0
        estimates[motif] = round(allele_size_in_repeat_units * count / total * continuation)
    return dict(sorted(estimates.items(), key=lambda item: (-item[1], item[0])))


def is_non_reference_motif(motif):
    return classify_motif(motif) != REFERENCE_MOTIF_CLASS


def is_pathogenic_motif(motif):
    return classify_motif(motif) == PATHOGENIC_MOTIF_CLASS


def label_expanded_allele_motifs(motif_class_sums, min_motif_share):
    """Returns "pathogenic" if at least min_motif_share of the non-reference motif counts are pathogenic motifs, and
    "uncertain significance" otherwise."""
    if motif_class_sums["pathogenic"] >= min_motif_share * motif_class_sums["non-reference"]:
        return "pathogenic"
    return "uncertain significance"


def check_whether_call_depends_on_aaagg(motif_counts, denominator, min_motif_share):
    """Returns whether the pathogenic motif counts reach min_motif_share of the denominator only because of AAAGG."""
    pathogenic_count_without_aaagg = sum(
        count for motif, count in motif_counts.items() if is_pathogenic_motif(motif) and not is_aaagg(motif))
    has_aaagg = any(is_aaagg(motif) and count > 0 for motif, count in motif_counts.items())
    return has_aaagg and pathogenic_count_without_aaagg < min_motif_share * denominator


def check_rfc1_record(locus_record, variant_record, thresholds):
    """Decides which list, if any, a sample's RFC1 record belongs in (see the module docstring for the rules).

    Args:
        locus_record (dict): the RFC1 locus record (LocusResults.<locus id>), with ReadLength and Coverage.
        variant_record (dict): its repeat record, with Genotype, the read counts and MotifComposition.
        thresholds (dict): the DEFAULT_THRESHOLDS keys, with values from the command line.

    Returns:
        tuple: (list name, entry): the list name is CANDIDATE_DIAGNOSES, CARRIERS,
            BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, SAMPLES_WITHOUT_RFC1_CALL, or None if the sample has no
            expanded allele with non-reference motifs; the entry is a dict of the fields that explain the call.
    """
    allele_sizes = parse_genotype(variant_record.get("Genotype"))
    if not allele_sizes:
        return SAMPLES_WITHOUT_RFC1_CALL, {"Reason": "ExpansionHunter didn't genotype the RFC1 locus (e.g. low coverage)"}
    motif_composition = variant_record.get("MotifComposition")
    if motif_composition is None:
        return SAMPLES_WITHOUT_RFC1_CALL, {"Reason": "The RFC1 record has no MotifComposition field (ExpansionHunter "
                                                     "was run without --output-motif-composition, or with "
                                                     "loci-with-non-ref-motifs, which leaves it out at loci where "
                                                     "reads show only the reference motif)"}
    coverage = locus_record.get("Coverage") or 0
    read_length = locus_record.get("ReadLength")
    if coverage <= 0 or not read_length:
        return SAMPLES_WITHOUT_RFC1_CALL, {"Reason": "The RFC1 record has no Coverage or ReadLength"}

    min_expanded_allele_size = thresholds["min_expanded_allele_size"] or read_length // len(STANDARD_RFC1_REPEAT_UNIT)
    min_units_per_coverage = thresholds["min_non_reference_motif_units_per_coverage"]
    min_motif_share = thresholds["min_motif_share"]
    max_mixed_pair_fraction = thresholds["max_mixed_motif_pair_fraction"]

    locus_motif_counts, motif_by_id = parse_motif_counts(motif_composition)
    locus_pair_counts = parse_motif_pair_counts(motif_composition, motif_by_id)
    locus_class_sums = sum_motif_counts_by_class(locus_motif_counts)
    num_spanning_reads = sum_read_counts(variant_record.get("CountsOfSpanningReads"))

    num_alleles_expanded_by_size = sum(size >= min_expanded_allele_size for size in allele_sizes)
    num_expanded_alleles = num_alleles_expanded_by_size
    expansion_evidence = []
    if num_alleles_expanded_by_size:
        expansion_evidence.append(f"{num_alleles_expanded_by_size} allele size(s) of at least "
                                  f"{min_expanded_allele_size} repeat units")
    elif locus_class_sums["non-reference"] / coverage >= min_units_per_coverage:
        num_expanded_alleles = 1
        expansion_evidence.append("non-reference motif counts, though no allele size is that long")
    if (num_expanded_alleles == 1 and len(allele_sizes) == 2
            and num_spanning_reads <= thresholds["max_spanning_reads_for_biallelic_expansion"]):
        num_expanded_alleles = 2
        expansion_evidence.append(f"only {num_spanning_reads} spanning read(s), so no short allele was seen")
    if num_expanded_alleles == 0:
        return None, {}
    if locus_class_sums["total"] == 0:
        return SAMPLES_WITHOUT_RFC1_CALL, {"Reason": "An allele is expanded, but the RFC1 record has no motif counts"}

    entry = {
        "Genotype": variant_record.get("Genotype"),
        "GenotypeConfidenceInterval": variant_record.get("GenotypeConfidenceInterval"),
        "ReadLength": read_length,
        "Coverage": coverage,
        "NumSpanningReads": num_spanning_reads,
        "NumFlankingReads": sum_read_counts(variant_record.get("CountsOfFlankingReads")),
        "NumInrepeatReads": sum_read_counts(variant_record.get("CountsOfInrepeatReads")),
        "NumExpandedAlleles": num_expanded_alleles,
        "ExpansionEvidence": expansion_evidence,
    }

    if num_expanded_alleles == 1:
        # ExpansionHunter writes an empty Allele2 ({}) when it assigned reads only to the short allele
        long_allele_motif_counts, _ = parse_motif_counts(motif_composition.get("Allele2", {}))
        if long_allele_motif_counts and num_alleles_expanded_by_size == 1:
            motif_counts = long_allele_motif_counts
            pair_counts = parse_motif_pair_counts(motif_composition["Allele2"], motif_by_id)
            entry["MotifCountsSource"] = "reads ExpansionHunter assigned to the long allele"
            estimated_pure_units_field, estimated_allele_size = (
                "EstimatedPureRepeatUnitsOfExpandedAllele", max(allele_sizes))
        else:
            motif_counts, pair_counts = locus_motif_counts, locus_pair_counts
            entry["MotifCountsSource"] = "all reads at the locus"
            estimated_pure_units_field, estimated_allele_size = (
                "EstimatedPureRepeatUnitsOfBothAlleles", sum(allele_sizes))
        class_sums = sum_motif_counts_by_class(motif_counts)
        add_motif_fields(entry, motif_counts, class_sums, coverage)
        entry[estimated_pure_units_field] = estimate_pure_repeat_units_of_non_reference_motifs(
            motif_counts, pair_counts, estimated_allele_size)
        if class_sums["non-reference"] < thresholds["min_non_reference_share_of_one_expanded_allele"] * class_sums["total"]:
            return None, entry
        entry["ExpandedAlleleMotifs"] = label_expanded_allele_motifs(class_sums, min_motif_share)
        entry["DependsOnAAAGG"] = (entry["ExpandedAlleleMotifs"] == "pathogenic" and check_whether_call_depends_on_aaagg(
            motif_counts, class_sums["non-reference"], min_motif_share))
        entry["Reason"] = (f"One expanded allele, with {entry['ExpandedAlleleMotifs']} non-reference motifs, and one "
                           f"short allele")
        return CARRIERS, entry

    entry["MotifCountsSource"] = "all reads at the locus"
    add_motif_fields(entry, locus_motif_counts, locus_class_sums, coverage)
    entry["EstimatedPureRepeatUnitsOfBothAlleles"] = estimate_pure_repeat_units_of_non_reference_motifs(
        locus_motif_counts, locus_pair_counts, sum(allele_sizes))
    total = locus_class_sums["total"]
    min_pathogenic_share_for_diagnosis = thresholds["min_pathogenic_share_for_diagnosis"]
    if locus_class_sums["pathogenic"] >= min_pathogenic_share_for_diagnosis * total:
        entry["DependsOnAAAGG"] = check_whether_call_depends_on_aaagg(
            locus_motif_counts, total, min_pathogenic_share_for_diagnosis)
        entry["Reason"] = "Both alleles expanded, with pathogenic motifs"
        return CANDIDATE_DIAGNOSES, entry
    if locus_class_sums["non-reference"] < thresholds["min_non_reference_share_with_both_alleles_expanded"] * total:
        return None, entry
    if locus_class_sums["non-reference"] >= min_motif_share * total:
        entry["Reason"] = (f"Both alleles expanded, with mostly non-reference motifs; pathogenic motifs are "
                           f"{locus_class_sums['pathogenic'] / total:.0%} of the motif counts, below the "
                           f"{min_pathogenic_share_for_diagnosis:.0%} needed for a candidate diagnosis")
        return BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, entry

    pathogenic_mixed_pair_fraction = compute_mixed_motif_pair_fraction(locus_pair_counts, is_pathogenic_motif)
    non_reference_mixed_pair_fraction = compute_mixed_motif_pair_fraction(locus_pair_counts, is_non_reference_motif)
    entry["PathogenicMotifMixedPairFraction"] = round_or_none(pathogenic_mixed_pair_fraction)
    entry["NonReferenceMotifMixedPairFraction"] = round_or_none(non_reference_mixed_pair_fraction)
    # Long runs of two motifs on the same allele also give few mixed pairs, so when ExpansionHunter wrote a consensus
    # sequence for each allele, those are checked before one allele is called reference
    if count_consensus_sequences_with_a_non_reference_stretch(variant_record) >= 2:
        entry["Reason"] = ("Both alleles expanded, and both alleles' consensus sequences show stretches of "
                           "non-reference motifs")
        return BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, entry
    min_pathogenic_share_for_carrier = thresholds["min_pathogenic_share_for_carrier_with_both_alleles_expanded"]
    if (locus_class_sums["pathogenic"] >= min_pathogenic_share_for_carrier * total
            and pathogenic_mixed_pair_fraction is not None
            and pathogenic_mixed_pair_fraction <= max_mixed_pair_fraction):
        entry["ExpandedAlleleMotifs"] = "pathogenic"
        entry["DependsOnAAAGG"] = check_whether_call_depends_on_aaagg(
            locus_motif_counts, total, min_pathogenic_share_for_carrier)
        entry["Reason"] = ("Both alleles expanded: one with pathogenic motifs, the other with other motifs (pathogenic "
                           "motifs rarely sit next to other motifs in the reads)")
        return CARRIERS, entry
    if non_reference_mixed_pair_fraction is not None and non_reference_mixed_pair_fraction <= max_mixed_pair_fraction:
        entry["ExpandedAlleleMotifs"] = label_expanded_allele_motifs(locus_class_sums, min_motif_share)
        entry["DependsOnAAAGG"] = (entry["ExpandedAlleleMotifs"] == "pathogenic" and check_whether_call_depends_on_aaagg(
            locus_motif_counts, locus_class_sums["non-reference"], min_motif_share))
        entry["Reason"] = (f"Both alleles expanded: one with {entry['ExpandedAlleleMotifs']} non-reference motifs, the "
                           f"other with the reference motif (non-reference motifs rarely sit next to it in the reads)")
        return CARRIERS, entry
    entry["Reason"] = "Both alleles expanded, with non-reference motifs mixed in with the reference motif"
    return BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, entry


def find_longest_non_reference_run_in_consensus(consensus, read_support, min_reads_supporting_each_base=2):
    """Returns the longest run of consecutive non-reference 5 bp units in an allele's consensus sequence, over the 5
    ways of splitting it into units. A unit counts only if all its bases are A, C, G or T and each is supported by at
    least min_reads_supporting_each_base reads (ConsensusSequencesReadSupport gives each base's support as a digit
    capped at 9).

    Args:
        consensus (str): one entry of ConsensusSequences.
        read_support (str): the matching entry of ConsensusSequencesReadSupport, or "" if there is none.
        min_reads_supporting_each_base (int): minimum read support of each base of a unit.

    Returns:
        int: the run length in units.
    """
    motif_size = len(STANDARD_RFC1_REPEAT_UNIT)
    longest_run = 0
    for offset in range(motif_size):
        run = 0
        for start in range(offset, len(consensus) - motif_size + 1, motif_size):
            unit = consensus[start:start + motif_size].upper()
            support = read_support[start:start + motif_size]
            is_supported = not read_support or all(digit.isdigit() and int(digit) >= min_reads_supporting_each_base
                                                   for digit in support)
            if re.fullmatch("[ACGT]+", unit) and is_supported and is_non_reference_motif(unit):
                run += 1
                longest_run = max(longest_run, run)
            else:
                run = 0
    return longest_run


def count_consensus_sequences_with_a_non_reference_stretch(variant_record, min_units_in_stretch=5):
    """Returns how many distinct ConsensusSequences of a repeat record have a run of at least min_units_in_stretch
    read-supported non-reference units. ExpansionHunter writes one consensus per allele, but for a homozygous call two
    copies of the same consensus built from all the reads, so identical copies count once."""
    consensus_sequences = variant_record.get("ConsensusSequences") or []
    read_supports = variant_record.get("ConsensusSequencesReadSupport") or [""] * len(consensus_sequences)
    distinct_consensus_sequences = dict(zip(consensus_sequences, read_supports))
    return sum(find_longest_non_reference_run_in_consensus(consensus, support) >= min_units_in_stretch
               for consensus, support in distinct_consensus_sequences.items())


def round_or_none(value, digits=3):
    return None if value is None else round(value, digits)


def add_motif_fields(entry, motif_counts, class_sums, coverage):
    """Adds the motif counts (with each motif's STRchive class, most frequent first) and the share of each class to an
    entry."""
    entry["MotifCounts"] = {
        motif: {"Count": count, "Class": classify_motif(motif)}
        for motif, count in sorted(motif_counts.items(), key=lambda item: (-item[1], item[0]))
    }
    total = class_sums["total"]
    entry["ShareOfMotifCounts"] = {
        motif_class: round(class_sums[motif_class] / total, 3) if total else None
        for motif_class in ("pathogenic", "uncertain", "reference")
    }
    entry["NonReferenceMotifUnitsPerCoverage"] = round(class_sums["non-reference"] / coverage, 2)


def find_standard_rfc1_record(json_path):
    """Streams an ExpansionHunter JSON until its standard RFC1 repeat record, and returns (locus record, variant
    record), or (None, None) if it has none."""
    records = iterate_repeat_records_of_json(json_path, False, None)
    try:
        for _, _, locus_record, variant_record in records:
            if (variant_record.get("ReferenceRegion") in STANDARD_RFC1_REFERENCE_REGIONS
                    and variant_record.get("RepeatUnit") == STANDARD_RFC1_REPEAT_UNIT):
                return locus_record, variant_record
    finally:
        records.close()
    return None, None


def call_with_retries(function, json_path, num_attempts=MAX_READ_ATTEMPTS_PER_FILE):
    """Returns function(json_path), calling it again after a pause if it raises (such as on a Google Cloud Storage
    read timeout), and re-raising the last error after num_attempts tries."""
    for attempt in range(1, num_attempts + 1):
        try:
            return function(json_path)
        except Exception as e:
            if attempt == num_attempts:
                raise
            pause_seconds = 10 * 2 ** (attempt - 1)
            print(f"WARNING: reading {json_path} failed ({type(e).__name__}: {e}); retrying in {pause_seconds}s")
            time.sleep(pause_seconds)


def read_sample_id(json_path):
    """Returns the SampleId of an ExpansionHunter JSON, or None if the file can't be read after retries."""
    try:
        return call_with_retries(lambda path: read_expansion_hunter_json_header(path).sample_id, json_path)
    except Exception as e:
        print(f"ERROR: couldn't read the SampleId of {json_path}: {type(e).__name__}: {e}")
        return None


def build_unreadable_file_entry(json_path, error):
    """Returns the SamplesWithoutRFC1Call entry of a JSON that couldn't be read, named after the file."""
    return {"SampleId": os.path.basename(json_path).split(".")[0], "InputPath": json_path,
            "Reason": f"The file couldn't be read: {type(error).__name__}: {error}"}


def check_json(task):
    """Checks one ExpansionHunter JSON. Runs in a worker process.

    Args:
        task (tuple): (JSON path, its SampleId, thresholds dict).

    Returns:
        tuple: (list name or None, entry dict with SampleId and InputPath first).
    """
    json_path, sample_id, thresholds = task
    entry = {"SampleId": sample_id, "InputPath": json_path}
    try:
        locus_record, variant_record = call_with_retries(find_standard_rfc1_record, json_path)
    except Exception as e:
        print(f"ERROR: couldn't read {json_path}: {type(e).__name__}: {e}")
        return SAMPLES_WITHOUT_RFC1_CALL, {**build_unreadable_file_entry(json_path, e), "SampleId": sample_id}
    if variant_record is None:
        entry["Reason"] = (f"No repeat record with RepeatUnit {STANDARD_RFC1_REPEAT_UNIT} at the standard RFC1 "
                           f"reference region (not in the catalog, or ExpansionHunter skipped it)")
        return SAMPLES_WITHOUT_RFC1_CALL, entry
    list_name, call_fields = check_rfc1_record(locus_record, variant_record, thresholds)
    entry.update(call_fields)
    expansion_hunter_rfc1_call = variant_record.get("RFC1MotifAnalysis") or {}
    entry["ExpansionHunterRFC1Call"] = expansion_hunter_rfc1_call.get("Call")
    entry["ExpansionHunterRFC1CallDescription"] = expansion_hunter_rfc1_call.get("Description")
    return list_name, entry


def check_that_sample_ids_are_unique(sample_ids, input_paths):
    """Raises ValueError naming both paths if two inputs have the same SampleId.

    Args:
        sample_ids (list): the SampleId of each input.
        input_paths (list): the inputs, in the same order.
    """
    input_path_by_sample_id = {}
    for sample_id, input_path in zip(sample_ids, input_paths):
        if sample_id in input_path_by_sample_id:
            raise ValueError(f"SampleId {sample_id} is in both {input_path_by_sample_id[sample_id]} and {input_path}")
        input_path_by_sample_id[sample_id] = input_path


def build_output(results, thresholds):
    """Returns the output JSON's contents, given check_json's results for every input."""
    output = {
        "Description": __doc__.split("\n\n")[0].replace("\n", " "),
        "STRchiveRFC1Motifs": {
            "Source": "https://github.com/dashnowlab/STRchive/blob/213b602/data/STRchive-loci.json (CANVAS_RFC1)",
            "Reference": list(STRCHIVE_REFERENCE_MOTIFS),
            "Pathogenic": list(STRCHIVE_PATHOGENIC_MOTIFS),
            "Benign": list(STRCHIVE_BENIGN_MOTIFS),
            "UnknownSignificance": list(STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS),
            "PathogenicMinRepeatUnits": STRCHIVE_PATHOGENIC_MIN_REPEAT_UNITS,
            "AAAGGPathogenicMinRepeatUnits": AAAGG_PATHOGENIC_MIN_REPEAT_UNITS,
        },
        "Thresholds": thresholds,
        "NumSamplesChecked": len(results),
    }
    for list_name in (CANDIDATE_DIAGNOSES, CARRIERS, BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE,
                      SAMPLES_WITHOUT_RFC1_CALL):
        output[list_name] = sorted((entry for name, entry in results if name == list_name),
                                   key=lambda entry: entry["SampleId"])
    return output


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-o", "--output-path",
                        help="Output JSON (a local path). Default: RFC1_expansion_check.<N>_samples.json in the current "
                             "directory, N being the number of inputs")
    parser.add_argument("-t", "--threads", type=int, default=1,
                        help="Number of worker processes reading the inputs (default: %(default)s)")
    parser.add_argument("--input-paths-file",
                        help="A file listing more input paths, one per line, for cohorts too large to list on the "
                             "command line")
    parser.add_argument("--show-progress-bar", action="store_true", help="Show a progress bar of the inputs read")
    parser.add_argument("--min-expanded-allele-size", type=int,
                        help="Smallest allele size, in repeat units, that counts as expanded (default: the read "
                             "length / 5)")
    parser.add_argument("--min-non-reference-motif-units-per-coverage", type=float,
                        default=DEFAULT_THRESHOLDS["min_non_reference_motif_units_per_coverage"],
                        help="When no allele size reaches --min-expanded-allele-size, non-reference motif counts "
                             "divided by the locus coverage at or above which one allele still counts as expanded "
                             "(default: %(default)s)")
    parser.add_argument("--min-non-reference-share-of-one-expanded-allele", type=float,
                        default=DEFAULT_THRESHOLDS["min_non_reference_share_of_one_expanded_allele"],
                        help="When one allele is expanded, the share of its motif counts that non-reference motifs "
                             "need for the sample to be listed as a carrier (default: %(default)s)")
    parser.add_argument("--min-pathogenic-share-for-diagnosis", type=float,
                        default=DEFAULT_THRESHOLDS["min_pathogenic_share_for_diagnosis"],
                        help="When both alleles are expanded, the share of the motif counts that pathogenic motifs "
                             "need for a candidate diagnosis (default: %(default)s)")
    parser.add_argument("--min-non-reference-share-with-both-alleles-expanded", type=float,
                        default=DEFAULT_THRESHOLDS["min_non_reference_share_with_both_alleles_expanded"],
                        help="When both alleles are expanded, the share of the motif counts that non-reference motifs "
                             "need for the sample to be listed at all (default: %(default)s)")
    parser.add_argument("--min-motif-share", type=float, default=DEFAULT_THRESHOLDS["min_motif_share"],
                        help="Share of the motif counts that non-reference motifs need for a biallelic expansion of "
                             "uncertain significance, and share of an expanded allele's non-reference motif counts "
                             "that pathogenic motifs need for the allele to be labeled pathogenic "
                             "(default: %(default)s)")
    parser.add_argument("--min-pathogenic-share-for-carrier-with-both-alleles-expanded", type=float,
                        default=DEFAULT_THRESHOLDS["min_pathogenic_share_for_carrier_with_both_alleles_expanded"],
                        help="When both alleles are expanded, the share of the motif counts that pathogenic motifs "
                             "need for the sample to be checked as a carrier of one pathogenic allele "
                             "(default: %(default)s)")
    parser.add_argument("--max-mixed-motif-pair-fraction", type=float,
                        default=DEFAULT_THRESHOLDS["max_mixed_motif_pair_fraction"],
                        help="When both alleles are expanded, the largest fraction of adjacent motif pairs with a "
                             "pathogenic (or non-reference) motif that may also have another motif, for those motifs "
                             "to be taken as being on an allele of their own (default: %(default)s)")
    parser.add_argument("--max-spanning-reads-for-biallelic-expansion", type=int,
                        default=DEFAULT_THRESHOLDS["max_spanning_reads_for_biallelic_expansion"],
                        help="If one allele is expanded and at most this many reads span the locus, both alleles "
                             "count as expanded (default: %(default)s)")
    parser.add_argument("input_paths", nargs="*",
                        help="ExpansionHunter output JSON files (.json, .json.gz, .json.bgz), local or gs:// paths")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    if args.output_path and is_gcs_path(args.output_path):
        parser.error("--output-path must be a local path; copy the output to Google Cloud Storage afterwards")
    if args.output_path and not os.path.isdir(os.path.dirname(os.path.abspath(args.output_path))):
        parser.error(f"The output folder {os.path.dirname(os.path.abspath(args.output_path))} doesn't exist")
    args.input_paths = read_input_paths(parser, args.input_paths, args.input_paths_file, JSON_SUFFIXES)
    return args


def main(argv=None):
    set_up_command_line_run()
    args = parse_args(argv)
    thresholds = {name: getattr(args, name) for name in DEFAULT_THRESHOLDS}
    output_path = args.output_path or f"RFC1_expansion_check.{len(args.input_paths)}_samples.json"
    print(f"Reading the SampleIds of {format_count_with_noun(len(args.input_paths), 'ExpansionHunter JSON file')}")
    sample_ids = map_in_threads(read_sample_id, args.input_paths)
    readable = [(path, sample_id) for path, sample_id in zip(args.input_paths, sample_ids) if sample_id is not None]
    check_that_sample_ids_are_unique([sample_id for _, sample_id in readable], [path for path, _ in readable])
    unreadable_results = [
        (SAMPLES_WITHOUT_RFC1_CALL, build_unreadable_file_entry(path, OSError("its header couldn't be read")))
        for path, sample_id in zip(args.input_paths, sample_ids) if sample_id is None]
    print(f"Checking the RFC1 locus in {format_count_with_noun(len(readable), 'ExpansionHunter JSON file')}")
    results = unreadable_results + map_in_worker_processes(
        check_json, [(path, sample_id, thresholds) for path, sample_id in readable],
        max(1, min(args.threads, len(readable))), args.show_progress_bar, "JSONs")
    output = build_output(results, thresholds)
    with open(output_path, "wt") as f:
        json.dump(output, f, indent=2)
        f.write("\n")
    for list_name in (CANDIDATE_DIAGNOSES, CARRIERS, BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE,
                      SAMPLES_WITHOUT_RFC1_CALL):
        print(f"{list_name}: {format_count_with_noun(len(output[list_name]), 'sample')}")
    print(f"Wrote {output_path}")


if __name__ == "__main__":
    main()
