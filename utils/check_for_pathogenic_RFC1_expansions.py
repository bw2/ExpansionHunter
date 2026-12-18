#!/usr/bin/env python3
"""This script detects candidate pathogenic expansions at the RFC1 locus by scanning ExpansionHunter JSON output files
from one or more samples that included the standard RFC1 locus definition in their input catalogs. It outputs a JSON
file listing sample(s) that show evidence of biallelic expansions of pathogenic RFC1 motifs (as annotated by STRchive),
implying candidate diagnoses, as well as all samples that may be carriers of a single expanded allele with any
non-reference motif, or biallelic expansions of non-reference motifs with uncertain significance. Short reads can't
size these expansions, so unlike check_TRGT_vcf_for_pathogenic_RFC1_expansions.py for long-read TRGT VCFs, it lists a
candidate diagnosis whatever the size of the two pathogenic-motif alleles.

check_TRGT_vcf_for_pathogenic_RFC1_expansions.py (https://github.com/broadinstitute/str-analysis) uses the same output
section names, but it lists a sample under CandidateDiagnoses only when both alleles reach STRchive's pathogenic size
(400 repeat units, or 600 with AAAGG). A sample with pathogenic motifs on two smaller expanded alleles is in
CandidateDiagnoses here and in BiallelicExpansionsOfUncertainSignificance there, so keep track of which script each
entry came from when combining their outputs. That script's MotifGenotypeCall joins per-allele labels:
    - Its PATHOGENIC EXPANSION and PATHOGENIC MOTIF BELOW PATHOGENIC SIZE are both PATHOGENIC MOTIF here.
    - Its NO OUTLIER EXPANSION covers REFERENCE MOTIF and NON-REFERENCE SHORT ALLELE here, and also non-reference
      alleles of fewer than 100 pathogenic and uncertain significance repeat units, which this script labels by their
      motifs.
    - MIXED PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS and MOTIF OF UNCERTAIN SIGNIFICANCE describe the same motif mix
      in both.

Standard RFC1 locus definition:
    RepeatUnit "AARRG" (LocusStructure "(AARRG)*") at Illumina's standard RFC1 repeat coordinates:
      - hg38 / GRCh38: chr4:39348424-39348479 (or 4:39348424-39348479)
      - hg19 / GRCh37: chr4:39350044-39350099 (or 4:39350044-39350099)
      - CHM13 v2.0:    chr4:39318077-39318132 (or 4:39318077-39318132)
    These are the exact definitions recognized by ExpansionHunter's built-in RFC1 motif analysis
    (ehunter/io/CatalogLoading.cpp).

STRchive CANVAS_RFC1 motif annotations (reference orientation; motifs are matched across same-strand rotations, so
e.g. AAGGG = AGGGA and CAGGG = AGGGC):
    - Reference (also benign): AAAAG
    - Benign (non-reference):  AAAGGG (6 bp; cannot be observed directly in 5 bp MotifComposition counts)
    - Pathogenic:              AAGGG, ACAGG, AAAGG, CAGGG
    - Unknown significance:    AAAAA, AAAAC, AACGG, ACAAG, AAGGT, AGGGG, AAGAG, AAAAGG, AAACG, AACAG, GAGGT, ACGGG,
                               AAAAAG, CAAGG (plus any non-reference motif not listed in STRchive)

Recommended ExpansionHunter inputs:
    Run this fork of ExpansionHunter with --output-motif-composition (either "all-loci" or "loci-with-non-ref-motifs").
    MotifComposition extracts repeat units from original BAM/CRAM alignments, capturing non-AARRG motifs such as ACAGG,
    CAGGG, and ACGGG that align poorly to the (AARRG)* locus graph.
      - Under "--output-motif-composition loci-with-non-ref-motifs", ExpansionHunter intentionally omits MotifComposition
        when all reads at RFC1 contain only the reference AAAAG motif; this script inspects RunInfo.CommandLine and
        treats such records as reference-only (unless RFC1MotifAnalysis flags a non-normal call).
      - When MotifComposition is absent and ExpansionHunter was not run in loci-with-non-ref-motifs mode (for example,
        streaming mode or upstream Illumina ExpansionHunter), the script optionally runs a fallback check using
        RFC1MotifAnalysis and ConsensusSequences to surface detectable findings (tagged
        EvaluationMethod="FallbackWithoutMotifComposition"), while placing remaining samples in
        SamplesWithoutRFC1Call because non-AAGGG/ACAGG motifs cannot be ruled out without MotifComposition.
        Pass --require-motif-composition to disable fallback evaluation.

Classification overview (inspired by broadinstitute/str-analysis call_non_ref_motifs.py and STRchive CANVAS_RFC1):
    1. Determine the number of expanded alleles (0, 1, or 2):
       - An allele counts as expanded if its called size is at least --min-expanded-allele-size (default:
         ReadLength // 5, matching ExpansionHunter's RFC1MotifAnalysis), or if its confidence interval upper bound
         reaches that threshold with at most --max-spanning-reads-for-biallelic-expansion spanning reads consistent
         with that allele.
       - Non-AARRG motifs (such as pathogenic ACAGG and CAGGG) mismatch the catalog's (AARRG)* repeat graph and can
         be under-sized by ExpansionHunter. If no allele is sized as expanded, one expanded allele is rescued by
         either of:
         * non-AARRG motifs meeting the read and tandem-pair thresholds with at least
           --min-non-aarrg-units-per-coverage-for-rescue units per unit of coverage, or
         * non-reference motifs meeting the read, tandem-pair and --min-non-ref-units-per-coverage thresholds,
           together with at least one of: at most --max-spanning-reads-for-biallelic-expansion spanning reads, at
           least 2 in-repeat reads, a non-normal RFC1MotifAnalysis call, or at least
           --min-short-genotype-general-rescue-units-per-coverage units per unit of coverage averaging at least
           MIN_MEAN_UNITS_PER_READ_FOR_RESCUE (12) units per read. That last signal is ignored when spanning reads
           support every called allele size and the longest called allele is at least as long as the reads' mean
           number of units, since the reads are then explained by an allele ExpansionHunter sized correctly.
       - ExpansionHunter leaves the Genotype out only when locus depth is too low, and then also leaves the spanning,
         flanking and in-repeat read counts empty. Such a record is rescued only when its non-reference motifs
         average at least MIN_MEAN_UNITS_PER_READ_FOR_RESCUE (12) units per read. This is a heuristic: reads from a
         typical short allele average fewer units, but intermediate-length alleles can also reach it. A rescued
         record is never treated as having two expanded alleles because there are no spanning read counts to rule
         out a short allele, and its other allele is reported as unassessed. Otherwise the record is listed in
         SamplesWithoutRFC1Call.
       - If one allele is expanded in a diploid call and total spanning reads are at most
         --max-spanning-reads-for-biallelic-expansion (default: 1) without strong short-allele reference support in
         Allele1, both alleles are treated as expanded (no short allele was observed).
    2. Single expanded allele (1 expanded allele + 1 short allele):
       - Motif composition of the expanded allele is taken from MotifComposition.Allele2 when available, while total
         non-reference read/unit support also leverages locus-level non-reference counts whenever Allele1 is pure
         reference (capturing shorter flanking reads from the expanded allele that were not assigned to Allele2).
       - If non-reference motifs meet read and tandem-pair thresholds, the sample is listed under Carriers with its
         motif genotype call (e.g., "REFERENCE MOTIF / PATHOGENIC MOTIF" or
         "REFERENCE MOTIF / MOTIF OF UNCERTAIN SIGNIFICANCE"). When non-reference motifs are under --min-motif-share
         of the expanded allele's counts, they must also meet the --min-non-ref-share-for-carrier and
         --min-non-ref-units-per-coverage thresholds; predominantly non-reference alleles below
         --min-non-ref-units-per-coverage are still called, with a low-depth warning.
    3. Both alleles expanded (2 expanded alleles):
       - All reads come from expanded alleles, so locus-level motif counts and adjacent motif pairs are used:
         * Pathogenic share >= --min-motif-share (default 0.80): CandidateDiagnoses
           ("PATHOGENIC MOTIF / PATHOGENIC MOTIF").
         * Pathogenic or non-reference share >= --min-motif-share but too few reads or tandem pairs: the call falls
           back to a non-normal RFC1MotifAnalysis call if there is one (see the MotifComposition notes above), and
           otherwise the sample is listed in SamplesWithoutRFC1Call.
         * Non-reference share under --min-motif-share whose non-reference motifs are a minor signal (under
           --min-non-ref-share-for-carrier, not well supported, or mostly interspersed with the reference motif):
           reference-only expansion (not listed).
         * Non-reference share >= --min-motif-share (default 0.80, with pathogenic < --min-motif-share):
           BiallelicExpansionsOfUncertainSignificance ("PATHOGENIC MOTIF / MOTIF OF UNCERTAIN SIGNIFICANCE" when a
           pathogenic motif is substantially present alongside uncertain non-reference motifs; otherwise
           "MOTIF OF UNCERTAIN SIGNIFICANCE / MOTIF OF UNCERTAIN SIGNIFICANCE").
         * Substantial reference (> 20%) and non-reference (10%-80%) motifs coexist:
           - If both alleles' read-supported ConsensusSequences show non-reference motif stretches, neither allele is
             reference -> BiallelicExpansionsOfUncertainSignificance (Allele1/Allele2 motif counts are only used to
             confirm a reference allele, and identical consensus copies of a homozygous call are not allele-specific).
           - Otherwise, if ref/non-ref transition pairs are rare (mixed pair fraction <=
             --max-mixed-motif-pair-fraction, default 0.25), the reference and non-reference stretches are on separate
             haplotypes -> Carriers (one expanded reference allele + one expanded non-reference allele). When no
             allele-specific evidence is available, a warning says this phasing was inferred from reads alone.
           - Otherwise (non-reference >= 25% heavily interspersed with reference in reads) ->
             BiallelicExpansionsOfUncertainSignificance.

Important clinical caveats (see https://strchive.org/loci/canvas_rfc1/):
    - Short-read WGS cannot reliably size expansions beyond ~1 fragment length (~80-120 pentanucleotide units), so it
      cannot confirm whether an expanded allele reaches STRchive's pathogenic threshold (>=400 units; >=600 for AAAGG)
      versus intermediate sizes (11-200 units). Confirm candidate diagnoses orthogonally (e.g., RP-PCR, Southern blot,
      long-read sequencing, or optical genome mapping).
    - Calls that rely on AAAGG are flagged with PathogenicLabelDependsOnAAAGG=true: STRchive reports AAAGG as pathogenic only at
      >=600 units (100-380 units are seen in unaffected controls), and 6 bp benign AAAGGG or uncertain AAAAGG repeats
      can appear in 5 bp MotifComposition counts as AAAGG/AAAAG with reduced adjacent-pair continuity.
"""

import argparse
import collections
import json
import os
import re
import time

import ijson

from expansion_hunter_json_streaming_utils import (
    JSON_SUFFIXES,
    RunInfoKeepingReader,
    format_count_with_noun,
    is_gcs_path,
    map_in_worker_processes,
    open_binary,
    output_would_overwrite_an_input,
    parse_genotype,
    parse_records_from_run_info_on,
    read_expansion_hunter_json_header,
    read_ids_to_exclude,
    read_input_paths,
    set_up_command_line_run,
    strip_suffix,
)

# Illumina's standard RFC1 repeat region on hg38/GRCh38, hg19/GRCh37, and CHM13 v2.0 (with and without "chr").
# Matches kRFC1ReferenceRegions in ehunter/io/CatalogLoading.cpp.
STANDARD_RFC1_REFERENCE_REGIONS = frozenset({
    "chr4:39348424-39348479", "4:39348424-39348479",  # hg38 / GRCh38
    "chr4:39350044-39350099", "4:39350044-39350099",  # hg19 / GRCh37
    "chr4:39318077-39318132", "4:39318077-39318132",  # CHM13 v2.0 / T2T
})
STANDARD_RFC1_REPEAT_UNIT = "AARRG"
RFC1_MOTIF_SIZE = len(STANDARD_RFC1_REPEAT_UNIT)

# STRchive CANVAS_RFC1 annotations from data/STRchive-loci.json in https://github.com/dashnowlab/STRchive (commit
# 213b602, 2026-11-24, the same commit check_TRGT_vcf_for_pathogenic_RFC1_expansions.py uses) and
# https://strchive.org/loci/canvas_rfc1/
STRCHIVE_SOURCE_URL = "https://github.com/dashnowlab/STRchive/blob/213b602/data/STRchive-loci.json"
STRCHIVE_LOCUS_URL = "https://strchive.org/loci/canvas_rfc1/"

STRCHIVE_REFERENCE_MOTIFS = ("AAAAG",)
STRCHIVE_PATHOGENIC_MOTIFS = ("AAGGG", "ACAGG", "AAAGG", "CAGGG")
STRCHIVE_BENIGN_MOTIFS = ("AAAAG", "AAAGGG")
STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS = (
    "AAAAA", "AAAAC", "AACGG", "ACAAG", "AAGGT", "AGGGG", "AAGAG",
    "AAAAGG", "AAACG", "AACAG", "GAGGT", "ACGGG", "AAAAAG", "CAAGG",
)

STRCHIVE_PATHOGENIC_MOTIFS_GENE_ORIENTATION = ("CCCTT", "CCTGT", "CCTTT", "CCCTG")
STRCHIVE_BENIGN_MOTIFS_GENE_ORIENTATION = ("CTTTT", "CCCTTT")
STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS_GENE_ORIENTATION = (
    "TTTTT", "GTTTT", "CCGTT", "CTTGT", "ACCTT", "CCCCT", "CTCTT",
    "CCTTTT", "CGTTT", "CTGTT", "ACCTC", "CCCGT", "CTTTTT", "CCTTG",
)

STRCHIVE_BENIGN_MAX_REPEAT_UNITS = 11
STRCHIVE_INTERMEDIATE_RANGE = (11, 200)
STRCHIVE_PATHOGENIC_MIN_REPEAT_UNITS = 400
STRCHIVE_PATHOGENIC_MAX_REPEAT_UNITS = 2750
AAAGG_MOTIF = "AAAGG"
AAAGG_PATHOGENIC_MIN_REPEAT_UNITS = 600

# Motif classes
MOTIF_CLASS_REFERENCE = "reference"
MOTIF_CLASS_BENIGN_NON_REF = "benign"
MOTIF_CLASS_PATHOGENIC = "pathogenic"
MOTIF_CLASS_UNKNOWN_SIGNIFICANCE = "unknown significance in STRchive"
MOTIF_CLASS_NOT_IN_STRCHIVE = "not in STRchive"

# Diploid motif genotype call vocabulary (aligned with broadinstitute/str-analysis call_non_ref_motifs.py)
CALL_PATHOGENIC_PATHOGENIC = "PATHOGENIC MOTIF / PATHOGENIC MOTIF"
CALL_PATHOGENIC_UNCERTAIN = "PATHOGENIC MOTIF / MOTIF OF UNCERTAIN SIGNIFICANCE"
CALL_UNCERTAIN_UNCERTAIN = "MOTIF OF UNCERTAIN SIGNIFICANCE / MOTIF OF UNCERTAIN SIGNIFICANCE"
CALL_REF_PATHOGENIC = "REFERENCE MOTIF / PATHOGENIC MOTIF"
CALL_REF_MIXED_PATHOGENIC_UNCERTAIN = "REFERENCE MOTIF / MIXED PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS"
CALL_REF_UNCERTAIN = "REFERENCE MOTIF / MOTIF OF UNCERTAIN SIGNIFICANCE"
CALL_NONREF_SHORT_PATHOGENIC = "NON-REFERENCE SHORT ALLELE / PATHOGENIC MOTIF"
CALL_NONREF_SHORT_MIXED = "NON-REFERENCE SHORT ALLELE / MIXED PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS"
CALL_NONREF_SHORT_UNCERTAIN = "NON-REFERENCE SHORT ALLELE / MOTIF OF UNCERTAIN SIGNIFICANCE"
# Used when ExpansionHunter did not genotype the locus, so the allele other than the expanded one was not assessed
CALL_UNASSESSED_PATHOGENIC = "UNASSESSED ALLELE / PATHOGENIC MOTIF"
CALL_UNASSESSED_MIXED = "UNASSESSED ALLELE / MIXED PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS"
CALL_UNASSESSED_UNCERTAIN = "UNASSESSED ALLELE / MOTIF OF UNCERTAIN SIGNIFICANCE"
CALL_HYBRID_UNCERTAIN = "MIXED REFERENCE AND NON-REFERENCE MOTIFS (UNCERTAIN SIGNIFICANCE)"

# Output sections
CANDIDATE_DIAGNOSES = "CandidateDiagnoses"
BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE = "BiallelicExpansionsOfUncertainSignificance"
CARRIERS = "Carriers"
SAMPLES_WITHOUT_RFC1_CALL = "SamplesWithoutRFC1Call"

# Evaluation methods
EVAL_METHOD_MOTIF_COMPOSITION = "MotifComposition"
EVAL_METHOD_LOCI_WITH_NON_REF_OMITTED = "MotifCompositionOmittedInLociWithNonRefMotifsMode"
EVAL_METHOD_FALLBACK = "FallbackWithoutMotifComposition"
EVAL_METHOD_FALLBACK_AFTER_INSUFFICIENT_MOTIF_COMPOSITION = "FallbackAfterInsufficientMotifComposition"
EVAL_METHOD_UNAVAILABLE = "Unavailable"

# RFC1MotifAnalysis calls that flag a possible pathogenic expansion
NON_NORMAL_RFC1_CALLS = ("affected", "carrier", "potential carrier")
CARRIER_RFC1_CALLS = ("carrier", "potential carrier")

# Reading a gs:// file can time out when many are read at once. A file is read up to 4 times, pausing this many
# seconds after each failed attempt, before it is listed in SamplesWithoutRFC1Call instead of stopping the run.
READ_RETRY_PAUSES_SECONDS = (10, 20, 40)

NORMALIZE_TO_COVERAGE = 40.0
# Rescue heuristic for a short or missing genotype: reads from a typical short allele (about 10 units) average fewer
# non-reference units per read than this. Intermediate-length alleles (12 units up to the expanded size threshold)
# can also reach it, so it does not prove the allele reaches the expanded size.
MIN_MEAN_UNITS_PER_READ_FOR_RESCUE = 12.0
# An allele counts as confirmed reference when its MotifComposition section has at least this many AAAAG reads and a
# non-reference share under the second value. The first value also keeps an expanded allele from being upgraded to two
# expanded alleles when Allele1 has that many AAAAG reads.
MIN_REFERENCE_READS_TO_CONFIRM_REFERENCE_ALLELE = 3
MAX_NON_REF_SHARE_TO_CONFIRM_REFERENCE_ALLELE = 0.10
# A read-supported consensus sequence shows a non-reference stretch if it has at least this many non-reference 5 bp
# units, making up at least this share of its units
MIN_CONSENSUS_NON_REF_UNITS = 5
MIN_CONSENSUS_NON_REF_SHARE = 0.15
# Below this non-reference share, frequent reference/non-reference transitions mark the non-reference units as
# scattered interruptions inside a reference expansion.
MAX_NON_REF_SHARE_FOR_INTERRUPTION_CHECK = 0.25
LOW_ADJACENT_PAIR_CONTINUITY_THRESHOLD = 0.82
MIN_COUNT_FOR_CONTINUITY_WARNING = 20
MIN_EXCESS_UNITS_FOR_CONTINUITY_WARNING = 10

DEFAULT_THRESHOLDS = {
    "min_expanded_allele_size": None,
    "max_spanning_reads_for_biallelic_expansion": 1,
    "min_non_ref_reads": 3,
    "min_non_ref_units_per_coverage": 1.5,
    "min_non_ref_tandem_pairs": 3,
    "min_non_ref_share_for_carrier": 0.10,
    "min_non_aarrg_units_per_coverage_for_rescue": 2.0,
    "min_short_genotype_general_rescue_units_per_coverage": 6.0,
    "min_motif_share": 0.80,
    "min_secondary_motif_share": 0.15,
    "max_mixed_motif_pair_fraction": 0.25,
}


def get_rotation_key(motif):
    """Returns the lexicographically smallest same-strand cyclic rotation of a motif."""
    if not motif:
        return ""
    return min(motif[i:] + motif[:i] for i in range(len(motif)))


# The 4 pentanucleotide motifs that match the catalog's IUPAC RepeatUnit "AARRG" (R = A or G), across all rotations.
AARRG_ROTATION_KEYS = frozenset(get_rotation_key(m) for m in ("AAAAG", "AAAGG", "AAGAG", "AAGGG"))
AAAGG_ROTATION_KEY = get_rotation_key(AAAGG_MOTIF)

# Map each STRchive rotation key to STRchive's reference-orientation spelling and motif class.
STRCHIVE_SPELLING_BY_ROTATION_KEY = {}
MOTIF_CLASS_BY_ROTATION_KEY = {}
for _motif in STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS:
    _key = get_rotation_key(_motif)
    STRCHIVE_SPELLING_BY_ROTATION_KEY[_key] = _motif
    MOTIF_CLASS_BY_ROTATION_KEY[_key] = MOTIF_CLASS_UNKNOWN_SIGNIFICANCE
for _motif in STRCHIVE_BENIGN_MOTIFS:
    _key = get_rotation_key(_motif)
    STRCHIVE_SPELLING_BY_ROTATION_KEY[_key] = _motif
    MOTIF_CLASS_BY_ROTATION_KEY[_key] = MOTIF_CLASS_BENIGN_NON_REF
for _motif in STRCHIVE_PATHOGENIC_MOTIFS:
    _key = get_rotation_key(_motif)
    STRCHIVE_SPELLING_BY_ROTATION_KEY[_key] = _motif
    MOTIF_CLASS_BY_ROTATION_KEY[_key] = MOTIF_CLASS_PATHOGENIC
for _motif in STRCHIVE_REFERENCE_MOTIFS:
    _key = get_rotation_key(_motif)
    STRCHIVE_SPELLING_BY_ROTATION_KEY[_key] = _motif
    MOTIF_CLASS_BY_ROTATION_KEY[_key] = MOTIF_CLASS_REFERENCE


def normalize_motif_to_strchive_spelling(motif):
    """Returns STRchive's reference-orientation spelling if any rotation of motif is in STRchive, and otherwise its
    alphabetically first rotation, so that a motif gets one name whichever rotation reads show (the same name
    check_TRGT_vcf_for_pathogenic_RFC1_expansions.py gives it)."""
    rotation_key = get_rotation_key(motif)
    return STRCHIVE_SPELLING_BY_ROTATION_KEY.get(rotation_key, rotation_key)


def classify_motif(motif):
    """Returns the STRchive motif class for a reference-orientation RFC1 motif."""
    return MOTIF_CLASS_BY_ROTATION_KEY.get(get_rotation_key(motif), MOTIF_CLASS_NOT_IN_STRCHIVE)


def is_reference_motif(motif):
    return classify_motif(motif) == MOTIF_CLASS_REFERENCE


def is_pathogenic_motif(motif):
    return classify_motif(motif) == MOTIF_CLASS_PATHOGENIC


def is_uncertain_motif(motif):
    return classify_motif(motif) in (MOTIF_CLASS_UNKNOWN_SIGNIFICANCE, MOTIF_CLASS_NOT_IN_STRCHIVE)


def is_non_reference_motif(motif):
    return not is_reference_motif(motif)


def is_aaagg_motif(motif):
    return get_rotation_key(motif) == AAAGG_ROTATION_KEY


def matches_aarrg(motif):
    return get_rotation_key(motif) in AARRG_ROTATION_KEYS


def parse_read_count_tuples(read_counts_string):
    """Parses ExpansionHunter read-count strings like '(10, 16), (11, 2)' or '()' into [(units, reads), ...]."""
    if not read_counts_string:
        return []
    return [(int(units), int(reads)) for units, reads in re.findall(r"\(\s*(\d+)\s*,\s*(\d+)\s*\)", read_counts_string)]


def sum_read_counts(read_counts_string):
    """Returns the total read count in an ExpansionHunter read-count string."""
    return sum(reads for _, reads in parse_read_count_tuples(read_counts_string))


def parse_confidence_intervals(ci_string):
    """Parses '10-10/41-73' or '15-18' into [(10, 10), (41, 73)], or None if absent or malformed."""
    if not ci_string:
        return None
    intervals = []
    for part in ci_string.split("/"):
        match = re.fullmatch(r"\s*(\d+)\s*-\s*(\d+)\s*", part)
        if not match:
            return None
        intervals.append((int(match.group(1)), int(match.group(2))))
    return intervals


def get_motif_composition_mode_from_command_line(command_line):
    """Extracts the --output-motif-composition mode from RunInfo.CommandLine, or None if not enabled."""
    if not command_line:
        return None
    match = re.search(
        r"(?:^|\s)--output-motif-composition(?:=|\s+)(all-loci|loci-with-non-ref-motifs|loci-with-known-motifs)(?:\s|$)",
        command_line,
    )
    if match:
        return match.group(1)
    return None


def parse_motif_composition_section(section):
    """Parses a MotifComposition section (locus totals, Allele1, or Allele2), merging same-strand rotations.

    Returns:
        tuple: (motif_stats, pair_counts) where:
            - motif_stats is {motif: {"count": int, "reads": int, "observed_motifs": [str, ...]}}, with motifs named
              by normalize_motif_to_strchive_spelling
            - pair_counts is {(motif1, motif2): number of adjacent occurrences}. ExpansionHunter
              writes MotifPairs whenever a section has motifs (empty when no two motifs were adjacent), so {} means
              zero adjacent pairs were observed.
    """
    raw_by_rot = {}
    motif_id_to_rot = {}
    for key, value in (section or {}).get("Motifs", {}).items():
        if ":" not in key:
            continue
        motif_id, motif = key.split(":", 1)
        motif = motif.upper()
        if not re.fullmatch(r"[ACGT]+", motif):
            continue
        rot_key = get_rotation_key(motif)
        motif_id_to_rot[motif_id] = rot_key
        count = int(value.get("count", 0))
        reads = int(value.get("reads", 0))
        if rot_key not in raw_by_rot:
            raw_by_rot[rot_key] = {"count": 0, "reads": 0, "observed": collections.Counter()}
        raw_by_rot[rot_key]["count"] += count
        # MotifComposition has no read IDs, so the reads of a motif's rotations are summed, as compute_group_support
        # sums reads across motifs. Taking the largest would undercount them whenever different reads show different
        # rotations, inflating the mean units per read.
        raw_by_rot[rot_key]["reads"] += reads
        raw_by_rot[rot_key]["observed"][motif] += count

    rot_to_label = {}
    motif_stats = {}
    for rot_key, info in raw_by_rot.items():
        label = normalize_motif_to_strchive_spelling(rot_key)
        rot_to_label[rot_key] = label
        motif_stats[label] = {
            "count": info["count"],
            "reads": info["reads"],
            "observed_motifs": [m for m, _ in info["observed"].most_common()],
        }

    pair_counts = collections.Counter()
    for key, value in (section or {}).get("MotifPairs", {}).items():
        match = re.fullmatch(r"\[(\d+)\]\[(\d+)\]", key)
        if not match:
            continue
        id1, id2 = match.group(1), match.group(2)
        if id1 not in motif_id_to_rot or id2 not in motif_id_to_rot:
            continue
        pair = (rot_to_label[motif_id_to_rot[id1]], rot_to_label[motif_id_to_rot[id2]])
        pair_counts[pair] += int(value.get("count", 0))

    return motif_stats, dict(pair_counts)


def summarize_motif_class_counts(motif_stats):
    """Sums motif counts by STRchive class."""
    sums = {
        "pathogenic": 0,
        "pathogenic_excluding_AAAGG": 0,
        "uncertain": 0,
        "benign_non_reference": 0,
        "reference": 0,
    }
    for motif, info in motif_stats.items():
        count = info["count"]
        motif_class = classify_motif(motif)
        if motif_class == MOTIF_CLASS_PATHOGENIC:
            sums["pathogenic"] += count
            if not is_aaagg_motif(motif):
                sums["pathogenic_excluding_AAAGG"] += count
        elif motif_class == MOTIF_CLASS_REFERENCE:
            sums["reference"] += count
        elif motif_class == MOTIF_CLASS_BENIGN_NON_REF:
            sums["benign_non_reference"] += count
        else:
            sums["uncertain"] += count
    sums["non_reference"] = sums["pathogenic"] + sums["uncertain"] + sums["benign_non_reference"]
    sums["total"] = sums["non_reference"] + sums["reference"]
    return sums


def compute_group_support(motif_stats, pair_counts, coverage, predicate):
    """Computes read, unit, tandem-pair, and transition-pair metrics for motifs matching predicate(motif)."""
    total_units = 0
    max_reads = 0
    sum_reads = 0
    motifs_in_group = []
    for motif, info in motif_stats.items():
        if predicate(motif) and info["count"] > 0:
            total_units += info["count"]
            max_reads = max(max_reads, info["reads"])
            sum_reads += info["reads"]
            motifs_in_group.append(motif)

    tandem_pairs = 0
    mixed_pairs = 0
    touching_pairs = 0
    for (m1, m2), count in pair_counts.items():
        in1, in2 = predicate(m1), predicate(m2)
        if in1 or in2:
            touching_pairs += count
            if in1 and in2:
                tandem_pairs += count
            else:
                mixed_pairs += count

    mixed_pair_fraction = (mixed_pairs / touching_pairs) if touching_pairs > 0 else None
    units_per_cov = (total_units / coverage) if coverage > 0 else 0.0
    norm_reads_40x = (max_reads * NORMALIZE_TO_COVERAGE / coverage) if coverage > 0 else 0.0
    mean_units_per_read = (total_units / sum_reads) if sum_reads > 0 else 0.0
    return {
        "motifs": sorted(motifs_in_group, key=lambda m: (-motif_stats[m]["count"], m)),
        "total_units": total_units,
        "max_reads": max_reads,
        "normalized_max_reads_40x": norm_reads_40x,
        "units_per_coverage": units_per_cov,
        "mean_units_per_read": mean_units_per_read,
        "tandem_pairs": tandem_pairs,
        "mixed_pair_fraction": mixed_pair_fraction,
    }


def has_min_reads_and_tandem_pairs(group_support, thresholds):
    """Checks read-count and tandem-pair support (without the coverage-normalized unit-count cutoff)."""
    if group_support["max_reads"] < thresholds["min_non_ref_reads"]:
        return False
    if group_support["tandem_pairs"] < thresholds["min_non_ref_tandem_pairs"]:
        return False
    return True


def is_group_well_supported(group_support, thresholds, min_units_per_coverage=None):
    """Checks whether a motif group meets read, normalized-unit, and tandem-pair support thresholds."""
    min_upc = thresholds["min_non_ref_units_per_coverage"] if min_units_per_coverage is None else min_units_per_coverage
    if not has_min_reads_and_tandem_pairs(group_support, thresholds):
        return False
    if group_support["units_per_coverage"] < min_upc:
        return False
    return True


def are_non_reference_motifs_too_sparse_or_interspersed_for_a_call(non_ref_share, non_ref_support, thresholds):
    """Checks whether non-reference motifs alongside reference motifs are too weak to support a non-reference call.

    Args:
        non_ref_share (float): share of the motif counts that are non-reference.
        non_ref_support (dict): compute_group_support result for the non-reference motifs.
        thresholds (dict): the script's thresholds.

    Returns:
        bool: True if the non-reference share is under --min-non-ref-share-for-carrier, the non-reference motifs are
            not well supported, or a small non-reference share (under MAX_NON_REF_SHARE_FOR_INTERRUPTION_CHECK)
            mostly transitions to and from the reference motif (scattered interruptions in a reference expansion).
    """
    if non_ref_share < thresholds["min_non_ref_share_for_carrier"]:
        return True
    if not is_group_well_supported(non_ref_support, thresholds):
        return True
    return (
        non_ref_share < MAX_NON_REF_SHARE_FOR_INTERRUPTION_CHECK
        and non_ref_support["mixed_pair_fraction"] is not None
        and non_ref_support["mixed_pair_fraction"] > thresholds["max_mixed_motif_pair_fraction"]
    )


def format_non_reference_support(non_ref_support, source):
    """Returns the NonReferenceSupport output dict for a compute_group_support result.

    Args:
        non_ref_support (dict): compute_group_support result for the non-reference motifs.
        source (str): which motif counts the support was computed from (e.g. "locus" or "Allele2").

    Returns:
        dict: the NonReferenceSupport output fields.
    """
    return {
        "Source": source,
        "TotalUnits": non_ref_support["total_units"],
        "MaxMotifReads": non_ref_support["max_reads"],
        "NormalizedMaxMotifReadsAt40x": round(non_ref_support["normalized_max_reads_40x"], 2),
        "UnitsPerCoverage": round(non_ref_support["units_per_coverage"], 2),
        "TandemPairs": non_ref_support["tandem_pairs"],
        "MixedPairFraction": round_or_none(non_ref_support["mixed_pair_fraction"]),
    }


def build_call_entry(
    evaluation_method,
    variant_record,
    read_length,
    coverage,
    num_spanning_reads,
    num_flanking_reads,
    num_inrepeat_reads,
    num_expanded_alleles,
    expansion_evidence,
    eh_rfc1_call,
    eh_rfc1_call_description,
):
    """Returns the output fields shared by every call made for an expanded RFC1 locus.

    Args:
        evaluation_method (str): one of the EVAL_METHOD_* values.
        variant_record (dict): the RFC1 variant record.
        read_length (int): the locus ReadLength.
        coverage (float): the locus Coverage.
        num_spanning_reads (int): total spanning reads.
        num_flanking_reads (int): total flanking reads.
        num_inrepeat_reads (int): total in-repeat reads.
        num_expanded_alleles (int): number of expanded alleles (1 or 2).
        expansion_evidence (list): reasons the alleles were considered expanded.
        eh_rfc1_call (str): RFC1MotifAnalysis.Call, or None.
        eh_rfc1_call_description (str): RFC1MotifAnalysis.Description, or None.

    Returns:
        dict: the shared output fields.
    """
    return {
        "EvaluationMethod": evaluation_method,
        "Genotype": variant_record.get("Genotype"),
        "GenotypeConfidenceInterval": variant_record.get("GenotypeConfidenceInterval"),
        "ReadLength": read_length,
        "Coverage": round(coverage, 2),
        "NumSpanningReads": num_spanning_reads,
        "NumFlankingReads": num_flanking_reads,
        "NumInrepeatReads": num_inrepeat_reads,
        "NumExpandedAlleles": num_expanded_alleles,
        "ExpansionEvidence": expansion_evidence,
        "ExpansionHunterRFC1Call": eh_rfc1_call,
        "ExpansionHunterRFC1CallDescription": eh_rfc1_call_description,
    }


def compute_motif_pair_continuities(motif_stats, pair_counts):
    """Computes per-motif self-pair counts and adjacent-pair continuity.

    In a gapless 5 bp tandem repeat read containing c units of motif m across r reads, there are at least (c - r)
    adjacent transitions involving m. A low adjacent-pair continuity (< ~0.82) indicates frequent gaps between 5 bp
    units (such as 6 bp AAAGGG/AAAAGG repeats or indels/uncounted motifs).
    """
    self_pairs = collections.Counter()
    out_pairs = collections.Counter()
    in_pairs = collections.Counter()
    for (m1, m2), c in pair_counts.items():
        out_pairs[m1] += c
        in_pairs[m2] += c
        if m1 == m2:
            self_pairs[m1] += c

    continuities = {}
    for motif, info in motif_stats.items():
        c, r = info["count"], info["reads"]
        if c > r:
            adj_cont = min(1.0, ((out_pairs[motif] + in_pairs[motif]) / 2.0) / float(c - r))
        else:
            adj_cont = None
        continuities[motif] = {
            "self_pairs": self_pairs[motif],
            "adjacent_pair_continuity": adj_cont,
        }
    return continuities


def round_or_none(value, digits=3):
    return None if value is None else round(value, digits)


def check_depends_on_aaagg(motif_stats, denominator, min_share):
    """Returns True if AAAGG is present and removing AAAGG drops pathogenic motifs below min_share * denominator."""
    if denominator <= 0:
        return False
    has_aaagg = any(is_aaagg_motif(m) and info["count"] > 0 for m, info in motif_stats.items())
    if not has_aaagg:
        return False
    pathogenic_without_aaagg = sum(
        info["count"] for m, info in motif_stats.items() if is_pathogenic_motif(m) and not is_aaagg_motif(m)
    )
    return pathogenic_without_aaagg < min_share * denominator


def count_spanning_reads_consistent_with_allele(spanning_tuples, allele_size, other_allele_size):
    """Counts spanning reads consistent with allele_size when distinguishing an unspanned expanded allele from a short one."""
    if other_allele_size is not None and allele_size >= other_allele_size + 5:
        # With the other allele at least 5 units shorter, the midpoint between the two sizes is always below this
        return sum(reads for units, reads in spanning_tuples if units >= allele_size - 2)
    return sum(reads for _, reads in spanning_tuples)


def build_motif_composition_summary(primary_stats, primary_pairs, locus_stats, coverage, primary_is_locus):
    """Builds a structured, sorted MotifCompositionSummary dict for the JSON output."""
    continuities = compute_motif_pair_continuities(primary_stats, primary_pairs)
    total_primary = sum(info["count"] for info in primary_stats.values())
    summary = {}
    for motif, info in sorted(primary_stats.items(), key=lambda item: (-item[1]["count"], item[0])):
        c = info["count"]
        r = info["reads"]
        cont = continuities[motif]
        item = {
            "STRchiveMotif": STRCHIVE_SPELLING_BY_ROTATION_KEY.get(get_rotation_key(motif)),
            "Class": classify_motif(motif),
            "MatchesAARRG": matches_aarrg(motif),
            "Count": c,
            "Reads": r,
            "NormalizedReadsAt40x": round(r * NORMALIZE_TO_COVERAGE / coverage, 2) if coverage > 0 else None,
            "UnitsPerCoverage": round(c / coverage, 2) if coverage > 0 else None,
            "Share": round(c / total_primary, 3) if total_primary > 0 else None,
            "SelfPairs": cont["self_pairs"],
            "AdjacentPairContinuity": round_or_none(cont["adjacent_pair_continuity"]),
        }
        if info["observed_motifs"] != [motif]:
            item["ObservedRotations"] = info["observed_motifs"]
        if not primary_is_locus and motif in locus_stats:
            lc = locus_stats[motif]["count"]
            lr = locus_stats[motif]["reads"]
            item["LocusCount"] = lc
            item["LocusReads"] = lr
            item["LocusNormalizedReadsAt40x"] = round(lr * NORMALIZE_TO_COVERAGE / coverage, 2) if coverage > 0 else None
            item["LocusUnitsPerCoverage"] = round(lc / coverage, 2) if coverage > 0 else None
        summary[motif] = item
    return summary


def build_class_shares(class_sums):
    total = class_sums["total"]
    return {
        key: round(class_sums[key] / total, 3) if total > 0 else None
        for key in ("pathogenic", "pathogenic_excluding_AAAGG", "uncertain", "benign_non_reference", "reference", "non_reference")
    }


def collect_warnings(
    call_category,
    depends_on_aaagg,
    locus_stats,
    locus_pairs,
    locus_class_sums,
    eh_rfc1_call,
    evaluation_method,
    rescued_from_short_or_missing_genotype,
    low_motif_depth=False,
):
    """Generates concise, actionable clinical/technical warnings for a called sample.

    Args:
        call_category (str): the output section of the call.
        depends_on_aaagg (bool): whether the pathogenic label depends on AAAGG.
        locus_stats (dict): locus-level motif stats ({} when MotifComposition was not used).
        locus_pairs (dict): locus-level motif pair counts ({} when MotifComposition was not used).
        locus_class_sums (dict): summarize_motif_class_counts result for locus_stats, or None.
        eh_rfc1_call (str): RFC1MotifAnalysis.Call, or None.
        evaluation_method (str): one of the EVAL_METHOD_* values.
        rescued_from_short_or_missing_genotype (bool): whether the expansion was rescued.
        low_motif_depth (bool): whether non-reference units per coverage were below the threshold.

    Returns:
        list: warning strings.
    """
    warnings = []
    if evaluation_method == EVAL_METHOD_FALLBACK:
        warnings.append(
            "MotifComposition was absent; call was made using fallback RFC1MotifAnalysis / ConsensusSequences evidence. "
            "Re-run ExpansionHunter with --output-motif-composition for complete STRchive motif detection."
        )
    elif evaluation_method == EVAL_METHOD_FALLBACK_AFTER_INSUFFICIENT_MOTIF_COMPOSITION:
        warnings.append(
            "MotifComposition had insufficient read or tandem-pair support; call relies on RFC1MotifAnalysis / "
            "ConsensusSequences evidence."
        )
    if rescued_from_short_or_missing_genotype:
        warnings.append(
            "Expansion was inferred from MotifComposition despite a short or missing ExpansionHunter genotype "
            "(common for non-AARRG motifs such as ACAGG or CAGGG at an (AARRG)* locus)."
        )
    if low_motif_depth:
        warnings.append(
            "Low non-reference motif depth relative to flank coverage (possible GC bias or dropout in the repeat); "
            "verify orthogonally."
        )
    if depends_on_aaagg:
        warnings.append(
            f"Call depends on {AAAGG_MOTIF}: STRchive reports {AAAGG_MOTIF} as pathogenic only at "
            f">={AAAGG_PATHOGENIC_MIN_REPEAT_UNITS} repeat units (~100-380 units occur in unaffected controls), which "
            f"short reads cannot distinguish. Six-base benign AAAGGG or uncertain AAAAGG repeats can also appear as "
            f"5 bp {AAAGG_MOTIF} units."
        )

    # Check for low adjacent-pair continuity indicating frequent gaps (e.g., 6 bp AAAGGG/AAAAGG or uncounted motifs)
    if locus_stats:
        continuities = compute_motif_pair_continuities(locus_stats, locus_pairs)
        low_cont_motifs = []
        for motif, info in sorted(locus_stats.items(), key=lambda item: (-item[1]["count"], item[0])):
            adj_cont = continuities[motif]["adjacent_pair_continuity"]
            if (
                adj_cont is not None
                and adj_cont < LOW_ADJACENT_PAIR_CONTINUITY_THRESHOLD
                and info["count"] >= MIN_COUNT_FOR_CONTINUITY_WARNING
                and (info["count"] - info["reads"]) >= MIN_EXCESS_UNITS_FOR_CONTINUITY_WARNING
            ):
                low_cont_motifs.append(f"{motif} ({adj_cont:.2f})")
        if low_cont_motifs:
            warnings.append(
                f"Low adjacent-pair continuity for {', '.join(low_cont_motifs)}: suggests frequent gaps between 5 bp "
                f"units (consistent with 6 bp repeats such as benign AAAGGG or uncertain AAAAGG, indels, or uncounted "
                f"non-AARRG sequence)."
            )

    if call_category == CANDIDATE_DIAGNOSES and locus_class_sums and locus_class_sums["total"] > 0:
        ref_share = locus_class_sums["reference"] / locus_class_sums["total"]
        ref_info = locus_stats.get("AAAAG")
        ref_self_pairs = locus_pairs.get(("AAAAG", "AAAAG"), 0)
        if ref_share >= 0.10 and ref_info and ref_info["reads"] >= 5 and ref_self_pairs >= 10:
            warnings.append(
                f"Non-trivial reference AAAAG signal ({ref_share:.1%}, {ref_info['reads']} reads, {ref_self_pairs} "
                f"self-pairs) present alongside pathogenic motifs; verify biallelic status orthogonally."
            )

    if call_category == CANDIDATE_DIAGNOSES and eh_rfc1_call and eh_rfc1_call != "affected":
        if evaluation_method == EVAL_METHOD_MOTIF_COMPOSITION:
            evidence_used = "original-alignment MotifComposition"
        else:
            evidence_used = "read-supported ConsensusSequences"
        warnings.append(
            f"ExpansionHunter's built-in RFC1MotifAnalysis called '{eh_rfc1_call}' (it only treats AAGGG and ACAGG "
            f"as pathogenic and uses graph alignments, whereas this script uses all STRchive pathogenic motifs and "
            f"{evidence_used})."
        )
    return warnings


def label_expanded_non_ref_allele(
    motif_stats, class_sums, thresholds, other_allele_is_non_ref=False, other_allele_was_assessed=True
):
    """Labels a single expanded allele's non-reference motifs.

    Args:
        motif_stats (dict): motif stats of the expanded allele.
        class_sums (dict): summarize_motif_class_counts result for motif_stats.
        thresholds (dict): the script's thresholds.
        other_allele_is_non_ref (bool): whether the other (short) allele shows non-reference motifs.
        other_allele_was_assessed (bool): False if the other allele could not be assessed (no genotype), in which
            case the genotype call names it as unassessed instead of reference or non-reference.

    Returns:
        tuple: (motif_class_label, genotype_call, contains_pathogenic, depends_on_aaagg).
    """
    non_ref_total = class_sums["non_reference"]
    min_share = thresholds["min_motif_share"]
    min_secondary = thresholds["min_secondary_motif_share"]

    def pick_call(call_with_reference_allele, call_with_short_non_ref_allele, call_with_unassessed_allele):
        if not other_allele_was_assessed:
            return call_with_unassessed_allele
        return call_with_short_non_ref_allele if other_allele_is_non_ref else call_with_reference_allele

    if non_ref_total <= 0:
        return "reference", None, False, False

    if class_sums["pathogenic"] >= min_share * non_ref_total:
        return (
            "pathogenic",
            pick_call(CALL_REF_PATHOGENIC, CALL_NONREF_SHORT_PATHOGENIC, CALL_UNASSESSED_PATHOGENIC),
            True,
            check_depends_on_aaagg(motif_stats, non_ref_total, min_share),
        )
    if class_sums["pathogenic"] >= min_secondary * non_ref_total:
        return (
            "mixed pathogenic and uncertain significance",
            pick_call(CALL_REF_MIXED_PATHOGENIC_UNCERTAIN, CALL_NONREF_SHORT_MIXED, CALL_UNASSESSED_MIXED),
            True,
            check_depends_on_aaagg(motif_stats, non_ref_total, min_secondary),
        )
    return (
        "uncertain significance",
        pick_call(CALL_REF_UNCERTAIN, CALL_NONREF_SHORT_UNCERTAIN, CALL_UNASSESSED_UNCERTAIN),
        False,
        False,
    )


def format_motif_list(motif_stats, predicate, limit=5):
    motifs = [
        m for m, info in sorted(motif_stats.items(), key=lambda item: (-item[1]["count"], item[0]))
        if predicate(m) and info["count"] > 0
    ]
    return ", ".join(motifs[:limit])


def extract_consensus_motif_counts(variant_record, allele_indices=None, min_base_support=2):
    """Extracts trusted 5 bp motif counts from ConsensusSequences (used for fallback when MotifComposition is absent)."""
    consensus_seqs = variant_record.get("ConsensusSequences") or []
    support_seqs = variant_record.get("ConsensusSequencesReadSupport") or []
    if not consensus_seqs:
        return {}

    if allele_indices is None:
        selected_indices = list(range(len(consensus_seqs)))
    else:
        selected_indices = []
        for idx in allele_indices:
            if idx < len(consensus_seqs):
                selected_indices.append(idx)
            elif len(consensus_seqs) == 1:
                selected_indices.append(0)
        selected_indices = sorted(set(selected_indices))

    counts = collections.Counter()
    counted_sequences_and_supports = set()
    for idx in selected_indices:
        seq = (consensus_seqs[idx] or "").upper()
        sup = support_seqs[idx] if idx < len(support_seqs) and len(support_seqs[idx]) == len(seq) else None
        if len(seq) < RFC1_MOTIF_SIZE:
            continue
        # For a homozygous genotype, ExpansionHunter may repeat one consensus (built from the reads of both alleles)
        # for each allele, with the same read support. Count such a copy once.
        if (seq, sup) in counted_sequences_and_supports:
            continue
        counted_sequences_and_supports.add((seq, sup))
        # Choose frame 0..4 maximizing trusted ACGT units (frame 0 wins ties).
        best_frame_units = []
        for frame in range(RFC1_MOTIF_SIZE):
            units = []
            for pos in range(frame, len(seq) - RFC1_MOTIF_SIZE + 1, RFC1_MOTIF_SIZE):
                unit = seq[pos:pos + RFC1_MOTIF_SIZE]
                if not re.fullmatch(r"[ACGT]{5}", unit):
                    continue
                if sup is not None and any(not ch.isdigit() or int(ch) < min_base_support for ch in sup[pos:pos + RFC1_MOTIF_SIZE]):
                    continue
                units.append(normalize_motif_to_strchive_spelling(unit))
            if len(units) > len(best_frame_units):
                best_frame_units = units
        counts.update(best_frame_units)

    return {motif: {"count": count, "reads": 0, "observed_motifs": [motif]} for motif, count in counts.items()}


def consensus_shows_non_reference_motifs(consensus_class_sums):
    """Checks whether consensus sequence motif counts include a substantial non-reference stretch.

    Args:
        consensus_class_sums (dict): summarize_motif_class_counts result for extract_consensus_motif_counts, or None.

    Returns:
        bool: True if there are at least MIN_CONSENSUS_NON_REF_UNITS non-reference units making up at least
            MIN_CONSENSUS_NON_REF_SHARE of the units.
    """
    return (
        consensus_class_sums is not None
        and consensus_class_sums["total"] > 0
        and consensus_class_sums["non_reference"] >= MIN_CONSENSUS_NON_REF_UNITS
        and consensus_class_sums["non_reference"] >= MIN_CONSENSUS_NON_REF_SHARE * consensus_class_sums["total"]
    )


def check_which_alleles_show_non_reference_motifs(variant_record, allele_motif_stats):
    """Checks each allele's own evidence for non-reference motifs, before one of two expanded alleles is called reference.

    Each allele's read-supported consensus sequence is used when ExpansionHunter wrote a different one per allele.
    For a homozygous genotype, ExpansionHunter builds one consensus from the reads of both alleles and either writes
    it once or repeats it for each allele, so identical copies are not allele-specific. An allele's MotifComposition
    section (Allele1 or Allele2) is only used to confirm a reference allele: ExpansionHunter assigns reads to two
    expanded alleles by length, not by haplotype, so one section can hold reads of both haplotypes.

    Args:
        variant_record (dict): the RFC1 variant record (ConsensusSequences, ConsensusSequencesReadSupport).
        allele_motif_stats (list): parse_motif_composition_section motif stats for Allele1 and Allele2 ({} if absent).

    Returns:
        list: for each allele, True if its consensus sequence shows a non-reference stretch, False if its consensus
            sequence or MotifComposition section shows only reference motifs, or None if there is no such evidence.
    """
    consensus_sequences = variant_record.get("ConsensusSequences") or []
    has_one_consensus_per_allele = (
        len(consensus_sequences) == len(allele_motif_stats)
        and len(set(consensus_sequences)) == len(consensus_sequences)
    )
    allele_flags = []
    for allele_index, motif_stats in enumerate(allele_motif_stats):
        if has_one_consensus_per_allele:
            consensus_class_sums = summarize_motif_class_counts(
                extract_consensus_motif_counts(variant_record, allele_indices=[allele_index])
            )
            if consensus_shows_non_reference_motifs(consensus_class_sums):
                allele_flags.append(True)
                continue
            # A consensus whose non-reference units fall short of a stretch confirms a reference allele only if they
            # are also rare, as for a MotifComposition section below
            if (
                consensus_class_sums["total"] >= MIN_CONSENSUS_NON_REF_UNITS
                and consensus_class_sums["non_reference"]
                < MAX_NON_REF_SHARE_TO_CONFIRM_REFERENCE_ALLELE * consensus_class_sums["total"]
            ):
                allele_flags.append(False)
                continue
        allele_class_sums = summarize_motif_class_counts(motif_stats)
        reference_reads = max(
            (info["reads"] for motif, info in motif_stats.items() if is_reference_motif(motif)), default=0
        )
        if (
            reference_reads >= MIN_REFERENCE_READS_TO_CONFIRM_REFERENCE_ALLELE
            and allele_class_sums["non_reference"]
            < MAX_NON_REF_SHARE_TO_CONFIRM_REFERENCE_ALLELE * allele_class_sums["total"]
        ):
            allele_flags.append(False)
        else:
            allele_flags.append(None)
    return allele_flags


def determine_expanded_alleles(
    allele_sizes,
    allele_cis,
    spanning_tuples,
    num_inrepeat_reads,
    read_length,
    coverage,
    locus_stats,
    locus_pairs,
    allele1_stats,
    eh_rfc1_call,
    thresholds,
):
    """Determines (num_expanded_alleles, expanded_indices, expansion_evidence, rescued_short_or_missing)."""
    min_expanded_size = thresholds["min_expanded_allele_size"] or (read_length // RFC1_MOTIF_SIZE)
    max_span_for_biallelic = thresholds["max_spanning_reads_for_biallelic_expansion"]
    num_spanning_reads = sum(reads for _, reads in spanning_tuples)

    expansion_evidence = []
    expanded_indices = []
    rescued = False

    if allele_sizes:
        # 1. Direct genotype size check
        for idx, size in enumerate(allele_sizes):
            if size >= min_expanded_size:
                expanded_indices.append(idx)
        if expanded_indices:
            sizes_str = ", ".join(str(allele_sizes[i]) for i in expanded_indices)
            expansion_evidence.append(
                f"{len(expanded_indices)} allele size(s) of at least {min_expanded_size} repeat units ({sizes_str})"
            )

        # 2. Borderline unspanned allele whose CI reaches min_expanded_size
        if allele_cis and len(allele_cis) == len(allele_sizes):
            for idx, (size, (_, ci_upper)) in enumerate(zip(allele_sizes, allele_cis)):
                if idx in expanded_indices:
                    continue
                if ci_upper >= min_expanded_size:
                    other_size = allele_sizes[1 - idx] if len(allele_sizes) == 2 else None
                    consistent_span = count_spanning_reads_consistent_with_allele(spanning_tuples, size, other_size)
                    if consistent_span <= max_span_for_biallelic:
                        expanded_indices.append(idx)
                        expansion_evidence.append(
                            f"allele {idx + 1} size {size} has confidence interval upper bound {ci_upper} >= "
                            f"{min_expanded_size} with only {consistent_span} consistent spanning read(s)"
                        )
    num_expanded = len(expanded_indices)

    # 3. Rescue when ExpansionHunter under-sized or failed to genotype an expanded non-reference allele.
    # ExpansionHunter leaves out the genotype only at low depth, and then also leaves the read counts empty, so the
    # spanning read count says nothing about a short allele. A missing genotype is rescued only by reads that hold long
    # runs of non-reference motifs.
    genotype_is_missing = allele_sizes is None
    if num_expanded == 0 and locus_stats is not None:
        non_aarrg_support = compute_group_support(
            locus_stats, locus_pairs, coverage, lambda m: is_non_reference_motif(m) and not matches_aarrg(m)
        )
        non_ref_support = compute_group_support(locus_stats, locus_pairs, coverage, is_non_reference_motif)

        def has_long_reads_if_genotype_is_missing(group_support):
            return (
                not genotype_is_missing
                or group_support["mean_units_per_read"] >= MIN_MEAN_UNITS_PER_READ_FOR_RESCUE
            )

        # Long non-reference reads are no sign of an under-sized expansion when spanning reads support every called
        # allele size and the longest called allele already holds as many units as the reads average (an
        # intermediate-length non-reference allele that ExpansionHunter sized correctly)
        spanning_read_sizes = {units for units, reads in spanning_tuples if reads > 0}
        long_reads_are_explained_by_spanned_alleles = (
            not genotype_is_missing
            and all(size in spanning_read_sizes for size in allele_sizes)
            and max(allele_sizes) >= non_ref_support["mean_units_per_read"]
        )

        if is_group_well_supported(
            non_aarrg_support,
            thresholds,
            min_units_per_coverage=thresholds["min_non_aarrg_units_per_coverage_for_rescue"],
        ) and has_long_reads_if_genotype_is_missing(non_aarrg_support):
            num_expanded = 1
            rescued = True
            motifs_str = ", ".join(non_aarrg_support["motifs"][:4])
            expansion_evidence.append(
                f"substantial non-AARRG motif counts ({motifs_str}: {non_aarrg_support['total_units']} units, "
                f"{non_aarrg_support['units_per_coverage']:.2f} units/coverage) despite short/missing genotype"
            )
        elif (
            is_group_well_supported(non_ref_support, thresholds)
            and has_long_reads_if_genotype_is_missing(non_ref_support)
            and (
                (not genotype_is_missing and num_spanning_reads <= max_span_for_biallelic)
                or num_inrepeat_reads >= 2
                or (
                    non_ref_support["units_per_coverage"]
                    >= thresholds["min_short_genotype_general_rescue_units_per_coverage"]
                    and non_ref_support["mean_units_per_read"] >= MIN_MEAN_UNITS_PER_READ_FOR_RESCUE
                    and not long_reads_are_explained_by_spanned_alleles
                )
                or eh_rfc1_call in NON_NORMAL_RFC1_CALLS
            )
        ):
            num_expanded = 1
            rescued = True
            expansion_evidence.append(
                f"strong non-reference motif evidence ({non_ref_support['total_units']} units, "
                f"{non_ref_support['units_per_coverage']:.2f} units/coverage) with supporting expansion signals "
                f"despite short/missing genotype"
            )

    # 4. Upgrade 1 -> 2 expanded alleles when no short allele is supported by spanning reads (only possible with a
    # diploid genotype, since a missing genotype comes with empty spanning read counts)
    is_diploid = not genotype_is_missing and len(allele_sizes) == 2
    if num_expanded == 1 and is_diploid and num_spanning_reads <= max_span_for_biallelic:
        # Guard against upgrading a low-coverage carrier whose short reference allele has a tight CI and strong Allele1 support.
        short_allele_strongly_supported = False
        if num_spanning_reads >= 1 and allele_cis and len(allele_cis) == 2:
            short_idx = 1 - expanded_indices[0] if len(expanded_indices) == 1 else 0
            short_ci_upper = allele_cis[short_idx][1]
            allele1_ref_reads = (allele1_stats or {}).get("AAAAG", {}).get("reads", 0)
            if short_ci_upper < min_expanded_size and allele1_ref_reads >= MIN_REFERENCE_READS_TO_CONFIRM_REFERENCE_ALLELE:
                short_allele_strongly_supported = True

        if not short_allele_strongly_supported:
            num_expanded = 2
            expanded_indices = [0, 1]
            expansion_evidence.append(
                f"only {num_spanning_reads} spanning read(s) at the locus (<= {max_span_for_biallelic}), "
                f"indicating no short allele was observed"
            )

    return num_expanded, sorted(set(expanded_indices)), expansion_evidence, rescued


def extract_rfc1_record_fields(locus_record, variant_record):
    """Parses the RFC1 locus and variant record fields that every evaluation path uses.

    Args:
        locus_record (dict): the RFC1 locus record.
        variant_record (dict): the RFC1 variant record.

    Returns:
        dict: allele_sizes (list or None), allele_cis (list or None), spanning_tuples (list of (units, reads)),
            num_spanning, num_flanking, num_inrepeat (read totals), coverage (0 if absent), read_length, and
            eh_call and eh_desc (RFC1MotifAnalysis Call and Description, or None).
    """
    spanning_tuples = parse_read_count_tuples(variant_record.get("CountsOfSpanningReads"))
    eh_rfc1 = variant_record.get("RFC1MotifAnalysis") or {}
    return {
        "allele_sizes": parse_genotype(variant_record.get("Genotype")),
        "allele_cis": parse_confidence_intervals(variant_record.get("GenotypeConfidenceInterval")),
        "spanning_tuples": spanning_tuples,
        "num_spanning": sum(reads for _, reads in spanning_tuples),
        "num_flanking": sum_read_counts(variant_record.get("CountsOfFlankingReads")),
        "num_inrepeat": sum_read_counts(variant_record.get("CountsOfInrepeatReads")),
        "coverage": locus_record.get("Coverage") or 0,
        "read_length": locus_record.get("ReadLength"),
        "eh_call": eh_rfc1.get("Call"),
        "eh_desc": eh_rfc1.get("Description"),
    }


def build_incomplete_call_entry(variant_record, reason, eh_call, eh_desc):
    """Returns the output fields of a SamplesWithoutRFC1Call entry.

    Args:
        variant_record (dict): the RFC1 variant record.
        reason (str): why no complete call could be made.
        eh_call (str): RFC1MotifAnalysis.Call, or None.
        eh_desc (str): RFC1MotifAnalysis.Description, or None.

    Returns:
        dict: EvaluationMethod, Genotype (None if absent), Reason and the RFC1MotifAnalysis call fields.
    """
    return {
        "EvaluationMethod": EVAL_METHOD_UNAVAILABLE,
        "Genotype": variant_record.get("Genotype"),
        "Reason": reason,
        "ExpansionHunterRFC1Call": eh_call,
        "ExpansionHunterRFC1CallDescription": eh_desc,
    }


def evaluate_fallback_without_motif_composition(
    variant_record,
    record_fields,
    thresholds,
    motif_composition_was_insufficient=False,
    expanded_alleles_from_motif_composition=None,
):
    """Fallback evaluation using RFC1MotifAnalysis and ConsensusSequences when MotifComposition can't be used.

    Args:
        variant_record (dict): the RFC1 variant record.
        record_fields (dict): extract_rfc1_record_fields result for the record.
        thresholds (dict): the script's thresholds.
        motif_composition_was_insufficient (bool): True if the record has MotifComposition but its motif counts had
            too little read or tandem-pair support for a call; False if MotifComposition is absent.
        expanded_alleles_from_motif_composition (tuple): (num_expanded, expanded_indices, expansion_evidence) as
            already determined with the MotifComposition counts (including the Allele1 short-allele check), or None
            to determine them here from the genotype and read counts alone.

    Returns:
        tuple: (section name, call fields dict with EvaluationMethod set).
    """
    allele_sizes = record_fields["allele_sizes"]
    coverage = record_fields["coverage"]
    read_length = record_fields["read_length"]
    eh_call = record_fields["eh_call"]
    eh_desc = record_fields["eh_desc"]
    if motif_composition_was_insufficient:
        evaluation_method = EVAL_METHOD_FALLBACK_AFTER_INSUFFICIENT_MOTIF_COMPOSITION
        motif_composition_status = "despite insufficient MotifComposition support"
    else:
        evaluation_method = EVAL_METHOD_FALLBACK
        motif_composition_status = "without MotifComposition"

    # ExpansionHunter writes RFC1MotifAnalysis only for a genotyped locus, and a genotyped locus always has Coverage
    # and ReadLength
    if not allele_sizes or coverage <= 0 or not read_length:
        return SAMPLES_WITHOUT_RFC1_CALL, build_incomplete_call_entry(
            variant_record, "RFC1 record lacks Genotype, Coverage, ReadLength, or MotifComposition", eh_call, eh_desc
        )

    if expanded_alleles_from_motif_composition is not None:
        num_expanded, expanded_indices, expansion_evidence = expanded_alleles_from_motif_composition
    else:
        num_expanded, expanded_indices, expansion_evidence, _ = determine_expanded_alleles(
            allele_sizes=allele_sizes,
            allele_cis=record_fields["allele_cis"],
            spanning_tuples=record_fields["spanning_tuples"],
            num_inrepeat_reads=record_fields["num_inrepeat"],
            read_length=read_length,
            coverage=coverage,
            locus_stats=None,
            locus_pairs=None,
            allele1_stats=None,
            eh_rfc1_call=eh_call,
            thresholds=thresholds,
        )

    consensus_indices = None if num_expanded == 2 else (expanded_indices if expanded_indices else None)
    consensus_stats = extract_consensus_motif_counts(variant_record, allele_indices=consensus_indices)
    consensus_sums = summarize_motif_class_counts(consensus_stats) if consensus_stats else None

    base_entry = build_call_entry(
        evaluation_method, variant_record, read_length, coverage, record_fields["num_spanning"],
        record_fields["num_flanking"], record_fields["num_inrepeat"], num_expanded, expansion_evidence, eh_call, eh_desc,
    )
    if consensus_stats:
        base_entry["ConsensusMotifUnitCounts"] = {
            m: {"Count": info["count"], "Class": classify_motif(m)}
            for m, info in sorted(consensus_stats.items(), key=lambda item: (-item[1]["count"], item[0]))
        }
        base_entry["MotifClassShares"] = build_class_shares(consensus_sums)

    min_share = thresholds["min_motif_share"]
    if eh_call == "affected":
        depends_on_aaagg = False
        base_entry.update({
            "CallCategory": CANDIDATE_DIAGNOSES,
            "MotifGenotypeCall": CALL_PATHOGENIC_PATHOGENIC,
            "ContainsPathogenicMotif": True,
            "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
            "Reason": f"ExpansionHunter RFC1MotifAnalysis called 'affected' ({eh_desc}) {motif_composition_status}",
            "Warnings": collect_warnings(CANDIDATE_DIAGNOSES, depends_on_aaagg, {}, {}, None, eh_call, evaluation_method, False),
        })
        return CANDIDATE_DIAGNOSES, base_entry

    if num_expanded == 2 and consensus_sums and consensus_sums["total"] >= 10:
        total = consensus_sums["total"]
        if consensus_sums["pathogenic"] >= min_share * total:
            depends_on_aaagg = check_depends_on_aaagg(consensus_stats, total, min_share)
            motifs_str = format_motif_list(consensus_stats, is_pathogenic_motif)
            base_entry.update({
                "CallCategory": CANDIDATE_DIAGNOSES,
                "MotifGenotypeCall": CALL_PATHOGENIC_PATHOGENIC,
                "ContainsPathogenicMotif": True,
                "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
                "Reason": f"Both alleles expanded; consensus sequences show pathogenic motif(s) ({motifs_str})",
                "Warnings": collect_warnings(CANDIDATE_DIAGNOSES, depends_on_aaagg, {}, {}, None, eh_call, evaluation_method, False),
            })
            return CANDIDATE_DIAGNOSES, base_entry
        allele_non_ref_flags = check_which_alleles_show_non_reference_motifs(variant_record, [{}, {}])
        if consensus_sums["non_reference"] >= min_share * total:
            motif_call = None
            reason = "Both alleles expanded; consensus sequences show non-reference motifs of uncertain significance"
        elif allele_non_ref_flags == [True, True]:
            # Pooling both alleles' consensus units can dilute the non-reference share below min_motif_share even
            # when each allele's own consensus shows a non-reference stretch, in which case neither allele is reference
            motif_call = CALL_HYBRID_UNCERTAIN
            reason = (
                "Both alleles expanded with reference and non-reference motifs, and the read-supported consensus "
                "sequences of both alleles contain non-reference motif stretches, so neither allele could be "
                "assigned as reference"
            )
        elif (
            eh_call not in CARRIER_RFC1_CALLS
            and False not in allele_non_ref_flags
            and consensus_shows_non_reference_motifs(consensus_sums)
        ):
            # Reference and non-reference motifs in a consensus pooled from both alleles (or in consensus sequences
            # that don't show which allele is reference) leave the phase unresolved, and nothing else (a consensus
            # confirming a reference allele, or a carrier call from RFC1MotifAnalysis) shows one allele is reference
            motif_call = CALL_HYBRID_UNCERTAIN
            reason = (
                f"Both alleles expanded; consensus sequences show reference and non-reference motif(s) "
                f"({format_motif_list(consensus_stats, is_non_reference_motif)}), but no allele-specific evidence "
                f"shows which allele carries them, so neither allele could be assigned as reference"
            )
        else:
            reason = None
        if reason is not None:
            has_path = consensus_sums["pathogenic"] >= thresholds["min_secondary_motif_share"] * total
            depends_on_aaagg = check_depends_on_aaagg(consensus_stats, total, thresholds["min_secondary_motif_share"]) if has_path else False
            if motif_call is None:
                motif_call = CALL_PATHOGENIC_UNCERTAIN if has_path else CALL_UNCERTAIN_UNCERTAIN
            base_entry.update({
                "CallCategory": BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE,
                "MotifGenotypeCall": motif_call,
                "ContainsPathogenicMotif": has_path,
                "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
                "Reason": reason,
                "Warnings": collect_warnings(
                    BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, depends_on_aaagg, {}, {}, None, eh_call, evaluation_method, False
                ),
            })
            return BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, base_entry

    consensus_has_non_ref = num_expanded >= 1 and consensus_shows_non_reference_motifs(consensus_sums)
    if eh_call in CARRIER_RFC1_CALLS or consensus_has_non_ref:
        # a few stray non-reference units don't relabel RFC1MotifAnalysis's carrier call
        if consensus_shows_non_reference_motifs(consensus_sums):
            motif_cls, motif_call, contains_path, depends_on_aaagg = label_expanded_non_ref_allele(
                consensus_stats, consensus_sums, thresholds
            )
            if eh_call in CARRIER_RFC1_CALLS and not contains_path:
                contains_path = True
                motif_cls = "mixed pathogenic and uncertain significance"
                motif_call = CALL_REF_MIXED_PATHOGENIC_UNCERTAIN
        else:
            motif_cls = "pathogenic"
            motif_call = CALL_REF_PATHOGENIC
            contains_path = True
            depends_on_aaagg = False
        base_entry.update({
            "CallCategory": CARRIERS,
            "MotifGenotypeCall": motif_call,
            "ExpandedAlleleMotifClass": motif_cls,
            "ContainsPathogenicMotif": contains_path,
            "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
            "Reason": (
                f"Fallback evidence {motif_composition_status} suggests carrier of an expanded allele with "
                f"{motif_cls} motif(s)"
            ),
            "Warnings": collect_warnings(CARRIERS, depends_on_aaagg, {}, {}, None, eh_call, evaluation_method, False),
        })
        return CARRIERS, base_entry

    # Only reached when MotifComposition is absent: with insufficient MotifComposition, this fallback runs only for an
    # 'affected' or carrier RFC1MotifAnalysis call, which returns above
    incomplete_call_entry = build_incomplete_call_entry(
        variant_record,
        "RFC1 record has no MotifComposition (ExpansionHunter was not run with --output-motif-composition); "
        "fallback check found no AAGGG/ACAGG or consensus non-reference expansion, but other STRchive motifs "
        "(e.g. CAGGG, AAAGG, or non-AARRG motifs) cannot be ruled out",
        eh_call,
        eh_desc,
    )
    incomplete_call_entry.update({
        "GenotypeConfidenceInterval": variant_record.get("GenotypeConfidenceInterval"),
        "ReadLength": read_length,
        "Coverage": round(coverage, 2),
    })
    return SAMPLES_WITHOUT_RFC1_CALL, incomplete_call_entry


def check_rfc1_record(locus_record, variant_record, command_line, thresholds, require_motif_composition=False):
    """Evaluates a sample's standard RFC1 locus and variant records.

    Returns:
        tuple: (section_name_or_None, evaluation_method, call_fields_dict)
    """
    record_fields = extract_rfc1_record_fields(locus_record, variant_record)
    allele_sizes = record_fields["allele_sizes"]
    allele_cis = record_fields["allele_cis"]
    spanning_tuples = record_fields["spanning_tuples"]
    num_spanning = record_fields["num_spanning"]
    num_flanking = record_fields["num_flanking"]
    num_inrepeat = record_fields["num_inrepeat"]
    coverage = record_fields["coverage"]
    read_length = record_fields["read_length"]
    eh_call = record_fields["eh_call"]
    eh_desc = record_fields["eh_desc"]
    motif_composition = variant_record.get("MotifComposition")
    mc_mode = get_motif_composition_mode_from_command_line(command_line)
    no_genotype_reason = "ExpansionHunter did not genotype the RFC1 locus (e.g. low coverage)"

    # Handle absent MotifComposition
    if motif_composition is None:
        if mc_mode == "loci-with-non-ref-motifs":
            if allele_sizes is None:
                return SAMPLES_WITHOUT_RFC1_CALL, EVAL_METHOD_UNAVAILABLE, build_incomplete_call_entry(
                    variant_record, no_genotype_reason, eh_call, eh_desc
                )
            # In loci-with-non-ref-motifs mode, omitting MotifComposition means all reads were pure reference AAAAG.
            # Cross-check RFC1MotifAnalysis as a safety net.
            if eh_call in NON_NORMAL_RFC1_CALLS:
                section, fields = evaluate_fallback_without_motif_composition(variant_record, record_fields, thresholds)
                return section, fields["EvaluationMethod"], fields
            return None, EVAL_METHOD_LOCI_WITH_NON_REF_OMITTED, {}

        if require_motif_composition:
            return SAMPLES_WITHOUT_RFC1_CALL, EVAL_METHOD_UNAVAILABLE, build_incomplete_call_entry(
                variant_record,
                "The RFC1 record has no MotifComposition (run ExpansionHunter with --output-motif-composition)",
                eh_call,
                eh_desc,
            )

        section, fields = evaluate_fallback_without_motif_composition(variant_record, record_fields, thresholds)
        return section, fields["EvaluationMethod"], fields

    if coverage <= 0 or not read_length:
        return SAMPLES_WITHOUT_RFC1_CALL, EVAL_METHOD_UNAVAILABLE, build_incomplete_call_entry(
            variant_record, "The RFC1 locus record has no valid Coverage or ReadLength", eh_call, eh_desc
        )

    locus_stats, locus_pairs = parse_motif_composition_section(motif_composition)
    locus_class_sums = summarize_motif_class_counts(locus_stats)

    allele1_stats, _ = parse_motif_composition_section(motif_composition.get("Allele1"))
    allele2_stats, allele2_pairs = parse_motif_composition_section(motif_composition.get("Allele2"))

    num_expanded, expanded_indices, expansion_evidence, rescued = determine_expanded_alleles(
        allele_sizes=allele_sizes,
        allele_cis=allele_cis,
        spanning_tuples=spanning_tuples,
        num_inrepeat_reads=num_inrepeat,
        read_length=read_length,
        coverage=coverage,
        locus_stats=locus_stats,
        locus_pairs=locus_pairs,
        allele1_stats=allele1_stats,
        eh_rfc1_call=eh_call,
        thresholds=thresholds,
    )

    if num_expanded == 0:
        if allele_sizes is None:
            # Without a genotype, reads that show no expansion don't rule one out
            return SAMPLES_WITHOUT_RFC1_CALL, EVAL_METHOD_UNAVAILABLE, build_incomplete_call_entry(
                variant_record, no_genotype_reason, eh_call, eh_desc
            )
        return None, EVAL_METHOD_MOTIF_COMPOSITION, {}

    def fall_back_to_rfc1_motif_analysis_or_report_incomplete_call(reason):
        """Falls back to RFC1MotifAnalysis if it made a non-normal call, else reports an incomplete call for reason."""
        if eh_call in NON_NORMAL_RFC1_CALLS:
            section, fallback_fields = evaluate_fallback_without_motif_composition(
                variant_record, record_fields, thresholds, motif_composition_was_insufficient=True,
                expanded_alleles_from_motif_composition=(num_expanded, expanded_indices, expansion_evidence),
            )
            return section, fallback_fields["EvaluationMethod"], fallback_fields
        return SAMPLES_WITHOUT_RFC1_CALL, EVAL_METHOD_UNAVAILABLE, build_incomplete_call_entry(
            variant_record, reason, eh_call, eh_desc
        )

    entry = build_call_entry(
        EVAL_METHOD_MOTIF_COMPOSITION, variant_record, read_length, coverage, num_spanning, num_flanking,
        num_inrepeat, num_expanded, expansion_evidence, eh_call, eh_desc,
    )
    if "LongestPureSegments" in variant_record:
        entry["LongestPureSegments"] = variant_record["LongestPureSegments"]

    min_motif_share = thresholds["min_motif_share"]
    min_secondary_share = thresholds["min_secondary_motif_share"]
    max_mixed_pair_fraction = thresholds["max_mixed_motif_pair_fraction"]

    # ------------------------------------------------------------------
    # Branch 1: One expanded allele (+ one short allele)
    # ------------------------------------------------------------------
    if num_expanded == 1:
        use_allele2 = bool(allele2_stats) and (len(expanded_indices) == 1) and (not rescued)
        if use_allele2:
            primary_stats = allele2_stats
            primary_pairs = allele2_pairs
            primary_is_locus = False
            entry["MotifCountsSource"] = "Allele2 (reads ExpansionHunter assigned to the expanded allele)"
        else:
            primary_stats = locus_stats
            primary_pairs = locus_pairs
            primary_is_locus = True
            entry["MotifCountsSource"] = "all reads at the locus"

        primary_class_sums = summarize_motif_class_counts(primary_stats)
        if primary_class_sums["total"] == 0:
            return fall_back_to_rfc1_motif_analysis_or_report_incomplete_call(
                "MotifComposition has 0 counted motifs for the expanded allele"
            )

        allele1_class_sums = summarize_motif_class_counts(allele1_stats) if allele1_stats else None
        allele1_is_non_ref = (
            allele1_class_sums is not None
            and allele1_class_sums["total"] > 0
            and (allele1_class_sums["non_reference"] / allele1_class_sums["total"]) >= 0.05
        )

        # If Allele1 has no non-reference motifs, locus-level non-reference reads all belong to the expanded allele
        # (including shorter flanking reads not unambiguously assigned to Allele2).
        if use_allele2 and not allele1_is_non_ref:
            support_stats, support_pairs = locus_stats, locus_pairs
            support_source = "locus (Allele1 has no non-reference motifs)"
        else:
            support_stats, support_pairs = primary_stats, primary_pairs
            support_source = "Allele2" if use_allele2 else "locus"

        non_ref_support = compute_group_support(support_stats, support_pairs, coverage, is_non_reference_motif)
        primary_non_ref_share = primary_class_sums["non_reference"] / primary_class_sums["total"]
        predominantly_non_ref = primary_non_ref_share >= min_motif_share

        # Reject if non-reference motifs lack support or look like minor scattered interruptions in a reference expansion
        if predominantly_non_ref:
            if not has_min_reads_and_tandem_pairs(non_ref_support, thresholds):
                return fall_back_to_rfc1_motif_analysis_or_report_incomplete_call(
                    "Expanded allele showed predominantly non-reference motifs in MotifComposition, but had "
                    "insufficient read or tandem-pair support for a confident call"
                )
            low_motif_depth = non_ref_support["units_per_coverage"] < thresholds["min_non_ref_units_per_coverage"]
        else:
            low_motif_depth = False
            if are_non_reference_motifs_too_sparse_or_interspersed_for_a_call(
                primary_non_ref_share, non_ref_support, thresholds
            ):
                if allele_sizes is None:
                    # Without a genotype, weak non-reference motifs don't show the locus is normal
                    return SAMPLES_WITHOUT_RFC1_CALL, EVAL_METHOD_UNAVAILABLE, build_incomplete_call_entry(
                        variant_record, no_genotype_reason, eh_call, eh_desc
                    )
                return None, EVAL_METHOD_MOTIF_COMPOSITION, {}

        # Without Allele1 motif counts, the other allele is called reference only if the locus has AAAAG reads
        allele1_has_motif_counts = allele1_class_sums is not None and allele1_class_sums["total"] > 0
        locus_has_reference_reads = (
            locus_stats.get("AAAAG", {}).get("reads", 0) >= MIN_REFERENCE_READS_TO_CONFIRM_REFERENCE_ALLELE
        )
        other_allele_was_assessed = allele_sizes is not None and (allele1_has_motif_counts or locus_has_reference_reads)
        motif_cls, motif_call, contains_pathogenic, depends_on_aaagg = label_expanded_non_ref_allele(
            primary_stats, primary_class_sums, thresholds, other_allele_is_non_ref=allele1_is_non_ref,
            other_allele_was_assessed=other_allele_was_assessed,
        )
        non_ref_motifs_str = format_motif_list(primary_stats, is_non_reference_motif)
        if allele_sizes is None:
            short_allele_desc = "another allele that could not be assessed because ExpansionHunter did not genotype the locus"
        elif not other_allele_was_assessed:
            short_allele_desc = (
                "another allele that could not be assessed (no Allele1 motif counts and no reference AAAAG reads)"
            )
        elif allele1_is_non_ref:
            short_allele_desc = "one short non-reference allele"
        else:
            short_allele_desc = "one short reference allele"

        entry.update({
            "CallCategory": CARRIERS,
            "MotifGenotypeCall": motif_call,
            "ExpandedAlleleMotifClass": motif_cls,
            "ContainsPathogenicMotif": contains_pathogenic,
            "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
            "Reason": f"One expanded allele carrying {motif_cls} motif(s) ({non_ref_motifs_str}) and {short_allele_desc}",
            "Warnings": collect_warnings(
                CARRIERS, depends_on_aaagg, locus_stats, locus_pairs, locus_class_sums,
                eh_call, EVAL_METHOD_MOTIF_COMPOSITION, rescued, low_motif_depth=low_motif_depth
            ),
            "MotifCompositionSummary": build_motif_composition_summary(
                primary_stats, primary_pairs, locus_stats, coverage, primary_is_locus
            ),
            "MotifClassShares": build_class_shares(primary_class_sums),
            "NonReferenceSupport": format_non_reference_support(non_ref_support, support_source),
        })
        return CARRIERS, EVAL_METHOD_MOTIF_COMPOSITION, entry

    # ------------------------------------------------------------------
    # Branch 2: Both alleles expanded (biallelic expansion)
    # ------------------------------------------------------------------
    total = locus_class_sums["total"]
    if total == 0:
        return fall_back_to_rfc1_motif_analysis_or_report_incomplete_call(
            "MotifComposition has 0 counted motifs despite biallelic expansion"
        )

    entry["MotifCountsSource"] = "all reads at the locus"
    entry["MotifCompositionSummary"] = build_motif_composition_summary(
        locus_stats, locus_pairs, locus_stats, coverage, primary_is_locus=True
    )
    entry["MotifClassShares"] = build_class_shares(locus_class_sums)

    non_ref_support = compute_group_support(locus_stats, locus_pairs, coverage, is_non_reference_motif)
    pathogenic_support = compute_group_support(locus_stats, locus_pairs, coverage, is_pathogenic_motif)

    entry["NonReferenceSupport"] = format_non_reference_support(non_ref_support, "locus")
    entry["NonReferenceSupport"]["PathogenicMixedPairFraction"] = round_or_none(pathogenic_support["mixed_pair_fraction"])

    # 2a. Biallelic pathogenic expansion -> CandidateDiagnoses
    if locus_class_sums["pathogenic"] >= min_motif_share * total:
        if has_min_reads_and_tandem_pairs(pathogenic_support, thresholds):
            low_motif_depth = pathogenic_support["units_per_coverage"] < thresholds["min_non_ref_units_per_coverage"]
            depends_on_aaagg = check_depends_on_aaagg(locus_stats, total, min_motif_share)
            path_motifs_str = format_motif_list(locus_stats, is_pathogenic_motif)
            entry.update({
                "CallCategory": CANDIDATE_DIAGNOSES,
                "MotifGenotypeCall": CALL_PATHOGENIC_PATHOGENIC,
                "ContainsPathogenicMotif": True,
                "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
                "Reason": f"Both alleles expanded with pathogenic RFC1 motif(s) ({path_motifs_str})",
                "Warnings": collect_warnings(
                    CANDIDATE_DIAGNOSES, depends_on_aaagg, locus_stats, locus_pairs, locus_class_sums,
                    eh_call, EVAL_METHOD_MOTIF_COMPOSITION, rescued, low_motif_depth=low_motif_depth
                ),
            })
            return CANDIDATE_DIAGNOSES, EVAL_METHOD_MOTIF_COMPOSITION, entry
        return fall_back_to_rfc1_motif_analysis_or_report_incomplete_call(
            "Both alleles expanded with predominantly pathogenic motifs in MotifComposition, but had insufficient "
            "read or tandem-pair support for a confident call"
        )

    # 2b. Check whether both expanded alleles are non-reference (reference share < 1 - min_motif_share)
    non_ref_share = locus_class_sums["non_reference"] / total
    if locus_class_sums["non_reference"] >= min_motif_share * total:
        if not has_min_reads_and_tandem_pairs(non_ref_support, thresholds):
            return fall_back_to_rfc1_motif_analysis_or_report_incomplete_call(
                "Both alleles expanded with predominantly non-reference motifs in MotifComposition, but had "
                "insufficient read or tandem-pair support for a confident call"
            )
        low_motif_depth = non_ref_support["units_per_coverage"] < thresholds["min_non_ref_units_per_coverage"]

        # Pathogenic + uncertain non-reference (highest-priority VUS!) vs uncertain + uncertain
        has_substantial_pathogenic = (
            locus_class_sums["pathogenic"] >= min_secondary_share * total
            and has_min_reads_and_tandem_pairs(pathogenic_support, thresholds)
        )
        if has_substantial_pathogenic:
            depends_on_aaagg = check_depends_on_aaagg(locus_stats, total, min_secondary_share)
            path_motifs_str = format_motif_list(locus_stats, is_pathogenic_motif)
            unc_motifs_str = format_motif_list(locus_stats, is_uncertain_motif)
            entry.update({
                "CallCategory": BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE,
                "MotifGenotypeCall": CALL_PATHOGENIC_UNCERTAIN,
                "ContainsPathogenicMotif": True,
                "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
                "Reason": (
                    f"Both alleles expanded with non-reference motifs: pathogenic motif(s) ({path_motifs_str}) "
                    f"together with motif(s) of uncertain significance ({unc_motifs_str})"
                ),
                "Warnings": collect_warnings(
                    BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, depends_on_aaagg, locus_stats, locus_pairs,
                    locus_class_sums, eh_call, EVAL_METHOD_MOTIF_COMPOSITION, rescued, low_motif_depth=low_motif_depth
                ),
            })
            return BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, EVAL_METHOD_MOTIF_COMPOSITION, entry

        unc_motifs_str = format_motif_list(locus_stats, is_uncertain_motif)
        entry.update({
            "CallCategory": BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE,
            "MotifGenotypeCall": CALL_UNCERTAIN_UNCERTAIN,
            "ContainsPathogenicMotif": False,
            "PathogenicLabelDependsOnAAAGG": False,
            "Reason": f"Both alleles expanded with non-reference motif(s) of uncertain significance ({unc_motifs_str})",
            "Warnings": collect_warnings(
                BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, False, locus_stats, locus_pairs,
                locus_class_sums, eh_call, EVAL_METHOD_MOTIF_COMPOSITION, rescued, low_motif_depth=low_motif_depth
            ),
        })
        return BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, EVAL_METHOD_MOTIF_COMPOSITION, entry

    # 2c. Check whether non-reference motifs are genuinely present (otherwise biallelic reference expansion -> normal)
    if are_non_reference_motifs_too_sparse_or_interspersed_for_a_call(
        non_ref_share, non_ref_support, thresholds
    ):
        return None, EVAL_METHOD_MOTIF_COMPOSITION, {}

    # 2d. Both alleles expanded with substantial reference AND substantial non-reference motifs:
    # Both alleles' own consensus sequences show non-reference stretches -> neither allele is reference, so
    # Biallelic expansion of uncertain significance;
    # Separate haplotypes (low mixed-pair fraction) -> Carrier (1 expanded ref + 1 expanded non-ref);
    # Heavily interspersed ref + non-ref -> Biallelic expansion of uncertain significance.
    mixed_frac = non_ref_support["mixed_pair_fraction"]
    allele_non_ref_flags = check_which_alleles_show_non_reference_motifs(variant_record, [allele1_stats, allele2_stats])
    both_alleles_show_non_ref = allele_non_ref_flags == [True, True]
    if (mixed_frac is None or mixed_frac <= max_mixed_pair_fraction) and not both_alleles_show_non_ref:
        motif_cls, motif_call, contains_pathogenic, depends_on_aaagg = label_expanded_non_ref_allele(
            locus_stats, locus_class_sums, thresholds
        )
        non_ref_motifs_str = format_motif_list(locus_stats, is_non_reference_motif)
        warnings = collect_warnings(
            CARRIERS, depends_on_aaagg, locus_stats, locus_pairs, locus_class_sums,
            eh_call, EVAL_METHOD_MOTIF_COMPOSITION, rescued
        )
        if False not in allele_non_ref_flags:
            warnings.append(
                "Which expanded allele is reference was inferred only from rare reference/non-reference motif "
                "transitions in reads, without allele-specific evidence of a reference allele; a biallelic "
                "non-reference expansion cannot be ruled out."
            )
        entry.update({
            "CallCategory": CARRIERS,
            "MotifGenotypeCall": motif_call,
            "ExpandedAlleleMotifClass": motif_cls,
            "ContainsPathogenicMotif": contains_pathogenic,
            "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
            "Reason": (
                f"Both alleles expanded: one expanded allele with {motif_cls} non-reference motif(s) "
                f"({non_ref_motifs_str}) and one expanded reference AAAAG allele (rarely adjacent in reads)"
            ),
            "Warnings": warnings,
        })
        return CARRIERS, EVAL_METHOD_MOTIF_COMPOSITION, entry

    # Non-reference motifs on both expanded alleles: heavily interspersed with the reference motif in reads, or shown
    # by both alleles' consensus sequences
    has_substantial_pathogenic = (
        locus_class_sums["pathogenic"] >= min_secondary_share * total
        and is_group_well_supported(pathogenic_support, thresholds)
    )
    depends_on_aaagg = (
        check_depends_on_aaagg(locus_stats, total, min_secondary_share) if has_substantial_pathogenic else False
    )
    non_ref_motifs_str = format_motif_list(locus_stats, is_non_reference_motif)
    if mixed_frac is not None and mixed_frac > max_mixed_pair_fraction:
        reason = (
            f"Both alleles expanded with non-reference motif(s) ({non_ref_motifs_str}) heavily interspersed "
            f"with the reference motif (mixed pair fraction {mixed_frac:.3f} > {max_mixed_pair_fraction})"
        )
    else:
        reason = (
            f"Both alleles expanded with reference and non-reference motif(s) ({non_ref_motifs_str}), and the "
            f"read-supported consensus sequences of both alleles contain non-reference motif stretches, so neither "
            f"allele could be assigned as reference"
        )
    entry.update({
        "CallCategory": BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE,
        "MotifGenotypeCall": CALL_HYBRID_UNCERTAIN,
        "ContainsPathogenicMotif": has_substantial_pathogenic,
        "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
        "Reason": reason,
        "Warnings": collect_warnings(
            BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, depends_on_aaagg, locus_stats, locus_pairs,
            locus_class_sums, eh_call, EVAL_METHOD_MOTIF_COMPOSITION, rescued
        ),
    })
    return BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, EVAL_METHOD_MOTIF_COMPOSITION, entry


def stream_rfc1_from_expansion_hunter_json(json_path, excluded_sample_ids=frozenset()):
    """Reads the header of an ExpansionHunter JSON, then streams its loci until the standard RFC1 record.

    SampleId, Sex and RunInfo.CommandLine come from read_expansion_hunter_json_header, so an excluded sample is
    returned before any loci are read. The loci are then streamed with ijson.kvitems and reading stops at the RFC1
    record, except in older optimized-streaming output (RunInfo after the loci) when the RFC1 record has no
    MotifComposition: the rest of the file is then read to get RunInfo.CommandLine, which says whether
    MotifComposition was left out on purpose.

    Args:
        json_path (str): the JSON, a local or gs:// path.
        excluded_sample_ids (frozenset): SampleIds to skip.

    Returns:
        dict: with keys sample_id, sex, command_line (None if the JSON has no RunInfo), excluded, locus_id,
            locus_record, variant_record and skipped_rfc1_reason.
    """
    header = read_expansion_hunter_json_header(json_path)
    result = {
        "sample_id": header.sample_id,
        "sex": header.sex,
        "command_line": header.command_line,
        "excluded": header.sample_id in excluded_sample_ids,
        "locus_id": None,
        "locus_record": None,
        "variant_record": None,
        "skipped_rfc1_reason": None,
    }
    if result["excluded"]:
        return result

    with open_binary(json_path) as raw_file:
        f = RunInfoKeepingReader(raw_file) if header.command_line is None else raw_file
        for locus_id, locus_record in ijson.kvitems(f, "LocusResults", use_float=True):
            if not isinstance(locus_record, dict):
                continue
            if locus_record.get("Status") == "skipped":
                if "RFC1" in locus_id.upper() and result["skipped_rfc1_reason"] is None:
                    result["skipped_rfc1_reason"] = (
                        f"Locus {locus_id} was skipped by ExpansionHunter: {locus_record.get('Reason', 'unknown reason')}"
                    )
                continue
            for variant_record in locus_record.get("Variants", {}).values():
                if (
                    variant_record.get("VariantType") == "Repeat"
                    and variant_record.get("ReferenceRegion") in STANDARD_RFC1_REFERENCE_REGIONS
                    and variant_record.get("RepeatUnit") == STANDARD_RFC1_REPEAT_UNIT
                ):
                    result["locus_id"] = locus_id
                    result["locus_record"] = locus_record
                    result["variant_record"] = variant_record
                    break
            if result["variant_record"] is not None:
                break

        if (
            header.command_line is None
            and result["variant_record"] is not None
            and result["variant_record"].get("MotifComposition") is None
        ):
            while f.read(1 << 20):
                pass
            run_info = parse_records_from_run_info_on(f.tail).get("RunInfo")
            if run_info is not None:
                result["command_line"] = run_info.get("CommandLine", "")
    return result


def call_with_retries(function, json_path, *args):
    """Returns function(json_path, *args), calling it again after a pause if it raises.

    Reading a gs:// file can time out when many are read at once, so each failed attempt is followed by the next
    pause in READ_RETRY_PAUSES_SECONDS, and the last error is re-raised once all attempts have failed.

    Args:
        function: the function that reads json_path.
        json_path (str): the file being read (used in the warnings).
        *args: further arguments for function.

    Returns:
        whatever function returns.
    """
    for pause_seconds in READ_RETRY_PAUSES_SECONDS:
        try:
            return function(json_path, *args)
        except Exception as e:
            print(f"WARNING: reading {json_path} failed ({type(e).__name__}: {e}); retrying in {pause_seconds}s")
            time.sleep(pause_seconds)
    return function(json_path, *args)


def check_json(task):
    """Processes one ExpansionHunter JSON file. Runs in a worker process.

    The file (its header and its RFC1 record) is read with call_with_retries. A file that still can't be read is
    listed in SamplesWithoutRFC1Call, under its file name, instead of stopping the run.

    Args:
        task (tuple): (JSON path, thresholds dict, require_motif_composition, excluded SampleIds).

    Returns:
        dict: excluded, and either sample_id and input_path (excluded) or section, evaluation_method and entry.
    """
    json_path, thresholds, require_motif_composition, excluded_sample_ids = task
    try:
        parsed = call_with_retries(stream_rfc1_from_expansion_hunter_json, json_path, excluded_sample_ids)
    except Exception as e:
        error = f"{type(e).__name__}: {e}"
        print(f"ERROR: couldn't read {json_path} after {len(READ_RETRY_PAUSES_SECONDS) + 1} attempts: {error}")
        sample_id = os.path.basename(strip_suffix(json_path, JSON_SUFFIXES))
        if sample_id in excluded_sample_ids:
            return {"excluded": True, "sample_id": sample_id, "input_path": json_path}
        return {
            "excluded": False,
            "section": SAMPLES_WITHOUT_RFC1_CALL,
            "evaluation_method": EVAL_METHOD_UNAVAILABLE,
            "entry": {
                "SampleId": sample_id,
                "InputPath": json_path,
                "EvaluationMethod": EVAL_METHOD_UNAVAILABLE,
                "Reason": f"The file could not be read: {error}",
            },
        }
    if parsed["excluded"]:
        return {"excluded": True, "sample_id": parsed["sample_id"], "input_path": json_path}

    entry = {
        "SampleId": parsed["sample_id"],
        "Sex": parsed["sex"],
        "InputPath": json_path,
    }
    variant_record = parsed["variant_record"]
    if variant_record is None:
        reason = parsed["skipped_rfc1_reason"] or (
            f"No repeat record with RepeatUnit {STANDARD_RFC1_REPEAT_UNIT} at the standard RFC1 "
            f"reference region (not in input catalog, or skipped)"
        )
        entry["EvaluationMethod"] = EVAL_METHOD_UNAVAILABLE
        entry["Reason"] = reason
        return {
            "excluded": False,
            "section": SAMPLES_WITHOUT_RFC1_CALL,
            "evaluation_method": EVAL_METHOD_UNAVAILABLE,
            "entry": entry,
        }

    entry["LocusId"] = parsed["locus_id"]
    entry["ReferenceRegion"] = variant_record.get("ReferenceRegion")
    section, eval_method, call_fields = check_rfc1_record(
        parsed["locus_record"],
        variant_record,
        parsed["command_line"],
        thresholds,
        require_motif_composition=require_motif_composition,
    )
    entry.update(call_fields)
    return {
        "excluded": False,
        "section": section,
        "evaluation_method": eval_method,
        "entry": entry,
    }


def build_output(results, thresholds, require_motif_composition):
    """Assembles the output JSON dictionary from check_json results. Entries that share a SampleId (see main) are all
    kept, and InputPath orders them."""
    included_results = [r for r in results if not r["excluded"]]
    candidate_diagnoses = sorted(
        (r["entry"] for r in included_results if r["section"] == CANDIDATE_DIAGNOSES),
        key=lambda e: (bool(e.get("PathogenicLabelDependsOnAAAGG")), e["SampleId"], e["InputPath"]),
    )
    biallelic_uncertain = sorted(
        (r["entry"] for r in included_results if r["section"] == BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE),
        key=lambda e: (
            not bool(e.get("ContainsPathogenicMotif")), bool(e.get("PathogenicLabelDependsOnAAAGG")), e["SampleId"],
            e["InputPath"]),
    )
    carriers = sorted(
        (r["entry"] for r in included_results if r["section"] == CARRIERS),
        key=lambda e: (
            not bool(e.get("ContainsPathogenicMotif")), bool(e.get("PathogenicLabelDependsOnAAAGG")), e["SampleId"],
            e["InputPath"]),
    )
    without_complete_call = sorted(
        (r["entry"] for r in included_results if r["section"] == SAMPLES_WITHOUT_RFC1_CALL),
        key=lambda e: (e["SampleId"], e["InputPath"]),
    )
    # Samples with no reportable expansion; these can still have a short non-reference allele or an expanded
    # reference allele, so they are not all reference samples.
    num_without_reportable_expansion = sum(1 for r in included_results if r["section"] is None)
    eval_method_counts = dict(sorted(collections.Counter(r["evaluation_method"] for r in included_results).items()))

    return {
        "Description": __doc__.split("\n\n")[0].replace("\n", " "),
        "STRchiveRFC1Annotations": {
            "Source": STRCHIVE_SOURCE_URL,
            "LocusUrl": STRCHIVE_LOCUS_URL,
            "LocusId": "CANVAS_RFC1",
            "Gene": "RFC1",
            "Disease": "Cerebellar ataxia, neuropathy, and vestibular areflexia syndrome (CANVAS)",
            "Inheritance": "AR",
            "ReferenceOrientationMotifs": {
                "Reference": list(STRCHIVE_REFERENCE_MOTIFS),
                "Pathogenic": list(STRCHIVE_PATHOGENIC_MOTIFS),
                "Benign": list(STRCHIVE_BENIGN_MOTIFS),
                "UnknownSignificance": list(STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS),
            },
            "GeneOrientationMotifs": {
                "Pathogenic": list(STRCHIVE_PATHOGENIC_MOTIFS_GENE_ORIENTATION),
                "Benign": list(STRCHIVE_BENIGN_MOTIFS_GENE_ORIENTATION),
                "UnknownSignificance": list(STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS_GENE_ORIENTATION),
            },
            "SizeRanges": {
                "BenignMaxRepeatUnits": STRCHIVE_BENIGN_MAX_REPEAT_UNITS,
                "IntermediateRepeatUnitsRange": list(STRCHIVE_INTERMEDIATE_RANGE),
                "PathogenicMinRepeatUnits": STRCHIVE_PATHOGENIC_MIN_REPEAT_UNITS,
                "PathogenicMaxRepeatUnits": STRCHIVE_PATHOGENIC_MAX_REPEAT_UNITS,
                "AAAGGPathogenicMinRepeatUnits": AAAGG_PATHOGENIC_MIN_REPEAT_UNITS,
            },
            "ShortReadSizingNote": (
                "Short-read WGS cannot distinguish intermediate expansions (11-200 units) from full pathogenic "
                "expansions (>=400 units; >=600 for AAAGG). Orthogonal confirmation (RP-PCR, Southern blot, long-read "
                "sequencing, or optical genome mapping) is required for candidate diagnoses."
            ),
        },
        "Thresholds": {
            **thresholds,
            "require_motif_composition": require_motif_composition,
        },
        "Summary": {
            "NumSamplesChecked": len(included_results),
            "NumSamplesExcluded": len(results) - len(included_results),
            "NumCandidateDiagnoses": len(candidate_diagnoses),
            "NumCandidateDiagnosesExcludingAAAGGDependent": sum(
                1 for e in candidate_diagnoses if not e.get("PathogenicLabelDependsOnAAAGG")
            ),
            "NumBiallelicExpansionsOfUncertainSignificance": len(biallelic_uncertain),
            "NumBiallelicExpansionsOfUncertainSignificanceWithPathogenicMotif": sum(
                1 for e in biallelic_uncertain if e.get("ContainsPathogenicMotif")
            ),
            "NumCarriers": len(carriers),
            "NumCarriersWithPathogenicMotif": sum(1 for e in carriers if e.get("ContainsPathogenicMotif")),
            "NumCarriersWithPathogenicMotifExcludingAAAGGDependent": sum(
                1 for e in carriers if e.get("ContainsPathogenicMotif") and not e.get("PathogenicLabelDependsOnAAAGG")
            ),
            "NumCarriersWithUncertainSignificanceMotif": sum(
                1 for e in carriers if not e.get("ContainsPathogenicMotif")
            ),
            "NumSamplesWithoutReportableExpansion": num_without_reportable_expansion,
            "NumSamplesWithoutRFC1Call": len(without_complete_call),
            "EvaluationMethodCounts": eval_method_counts,
        },
        CANDIDATE_DIAGNOSES: candidate_diagnoses,
        BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE: biallelic_uncertain,
        CARRIERS: carriers,
        SAMPLES_WITHOUT_RFC1_CALL: without_complete_call,
    }


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "-o", "--output-path",
        help="Output JSON file (local path). Default: RFC1_pathogenic_expansions.<N>_samples.json in the current "
             "directory, where N is the number of inputs",
    )
    parser.add_argument(
        "-t", "--threads", type=int, default=1,
        help="Number of worker processes reading input JSONs (default: %(default)s)",
    )
    parser.add_argument(
        "--input-paths-file",
        help="File listing additional ExpansionHunter JSON paths, one per line (local or gs:// paths)",
    )
    parser.add_argument(
        "--samples-to-exclude",
        help="Optional TSV with a SampleId column (or file with one SampleId per line) listing samples to skip. Every "
             "input JSON with a listed SampleId is skipped",
    )
    parser.add_argument(
        "--show-progress-bar", action="store_true",
        help="Show a progress bar as input JSON files are processed",
    )
    parser.add_argument(
        "--require-motif-composition", action="store_true",
        help="Do not fall back to RFC1MotifAnalysis / ConsensusSequences when MotifComposition is absent (outside "
             "--output-motif-composition loci-with-non-ref-motifs mode)",
    )
    parser.add_argument(
        "--min-expanded-allele-size", type=int,
        help="Minimum allele size in repeat units that counts as expanded (default: ReadLength // 5)",
    )
    parser.add_argument(
        "--max-spanning-reads-for-biallelic-expansion", type=int,
        default=DEFAULT_THRESHOLDS["max_spanning_reads_for_biallelic_expansion"],
        help="If one allele is expanded and total spanning reads are at most this value (without strong short-allele "
             "reference support), both alleles count as expanded (default: %(default)s)",
    )
    parser.add_argument(
        "--min-non-ref-reads", type=int,
        default=DEFAULT_THRESHOLDS["min_non_ref_reads"],
        help="Minimum distinct reads supporting a non-reference motif for it to count as well-supported "
             "(default: %(default)s, matching call_non_ref_motifs.py)",
    )
    parser.add_argument(
        "--min-non-ref-units-per-coverage", type=float,
        default=DEFAULT_THRESHOLDS["min_non_ref_units_per_coverage"],
        help="Minimum non-reference repeat unit count divided by locus coverage. Calls whose non-reference motifs are "
             "under --min-motif-share of the motif counts need at least this many non-reference units per unit of "
             "coverage; predominantly non-reference calls below it get a low-depth warning (default: %(default)s)",
    )
    parser.add_argument(
        "--min-non-ref-tandem-pairs", type=int,
        default=DEFAULT_THRESHOLDS["min_non_ref_tandem_pairs"],
        help="Minimum consecutive non-reference motif pairs in MotifPairs, filtering out isolated 1-unit point "
             "interruptions (default: %(default)s)",
    )
    parser.add_argument(
        "--min-non-ref-share-for-carrier", type=float,
        default=DEFAULT_THRESHOLDS["min_non_ref_share_for_carrier"],
        help="Minimum share of motif counts on the expanded allele (or locus when both alleles are expanded) that "
             "must be non-reference for a carrier call (default: %(default)s)",
    )
    parser.add_argument(
        "--min-non-aarrg-units-per-coverage-for-rescue", type=float,
        default=DEFAULT_THRESHOLDS["min_non_aarrg_units_per_coverage_for_rescue"],
        help="Minimum non-AARRG motif units divided by coverage to rescue an expansion when ExpansionHunter's genotype "
             "is short, e.g. for ACAGG or CAGGG (default: %(default)s)",
    )
    parser.add_argument(
        "--min-short-genotype-general-rescue-units-per-coverage", type=float,
        default=DEFAULT_THRESHOLDS["min_short_genotype_general_rescue_units_per_coverage"],
        help="Minimum non-reference motif units divided by coverage (together with long mean units/read) to rescue an "
             "under-sized AARRG-matching expansion when genotype is short (default: %(default)s)",
    )
    parser.add_argument(
        "--min-motif-share", type=float,
        default=DEFAULT_THRESHOLDS["min_motif_share"],
        help="Minimum share of motif counts. When both alleles are expanded, it is the share of all locus motif counts "
             "that pathogenic motifs need for a candidate diagnosis, and that non-reference motifs need for a biallelic "
             "uncertain expansion. For a carrier's expanded allele, it is the share of that allele's non-reference "
             "motif counts (reference AAAAG units are not counted) that pathogenic motifs need for a purely "
             "pathogenic label, so an allele whose units are mostly AAAAG can still be labeled pathogenic "
             "(default: %(default)s)",
    )
    parser.add_argument(
        "--min-secondary-motif-share", type=float,
        default=DEFAULT_THRESHOLDS["min_secondary_motif_share"],
        help="Minimum share of motif counts for a secondary pathogenic motif in a mixed or compound heterozygous "
             "expansion (default: %(default)s)",
    )
    parser.add_argument(
        "--max-mixed-motif-pair-fraction", type=float,
        default=DEFAULT_THRESHOLDS["max_mixed_motif_pair_fraction"],
        help="Maximum fraction of adjacent motif pairs involving non-reference motifs that transition to/from the "
             "reference motif for the non-reference stretch to be inferred as a separate allele (default: %(default)s)",
    )
    parser.add_argument(
        "input_paths", nargs="*",
        help="ExpansionHunter output JSON files (.json, .json.gz, .json.bgz), local or gs:// paths",
    )

    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    if args.min_expanded_allele_size is not None and args.min_expanded_allele_size < 1:
        parser.error("--min-expanded-allele-size must be at least 1")
    if args.min_non_ref_reads < 1:
        parser.error("--min-non-ref-reads must be at least 1")
    if not (0.0 < args.min_motif_share <= 1.0):
        parser.error("--min-motif-share must be in (0, 1]")
    if not (0.0 <= args.min_secondary_motif_share <= args.min_motif_share):
        parser.error("--min-secondary-motif-share must be in [0, --min-motif-share]")
    if not (0.0 <= args.min_non_ref_share_for_carrier <= 1.0):
        parser.error("--min-non-ref-share-for-carrier must be in [0, 1]")
    if not (0.0 <= args.max_mixed_motif_pair_fraction <= 1.0):
        parser.error("--max-mixed-motif-pair-fraction must be in [0, 1]")

    args.input_paths = read_input_paths(parser, args.input_paths, args.input_paths_file, JSON_SUFFIXES)
    if args.output_path:
        if is_gcs_path(args.output_path):
            parser.error("--output-path must be a local path; copy the output to Google Cloud Storage afterwards")
        output_dir = os.path.dirname(os.path.abspath(args.output_path))
        if not os.path.isdir(output_dir):
            parser.error(f"The output folder {output_dir} doesn't exist")
        if output_would_overwrite_an_input(args.output_path, args.input_paths):
            parser.error(f"--output-path {args.output_path} would overwrite an input file")
    return args


def main(argv=None):
    set_up_command_line_run()
    args = parse_args(argv)
    thresholds = {name: getattr(args, name) for name in DEFAULT_THRESHOLDS}
    excluded_sample_ids = (
        read_ids_to_exclude(args.samples_to_exclude, "SampleId") if args.samples_to_exclude else frozenset()
    )
    output_path = args.output_path or f"RFC1_pathogenic_expansions.{len(args.input_paths)}_samples.json"
    if output_would_overwrite_an_input(output_path, args.input_paths):
        raise ValueError(f"Output path {output_path} would overwrite an input file")

    print(f"Checking the RFC1 locus in {format_count_with_noun(len(args.input_paths), 'ExpansionHunter JSON file')}")
    tasks = [
        (path, thresholds, args.require_motif_composition, excluded_sample_ids)
        for path in args.input_paths
    ]
    results = map_in_worker_processes(
        check_json, tasks, min(args.threads, len(args.input_paths)), args.show_progress_bar, "JSONs"
    )
    sample_id_counts = collections.Counter(r["entry"]["SampleId"] for r in results if not r["excluded"])
    sample_ids_of_more_than_one_input = sorted(sid for sid, count in sample_id_counts.items() if count > 1)
    if sample_ids_of_more_than_one_input:
        print(
            f"WARNING: {len(sample_ids_of_more_than_one_input):,d} SampleId(s) are in more than one input JSON, so "
            f"tell their entries apart by InputPath: {', '.join(sample_ids_of_more_than_one_input)}"
        )
    output = build_output(results, thresholds, args.require_motif_composition)
    with open(output_path, "wt") as f:
        json.dump(output, f, indent=2)
        f.write("\n")

    summary = output["Summary"]
    print(
        f"{CANDIDATE_DIAGNOSES}: {format_count_with_noun(summary['NumCandidateDiagnoses'], 'sample')} "
        f"({summary['NumCandidateDiagnosesExcludingAAAGGDependent']} excluding AAAGG-dependent)"
    )
    print(
        f"{BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE}: "
        f"{format_count_with_noun(summary['NumBiallelicExpansionsOfUncertainSignificance'], 'sample')} "
        f"({summary['NumBiallelicExpansionsOfUncertainSignificanceWithPathogenicMotif']} containing pathogenic motif)"
    )
    print(
        f"{CARRIERS}: {format_count_with_noun(summary['NumCarriers'], 'sample')} "
        f"({summary['NumCarriersWithPathogenicMotif']} pathogenic "
        f"[{summary['NumCarriersWithPathogenicMotifExcludingAAAGGDependent']} excluding AAAGG-dependent], "
        f"{summary['NumCarriersWithUncertainSignificanceMotif']} uncertain significance)"
    )
    print(
        f"Samples without a reportable expansion: "
        f"{format_count_with_noun(summary['NumSamplesWithoutReportableExpansion'], 'sample')}"
    )
    print(
        f"{SAMPLES_WITHOUT_RFC1_CALL}: "
        f"{format_count_with_noun(summary['NumSamplesWithoutRFC1Call'], 'sample')}"
    )
    print(f"Wrote {output_path}")


if __name__ == "__main__":
    main()
