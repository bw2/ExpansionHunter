"""Estimates the longest pure segment (LPS) of each motif in each allele, from ExpansionHunter output JSONs.

A pure segment of a motif is a run of consecutive repeat units that all equal the motif exactly, so a single-base
difference (such as a CAA unit inside a CAG stretch) ends the segment. The estimate combines two of ExpansionHunter's
outputs for each repeat:

    ConsensusSequences    each allele's sequence, from a per-position vote of the reads placed on that allele. It shows
                          where interruptions are, but its positions are only reliable within a read length of the
                          flanks, where reads that reach into the flank fix where they sit. Further in, positions come
                          from in-repeat reads, whose placement along the allele is arbitrary, so an interruption there
                          would not line up across reads and would be outvoted.
    MotifComposition      the motifs seen in the reads, per allele when ExpansionHunter writes allele groups (Allele1
                          and Allele2: when the two alleles differ by at least 2 repeat units and some read was
                          assigned to an allele), otherwise for the whole locus. They carry no positions, but they
                          cover the whole allele, including its middle.

For each allele and motif, the consensus is split into repeat units starting at each offset from 0 to the motif length
minus 1. The motif's LPS is taken from the offset that gives it the longest segment, and each end of its LPSRange is
the largest over the offsets. A base is trusted when it lies within ReadLength - 10 bp of one end of the allele or the
other, and is supported by at least --min-reads-supporting-each-consensus-base reads (the consensus gives each base's
support as a digit capped at 9). A unit is trusted when all of its bases are. Then:

    - The longest run of the motif among trusted units, with untrusted units breaking runs, is the lower end of the
      LPS's range (LPSRange). The longest run with every untrusted unit whose trusted bases agree with the motif
      counted as the motif is its upper end. When part of the allele is unseen (its middle is untrusted or, at a
      fast-path call, units are missing at an edge; see Limits), the upper end also allows for the allele being as
      long as the upper end of its GenotypeConfidenceInterval, by adding that many more untrusted units to the unseen
      part (the LPS itself uses the called size).
    - When the motif is the only motif in the allele's MotifComposition counts, the untrusted units are taken to be the
      motif, so the LPS is the longest run with them counted as the motif, at the called allele size. It is the upper
      end of the range when the range was not widened as above and, at a fast-path call with units missing at an
      edge, both placements of those units give the same run (otherwise the LPS is the shorter one; see Limits).
      This is what gives an LPS for alleles longer than a
      read, such as pure expansions. Trusted units of other motifs still end segments: the counts often miss the
      units at an allele's edges (such as the AGCCTG that starts the NOP56 repeat), which the consensus does show.
    - When the allele's counts hold a single motif and it is not this one, the untrusted units are taken to be that
      motif, so the upper end of this motif's range is its lower end.
    - Otherwise the LPS is the lower end: the longest segment the trusted units show.
    - When the allele's counts hold a motif (seen at least 10 times in at least 3 reads) that is not a repeat unit of
      its consensus in any frame (nor, when the counts are the whole locus's, of the other allele's consensus), the
      consensus misses part of the allele: it tends to show the motif purer than it is, and the allele can be longer
      than called. The lower end of every motif's LPSRange then drops to at most 1,
      and the upper end becomes the motif's share f of the counted units times the upper end U of the allele's
      GenotypeConfidenceInterval, plus 2 (no run is longer than the motif's units), but at least the LPS and at most U.
      The LPS is kept. On HG002 this happens mostly at full-genotyper calls of complex or read-length-capped alleles,
      and the counts, not the consensus, are right in about 98% of such cases.
    - At other full-genotyper calls, whose consensus can also be built for a wrongly sized allele or miss
      interruptions without the counts showing a motif it lacks, LPSRange also spans what the counts allow: with
      T = f x the called size and r = max(1, T x (1 - c)) runs of the motif, where c is the fraction of the motif pair
      counts starting with the motif that continue into another unit of it (1 when no counted pair starts with the
      motif), the lower end drops to at most T / r and
      the upper end rises to at least f x U. An allele whose own counts are empty uses the locus's counts.

The point estimate is never computed from the counts' numbers: on HG002, estimates such as f x the called size, or the
expected longest of r runs, were further from the truth than the consensus-based LPS, even at full-genotyper calls.

The counts' read types (spanning, flanking, in-repeat, and off-target in-repeat reads) cover the allele unevenly, so a
motif's share of the counts is only roughly its share of the allele. The counts' numbers therefore only decide how far
LPSRange may reach at the calls described above. Which motifs the counts hold also decides how untrusted units are
filled in, so it can change the LPS (when the counts hold only this motif, as described above).

Limits:
    - The consensus is only built for loci with a single repeat variant. The full genotyper's consensus also leaves out
      read bases inserted relative to the called allele's sequence (bases with no position on it), which hides an
      interruption made of such bases and joins the units on either side of it. (The optimized-streaming fast path's consensus keeps them.)
    - A homozygous call gets one consensus for both alleles, and the counts then come from the whole locus, so two
      equal-length alleles with different interruptions cannot be told apart. Both alleles get the same LPS, and
      their ranges differ only where their GenotypeConfidenceIntervals' upper ends do.
    - A consensus built for an over-called allele runs into the flank, which ends the last segment early.
    - The locus's FragmentLength is measured in base pairs, but the full genotyper uses that number as a cap in repeat
      units: it builds the consensus of an allele with more units than that as if the allele had exactly that many
      units. The units left out are added to the allele's untrusted middle. When both alleles of a call with two
      different sizes are that long, they are capped to the same size, so their reads cannot be told apart, and
      ExpansionHunter leaves out the consensus fields, so the repeat is skipped. (Older versions wrote one consensus for
      both, which this script does not use either.) A homozygous call's consensus is still used.
    - In optimized-streaming fast-path calls (QuickGenotype), the consensus is the observed spanning-read tract, whose
      length can differ from the genotype's by up to several repeat units. Its whole units are used as they are. When
      it is shorter than the allele, the missing units are insertions just outside the locus whose length is a
      multiple of the motif length (their sequence is not checked against the motif), which the fast path counts in a
      read's size but not in its tract, so they are added as untrusted units at the left edge or the right one: the
      lower end of LPSRange is the longest run the tract shows, the upper end the longest run with the missing units
      at either edge, and a filled-in LPS (when the counts show only the motif) the shorter of the two placements.
      For the upper end, the units by which the upper end of the allele's GenotypeConfidenceInterval exceeds its size
      are added to the untrusted middle when the tract's middle is untrusted, and otherwise at the edge with the
      missing units. Counts that
      show only the motif can still miss an interruption in those inserted bases, which then makes the filled-in LPS
      too long. Since the tract can also be longer than the allele, the LPS and the lower end of LPSRange are capped
      at the allele's size, and the upper end of LPSRange at the upper end of the allele's GenotypeConfidenceInterval.
    - Repeats without both ConsensusSequences and MotifComposition are skipped. Run ExpansionHunter with
      --output-motif-composition all-loci: loci-with-non-ref-motifs leaves out the loci whose reads show only
      reference motifs, such as pure alleles, and loci-with-known-motifs keeps only the loci whose catalog record has
      a KnownMotifs list.

Output: one JSON per input, named after it (<input name>.longest_pure_segments.json, plus .gz if the input is
compressed), in --output-dir:

    {"SampleId": "S1",
     "LocusResults": {
       "ATXN1": {"VariantId": "ATXN1", "ReferenceRegion": "chr6:16327633-16327723", "RepeatUnit": "TGC",
                 "Genotype": "27/27",
                 "LongestPureSegments": {
                   "TGC": {"LPS": "14/14", "LPSRange": "14-14/14-14", "UsesMotifCounts": "false/false"}}},
       ...}}

LPS is the longest pure segment's estimated length, and LPSRange the range of lengths the consensus and counts allow
(not a statistical confidence interval), written like ExpansionHunter's Genotype and GenotypeConfidenceInterval. Each
locus is written on one line. The per-allele values are separated by "/" in the order of the Genotype field (one value
for a one-allele call), with "." for an allele whose consensus could not be used. The LPS is also "." when the
allele has units but no trusted base, unless its counts hold a single motif (the LPSRange is still given); a 0-unit
allele's LPS is 0. Values
are in repeat units.
UsesMotifCounts is "true" for an allele whose LPS or LPSRange the MotifComposition counts changed from what the
consensus alone shows. A motif is listed when it is the main motif of one of the alleles (the most common one in the
allele's counts, or, when the allele has no counts, the one with the most trusted units), or when one of the alleles'
counts or trusted units contain it and its LPS is at least --min-lps-to-output-other-motifs. (On HG002, listing by the
upper end of LPSRange instead added 4% more values, of which only 14% truly had a segment that long.)
A motif is one of the locus's MotifComposition motifs, so a trusted unit that matches none of them gets no entry. A
repeat without any motif to list (for example, one whose consensus could not be used) is left out.
"""

import argparse
import collections
import fractions
import gzip
import json
import math
import os

import expansion_hunter_json_streaming_utils as streaming_utils

# A read needs this many bases of flank to fix its position on the allele, as for spanning reads in MotifComposition
# (kMotifCompositionMinFlankBases in ehunter/locus/MotifComposition.cpp)
MIN_FLANK_BASES_TO_POSITION_A_READ = 10

OUTPUT_SUFFIX = ".longest_pure_segments.json"

# An allele's consensus misses part of it when its MotifComposition counts hold a motif seen at least this many times
# in at least this many reads that is not a repeat unit of the consensus in any frame (see
# has_counted_motif_missing_from_consensus)
MIN_OCCURRENCES_OF_A_MOTIF_MISSING_FROM_CONSENSUS = 10
MIN_READS_WITH_A_MOTIF_MISSING_FROM_CONSENSUS = 3

# Marks an untrusted base (see mark_untrusted_bases and split_into_units)
UNTRUSTED_BASE = "."

LongestPureSegment = collections.namedtuple("LongestPureSegment", ["estimate", "lower_bound", "upper_bound",
                                                                   "uses_motif_counts"])

AlleleResult = collections.namedtuple("AlleleResult", ["segment_by_motif", "motifs_seen", "main_motif"])


def parse_motif_counts(motif_composition_counts):
    """Returns [(motif, occurrences)] in motif ID order (most common at the locus first) from one group of a
    MotifComposition record (the locus, Allele1 or Allele2), whose "Motifs" keys look like "1:CAG". A group without
    counts gives []."""
    id_motif_and_count = []
    for key, value in motif_composition_counts.get("Motifs", {}).items():
        motif_id, motif = key.split(":", 1)
        id_motif_and_count.append((int(motif_id), motif, value["count"]))
    return [(motif, count) for _, motif, count in sorted(id_motif_and_count)]


def mark_untrusted_bases(consensus, read_support, trusted_bases_from_each_end, min_reads_supporting_each_base):
    """Returns the consensus with UNTRUSTED_BASE in place of each untrusted base.

    Args:
        consensus (str): the allele's consensus sequence, with N where no read covers a position.
        read_support (str): per base, the number of reads that agree with the consensus base, as a digit capped at 9.
        trusted_bases_from_each_end (int): a base is trusted only if it lies within this many bases of one end of the
            consensus or the other.
        min_reads_supporting_each_base (int): a base is trusted only if it is not N and has at least this support.
    """
    untrusted_middle_start = trusted_bases_from_each_end
    untrusted_middle_end = len(consensus) - trusted_bases_from_each_end
    return "".join(
        base if base != "N" and int(support) >= min_reads_supporting_each_base
        and not untrusted_middle_start <= position < untrusted_middle_end else UNTRUSTED_BASE
        for position, (base, support) in enumerate(zip(consensus, read_support)))


def split_into_units(trusted_or_untrusted_bases, offset, motif_size):
    """Cuts a consensus marked by mark_untrusted_bases into whole motif-sized units starting at offset (a partial unit
    at either end is dropped).

    Returns:
        list: each unit's sequence when all its bases are trusted, None when none is, and otherwise the sequence with
            UNTRUSTED_BASE in place of each untrusted base.
    """
    units = []
    for start in range(offset, len(trusted_or_untrusted_bases) - motif_size + 1, motif_size):
        unit = trusted_or_untrusted_bases[start:start + motif_size]
        units.append(None if unit == UNTRUSTED_BASE * motif_size else unit)
    return units


def is_untrusted_unit(unit):
    """True for a unit with any untrusted base (None, or a unit containing UNTRUSTED_BASE)."""
    return unit is None or UNTRUSTED_BASE in unit


def could_be_the_motif(unit, motif):
    """True if each trusted base of the unit equals the motif's base at that position (always for None)."""
    return unit is None or all(base in (UNTRUSTED_BASE, motif_base) for base, motif_base in zip(unit, motif))


def compute_longest_run(units, motif, count_untrusted_units_as_the_motif):
    """Returns the length of the longest run of units equal to the motif. Untrusted units either break runs or,
    when their trusted bases agree with the motif, count as the motif."""
    longest_run = current_run = 0
    for unit in units:
        if unit == motif or (count_untrusted_units_as_the_motif and could_be_the_motif(unit, motif)):
            current_run += 1
            longest_run = max(longest_run, current_run)
        else:
            current_run = 0
    return longest_run


def estimate_longest_pure_segment(possible_units, motif, motifs_in_counts, possible_units_for_the_upper_end=None):
    """Estimates the longest pure segment of the motif in one allele, in repeat units.

    Args:
        possible_units (list): the ways the allele's units may be laid out (each a list of consensus units as
            split_into_units gives them, with None also for unseen units). They differ only in where unseen
            units sit, so the observed units, and the lower end, are the same in each.
        motif (str): the motif.
        motifs_in_counts (list): the motifs in the allele's MotifComposition counts (empty if it has none).
        possible_units_for_the_upper_end (list): the layouts to compute the range's upper end from, when it
            should allow for an allele longer than the called one (layouts with extra untrusted units); None to use
            possible_units.

    Returns:
        tuple: (the estimate, the lower end of its range, the upper end). A filled-in estimate is the smallest over
            the layouts, and the upper end the largest.
    """
    lower_bound = compute_longest_run(possible_units[0], motif, count_untrusted_units_as_the_motif=False)
    filled_in_estimate = min(
        compute_longest_run(units, motif, count_untrusted_units_as_the_motif=True) for units in possible_units)
    upper_bound = max(
        compute_longest_run(units, motif, count_untrusted_units_as_the_motif=True)
        for units in possible_units_for_the_upper_end or possible_units)
    if motifs_in_counts == [motif]:
        return filled_in_estimate, lower_bound, upper_bound
    if len(motifs_in_counts) == 1:
        # The untrusted units are taken to be the one other motif in the counts
        return lower_bound, lower_bound, lower_bound
    return lower_bound, lower_bound, upper_bound


def iterate_alleles_with_a_consensus(variant_record, fragment_length):
    """Yields (indexes of the Genotype alleles it stands for, consensus, read support, MotifComposition group name,
    units left out of the consensus's middle, units missing at one of its edges) for each consensus the estimate can
    use. ExpansionHunter writes one consensus per allele, so a homozygous call repeats its consensus, and each allele
    gets the same values from it; JSONs from older versions have a single consensus for both alleles of a homozygous
    call, which gives the same values.

    A consensus is used when its length is the allele's size, when it comes from the optimized-streaming fast path
    (QuickGenotype), whose consensus is the observed spanning-read tract and can be longer or shorter than the allele
    by up to several repeat units, or when the allele is longer than fragment_length repeat units and the consensus has
    exactly fragment_length units, since ExpansionHunter caps the alleles it builds a consensus for at that many units.
    The units a capped consensus is short of the allele's size were left out of its middle. The units a fast-path
    consensus is short of are insertions just outside the locus whose length is a multiple of the motif length, which
    the fast path counts in a read's size but not in its tract, so they are missing at the left edge or the right one.

    Args:
        variant_record (dict): the repeat's ExpansionHunter record.
        fragment_length (int): the locus's FragmentLength (0 if unknown), measured in base pairs but used by
            ExpansionHunter, and so here, as a number of repeat units.
    """
    allele_sizes = streaming_utils.parse_genotype(variant_record.get("Genotype"))
    consensuses = variant_record.get("ConsensusSequences", [])
    read_supports = variant_record.get("ConsensusSequencesReadSupport", [])
    motif_size = len(variant_record["RepeatUnit"])
    if not allele_sizes or len(consensuses) != len(read_supports):
        return
    has_allele_groups = "Allele1" in variant_record.get("MotifComposition", {})
    if len(consensuses) == 1 and len(set(allele_sizes)) == 1:
        alleles_sizes_and_groups = [(tuple(range(len(allele_sizes))), allele_sizes[0], "Locus")]
    elif len(consensuses) == 2 and len(allele_sizes) == 2:
        alleles_sizes_and_groups = [
            ((index,), size, f"Allele{index + 1}" if has_allele_groups else "Locus")
            for index, size in enumerate(allele_sizes)]
    else:
        return
    is_quick_genotype = bool(variant_record.get("QuickGenotype"))
    for (alleles, size, group), consensus, read_support in zip(alleles_sizes_and_groups, consensuses, read_supports):
        if len(read_support) != len(consensus):
            continue
        if is_quick_genotype:
            yield alleles, consensus, read_support, group, 0, max(0, size - len(consensus) // motif_size)
        elif len(consensus) == size * motif_size:
            yield alleles, consensus, read_support, group, 0, 0
        elif 0 < fragment_length < size and len(consensus) == fragment_length * motif_size:
            yield alleles, consensus, read_support, group, size - fragment_length, 0


def compute_allele_result(consensus, read_support, motif_counts, locus_motifs, motif_size, trusted_bases_from_each_end,
                          min_reads_supporting_each_consensus_base, units_left_out_of_the_middle,
                          units_missing_at_an_edge, extra_units_for_the_upper_end,
                          fast_path_allele_size_and_confidence_interval_upper_end=None):
    """Scores every locus motif in one allele's consensus.

    Each motif is scored in every frame (unit start offset), so that a motif whose units sit in a different frame from
    the allele's other motifs is still found: its LPS, and each end of its range, is the largest over the frames, and
    it uses the motif counts when that result differs from the one without them. Units left out of the middle are
    added there as untrusted units. Units missing at an edge are added at the left edge in one layout of the allele
    and at the right edge in another (see estimate_longest_pure_segment). When part of the allele is unseen (units
    are missing, or a base in the motif-length window at the center of the consensus is untrusted, decided once for
    all frames), extra_units_for_the_upper_end more untrusted units are added to those unseen units for the upper end
    of each range, to allow for an allele longer than the called one. For the upper end, the unseen units in the
    middle are tried at each position in the untrusted run around the center, since a partly trusted unit there can
    rule out the motif on one side of the midpoint but not the other.

    A fast-path consensus is the observed spanning-read tract, which can be longer than the called allele, so for a
    fast-path call (fast_path_allele_size_and_confidence_interval_upper_end given) each LPS and lower end is capped at
    the allele's size and each upper end at the upper end of its GenotypeConfidenceInterval, before comparing the
    result with the one without counts.

    Returns:
        AlleleResult: {motif: LongestPureSegment} for every locus motif, the motifs the allele's counts or trusted
            units contain, and the allele's main motif (the most common one in its counts, or, when it has no counts,
            the one with the most trusted units; None if it shows no locus motif at all).
    """
    motifs_in_counts = [motif for motif, _ in motif_counts]

    def lay_out(units, unseen_units_in_the_middle, unseen_units_at_an_edge, position_in_the_middle):
        units = units[:position_in_the_middle] + [None] * unseen_units_in_the_middle + units[position_in_the_middle:]
        if not unseen_units_at_an_edge:
            return [units]
        return [[None] * unseen_units_at_an_edge + units, units + [None] * unseen_units_at_an_edge]

    def find_positions_for_unseen_units_in_the_middle(units):
        """Returns the positions (indexes between units) where unseen units added to the middle can sit and give
        different runs: the center, and, within the run of untrusted units around it, that run's two ends and each side
        of a unit with some trusted bases (anywhere inside a stretch of wholly untrusted units gives the same runs)."""
        middle = start = end = len(units) // 2
        while start > 0 and is_untrusted_unit(units[start - 1]):
            start -= 1
        while end < len(units) and is_untrusted_unit(units[end]):
            end += 1
        positions = {middle, start, end}
        for index in range(start, end):
            if units[index] is not None:
                positions.update((index, index + 1))
        return sorted(positions)

    trusted_or_untrusted_bases = mark_untrusted_bases(
        consensus, read_support, trusted_bases_from_each_end, min_reads_supporting_each_consensus_base)
    # An empty consensus with no units missing is a 0-unit allele, whose LPS of 0 is known
    every_unit_is_untrusted_or_unseen = (
        trusted_or_untrusted_bases == UNTRUSTED_BASE * len(trusted_or_untrusted_bases)
        and bool(consensus or units_missing_at_an_edge or units_left_out_of_the_middle))
    # Whether the allele's middle is unseen is a property of its bases, so it is decided once, from the motif-length
    # window at the center of the consensus, and not from each frame's own center unit
    center_start = max(0, (len(consensus) - motif_size) // 2)
    has_an_untrusted_middle = units_left_out_of_the_middle > 0 or (
        UNTRUSTED_BASE in trusted_or_untrusted_bases[center_start:center_start + motif_size])
    if has_an_untrusted_middle:
        extra_units_in_the_middle, extra_units_at_an_edge = extra_units_for_the_upper_end, 0
    elif units_missing_at_an_edge:
        extra_units_in_the_middle, extra_units_at_an_edge = 0, extra_units_for_the_upper_end
    else:
        extra_units_in_the_middle = extra_units_at_an_edge = 0
    unseen_units_in_the_middle_for_the_upper_end = units_left_out_of_the_middle + extra_units_in_the_middle

    observed_units_in_each_frame = []
    layouts_in_each_frame = []
    for offset in range(motif_size):
        units = split_into_units(trusted_or_untrusted_bases, offset, motif_size)
        observed_units_in_each_frame.append(units)
        middle = len(units) // 2
        # For the upper end, unseen units in the middle can sit anywhere in the untrusted run around the center
        positions_for_the_upper_end = (
            find_positions_for_unseen_units_in_the_middle(units) if unseen_units_in_the_middle_for_the_upper_end
            else [middle])
        layouts_in_each_frame.append((
            lay_out(units, units_left_out_of_the_middle, units_missing_at_an_edge, middle),
            [layout for position in positions_for_the_upper_end
             for layout in lay_out(units, unseen_units_in_the_middle_for_the_upper_end,
                                   units_missing_at_an_edge + extra_units_at_an_edge, position)]))

    def score_in_every_frame(motif, motifs_in_counts_to_use):
        """Returns (LPS, lower end, upper end), each the largest over the frames."""
        return tuple(max(values) for values in zip(*(
            estimate_longest_pure_segment(possible_units, motif, motifs_in_counts_to_use, possible_units_for_upper_end)
            for possible_units, possible_units_for_upper_end in layouts_in_each_frame)))

    segment_by_motif = {}
    for motif in locus_motifs:
        segment = score_in_every_frame(motif, motifs_in_counts)
        segment_without_counts = score_in_every_frame(motif, [])
        if fast_path_allele_size_and_confidence_interval_upper_end:
            segment = cap_segment(segment, *fast_path_allele_size_and_confidence_interval_upper_end)
            segment_without_counts = cap_segment(
                segment_without_counts, *fast_path_allele_size_and_confidence_interval_upper_end)
        uses_motif_counts = segment != segment_without_counts
        if every_unit_is_untrusted_or_unseen and len(motifs_in_counts) != 1:
            # With no trusted base, the LPS would be the lower end, 0, which would read as "no pure segment"; it is
            # only known when the counts hold a single motif, which fills in every unit (as this motif or another)
            segment = (None,) + segment[1:]
        segment_by_motif[motif] = LongestPureSegment(*segment, uses_motif_counts)
    motifs_seen = [
        motif for motif in locus_motifs
        if motif in motifs_in_counts or any(motif in units for units in observed_units_in_each_frame)]
    if motif_counts:
        main_motif = max(motif_counts, key=lambda motif_and_count: motif_and_count[1])[0]
    elif motifs_seen:
        main_motif = max(motifs_seen,
                         key=lambda motif: max(units.count(motif) for units in observed_units_in_each_frame))
    else:
        main_motif = None
    return AlleleResult(segment_by_motif, motifs_seen, main_motif)


def parse_confidence_interval_upper_ends(variant_record):
    """Returns the upper end of each allele's GenotypeConfidenceInterval ("16-18/21-21" gives [18, 21]), falling back
    to the allele's size from Genotype when the record has no interval."""
    allele_sizes = streaming_utils.parse_genotype(variant_record["Genotype"])
    confidence_interval = variant_record.get("GenotypeConfidenceInterval")
    if not confidence_interval:
        return allele_sizes
    return [int(allele_interval.split("-")[1]) for allele_interval in confidence_interval.split("/")]


def select_motif_counts_and_the_consensuses_they_cover(variant_record, group, consensus):
    """Returns (the MotifComposition counts for a consensus that iterate_alleles_with_a_consensus gave with this group
    name, the consensuses those counts cover): an allele group's counts cover only its own allele's consensus, and the
    whole locus's counts cover all of the call's consensuses."""
    if group == "Locus":
        return variant_record["MotifComposition"], variant_record["ConsensusSequences"]
    return variant_record["MotifComposition"][group], [consensus]


def has_counted_motif_missing_from_consensus(
        motif_composition_counts, consensuses, min_occurrences=MIN_OCCURRENCES_OF_A_MOTIF_MISSING_FROM_CONSENSUS,
        min_reads=MIN_READS_WITH_A_MOTIF_MISSING_FROM_CONSENSUS):
    """True if the MotifComposition counts hold a motif seen at least min_occurrences times in at least min_reads reads
    that none of the consensuses the counts cover contains (in any frame): a consensus then misses part of its allele.
    Counts pooled over both alleles of a call are checked against both consensuses, since a motif of one allele is not
    expected in the other's."""
    return any(
        value["count"] >= min_occurrences and value["reads"] >= min_reads
        and all(key.split(":", 1)[1] not in consensus for consensus in consensuses)
        for key, value in motif_composition_counts.get("Motifs", {}).items())


def compute_motif_share_and_continuation(motif_composition_counts, motif):
    """Returns (the motif's share of the counted repeat units, the fraction of its units followed by another unit of it
    among those followed by any counted unit; 1 when none is) from one group of a MotifComposition record, as exact
    Fractions so that a bound computed from them is not rounded down to the wrong integer."""
    count_by_motif = {}
    motif_by_id = {}
    for key, value in motif_composition_counts.get("Motifs", {}).items():
        motif_id, name = key.split(":", 1)
        count_by_motif[name] = value["count"]
        motif_by_id[motif_id] = name
    total_count = sum(count_by_motif.values())
    share = fractions.Fraction(count_by_motif.get(motif, 0), total_count) if total_count else fractions.Fraction(0)
    pairs_into_the_same_motif = pairs_into_other_motifs = 0
    for key, value in motif_composition_counts.get("MotifPairs", {}).items():
        first_id, second_id = key[1:-1].split("][")
        if motif_by_id.get(first_id) != motif:
            continue
        if motif_by_id.get(second_id) == motif:
            pairs_into_the_same_motif += value["count"]
        else:
            pairs_into_other_motifs += value["count"]
    pairs = pairs_into_the_same_motif + pairs_into_other_motifs
    return share, (fractions.Fraction(pairs_into_the_same_motif, pairs) if pairs else fractions.Fraction(1))


def adjust_segment_for_an_incomplete_consensus(segment, motif_share, confidence_interval_upper_end):
    """Adjusts a LongestPureSegment's range for an allele whose consensus misses part of it: the consensus then tends to
    show the motif purer than it is, and the allele can be longer than called. The lower end drops to at most 1, and the
    upper end is replaced (so it can also go down) by the motif's share of the counted units times the upper end of the
    allele's GenotypeConfidenceInterval, plus 2 (a run cannot be longer than the motif's units), but no less than the
    LPS (when it is known) and no more than that upper end of the interval."""
    lower_bound = min(segment.lower_bound, 1)
    upper_bound = min(math.ceil(motif_share * confidence_interval_upper_end) + 2, confidence_interval_upper_end)
    if segment.estimate is not None:
        upper_bound = max(segment.estimate, upper_bound)
    return LongestPureSegment(
        segment.estimate, lower_bound, upper_bound,
        segment.uses_motif_counts or (lower_bound, upper_bound) != (segment.lower_bound, segment.upper_bound))


def widen_segment_with_motif_counts(segment, motif_share, motif_continuation, allele_size, confidence_interval_upper_end):
    """Widens a full-genotyper LongestPureSegment's range by what the MotifComposition counts allow, since a
    full-genotyper consensus can miss interruptions and be built for a wrongly sized allele even when the counts show
    no motif it lacks. With T = the motif's share of the counted units times the called allele size, and
    r = max(1, T x (1 - the motif's continuation)) runs of it, the lower end drops to at most T / r (the average run
    length, rounded down) and the upper end rises to at least the motif's share times the upper end of the allele's
    GenotypeConfidenceInterval (rounded up)."""
    motif_units = motif_share * allele_size
    runs = max(1, motif_units * (1 - motif_continuation))
    lower_bound = min(segment.lower_bound, math.floor(motif_units / runs))
    upper_bound = max(segment.upper_bound, math.ceil(motif_share * confidence_interval_upper_end))
    return LongestPureSegment(
        segment.estimate, lower_bound, upper_bound,
        segment.uses_motif_counts or (lower_bound, upper_bound) != (segment.lower_bound, segment.upper_bound))


def cap_segment(segment, allele_size, confidence_interval_upper_end):
    """Caps an (LPS, lower end, upper end) tuple: the LPS and lower end at the allele's size, and the upper end at the
    upper end of the allele's confidence interval."""
    estimate, lower_bound, upper_bound = segment
    return min(estimate, allele_size), min(lower_bound, allele_size), min(upper_bound, confidence_interval_upper_end)


def format_per_allele(values):
    """Joins per-allele values with "/" (None, for an allele without a result, becomes ".")."""
    return "/".join("." if value is None else str(value) for value in values)


def compute_longest_pure_segments_for_repeat(locus_record, variant_record, min_reads_supporting_each_consensus_base,
                                             min_lps_for_other_motifs):
    """Returns {motif: {"LPS": .., "LPSRange": .., "UsesMotifCounts": ..}} for the motifs to list at one repeat (see
    the module docstring), or {} if there are none or the repeat lacks what the estimate needs (a genotype,
    ConsensusSequences, MotifComposition and ReadLength)."""
    motif_composition = variant_record.get("MotifComposition")
    read_length = locus_record.get("ReadLength")
    if not motif_composition or not variant_record.get("ConsensusSequences") or not read_length:
        return {}
    locus_motifs = [motif for motif, _ in parse_motif_counts(motif_composition)]
    motif_size = len(variant_record["RepeatUnit"])
    trusted_bases_from_each_end = int(read_length) - MIN_FLANK_BASES_TO_POSITION_A_READ
    fragment_length = int(locus_record.get("FragmentLength") or 0)

    allele_sizes = streaming_utils.parse_genotype(variant_record.get("Genotype")) or []
    allele_results = [None] * len(allele_sizes)
    confidence_interval_upper_ends = parse_confidence_interval_upper_ends(variant_record) if allele_sizes else []
    # A fast-path consensus is the observed spanning-read tract, which can be longer than the called allele, so each
    # allele's LPS and the lower end of its LPSRange are capped at the allele's size, and the upper end at the upper
    # end of the allele's GenotypeConfidenceInterval
    is_quick_genotype = bool(variant_record.get("QuickGenotype"))
    for alleles, consensus, read_support, group, units_left_out_of_the_middle, units_missing_at_an_edge in (
            iterate_alleles_with_a_consensus(variant_record, fragment_length)):
        counts_record, consensuses_the_counts_cover = select_motif_counts_and_the_consensuses_they_cover(
            variant_record, group, consensus)
        motif_counts = parse_motif_counts(counts_record)
        # The two alleles of a homozygous call share a consensus but can have different GenotypeConfidenceInterval upper ends
        for allele in alleles:
            result = compute_allele_result(
                consensus, read_support, motif_counts, locus_motifs, motif_size, trusted_bases_from_each_end,
                min_reads_supporting_each_consensus_base, units_left_out_of_the_middle, units_missing_at_an_edge,
                max(0, confidence_interval_upper_ends[allele] - allele_sizes[allele]),
                (allele_sizes[allele], confidence_interval_upper_ends[allele]) if is_quick_genotype else None)
            if has_counted_motif_missing_from_consensus(counts_record, consensuses_the_counts_cover):
                result = result._replace(segment_by_motif={
                    motif: adjust_segment_for_an_incomplete_consensus(
                        segment, compute_motif_share_and_continuation(counts_record, motif)[0],
                        confidence_interval_upper_ends[allele])
                    for motif, segment in result.segment_by_motif.items()})
            elif not is_quick_genotype:
                # An allele group without counts (no read was assigned to the allele) falls back to the locus's counts
                counts_for_widening = counts_record if counts_record.get("Motifs") else motif_composition
                result = result._replace(segment_by_motif={
                    motif: widen_segment_with_motif_counts(
                        segment, *compute_motif_share_and_continuation(counts_for_widening, motif),
                        allele_sizes[allele], confidence_interval_upper_ends[allele])
                    for motif, segment in result.segment_by_motif.items()})
            allele_results[allele] = result

    def is_listed(motif, result):
        # The count-based adjustments above change only LPSRange, so they don't affect listing. The fast-path cap can
        # lower the LPS, and listing uses the capped LPS.
        return motif == result.main_motif or (
            motif in result.motifs_seen and result.segment_by_motif[motif].estimate is not None
            and result.segment_by_motif[motif].estimate >= min_lps_for_other_motifs)

    longest_pure_segments = {}
    for motif in locus_motifs:
        if not any(result is not None and is_listed(motif, result) for result in allele_results):
            continue
        segments = [None if result is None else result.segment_by_motif[motif] for result in allele_results]
        longest_pure_segments[motif] = {
            "LPS": format_per_allele([None if segment is None else segment.estimate for segment in segments]),
            "LPSRange": format_per_allele(
                [None if segment is None else f"{segment.lower_bound}-{segment.upper_bound}" for segment in segments]),
            "UsesMotifCounts": format_per_allele(
                [None if segment is None else str(segment.uses_motif_counts).lower() for segment in segments]),
        }
    return longest_pure_segments


def get_output_path(input_path, output_dir):
    """Returns <output_dir>/<input name without its .json suffix>.longest_pure_segments.json, plus .gz if the input
    is compressed."""
    name = streaming_utils.strip_suffix(os.path.basename(input_path), streaming_utils.JSON_SUFFIXES)
    compressed_suffix = ".gz" if input_path.endswith((".gz", ".bgz")) else ""
    return os.path.join(output_dir, name + OUTPUT_SUFFIX + compressed_suffix)


def write_longest_pure_segments_json(input_path, output_path, min_reads_supporting_each_consensus_base,
                                     min_lps_for_other_motifs):
    """Writes the output JSON for one ExpansionHunter JSON, one locus per line, streaming both files.

    Returns:
        tuple: (repeats read, repeats written).
    """
    sample_id = streaming_utils.read_expansion_hunter_json_header(input_path).sample_id
    open_output = gzip.open if output_path.endswith(".gz") else open
    repeats_read = repeats_written = 0
    with open_output(output_path, "wt") as output_file:
        output_file.write(f'{{"SampleId": {json.dumps(sample_id)},\n "LocusResults": {{')
        for locus_id, variant_id, locus_record, variant_record in streaming_utils.iterate_repeat_records_of_json(
                input_path, run_info_comes_after_the_loci=False, handle_run_info_after_the_loci=None):
            repeats_read += 1
            longest_pure_segments = compute_longest_pure_segments_for_repeat(
                locus_record, variant_record, min_reads_supporting_each_consensus_base,
                min_lps_for_other_motifs)
            if not longest_pure_segments:
                continue
            record = {
                "VariantId": variant_id,
                "ReferenceRegion": variant_record.get("ReferenceRegion", ""),
                "RepeatUnit": variant_record["RepeatUnit"],
                "Genotype": variant_record["Genotype"],
                "LongestPureSegments": longest_pure_segments,
            }
            output_file.write(("\n  " if repeats_written == 0 else ",\n  ") + f"{json.dumps(locus_id)}: {json.dumps(record)}")
            repeats_written += 1
        output_file.write("\n }\n}\n")
    return repeats_read, repeats_written


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output-dir", default=".", help="Local directory for the output JSONs (default: the current "
                        "one). To put them in Google Cloud Storage, copy them there afterwards.")
    parser.add_argument("--min-reads-supporting-each-consensus-base", type=int, default=2,
                        help="A consensus unit is trusted only if each of its bases is supported by at least this "
                             "many reads (1 to 9, since ExpansionHunter caps the support it reports at 9).")
    parser.add_argument("--min-lps-to-output-other-motifs", type=int, default=3,
                        help="List a motif that is no allele's main motif (the most common one in the allele's counts, "
                             "or in its trusted consensus when it has no counts) only if, in an allele whose counts or "
                             "trusted units contain it, its LPS is at least this many repeat units.")
    parser.add_argument("input_paths", nargs="+",
                        help="ExpansionHunter output JSONs (.json, .json.gz, .json.bgz), local or gs:// paths.")
    args = parser.parse_args(argv)
    if not 1 <= args.min_reads_supporting_each_consensus_base <= 9:
        parser.error("--min-reads-supporting-each-consensus-base must be between 1 and 9")
    if streaming_utils.is_gcs_path(args.output_dir):
        parser.error("--output-dir must be a local directory; copy the output files to Google Cloud Storage afterwards")
    output_paths = [get_output_path(input_path, args.output_dir) for input_path in args.input_paths]
    if len(set(output_paths)) != len(output_paths):
        parser.error("two inputs have the same file name, so their outputs would overwrite each other")
    return args


def main(argv=None):
    args = parse_args(argv)
    os.makedirs(args.output_dir, exist_ok=True)
    for input_path in args.input_paths:
        output_path = get_output_path(input_path, args.output_dir)
        repeats_read, repeats_written = write_longest_pure_segments_json(
            input_path, output_path, args.min_reads_supporting_each_consensus_base,
            args.min_lps_to_output_other_motifs)
        print(f"Read {streaming_utils.format_count_with_noun(repeats_read, 'repeat')} from {input_path}. Wrote "
              f"{streaming_utils.format_count_with_noun(repeats_written, 'repeat')} to {output_path}")


if __name__ == "__main__":
    main()
