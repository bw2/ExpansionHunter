import contextlib
from fractions import Fraction
import gzip
import io
import json
import os
import tempfile
import unittest

import estimate_longest_pure_segment_per_motif_from_EH_json as m


def motif_composition_counts(count_by_motif_id_and_motif):
    """Returns a MotifComposition group ({"Motifs": ..., "MotifPairs": {}}) from {"1:CAG": count}."""
    return {
        "Motifs": {key: {"count": count, "reads": 1} for key, count in count_by_motif_id_and_motif.items()},
        "MotifPairs": {},
    }


def variant_record(genotype, consensuses, motif_composition, motif="CAG"):
    """Returns an ExpansionHunter repeat record with a consensus (support 9 at every base)."""
    return {
        "VariantId": "L1",
        "VariantType": "Repeat",
        "ReferenceRegion": "chr1:100-160",
        "RepeatUnit": motif,
        "Genotype": genotype,
        "ConsensusSequences": consensuses,
        "ConsensusSequencesReadSupport": ["9" * len(consensus) for consensus in consensuses],
        "MotifComposition": motif_composition,
    }


def lps_record(lps, lps_range, uses_motif_counts):
    return {"LPS": lps, "LPSRange": lps_range, "UsesMotifCounts": uses_motif_counts}


class SplitConsensusTests(unittest.TestCase):
    def test_parse_motif_counts_orders_by_motif_id(self):
        counts = {"Motifs": {"2:CAA": {"count": 5, "reads": 1}, "1:CAG": {"count": 50, "reads": 9}}}
        self.assertEqual(m.parse_motif_counts(counts), [("CAG", 50), ("CAA", 5)])
        self.assertEqual(m.parse_motif_counts({}), [])

    def test_units_far_from_both_ends_are_untrusted(self):
        consensus = "CAG" * 10
        bases = m.mark_untrusted_bases(
            consensus, "9" * len(consensus), trusted_bases_from_each_end=9, min_reads_supporting_each_base=2)
        self.assertEqual(m.split_into_units(bases, offset=0, motif_size=3), ["CAG"] * 3 + [None] * 4 + ["CAG"] * 3)

    def test_unit_whose_bases_are_each_near_one_end_or_the_other_is_trusted(self):
        # Bases 0-15 are near the left end and bases 14-29 near the right end, so the unit at 15-17 is trusted
        consensus = "CAG" * 10
        bases = m.mark_untrusted_bases(
            consensus, "9" * len(consensus), trusted_bases_from_each_end=16, min_reads_supporting_each_base=2)
        self.assertEqual(m.split_into_units(bases, offset=0, motif_size=3), ["CAG"] * 10)

    def test_bases_that_are_N_or_have_low_support_are_untrusted(self):
        bases = m.mark_untrusted_bases(
            "CAGCNGCAANNN", "999909919000", trusted_bases_from_each_end=100, min_reads_supporting_each_base=2)
        self.assertEqual(bases, "CAGC.GC.A...")
        self.assertEqual(m.split_into_units(bases, offset=0, motif_size=3), ["CAG", "C.G", "C.A", None])

    def test_untrusted_unit_counts_as_the_motif_only_where_its_trusted_bases_agree(self):
        # The second unit's last base is untrusted, but its supported A rules out GGCCCC
        units = ["GGCCCC", "GACCC.", "GGCC.C", "GGCCCC"]
        self.assertEqual(m.compute_longest_run(units, "GGCCCC", count_untrusted_units_as_the_motif=True), 2)

    def test_partial_units_are_dropped(self):
        self.assertEqual(m.split_into_units("GCAGCAGCA", offset=1, motif_size=3), ["CAG", "CAG"])


class EstimateLongestPureSegmentTests(unittest.TestCase):
    def test_compute_longest_run(self):
        units = ["CAG", "CAG", None, "CAG", "CAA", "CAG"]
        self.assertEqual(m.compute_longest_run(units, "CAG", count_untrusted_units_as_the_motif=False), 2)
        self.assertEqual(m.compute_longest_run(units, "CAG", count_untrusted_units_as_the_motif=True), 4)
        self.assertEqual(m.compute_longest_run(units, "CAA", count_untrusted_units_as_the_motif=False), 1)
        self.assertEqual(m.compute_longest_run([], "CAG", count_untrusted_units_as_the_motif=True), 0)

    def test_fully_trusted_allele_gives_an_exact_value(self):
        units = ["CAG"] * 10 + ["CAA"] + ["CAG"] * 14
        self.assertEqual(m.estimate_longest_pure_segment([units],"CAG", ["CAG", "CAA"]), (14, 14, 14))
        self.assertEqual(m.estimate_longest_pure_segment([units],"CAA", ["CAG", "CAA"]), (1, 1, 1))

    def test_untrusted_middle_is_filled_when_the_counts_have_only_the_motif(self):
        units = ["CAG"] * 5 + [None] * 20 + ["CAG"] * 5
        self.assertEqual(m.estimate_longest_pure_segment([units],"CAG", ["CAG"]), (30, 5, 30))

    def test_trusted_interruption_still_ends_a_segment_when_the_counts_have_only_the_motif(self):
        units = ["AGCCTG"] + ["GGCCTG"] * 4 + [None] * 20 + ["GGCCTG"] * 5
        self.assertEqual(m.estimate_longest_pure_segment([units],"GGCCTG", ["GGCCTG"]), (29, 5, 29))

    def test_untrusted_middle_is_ruled_out_when_the_counts_have_only_another_motif(self):
        units = ["AGCCTG"] + ["GGCCTG"] * 4 + [None] * 20 + ["GGCCTG"] * 5
        self.assertEqual(m.estimate_longest_pure_segment([units],"AGCCTG", ["GGCCTG"]), (1, 1, 1))

    def test_untrusted_middle_gives_a_range_when_the_counts_have_other_motifs(self):
        units = ["CAG"] * 5 + [None] * 20 + ["CAG"] * 3 + ["CAA"] + ["CAG"]
        self.assertEqual(m.estimate_longest_pure_segment([units],"CAG", ["CAG", "CAA"]), (5, 5, 28))

    def test_unseen_units_at_either_edge_give_the_shorter_filled_in_estimate_and_the_longer_upper_end(self):
        units = ["AGCCTG"] + ["GGCCTG"] * 3
        layouts = [[None] * 2 + units, units + [None] * 2]
        self.assertEqual(m.estimate_longest_pure_segment(layouts, "GGCCTG", ["GGCCTG"]), (3, 3, 5))
        self.assertEqual(m.estimate_longest_pure_segment(layouts, "GGCCTG", ["GGCCTG", "AGCCTG"]), (3, 3, 5))

    def test_motif_share_and_continuation_from_the_counts(self):
        counts = {"Motifs": {"1:CAG": {"count": 80, "reads": 9}, "2:CAA": {"count": 20, "reads": 5}},
                  "MotifPairs": {"[1][1]": {"count": 60, "reads": 9}, "[1][2]": {"count": 20, "reads": 5},
                                 "[2][1]": {"count": 20, "reads": 5}}}
        self.assertEqual(m.compute_motif_share_and_continuation(counts, "CAG"), (Fraction(4, 5), Fraction(3, 4)))
        self.assertEqual(m.compute_motif_share_and_continuation(counts, "CAA"), (Fraction(1, 5), Fraction(0)))
        self.assertEqual(m.compute_motif_share_and_continuation({}, "CAG"), (Fraction(0), Fraction(1)))

    def test_average_run_length_that_is_a_whole_number_is_not_rounded_down(self):
        # 576 of the 648 CAG units followed by a counted unit are followed by CAG, so CAG runs average 1 / (1 - 8/9) = 9
        # units; in floating point, 1 - 8/9 is slightly too large and the lower end came out as 8
        counts = {"Motifs": {"1:CAG": {"count": 719, "reads": 30}, "2:CAA": {"count": 73, "reads": 20}},
                  "MotifPairs": {"[1][1]": {"count": 576, "reads": 30}, "[1][2]": {"count": 72, "reads": 20}}}
        share, continuation = m.compute_motif_share_and_continuation(counts, "CAG")
        segment = m.LongestPureSegment(18, 18, 18, False)
        self.assertEqual(m.widen_segment_with_motif_counts(segment, share, continuation, 18, 18).lower_bound, 9)

    def test_pooled_counts_are_checked_against_both_consensuses(self):
        # The locus counts of a heterozygous call without allele groups pool both alleles, so CAA, seen only in allele
        # 2, does not make allele 1's pure consensus look incomplete
        counts = {"Motifs": {"1:CAG": {"count": 255, "reads": 30}, "2:CAA": {"count": 60, "reads": 15}}}
        pure_allele, interrupted_allele = "CAG" * 10, "CAG" * 7 + "CAA" * 4
        self.assertFalse(m.has_counted_motif_missing_from_consensus(counts, [pure_allele, interrupted_allele]))
        self.assertTrue(m.has_counted_motif_missing_from_consensus(counts, [pure_allele]))

    def test_widening_with_motif_counts(self):
        # 40 units, 80% CAG: 32 CAG units in 32 x (1 - 0.75) = 8 runs, so runs of 4 on average
        segment = m.LongestPureSegment(20, 20, 20, False)
        self.assertEqual(m.widen_segment_with_motif_counts(segment, 0.8, 0.75, 40, 45), (20, 4, 36, True))
        # A range that already spans what the counts allow is kept
        segment = m.LongestPureSegment(3, 2, 40, False)
        self.assertEqual(m.widen_segment_with_motif_counts(segment, 0.8, 0.75, 40, 45), (3, 2, 40, False))

    def test_range_adjustment_for_an_incomplete_consensus(self):
        # CAG is half the counted units of an allele of up to 30 units: up to 15 units, plus 2
        segment = m.LongestPureSegment(20, 20, 20, False)
        self.assertEqual(m.adjust_segment_for_an_incomplete_consensus(segment, 0.5, 30), (20, 1, 20, True))
        segment = m.LongestPureSegment(5, 5, 5, False)
        self.assertEqual(m.adjust_segment_for_an_incomplete_consensus(segment, 0.5, 30), (5, 1, 17, True))
        # Never past the interval's upper end
        self.assertEqual(m.adjust_segment_for_an_incomplete_consensus(segment, 1.0, 30), (5, 1, 30, True))

    def test_each_end_of_the_range_is_the_largest_over_the_frames(self):
        # Frame 0 shows 3 trusted AAG units, then a C that ends the run before 3 untrusted units. Frame 1 sees no AAG
        # unit but 4 untrusted units, so the upper end is 4 while the LPS and lower end stay at frame 0's 3
        consensus = "AAGAAGAAGC" + "N" * 12
        read_support = "9" * 10 + "0" * 12
        result = m.compute_allele_result(
            consensus, read_support, [("AAG", 10), ("CAG", 5)], ["AAG", "CAG"], 3, trusted_bases_from_each_end=100,
            min_reads_supporting_each_consensus_base=2, units_left_out_of_the_middle=0, units_missing_at_an_edge=0,
            extra_units_for_the_upper_end=0)
        self.assertEqual(result.segment_by_motif["AAG"], (3, 3, 4, False))

    def test_untrusted_unit_left_of_the_single_center_unit_does_not_widen_the_range(self):
        # Of 9 GAA units, only the 4th has an untrusted base; the 5th, the center, is trusted, so the range does not
        # allow for 6 more units up to the upper end of the GenotypeConfidenceInterval
        consensus = "GAA" * 9
        read_support = "2" * 11 + "1" + "2" * 15
        result = m.compute_allele_result(
            consensus, read_support, [("GAA", 10), ("GAG", 5)], ["GAA", "GAG"], 3, trusted_bases_from_each_end=100,
            min_reads_supporting_each_consensus_base=2, units_left_out_of_the_middle=0, units_missing_at_an_edge=0,
            extra_units_for_the_upper_end=6)
        self.assertEqual(result.segment_by_motif["GAA"], (5, 5, 9, False))
        # The untrusted base sits at the center of another frame's units, but whether the middle is unseen does not
        # depend on the frame, so GAG, which only the partly trusted GA. unit allows, gets no extra units either
        self.assertEqual(result.segment_by_motif["GAG"], (0, 0, 1, False))

    def test_extra_units_for_the_upper_end_go_where_they_give_the_longest_run(self):
        # Units: CAG CAG CAA CAA CAA ... CT. ... ... ... CAG CAG (... = untrusted). At the midpoint (before CT.), 5 extra
        # units join only 1 untrusted unit; after CT., which rules out CAG, they join 3 untrusted units and 2 CAG units
        units = ["CAG", "CAG", "CAA", "CAA", "CAA", "CAG", "CTG", "CAG", "CAG", "CAG", "CAG", "CAG"]
        support = ["999", "999", "999", "999", "999", "000", "991", "000", "000", "000", "999", "999"]
        result = m.compute_allele_result(
            "".join(units), "".join(support), [("CAG", 10), ("CAA", 5)], ["CAG", "CAA"], 3,
            trusted_bases_from_each_end=100, min_reads_supporting_each_consensus_base=2, units_left_out_of_the_middle=0,
            units_missing_at_an_edge=0, extra_units_for_the_upper_end=5)
        self.assertEqual(result.segment_by_motif["CAG"], (2, 2, 10, False))

    def test_allele_without_a_trusted_base_has_an_unknown_lps_unless_the_counts_fill_it_in(self):
        # Every base is supported by only 1 read, below the threshold of 2
        def score(motif_counts):
            return m.compute_allele_result(
                "CTG" * 17, "1" * 51, motif_counts, ["CTG", "TTG"], 3, trusted_bases_from_each_end=100,
                min_reads_supporting_each_consensus_base=2, units_left_out_of_the_middle=0, units_missing_at_an_edge=0,
                extra_units_for_the_upper_end=0).segment_by_motif["CTG"]
        self.assertEqual(score([("CTG", 136), ("TTG", 10)]), (None, 0, 17, False))
        self.assertEqual(score([("CTG", 136)]), (17, 0, 17, True))
        # Counts holding only another motif fill every unit in as that motif, so this motif's LPS is known to be 0
        self.assertEqual(score([("TTG", 136)]), (0, 0, 0, True))

    def test_zero_unit_allele_has_lps_0_but_an_empty_fast_path_tract_short_of_the_allele_does_not(self):
        def score(units_missing_at_an_edge):
            return m.compute_allele_result(
                "", "", [("CTG", 136), ("TTG", 10)], ["CTG", "TTG"], 3, trusted_bases_from_each_end=100,
                min_reads_supporting_each_consensus_base=2, units_left_out_of_the_middle=0,
                units_missing_at_an_edge=units_missing_at_an_edge, extra_units_for_the_upper_end=0).segment_by_motif["CTG"]
        self.assertEqual(score(0), (0, 0, 0, False))
        self.assertEqual(score(4).estimate, None)

    def test_untrusted_middle_gives_a_range_without_counts(self):
        units = ["CAG"] * 5 + [None] * 20 + ["CAG"] * 5
        self.assertEqual(m.estimate_longest_pure_segment([units],"CAG", []), (5, 5, 30))


class ComputeLongestPureSegmentsForRepeatTests(unittest.TestCase):
    LOCUS_RECORD = {"ReadLength": 40}  # trusted within 30 bp (10 units) of either end

    def lps(self, record, locus_record=None, min_lps_for_other_motifs=0):
        return m.compute_longest_pure_segments_for_repeat(
            locus_record or self.LOCUS_RECORD, record, 2, min_lps_for_other_motifs)

    def test_heterozygous_call_uses_each_alleles_counts(self):
        short_allele = "CAG" * 4 + "CAA" + "CAG" * 3
        long_allele = "CAG" * 40
        composition = motif_composition_counts({"1:CAG": 500, "2:CAA": 10})
        composition["Allele1"] = motif_composition_counts({"1:CAG": 50, "2:CAA": 10})
        composition["Allele2"] = motif_composition_counts({"1:CAG": 450})
        # A full-genotyper call: allele 1's ranges also reach what its counts allow (CAG is 5/6 of its units, so up to 7
        # of its 8 units; CAA up to 2)
        self.assertEqual(self.lps(variant_record("8/40", [short_allele, long_allele], composition)), {
            "CAG": lps_record("4/40", "4-7/10-40", "true/true"),
            "CAA": lps_record("1/0", "1-2/0-0", "true/true"),
        })

    def test_homozygous_call_gives_both_alleles_the_merged_consensus_values(self):
        consensus = "CAG" * 4 + "CAA" + "CAG" * 3
        composition = motif_composition_counts({"1:CAG": 70, "2:CAA": 10})
        # The counts allow a CAG run of up to 7 of the 8 units (7/8 of the counted units are CAG)
        self.assertEqual(self.lps(variant_record("8/8", [consensus], composition)), {
            "CAG": lps_record("4/4", "4-7/4-7", "true/true"),
            "CAA": lps_record("1/1", "1-1/1-1", "false/false"),
        })

    def test_homozygous_call_with_its_consensus_repeated_for_each_allele_gives_the_same_values(self):
        # ExpansionHunter now writes a homozygous call's consensus once per allele; older versions wrote it once
        consensus = "CAG" * 4 + "CAA" + "CAG" * 3
        composition = motif_composition_counts({"1:CAG": 70, "2:CAA": 10})
        self.assertEqual(self.lps(variant_record("8/8", [consensus, consensus], composition)),
                         self.lps(variant_record("8/8", [consensus], composition)))

    def test_heterozygous_fast_path_call_with_identical_consensuses_keeps_both_alleles(self):
        # A fast-path tract leaves out an insertion just outside the locus, so an 11/12 call can have two 11-unit tracts
        record = variant_record("11/12", ["GCC" * 11, "GCC" * 11], motif_composition_counts({"1:GCC": 230}),
                                motif="GCC")
        record["QuickGenotype"] = True
        self.assertEqual(set(self.lps(record)), {"GCC"})
        self.assertNotIn(".", self.lps(record)["GCC"]["LPS"])

    def test_hemizygous_call_has_one_value(self):
        self.assertEqual(self.lps(variant_record("6", ["CAG" * 6], motif_composition_counts({"1:CAG": 60}))),
                         {"CAG": lps_record("6", "6-6", "false")})

    def test_allele_without_assigned_reads_gets_consensus_only_values(self):
        composition = motif_composition_counts({"1:CAG": 500})
        composition["Allele1"] = {}
        composition["Allele2"] = motif_composition_counts({"1:CAG": 450})
        self.assertEqual(self.lps(variant_record("30/40", ["CAG" * 30, "CAG" * 40], composition)),
                         {"CAG": lps_record("10/40", "10-30/10-40", "false/true")})

    def test_heterozygous_call_without_allele_groups_uses_the_locus_counts(self):
        # Both alleles have an untrusted middle, which the locus counts (only CAG) fill in
        record = variant_record("30/31", ["CAG" * 30, "CAG" * 31], motif_composition_counts({"1:CAG": 610}))
        self.assertEqual(self.lps(record), {"CAG": lps_record("30/31", "10-30/10-31", "true/true")})

    def test_allele_whose_consensus_length_does_not_match_the_genotype_gets_dots(self):
        record = variant_record("8/9", ["CAG" * 8, "CAG" * 10], motif_composition_counts({"1:CAG": 170}))
        self.assertEqual(self.lps(record), {"CAG": lps_record("8/.", "8-8/.", "false/.")})

    def test_repeats_missing_an_input_give_nothing(self):
        record = variant_record("8/8", ["CAG" * 8], motif_composition_counts({"1:CAG": 80}))
        self.assertEqual(m.compute_longest_pure_segments_for_repeat({}, record, 2, 0), {})
        self.assertEqual(self.lps({**record, "MotifComposition": None}), {})
        self.assertEqual(self.lps({**record, "ConsensusSequences": []}), {})
        self.assertEqual(self.lps({**record, "Genotype": None}), {})

    def test_motif_only_in_the_consensus_is_listed(self):
        # CAA is a motif at the locus (it is in the locus counts) but not in allele 1's counts
        composition = motif_composition_counts({"1:CAG": 500, "2:CAA": 5})
        composition["Allele1"] = motif_composition_counts({"1:CAG": 50})
        composition["Allele2"] = motif_composition_counts({"1:CAG": 450, "2:CAA": 5})
        # A full-genotyper call, so the ranges also span what the counts allow: allele 1's counts have no CAA at all
        self.assertEqual(self.lps(variant_record("8/12", ["CAA" + "CAG" * 7, "CAG" * 12], composition)), {
            "CAG": lps_record("7/12", "7-8/11-12", "true/true"),
            "CAA": lps_record("1/0", "0-1/0-1", "true/true"),
        })

    def test_each_motif_is_scored_in_its_own_frame(self):
        # The CAG units start at offset 0 and the GGA units after one extra base, at offset 1
        consensus = "CAG" * 6 + "T" + "GGA" * 4 + "GG"
        composition = motif_composition_counts({"1:CAG": 60, "2:GGA": 40})
        lps = self.lps(variant_record("11/11", [consensus], composition), locus_record={"ReadLength": 100})
        self.assertEqual({motif: values["LPS"] for motif, values in lps.items()}, {"CAG": "6/6", "GGA": "4/4"})

    def test_allele_longer_than_the_fragment_length_has_its_capped_consensus_used(self):
        composition = motif_composition_counts({"1:CAG": 500})
        composition["Allele1"] = motif_composition_counts({"1:CAG": 50})
        composition["Allele2"] = motif_composition_counts({"1:CAG": 450})
        # The 100-unit allele's consensus is capped at the 30-unit fragment length, so 70 units are added to its
        # untrusted middle
        record = variant_record("5/100", ["CAG" * 5, "CAG" * 30], composition)
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 40, "FragmentLength": 30}),
                         {"CAG": lps_record("5/100", "5-5/10-100", "false/true")})

    def test_fast_path_consensus_with_a_partial_unit_is_used(self):
        record = variant_record("12/13", ["CC" + "GCC" * 12, "GCC" * 13], motif_composition_counts({"1:GCC": 250}))
        record["QuickGenotype"] = True
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 100})["GCC"]["LPS"], "12/13")

    def test_fast_path_consensus_longer_than_the_allele_is_capped_by_the_genotype_and_its_interval(self):
        record = variant_record("12/12", ["GCC" * 14], motif_composition_counts({"1:GCC": 250}))
        record["QuickGenotype"] = True
        record["GenotypeConfidenceInterval"] = "12-13/11-12"
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 100})["GCC"],
                         lps_record("12/12", "12-13/12-12", "false/false"))
        # Without an interval, the allele's size is the cap for the upper end too
        del record["GenotypeConfidenceInterval"]
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 100})["GCC"]["LPSRange"], "12-12/12-12")

    def test_fast_path_counts_that_change_only_capped_values_are_not_reported_as_used(self):
        # With only GCC in the counts, the one low-support base is filled in, giving an LPS of 12 instead of 10, but
        # both are capped at the allele's 10 units, so the output does not depend on the counts
        record = variant_record("10/10", ["GCC" * 12], motif_composition_counts({"1:GCC": 250}))
        record["ConsensusSequencesReadSupport"] = ["3" * 30 + "1" + "3" * 5]
        record["QuickGenotype"] = True
        record["GenotypeConfidenceInterval"] = "10-11/10-11"
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 150})["GCC"],
                         lps_record("10/10", "10-11/10-11", "false/false"))

    def test_upper_end_allows_for_the_genotype_interval_when_the_middle_is_untrusted(self):
        composition = motif_composition_counts({"1:CAG": 500})
        composition["Allele1"] = motif_composition_counts({"1:CAG": 50})
        composition["Allele2"] = motif_composition_counts({"1:CAG": 450})
        record = variant_record("5/100", ["CAG" * 5, "CAG" * 30], composition)
        record["GenotypeConfidenceInterval"] = "4-6/80-130"
        # Allele 1 is trusted end to end, so its untrusted middle is not widened, but its counts (only CAG) allow a run as
        # long as its interval's upper end (6); allele 2 could be up to 130 units long
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 40, "FragmentLength": 30}),
                         {"CAG": lps_record("5/100", "5-6/10-130", "true/true")})

    def test_upper_end_is_widened_when_one_unit_is_left_out_of_an_odd_length_consensus(self):
        composition = motif_composition_counts({"1:CAG": 500})
        composition["Allele1"] = motif_composition_counts({"1:CAG": 50})
        composition["Allele2"] = motif_composition_counts({"1:CAG": 450})
        # The 30-unit allele's consensus is capped at the 29-unit fragment length, leaving out one unit
        record = variant_record("5/30", ["CAG" * 5, "CAG" * 29], composition)
        record["GenotypeConfidenceInterval"] = "5-5/28-35"
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 40, "FragmentLength": 29})["CAG"]["LPSRange"],
                         "5-5/10-35")

    def test_homozygous_alleles_get_their_own_interval_upper_ends(self):
        record = variant_record("40/40", ["CAG" * 40], motif_composition_counts({"1:CAG": 500}))
        record["GenotypeConfidenceInterval"] = "38-42/40-45"
        self.assertEqual(self.lps(record)["CAG"]["LPSRange"], "10-42/10-45")

    def test_other_motifs_are_listed_by_their_capped_upper_end(self):
        # The fast-path tract holds 3 CAA units, but the call is 2 units, so CAA's capped upper end is 2
        record = variant_record("2/2", ["CAG" * 2 + "CAA" * 3], motif_composition_counts({"1:CAG": 100, "2:CAA": 10}))
        record["QuickGenotype"] = True
        record["GenotypeConfidenceInterval"] = "2-2/2-2"
        lps = self.lps(record, locus_record={"ReadLength": 100}, min_lps_for_other_motifs=3)
        self.assertEqual(list(lps), ["CAG"])

    def test_range_is_widened_when_the_counts_hold_a_motif_the_consensus_lacks(self):
        composition = {"Motifs": {"1:CAG": {"count": 70, "reads": 10}, "2:CTG": {"count": 20, "reads": 5}},
                       "MotifPairs": {}}
        record = variant_record("8/8", ["CAG" * 8], composition)
        record["GenotypeConfidenceInterval"] = "7-9/7-10"
        self.assertEqual(self.lps(record)["CAG"], lps_record("8/8", "1-9/1-10", "true/true"))
        # A missing motif seen in fewer than 3 reads does not make the consensus incomplete; the range then only spans
        # what the counts allow (CAG is 7/9 of the units: average run 6 of the 8, at most 7 of the 9 possible units)
        composition["Motifs"]["2:CTG"]["reads"] = 2
        self.assertEqual(self.lps(record)["CAG"], lps_record("8/8", "6-8/6-8", "true/true"))

    def test_full_genotyper_consensus_is_not_capped(self):
        # Only the fast path's consensus can be longer than the allele, so a full-genotyper record is left as is
        record = variant_record("12/12", ["GCC" * 12], motif_composition_counts({"1:GCC": 250}))
        record["GenotypeConfidenceInterval"] = "10-11/10-11"
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 100})["GCC"]["LPSRange"], "12-12/12-12")

    def test_fast_path_consensus_shorter_than_the_allele_has_the_missing_units_at_an_edge(self):
        record = variant_record("12/20", ["GCC" * 12, "GCC" * 16], motif_composition_counts({"1:GCC": 250}))
        record["QuickGenotype"] = True
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 100})["GCC"],
                         lps_record("12/20", "12-12/16-20", "false/true"))
        # With another motif in the counts, the missing units are not assumed to be GCC, but the tract's intact run of
        # 16 is still the lower end
        record["MotifComposition"] = motif_composition_counts({"1:GCC": 250, "2:GCA": 10})
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 100})["GCC"],
                         lps_record("12/16", "12-12/16-20", "false/false"))

    def test_fast_path_tract_with_an_interruption_at_one_edge(self):
        # The 6/6 call's tract holds 4 units, AGCCTG then 3 GGCCTG: the 2 missing GGCCTG units may extend the
        # GGCCTG run (if they sit at the right edge) or not (if at the left edge, beyond the AGCCTG)
        record = variant_record("6/6", ["AGCCTG" + "GGCCTG" * 3], motif_composition_counts({"1:GGCCTG": 100}),
                                motif="GGCCTG")
        record["QuickGenotype"] = True
        self.assertEqual(self.lps(record, locus_record={"ReadLength": 100})["GGCCTG"],
                         lps_record("3/3", "3-5/3-5", "false/false"))

    def test_other_motifs_below_the_minimum_upper_bound_are_left_out(self):
        consensus = "CAG" * 4 + "CAA" + "CAG" * 3
        composition = motif_composition_counts({"1:CAG": 70, "2:CAA": 10})
        lps = self.lps(variant_record("8/8", [consensus], composition), min_lps_for_other_motifs=3)
        self.assertEqual(list(lps), ["CAG"])

    def test_other_motifs_are_listed_by_their_lps_not_their_upper_end(self):
        # CAA's LPS is 1, but its upper end counts the 20 untrusted units of the 40-unit allele as CAA
        consensus = "CAA" + "CAG" * 39
        composition = motif_composition_counts({"1:CAG": 400, "2:CAA": 5})
        lps = self.lps(variant_record("40/40", [consensus], composition), min_lps_for_other_motifs=3)
        self.assertEqual(list(lps), ["CAG"])

    def test_each_alleles_main_motif_is_listed(self):
        # The expanded allele makes AAGGG the most common motif at the locus, but the short allele is AAAAG. Each
        # allele's counts hold only its own motif, so its untrusted middle is ruled out for the other motif.
        composition = motif_composition_counts({"1:AAGGG": 900, "2:AAAAG": 20})
        composition["Allele1"] = motif_composition_counts({"2:AAAAG": 20})
        composition["Allele2"] = motif_composition_counts({"1:AAGGG": 880})
        record = variant_record("2/60", ["AAAAG" * 2, "AAGGG" * 60], composition, motif="AAAAG")
        lps = self.lps(record, locus_record={"ReadLength": 100}, min_lps_for_other_motifs=3)
        self.assertEqual(lps, {
            "AAGGG": lps_record("0/60", "0-0/18-60", "false/true"),
            "AAAAG": lps_record("2/0", "2-2/0-0", "false/true"),
        })

    def test_main_motif_without_counts_is_the_one_with_the_most_trusted_units(self):
        composition = motif_composition_counts({"1:CAG": 500, "2:CAA": 50})
        composition["Allele1"] = {}
        composition["Allele2"] = motif_composition_counts({"1:CAG": 450})
        # CAA's run of 4 is below the threshold of 5, so it is listed only as allele 1's main motif
        lps = self.lps(variant_record("6/40", ["CAA" * 4 + "CAG" * 2, "CAG" * 40], composition),
                       min_lps_for_other_motifs=5)
        self.assertEqual(lps["CAA"]["LPS"], "4/0")
        self.assertEqual(lps["CAG"]["LPS"], "2/40")


class MainTests(unittest.TestCase):
    def test_main_writes_one_json_per_input(self):
        composition = motif_composition_counts({"1:CAG": 500})
        composition["Allele1"] = motif_composition_counts({"1:CAG": 50})
        composition["Allele2"] = motif_composition_counts({"1:CAG": 450})
        expansion_hunter_json = {
            "SampleParameters": {"SampleId": "S1", "Sex": "Female"},
            "RunInfo": {"AnalysisMode": "seeking"},
            "LocusResults": {
                "L1": {"LocusId": "L1", "ReadLength": 40,
                       "Variants": {"L1": variant_record("5/40", ["CAG" * 5, "CAG" * 40], composition)}},
                "L2": {"LocusId": "L2", "ReadLength": 40,
                       "Variants": {"L2": {**variant_record("5/5", ["CAG" * 5], composition), "VariantId": "L2",
                                           "MotifComposition": None}}},
            },
            "RunStats": {},
        }
        with tempfile.TemporaryDirectory() as directory:
            input_path = os.path.join(directory, "sample1.json.gz")
            with gzip.open(input_path, "wt") as f:
                json.dump(expansion_hunter_json, f)
            output_dir = os.path.join(directory, "out")
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                m.main(["--output-dir", output_dir, input_path])
            with gzip.open(os.path.join(output_dir, "sample1.longest_pure_segments.json.gz"), "rt") as f:
                output = json.load(f)
        self.assertEqual(output, {
            "SampleId": "S1",
            "LocusResults": {
                "L1": {"VariantId": "L1", "ReferenceRegion": "chr1:100-160", "RepeatUnit": "CAG", "Genotype": "5/40",
                       "LongestPureSegments": {"CAG": lps_record("5/40", "5-5/10-40", "false/true")}},
            },
        })
        self.assertIn("Read 2 repeats", stdout.getvalue())
        self.assertIn("Wrote 1 repeat to", stdout.getvalue())

    def test_output_path_of_an_uncompressed_input_has_no_gz_suffix(self):
        self.assertEqual(m.get_output_path("gs://bucket/dir/sample1.json", "out"),
                         os.path.join("out", "sample1.longest_pure_segments.json"))

    def test_min_reads_supporting_each_consensus_base_must_be_a_digit(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            m.parse_args(["--min-reads-supporting-each-consensus-base", "10", "in.json"])

    def test_inputs_with_the_same_file_name_are_an_error(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            m.parse_args(["a/sample1.json.gz", "b/sample1.json.gz"])

    def test_gcs_output_dir_is_an_error(self):
        # Output is written with local file calls, so a gs:// directory would become a local folder named "gs:"
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            m.parse_args(["--output-dir", "gs://bucket/lps", "in.json"])


if __name__ == "__main__":
    unittest.main()
