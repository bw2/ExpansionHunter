"""Unit tests for evaluate_longest_pure_segments_vs_truth.py."""

import contextlib
import io
import json
import os
import tempfile
import unittest

import evaluate_longest_pure_segments_vs_truth as ev


class UnorderedEqualLengthTruthPairingTests(unittest.TestCase):
    def test_different_length_truth_haplotypes_always_pair_by_length(self):
        # Truth alleles differ in length (15 bp vs 30 bp), so length rank uniquely fixes (0, 1) even if reversed LPS
        # would have smaller error.
        hap0 = "CAG" * 5
        hap1 = "CAG" * 10
        lps_by_motif = {"CAG": {"LPS": "10/5", "LPSRange": "10-10/5-5"}}
        self.assertEqual(ev.choose_truth_haplotype_order([hap0, hap1], ["5", "10"], lps_by_motif), (0, 1))

    def test_equal_called_sizes_pick_better_matching_bijection_even_for_different_length_truth(self):
        # A 5/5 call whose consensuses are ordered by sequence: allele 1 has TAC LPS 5 and matches the longer truth
        # haplotype (TAC LPS 5), allele 2 has LPS 4 and matches the shorter one (TAC LPS 4).
        hap0 = "TAC" * 4 + "TAT"
        hap1 = "TAC" * 5 + "T"
        lps_by_motif = {"TAC": {"LPS": "5/4", "LPSRange": "5-5/4-4"}}
        self.assertEqual(ev.choose_truth_haplotype_order([hap0, hap1], ["5", "5"], lps_by_motif), (1, 0))

    def test_equal_length_diff_seq_truth_picks_better_matching_bijection(self):
        # Both truth haplotypes are 30 bp: hap0 has pure CAG*10, hap1 has CAG*5 + CAA + CAG*4 (truth LPS 10 vs 5).
        # Caller emits [5, 10] (opposite arbitrary phase order) -> should choose (1, 0) so both alleles score exact.
        hap0 = "CAG" * 10
        hap1 = "CAG" * 5 + "CAA" + "CAG" * 4
        lps_by_motif = {"CAG": {"LPS": "5/10", "LPSRange": "5-5/10-10"}}
        self.assertEqual(ev.choose_truth_haplotype_order([hap0, hap1], ["10", "10"], lps_by_motif), (1, 0))

    def test_equal_length_multi_motif_uses_one_consistent_bijection_per_locus(self):
        # hap0 = (CAG)8 + (CAA)2 (30bp: CAG=8, CAA=2), hap1 = (CAG)4 + (CAA)6 (30bp: CAG=4, CAA=6).
        # Caller predicts allele 1: CAG=4, CAA=6; allele 2: CAG=8, CAA=2 -> consistent bijection (1, 0) has 0 error.
        hap0 = "CAG" * 8 + "CAA" * 2
        hap1 = "CAG" * 4 + "CAA" * 6
        lps_by_motif = {
            "CAG": {"LPS": "4/8", "LPSRange": "4-4/8-8"},
            "CAA": {"LPS": "6/2", "LPSRange": "6-6/2-2"},
        }
        self.assertEqual(ev.choose_truth_haplotype_order([hap0, hap1], ["10", "10"], lps_by_motif), (1, 0))

    def test_equal_length_identical_predictions_tie_break_to_identity_order(self):
        hap0 = "CAG" * 10
        hap1 = "CAG" * 5 + "CAA" + "CAG" * 4
        lps_by_motif = {"CAG": {"LPS": "10/10", "LPSRange": "10-10/10-10"}}
        self.assertEqual(ev.choose_truth_haplotype_order([hap0, hap1], ["10", "10"], lps_by_motif), (0, 1))

    def test_equal_length_tie_in_abs_error_breaks_by_in_range_then_exact(self):
        # Truth LPS: hap0=10, hap1=4. Preds: allele 0 = 7 [4-7], allele 1 = 7 [7-10].
        # Both bijections have |7-10|+|7-4| = 6, but (1, 0) puts both truths in range (4 in [4-7], 10 in [7-10]).
        hap0 = "CAG" * 10
        hap1 = "CAG" * 4 + "CAA" * 2 + "CAG" * 4
        lps_by_motif = {"CAG": {"LPS": "7/7", "LPSRange": "4-7/7-10"}}
        self.assertEqual(ev.choose_truth_haplotype_order([hap0, hap1], ["10", "10"], lps_by_motif), (1, 0))

    def test_missing_allele_dot_is_handled_cleanly(self):
        hap0 = "CAG" * 10
        hap1 = "CAG" * 5 + "CAA" + "CAG" * 4
        lps_by_motif = {"CAG": {"LPS": "./10", "LPSRange": "0-10/10-10"}}
        self.assertEqual(ev.choose_truth_haplotype_order([hap0, hap1], ["10", "10"], lps_by_motif), (1, 0))

    def test_iterate_scored_values_scores_equal_length_split_call_as_exact(self):
        hap0 = "CAG" * 10
        hap1 = "CAG" * 5 + "CAA" + "CAG" * 4
        eh_json = {
            "SampleParameters": {"SampleId": "S1", "Sex": "Female"},
            "LocusResults": {
                "chr1-100-130-CAG": {
                    "LocusId": "chr1-100-130-CAG",
                    "FragmentLength": 400,
                    "ReadLength": 150,
                    "Variants": {
                        "chr1-100-130-CAG": {
                            "VariantId": "chr1-100-130-CAG",
                            "VariantType": "Repeat",
                            "RepeatUnit": "CAG",
                            "ReferenceRegion": "chr1:100-130",
                            "Genotype": "10/10",
                            "GenotypeConfidenceInterval": "10-10/10-10",
                            "QuickGenotype": True,
                            "ConsensusSequences": [hap1, hap0],
                            "ConsensusSequencesReadSupport": ["9" * 30, "9" * 30],
                            "MotifComposition": {
                                "Motifs": {"1:CAG": {"count": 190, "reads": 20}, "2:CAA": {"count": 10, "reads": 10}},
                                "MotifPairs": {"[1][1]": {"count": 160, "reads": 20}},
                            },
                            "LongestPureSegments": {
                                "CAG": {"LPS": "5/10", "LPSRange": "5-5/10-10"},
                            },
                        }
                    },
                }
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, "test.json")
            with open(p, "w") as f:
                json.dump(eh_json, f)
            rows = list(ev.iterate_scored_values(p, {"1-100-130-CAG": [hap0, hap1]}, 10, 3))
        self.assertEqual(len(rows), 2)
        self.assertEqual([(r["LPS"], r["TruthLPS"]) for r in rows], [(5, 5), (10, 10)])

    def test_iterate_scored_values_keeps_an_allele_without_an_lps_for_its_range(self):
        hap = "CAG" * 10
        eh_json = {"LocusResults": {"chr1-100-130-CAG": {"LocusId": "chr1-100-130-CAG", "Variants": {
            "chr1-100-130-CAG": {
                "VariantId": "chr1-100-130-CAG", "VariantType": "Repeat", "RepeatUnit": "CAG",
                "ReferenceRegion": "chr1:100-130", "Genotype": "10/12", "GenotypeConfidenceInterval": "10-10/10-14",
                "ConsensusSequences": [hap, hap], "MotifComposition": {"Motifs": {"1:CAG": {"count": 100, "reads": 10}}},
                "LongestPureSegments": {"CAG": {"LPS": "10/.", "LPSRange": "10-10/0-14"}},
            }}}}}
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, "test.json")
            with open(p, "w") as f:
                json.dump(eh_json, f)
            rows = list(ev.iterate_scored_values(p, {"1-100-130-CAG": [hap, "CAG" * 12]}, 10, 3))
        self.assertEqual([(r["LPS"], r["LPSRangeLow"], r["LPSRangeHigh"], r["TruthLPS"]) for r in rows],
                         [(10, 10, 10, 10), (None, 0, 14, 12)])


class SummarizeTests(unittest.TestCase):
    def test_point_figures_use_only_values_with_an_lps_and_range_figures_use_all(self):
        values = [
            {"LPS": 10, "LPSRangeLow": 10, "LPSRangeHigh": 10, "TruthLPS": 11},
            {"LPS": None, "LPSRangeLow": 0, "LPSRangeHigh": 14, "TruthLPS": 12},
        ]
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            ev.summarize(values, lambda value: ("all",))
        self.assertEqual(output.getvalue().splitlines()[1].split(),
                         ["all", "2", "1", "0.0%", "50.0%", "1.00", "100.0%", "0.0%", "7.00"])


class LoadTruthHaplotypesTests(unittest.TestCase):
    def load(self, rows):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "truth.tsv")
            with open(path, "w") as f:
                f.write("\n".join("\t".join(row) for row in rows) + "\n")
            return ev.load_truth_haplotypes(path, {"1-100-120-CCG", "1-200-230-CAG", "X-300-330-CAG"})

    def test_zygosity_keeps_a_two_allele_call_with_a_zero_length_allele_and_skips_one_allele_calls(self):
        truth = self.load([
            ["LocusId", "Zygosity", "Allele1Sequence", "Allele2Sequence", "NoCallReason"],
            ["chr1-100-120-CCG", "HET", "CCG" * 7, "", ""],
            ["chr1-200-230-CAG", "", "", "", "no coverage"],
            ["chrX-300-330-CAG", "HEMI", "CAG" * 10, "", ""],
        ])
        self.assertEqual(truth, {"1-100-120-CCG": ["", "CCG" * 7]})

    def test_without_zygosity_a_row_needs_both_allele_sequences(self):
        truth = self.load([
            ["LocusId", "Allele1Sequence", "Allele2Sequence"],
            ["chr1-100-120-CCG", "CCG" * 7, ""],
            ["chr1-200-230-CAG", "CAG" * 10, "CAG" * 8],
        ])
        self.assertEqual(truth, {"1-200-230-CAG": ["CAG" * 8, "CAG" * 10]})


if __name__ == "__main__":
    unittest.main()
