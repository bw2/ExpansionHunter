"""Unit tests for utils/check_for_pathogenic_RFC1_expansions.py."""

import contextlib
import gzip
import io
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_for_pathogenic_RFC1_expansions as rfc1


def make_motif_section(motifs_dict, pairs_dict=None):
    """Helper to build a MotifComposition section from {motif: (count, reads)} and {(m1, m2): (count, reads)}."""
    ordered = sorted(motifs_dict.items(), key=lambda item: (-item[1][0], item[0]))
    id_by_motif = {}
    motifs_json = {}
    for idx, (motif, (count, reads)) in enumerate(ordered, start=1):
        id_by_motif[motif] = str(idx)
        motifs_json[f"{idx}:{motif}"] = {"count": count, "reads": reads}

    pairs_json = {}
    for (m1, m2), (count, reads) in (pairs_dict or {}).items():
        if m1 in id_by_motif and m2 in id_by_motif:
            pairs_json[f"[{id_by_motif[m1]}][{id_by_motif[m2]}]"] = {"count": count, "reads": reads}
    return {"Motifs": motifs_json, "MotifPairs": pairs_json}


def make_rfc1_json(
    sample_id="SAMPLE1",
    sex="Female",
    genotype="10/11",
    genotype_ci="10-10/11-11",
    coverage=40.0,
    read_length=150,
    spanning="(10, 15), (11, 15)",
    flanking="(5, 10)",
    inrepeat="()",
    motif_composition="default_ref",
    rfc1_motif_analysis=None,
    consensus_sequences=None,
    consensus_support=None,
    longest_pure_segments=None,
    reference_region="chr4:39348424-39348479",
    repeat_unit="AARRG",
    locus_id="RFC1",
    command_line="ExpansionHunter --output-motif-composition all-loci",
    include_run_info=True,
    order="modern",
    extra_loci_before=None,
    extra_loci_after=None,
):
    variant = {
        "VariantId": locus_id,
        "VariantType": "Repeat",
        "VariantSubtype": "Repeat",
        "ReferenceRegion": reference_region,
        "RepeatUnit": repeat_unit,
        "CountsOfSpanningReads": spanning,
        "CountsOfFlankingReads": flanking,
        "CountsOfInrepeatReads": inrepeat,
    }
    if genotype is not None:
        variant["Genotype"] = genotype
    if genotype_ci is not None:
        variant["GenotypeConfidenceInterval"] = genotype_ci
    if motif_composition == "default_ref":
        variant["MotifComposition"] = make_motif_section(
            {"AAAAG": (400, 50)},
            {("AAAAG", "AAAAG"): (340, 48)},
        )
    elif motif_composition is not None:
        variant["MotifComposition"] = motif_composition
    if rfc1_motif_analysis is not None:
        variant["RFC1MotifAnalysis"] = rfc1_motif_analysis
    if consensus_sequences is not None:
        variant["ConsensusSequences"] = consensus_sequences
    if consensus_support is not None:
        variant["ConsensusSequencesReadSupport"] = consensus_support
    if longest_pure_segments is not None:
        variant["LongestPureSegments"] = longest_pure_segments

    locus = {
        "LocusId": locus_id,
        "AlleleCount": 2,
        "Coverage": coverage,
        "ReadLength": read_length,
        "FragmentLength": 450,
        "Variants": {locus_id: variant},
    }

    locus_results = {}
    if extra_loci_before:
        locus_results.update(extra_loci_before)
    locus_results[locus_id] = locus
    if extra_loci_after:
        locus_results.update(extra_loci_after)

    sample_params = {"SampleId": sample_id, "Sex": sex}
    run_info = {"AnalysisMode": "optimized-streaming", "CommandLine": command_line}

    if order == "modern":
        doc = {"SampleParameters": sample_params}
        if include_run_info:
            doc["RunInfo"] = run_info
        doc["LocusResults"] = locus_results
        doc["RunStats"] = {"Runtime": "1s"}
        return doc
    if order == "legacy_illumina":
        return {"LocusResults": locus_results, "SampleParameters": sample_params}
    if order == "legacy_opt_streaming":
        doc = {"SampleParameters": sample_params, "LocusResults": locus_results}
        if include_run_info:
            doc["RunInfo"] = run_info
        return doc
    raise ValueError(order)


class TestMotifClassificationAndHelpers(unittest.TestCase):
    def test_strchive_motif_classification_and_rotations(self):
        # Reference (AAAAG) across rotations
        for m in ("AAAAG", "AAAGA", "AAGAA", "AGAAA", "GAAAA"):
            self.assertEqual(rfc1.classify_motif(m), rfc1.MOTIF_CLASS_REFERENCE)
            self.assertEqual(rfc1.normalize_motif_to_strchive_spelling(m), "AAAAG")
            self.assertTrue(rfc1.matches_aarrg(m))

        # All 4 STRchive pathogenic motifs and their rotations
        for m, expected_spelling, expected_aarrg in [
            ("AAGGG", "AAGGG", True),
            ("GGAAG", "AAGGG", True),
            ("ACAGG", "ACAGG", False),
            ("CAGGA", "ACAGG", False),
            ("AAAGG", "AAAGG", True),
            ("AGGAA", "AAAGG", True),
            ("CAGGG", "CAGGG", False),
            ("AGGGC", "CAGGG", False),
        ]:
            self.assertEqual(rfc1.classify_motif(m), rfc1.MOTIF_CLASS_PATHOGENIC)
            self.assertEqual(rfc1.normalize_motif_to_strchive_spelling(m), expected_spelling)
            self.assertEqual(rfc1.matches_aarrg(m), expected_aarrg)

        # Reverse complement of AAGGG (CCCTT) on the + strand is NOT pathogenic reference-orientation AAGGG
        self.assertEqual(rfc1.classify_motif("CCCTT"), rfc1.MOTIF_CLASS_NOT_IN_STRCHIVE)

        # Benign non-reference 6 bp motif (AAAGGG)
        self.assertEqual(rfc1.classify_motif("AAAGGG"), rfc1.MOTIF_CLASS_BENIGN_NON_REF)
        self.assertEqual(rfc1.classify_motif("GGGAAA"), rfc1.MOTIF_CLASS_BENIGN_NON_REF)

        # STRchive unknown significance motifs (including GTGAG = rotation of GAGGT)
        for m, expected_spelling in [
            ("AAGAG", "AAGAG"),
            ("ACGGG", "ACGGG"),
            ("AACGG", "AACGG"),
            ("GTGAG", "GAGGT"),
            ("AAGGC", "CAAGG"),
            ("AAAAGG", "AAAAGG"),
        ]:
            self.assertEqual(rfc1.classify_motif(m), rfc1.MOTIF_CLASS_UNKNOWN_SIGNIFICANCE)
            self.assertEqual(rfc1.normalize_motif_to_strchive_spelling(m), expected_spelling)

        # Unlisted motif, named by its alphabetically first rotation whichever rotation is given
        self.assertEqual(rfc1.classify_motif("ATGCT"), rfc1.MOTIF_CLASS_NOT_IN_STRCHIVE)
        for m in ("ATGCT", "TGCTA", "CTATG"):
            self.assertEqual(rfc1.normalize_motif_to_strchive_spelling(m), "ATGCT")

    def test_motif_not_in_strchive_is_named_by_its_first_rotation_not_its_most_common_one(self):
        section = make_motif_section({"TGCTA": (50, 5), "ATGCT": (10, 2)}, {("TGCTA", "TGCTA"): (40, 5)})
        motif_stats, pair_counts = rfc1.parse_motif_composition_section(section)
        self.assertEqual(motif_stats, {"ATGCT": {"count": 60, "reads": 7, "observed_motifs": ["TGCTA", "ATGCT"]}})
        self.assertEqual(pair_counts, {("ATGCT", "ATGCT"): 40})

    def test_rotations_of_a_motif_are_merged_with_their_reads_summed(self):
        # MotifComposition has no read IDs, so the reads of AAGGG and its rotation GGGAA are summed, as
        # compute_group_support sums the reads of different motifs: merging the rotations leaves the mean units per
        # read as it is for two motifs
        section = make_motif_section(
            {"AAGGG": (120, 10), "GGGAA": (60, 6)}, {("AAGGG", "AAGGG"): (100, 10), ("GGGAA", "GGGAA"): (50, 6)})
        motif_stats, pair_counts = rfc1.parse_motif_composition_section(section)
        self.assertEqual(motif_stats, {"AAGGG": {"count": 180, "reads": 16, "observed_motifs": ["AAGGG", "GGGAA"]}})
        self.assertEqual(pair_counts, {("AAGGG", "AAGGG"): 150})
        as_two_motifs = {"AAGGG": {"count": 120, "reads": 10}, "ACAGG": {"count": 60, "reads": 6}}
        self.assertEqual(
            rfc1.compute_group_support(motif_stats, pair_counts, 40.0, rfc1.is_pathogenic_motif)[
                "mean_units_per_read"],
            rfc1.compute_group_support(as_two_motifs, {}, 40.0, rfc1.is_pathogenic_motif)["mean_units_per_read"])

    def test_command_line_motif_composition_mode_parsing(self):
        self.assertEqual(
            rfc1.get_motif_composition_mode_from_command_line("ExpansionHunter --output-motif-composition all-loci"),
            "all-loci",
        )
        self.assertEqual(
            rfc1.get_motif_composition_mode_from_command_line(
                "ExpansionHunter --output-motif-composition=loci-with-non-ref-motifs --threads 4"
            ),
            "loci-with-non-ref-motifs",
        )
        self.assertIsNone(rfc1.get_motif_composition_mode_from_command_line("ExpansionHunter --analysis-mode streaming"))
        self.assertIsNone(rfc1.get_motif_composition_mode_from_command_line(None))


class TestRFC1ClassificationLogic(unittest.TestCase):
    def setUp(self):
        self.thresholds = dict(rfc1.DEFAULT_THRESHOLDS)

    def run_check(self, doc, require_mc=False):
        locus_id = next(iter(doc["LocusResults"]))
        locus = doc["LocusResults"][locus_id]
        variant = next(iter(locus["Variants"].values()))
        cmd = (doc.get("RunInfo") or {}).get("CommandLine")
        return rfc1.check_rfc1_record(locus, variant, cmd, self.thresholds, require_motif_composition=require_mc)

    def test_normal_short_and_expanded_reference_samples_not_listed(self):
        # Short reference 10/11
        section, method, _ = self.run_check(make_rfc1_json(genotype="10/11", genotype_ci="10-10/11-11"))
        self.assertIsNone(section)
        self.assertEqual(method, rfc1.EVAL_METHOD_MOTIF_COMPOSITION)

        # Heterozygous expanded reference 10/65
        mc = make_motif_section({"AAAAG": (800, 60)}, {("AAAAG", "AAAAG"): (710, 58)})
        mc["Allele1"] = make_motif_section({"AAAAG": (120, 12)}, {("AAAAG", "AAAAG"): (108, 12)})
        mc["Allele2"] = make_motif_section({"AAAAG": (500, 30)}, {("AAAAG", "AAAAG"): (460, 30)})
        section, _, _ = self.run_check(make_rfc1_json(genotype="10/65", genotype_ci="10-10/52-84", motif_composition=mc))
        self.assertIsNone(section)

        # Homozygous expanded reference 70/70
        mc_hom = make_motif_section({"AAAAG": (1200, 80)}, {("AAAAG", "AAAAG"): (1080, 78)})
        section, _, _ = self.run_check(
            make_rfc1_json(genotype="70/70", genotype_ci="45-85/55-100", spanning="()", motif_composition=mc_hom)
        )
        self.assertIsNone(section)

    def test_loci_with_non_ref_motifs_mode_treats_absent_motif_composition_as_normal(self):
        doc = make_rfc1_json(
            genotype="10/60",
            genotype_ci="10-10/48-75",
            motif_composition=None,
            rfc1_motif_analysis={"Call": "normal", "Description": "1 expanded benign allele, 1 short reference allele"},
            command_line="ExpansionHunter --analysis-mode optimized-streaming --output-motif-composition loci-with-non-ref-motifs",
        )
        section, method, _ = self.run_check(doc)
        self.assertIsNone(section)
        self.assertEqual(method, rfc1.EVAL_METHOD_LOCI_WITH_NON_REF_OMITTED)

    def test_require_motif_composition_keeps_the_fallback_for_non_normal_calls_in_loci_with_non_ref_motifs_mode(self):
        # --require-motif-composition applies only outside loci-with-non-ref-motifs mode, so an 'affected'
        # RFC1MotifAnalysis call at a record whose MotifComposition was omitted is still evaluated, not dropped
        doc = make_rfc1_json(
            genotype="10/60",
            genotype_ci="10-10/48-75",
            motif_composition=None,
            rfc1_motif_analysis={"Call": "affected", "Description": "2 expanded pathogenic alleles"},
            command_line="ExpansionHunter --analysis-mode optimized-streaming --output-motif-composition loci-with-non-ref-motifs",
        )
        section, method, _ = self.run_check(doc, require_mc=True)
        self.assertIsNotNone(section)
        self.assertEqual(method, rfc1.EVAL_METHOD_FALLBACK)

    def test_biallelic_aaggg_candidate_diagnosis(self):
        mc = make_motif_section(
            {"AAGGG": (450, 40), "AAAAG": (2, 1)},
            {("AAGGG", "AAGGG"): (400, 38), ("AAAAG", "AAAAG"): (1, 1)},
        )
        doc = make_rfc1_json(
            genotype="56/56",
            genotype_ci="30-68/42-85",
            spanning="()",
            inrepeat="(30, 12)",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "affected", "Description": "2 expanded pathogenic alleles"},
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_PATHOGENIC_PATHOGENIC)
        self.assertTrue(entry["ContainsPathogenicMotif"])
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])
        self.assertEqual(entry["Warnings"], [])

    def test_biallelic_compound_pathogenic_aaggg_and_rotated_caggg(self):
        # AGGGC is a rotation of STRchive pathogenic motif CAGGG
        mc = make_motif_section(
            {"AAGGG": (240, 22), "AGGGC": (190, 18)},
            {("AAGGG", "AAGGG"): (210, 20), ("AGGGC", "AGGGC"): (165, 16)},
        )
        doc = make_rfc1_json(
            genotype="22/54",
            genotype_ci="15-40/42-78",
            spanning="()",
            inrepeat="(30, 10)",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "carrier", "Description": "1 expanded pathogenic allele, 1 expanded benign allele"},
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])
        self.assertIn("CAGGG", entry["MotifCompositionSummary"])
        self.assertEqual(entry["MotifCompositionSummary"]["CAGGG"]["ObservedRotations"], ["AGGGC"])
        self.assertTrue(any("built-in RFC1MotifAnalysis" in w for w in entry["Warnings"]))

    def test_biallelic_acagg_rescued_despite_short_genotype(self):
        # Non-AARRG ACAGG homozygote under-sized by EH as 10/10 with 0 spanning reads
        mc = make_motif_section({"ACAGG": (280, 24)}, {("ACAGG", "ACAGG"): (245, 22)})
        doc_short = make_rfc1_json(
            genotype="10/10",
            genotype_ci="10-10/10-10",
            spanning="()",
            inrepeat="()",
            motif_composition=mc,
        )
        section, _, entry = self.run_check(doc_short)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(entry["NumExpandedAlleles"], 2)
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])
        self.assertTrue(any("short or missing" in w for w in entry["Warnings"]))

    def test_missing_genotype_with_long_acagg_reads_rescued_as_one_expanded_allele(self):
        # At low depth EH leaves out the Genotype and all read counts, so spanning reads can't rule out a short allele:
        # long ACAGG reads (16 units per read) show one expanded allele, but are not upgraded to two.
        mc = make_motif_section({"ACAGG": (96, 6)}, {("ACAGG", "ACAGG"): (88, 6)})
        doc_nocall = make_rfc1_json(
            genotype=None,
            genotype_ci=None,
            coverage=8.0,
            spanning="()",
            flanking="()",
            inrepeat="()",
            motif_composition=mc,
        )
        section, _, entry = self.run_check(doc_nocall)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["NumExpandedAlleles"], 1)
        self.assertIn("could not be assessed", entry["Reason"])
        # The structured call names the other allele as unassessed, not as reference
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_UNASSESSED_PATHOGENIC)
        self.assertNotIn("REFERENCE", entry["MotifGenotypeCall"])

    def test_missing_genotype_rescued_then_rejected_as_interspersed_is_incomplete_call(self):
        # Low-depth no-call whose ACAGG reads are long enough to rescue one expanded allele, but whose ACAGG units are
        # a small share (21%) mostly adjacent to AAAAG (mixed pair fraction 0.5): without a genotype this is not normal.
        mc = make_motif_section(
            {"AAAAG": (180, 15), "ACAGG": (48, 4)},
            {
                ("AAAAG", "AAAAG"): (160, 15),
                ("ACAGG", "ACAGG"): (20, 4),
                ("AAAAG", "ACAGG"): (10, 4),
                ("ACAGG", "AAAAG"): (10, 4),
            },
        )
        doc = make_rfc1_json(
            genotype=None,
            genotype_ci=None,
            coverage=8.0,
            spanning="()",
            flanking="()",
            inrepeat="()",
            motif_composition=mc,
        )
        section, method, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertEqual(method, rfc1.EVAL_METHOD_UNAVAILABLE)
        self.assertIn("did not genotype", entry["Reason"])

        # The same motif counts with a genotype are a normal (unlisted) result
        doc = make_rfc1_json(genotype="10/10", genotype_ci="10-10/10-10", spanning="()", coverage=8.0, motif_composition=mc)
        section, _, _ = self.run_check(doc)
        self.assertIsNone(section)

    def test_missing_genotype_with_short_non_reference_reads_is_incomplete_call(self):
        # Low-depth no-call (Genotype absent, read counts empty) where reads hold a short 10-unit AAGAG allele
        # (10 units per read), with and without reads from a short AAAAG allele: neither may be rescued as an
        # expansion, and neither is normal.
        for motifs, pairs in [
            ({"AAGAG": (40, 4), "AAAAG": (44, 4)}, {("AAGAG", "AAGAG"): (36, 4), ("AAAAG", "AAAAG"): (40, 4)}),
            ({"AAGAG": (40, 4)}, {("AAGAG", "AAGAG"): (36, 4)}),
        ]:
            for rfc1_motif_analysis in (None, {"Call": "carrier", "Description": "1 expanded pathogenic allele"}):
                doc = make_rfc1_json(
                    genotype=None,
                    genotype_ci=None,
                    coverage=8.0,
                    spanning="()",
                    flanking="()",
                    inrepeat="()",
                    motif_composition=make_motif_section(motifs, pairs),
                    rfc1_motif_analysis=rfc1_motif_analysis,
                )
                section, method, entry = self.run_check(doc)
                self.assertEqual(section, rfc1.SAMPLES_WITHOUT_RFC1_CALL)
                self.assertEqual(method, rfc1.EVAL_METHOD_UNAVAILABLE)
                self.assertIn("did not genotype", entry["Reason"])

    def test_heterozygous_acagg_carrier_rescued_despite_short_genotype(self):
        # AAAAG(10) / ACAGG(exp) where EH calls 10/10 with 15 spanning reads for AAAAG
        mc = make_motif_section(
            {"AAAAG": (200, 25), "ACAGG": (140, 12)},
            {("AAAAG", "AAAAG"): (170, 24), ("ACAGG", "ACAGG"): (125, 11)},
        )
        doc = make_rfc1_json(
            genotype="10/10",
            genotype_ci="10-10/10-10",
            spanning="(10, 15)",
            motif_composition=mc,
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["NumExpandedAlleles"], 1)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_PATHOGENIC)
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])

    def test_short_non_expanded_aarrg_non_ref_allele_not_listed(self):
        # Truly short 10/11 AAAAG/AAGAG (AAGAG matches AARRG, so EH accurately sizes it at 11)
        mc = make_motif_section(
            {"AAAAG": (180, 22), "AAGAG": (190, 23)},
            {("AAAAG", "AAAAG"): (155, 20), ("AAGAG", "AAGAG"): (165, 21)},
        )
        doc = make_rfc1_json(
            genotype="10/11",
            genotype_ci="10-10/11-11",
            spanning="(10, 14), (11, 15)",
            inrepeat="()",
            motif_composition=mc,
        )
        section, _, _ = self.run_check(doc)
        self.assertIsNone(section)

    def test_spanned_intermediate_non_ref_allele_is_not_rescued_as_expanded(self):
        # 10/25 with spanning reads at both 10 and 25: the 25-unit AAGAG allele (13.3 units per read) was sized
        # correctly by EH, so its long reads are not evidence of an under-sized expansion.
        mc = make_motif_section(
            {"AAGAG": (480, 36), "AAAAG": (300, 40)},
            {("AAGAG", "AAGAG"): (440, 34), ("AAAAG", "AAAAG"): (260, 38)},
        )
        mc["Allele1"] = make_motif_section({"AAAAG": (150, 15)}, {("AAAAG", "AAAAG"): (135, 15)})
        mc["Allele2"] = make_motif_section({"AAGAG": (375, 15)}, {("AAGAG", "AAGAG"): (360, 15)})
        doc = make_rfc1_json(
            genotype="10/25",
            genotype_ci="10-10/25-25",
            spanning="(10, 15), (25, 15)",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "normal", "Description": "2 short alleles"},
        )
        section, _, _ = self.run_check(doc)
        self.assertIsNone(section)

        # The same reads with only the short allele spanned (an under-sized expansion called 10/10) are still rescued
        doc = make_rfc1_json(
            genotype="10/10",
            genotype_ci="10-10/10-10",
            spanning="(10, 15)",
            motif_composition=make_motif_section(
                {"AAGGG": (480, 36), "AAAAG": (300, 40)},
                {("AAGGG", "AAGGG"): (440, 34), ("AAAAG", "AAAAG"): (260, 38)},
            ),
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["NumExpandedAlleles"], 1)

    def test_other_allele_without_allele1_counts_or_aaaag_reads_is_unassessed(self):
        # 10/60 whose Allele1 section is empty and whose locus has no AAAAG reads: nothing shows the short allele is
        # reference, so the genotype call names it as unassessed.
        mc = make_motif_section({"AAGGG": (300, 25)}, {("AAGGG", "AAGGG"): (270, 24)})
        mc["Allele1"] = {}
        mc["Allele2"] = make_motif_section({"AAGGG": (250, 12)}, {("AAGGG", "AAGGG"): (235, 12)})
        doc = make_rfc1_json(genotype="10/60", genotype_ci="10-10/48-75", spanning="(10, 15)", motif_composition=mc)
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_UNASSESSED_PATHOGENIC)
        self.assertIn("could not be assessed", entry["Reason"])

        # With AAAAG reads at the locus, the short allele is called reference as before
        mc_with_reference_reads = make_motif_section(
            {"AAGGG": (300, 25), "AAAAG": (150, 15)},
            {("AAGGG", "AAGGG"): (270, 24), ("AAAAG", "AAAAG"): (135, 15)},
        )
        mc_with_reference_reads["Allele1"] = {}
        mc_with_reference_reads["Allele2"] = mc["Allele2"]
        doc = make_rfc1_json(
            genotype="10/60", genotype_ci="10-10/48-75", spanning="(10, 15)", motif_composition=mc_with_reference_reads
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_PATHOGENIC)
        self.assertIn("one short reference allele", entry["Reason"])

    def test_fallback_after_weak_motif_composition_keeps_the_allele1_short_allele_check(self):
        # Low-coverage 10/50 carrier: one spanning read, but Allele1 has 5 AAAAG reads, so only one allele is expanded.
        # Its AAGGG reads (2) are too few, so the call falls back to RFC1MotifAnalysis ('carrier'); the fallback must
        # not re-decide that both alleles are expanded and pool both consensus sequences into a diagnosis.
        mc = make_motif_section(
            {"AAGGG": (40, 2), "AAAAG": (35, 5)},
            {("AAGGG", "AAGGG"): (38, 2), ("AAAAG", "AAAAG"): (28, 5)},
        )
        mc["Allele1"] = make_motif_section({"AAAAG": (35, 5)}, {("AAAAG", "AAAAG"): (28, 5)})
        mc["Allele2"] = make_motif_section({"AAGGG": (40, 2)}, {("AAGGG", "AAGGG"): (38, 2)})
        consensus_sequences = ["AAAAG" * 10, "AAGGG" * 50]
        doc = make_rfc1_json(
            genotype="10/50",
            genotype_ci="10-10/38-68",
            coverage=18.0,
            spanning="(10, 1)",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "carrier", "Description": "1 expanded pathogenic allele, 1 short reference allele"},
            consensus_sequences=consensus_sequences,
            consensus_support=["3" * len(seq) for seq in consensus_sequences],
        )
        section, method, entry = self.run_check(doc)
        self.assertEqual(method, rfc1.EVAL_METHOD_FALLBACK_AFTER_INSUFFICIENT_MOTIF_COMPOSITION)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["NumExpandedAlleles"], 1)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_PATHOGENIC)

    def test_heterozygous_aaggg_carrier_at_realistic_depth_is_detected(self):
        # Heterozygous carrier: 10/50, cov=44.7, AAGGG=234(18r) locus, 197(8r) Allele2
        mc = make_motif_section(
            {"AAGGG": (234, 18), "AAAAG": (199, 29)},
            {("AAGGG", "AAGGG"): (211, 15), ("AAAAG", "AAAAG"): (163, 27)},
        )
        mc["Allele1"] = make_motif_section({"AAAAG": (115, 13)}, {("AAAAG", "AAAAG"): (100, 13)})
        mc["Allele2"] = make_motif_section({"AAGGG": (197, 8)}, {("AAGGG", "AAGGG"): (184, 8)})
        doc = make_rfc1_json(
            genotype="10/50",
            genotype_ci="10-10/41-73",
            coverage=44.67,
            read_length=151,
            spanning="(10, 16)",
            inrepeat="(30, 4), (31, 5)",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "carrier", "Description": "1 expanded pathogenic allele, 1 short reference allele"},
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_PATHOGENIC)
        self.assertTrue(entry["ContainsPathogenicMotif"])
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])

    def test_carrier_with_both_alleles_expanded_ref_plus_aaggg(self):
        # Both alleles expanded: 49/49, AAAAG=381(28r), AAGGG=180(18r), zero mixed pairs
        mc = make_motif_section(
            {"AAAAG": (381, 28), "AAGGG": (180, 18)},
            {("AAAAG", "AAAAG"): (346, 27), ("AAGGG", "AAGGG"): (153, 16)},
        )
        doc = make_rfc1_json(
            genotype="49/49",
            genotype_ci="29-59/39-82",
            coverage=43.53,
            read_length=151,
            spanning="(10, 1)",
            inrepeat="(30, 7), (31, 4)",
            motif_composition=mc,
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["NumExpandedAlleles"], 2)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_PATHOGENIC)
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])
        # Without allele-specific evidence, the warnings say the reference allele was inferred from reads alone
        self.assertTrue(any("cannot be ruled out" in w for w in entry["Warnings"]))

    def test_identical_consensus_copies_of_homozygous_call_are_not_per_allele_evidence(self):
        # For a homozygous genotype ExpansionHunter can repeat one consensus, built from the reads of both alleles, for
        # each allele. Two identical copies with AAGGG units must not count as both alleles showing AAGGG.
        mc = make_motif_section(
            {"AAAAG": (381, 28), "AAGGG": (180, 18)},
            {("AAAAG", "AAAAG"): (346, 27), ("AAGGG", "AAGGG"): (153, 16)},
        )
        pooled_consensus = "AAAAG" * 20 + "AAGGG" * 10 + "AAAAG" * 19
        doc = make_rfc1_json(
            genotype="49/49",
            genotype_ci="29-59/39-82",
            coverage=43.53,
            read_length=151,
            spanning="(10, 1)",
            inrepeat="(30, 7), (31, 4)",
            motif_composition=mc,
            consensus_sequences=[pooled_consensus, pooled_consensus],
            consensus_support=["9" * len(pooled_consensus)] * 2,
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_PATHOGENIC)
        self.assertTrue(any("cannot be ruled out" in w for w in entry["Warnings"]))

    def test_longest_pure_segments_are_copied_to_the_output(self):
        mc = make_motif_section(
            {"AAGGG": (450, 40), "AAAAG": (2, 1)},
            {("AAGGG", "AAGGG"): (400, 38), ("AAAAG", "AAAAG"): (1, 1)},
        )
        longest_pure_segments = {"AAGGG": 52}
        doc = make_rfc1_json(
            genotype="56/56",
            genotype_ci="30-68/42-85",
            spanning="()",
            motif_composition=mc,
            longest_pure_segments=longest_pure_segments,
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(entry["LongestPureSegments"], longest_pure_segments)

    def test_empty_motif_pairs_means_zero_tandem_pairs_not_missing_pair_data(self):
        # Gapped 5 bp AAAGG units (as from a 6 bp AAAGGG repeat) are counted with no adjacent pairs, and ExpansionHunter
        # then writes an empty MotifPairs. That must fail the tandem-pair check instead of skipping it.
        mc_with_empty_pairs = make_motif_section({"AAAGG": (200, 25)})
        self.assertEqual(mc_with_empty_pairs["MotifPairs"], {})
        doc = make_rfc1_json(genotype="55/55", genotype_ci="35-70/45-85", spanning="()", motif_composition=mc_with_empty_pairs)
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertIn("insufficient read or tandem-pair support", entry["Reason"])

        # An empty MotifPairs also yields the low adjacent-pair continuity warning (continuity 0.0)
        locus_stats, locus_pairs = rfc1.parse_motif_composition_section(mc_with_empty_pairs)
        self.assertEqual(locus_pairs, {})
        warnings = rfc1.collect_warnings(
            rfc1.CANDIDATE_DIAGNOSES, True, locus_stats, locus_pairs,
            rfc1.summarize_motif_class_counts(locus_stats), None, rfc1.EVAL_METHOD_MOTIF_COMPOSITION, False,
        )
        self.assertTrue(any("Low adjacent-pair continuity for AAAGG (0.00)" in w for w in warnings))

    def test_both_allele_consensus_sequences_with_non_reference_stretches_override_zero_mixed_pairs(self):
        # 29/42 with both alleles expanded, AAAAG and AAGAG never adjacent in reads (zero mixed pairs), but the
        # read-supported consensus sequences of both alleles contain long AAGAG stretches, so neither allele is
        # reference.
        mc = make_motif_section(
            {"AAAAG": (227, 34), "AAGAG": (126, 15)},
            {("AAAAG", "AAAAG"): (182, 30), ("AAGAG", "AAGAG"): (107, 11)},
        )
        mc["Allele1"] = {}
        mc["Allele2"] = make_motif_section(
            {"AAAAG": (29, 3), "AAGAG": (63, 3)},
            {("AAAAG", "AAAAG"): (20, 2), ("AAGAG", "AAGAG"): (59, 3)},
        )
        consensus_sequences = [
            "AAAAG" * 3 + "AAGAG" * 16 + "AAAAG" * 8,
            "AAAAG" * 3 + "AAGAG" * 30 + "AAAAG" * 9,
        ]
        doc_kwargs = dict(
            genotype="29/42",
            genotype_ci="22-41/32-63",
            coverage=31.46,
            read_length=150,
            spanning="(29, 1)",
            inrepeat="(28, 1), (30, 1), (31, 2)",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "normal", "Description": "2 expanded alleles (possibly reference)"},
        )
        section, _, entry = self.run_check(make_rfc1_json(
            consensus_sequences=consensus_sequences,
            consensus_support=["3" * len(seq) for seq in consensus_sequences],
            **doc_kwargs,
        ))
        self.assertEqual(section, rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)
        self.assertEqual(entry["NumExpandedAlleles"], 2)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_HYBRID_UNCERTAIN)
        self.assertEqual(entry["NonReferenceSupport"]["MixedPairFraction"], 0.0)
        self.assertIn("consensus sequences of both alleles", entry["Reason"])

        # If one allele's consensus is pure reference, the carrier call stands, without the phasing warning
        consensus_sequences[0] = "AAAAG" * 29
        section, _, entry = self.run_check(make_rfc1_json(
            consensus_sequences=consensus_sequences,
            consensus_support=["3" * len(seq) for seq in consensus_sequences],
            **doc_kwargs,
        ))
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_UNCERTAIN)
        self.assertFalse(any("cannot be ruled out" in w for w in entry["Warnings"]))

        # A consensus with some AAGAG units (40%, too few for a stretch) does not confirm a reference allele either,
        # so the carrier call keeps the phasing warning
        consensus_sequences[0] = "AAAAG" * 6 + "AAGAG" * 4
        section, _, entry = self.run_check(make_rfc1_json(
            consensus_sequences=consensus_sequences,
            consensus_support=["3" * len(seq) for seq in consensus_sequences],
            **doc_kwargs,
        ))
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertTrue(any("cannot be ruled out" in w for w in entry["Warnings"]))

    def test_biallelic_pathogenic_plus_uncertain_is_high_priority_vus(self):
        # Expanded AAGGG + expanded AAGAG (both non-reference!)
        mc = make_motif_section(
            {"AAGGG": (240, 24), "AAGAG": (260, 26)},
            {("AAGGG", "AAGGG"): (210, 22), ("AAGAG", "AAGAG"): (230, 24)},
        )
        doc = make_rfc1_json(
            genotype="52/52",
            genotype_ci="35-65/40-80",
            spanning="()",
            motif_composition=mc,
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_PATHOGENIC_UNCERTAIN)
        self.assertTrue(entry["ContainsPathogenicMotif"])
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])

    def test_biallelic_uncertain_uncertain(self):
        mc = make_motif_section(
            {"AAGAG": (300, 28), "ACGGG": (220, 20)},
            {("AAGAG", "AAGAG"): (265, 26), ("ACGGG", "ACGGG"): (195, 18)},
        )
        doc = make_rfc1_json(genotype="50/50", genotype_ci="35-62/40-75", spanning="()", motif_composition=mc)
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_UNCERTAIN_UNCERTAIN)
        self.assertFalse(entry["ContainsPathogenicMotif"])

    def test_biallelic_heavily_interspersed_ref_and_non_ref_is_uncertain(self):
        # 50% AAAAG and 50% AAGAG heavily alternating in the same reads
        mc = make_motif_section(
            {"AAAAG": (250, 30), "AAGAG": (250, 30)},
            {("AAAAG", "AAGAG"): (190, 28), ("AAGAG", "AAAAG"): (190, 28), ("AAGAG", "AAGAG"): (20, 10), ("AAAAG", "AAAAG"): (20, 10)},
        )
        doc = make_rfc1_json(genotype="50/50", genotype_ci="35-65/40-80", spanning="()", motif_composition=mc)
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_HYBRID_UNCERTAIN)

    def test_single_unit_interruption_inside_expanded_reference_is_ignored(self):
        # 1-unit AAGAG point mutation in an expanded AAAAG allele: count=20, reads=20, 0 tandem pairs
        mc = make_motif_section(
            {"AAAAG": (900, 70), "AAGAG": (20, 20)},
            {("AAAAG", "AAAAG"): (800, 68), ("AAAAG", "AAGAG"): (18, 18), ("AAGAG", "AAAAG"): (18, 18)},
        )
        mc["Allele1"] = make_motif_section({"AAAAG": (100, 10)}, {("AAAAG", "AAAAG"): (90, 10)})
        mc["Allele2"] = make_motif_section(
            {"AAAAG": (550, 35), "AAGAG": (18, 18)},
            {("AAAAG", "AAAAG"): (480, 35), ("AAAAG", "AAGAG"): (17, 17), ("AAGAG", "AAAAG"): (17, 17)},
        )
        doc = make_rfc1_json(genotype="10/60", genotype_ci="10-10/48-75", spanning="(10, 15)", motif_composition=mc)
        section, _, _ = self.run_check(doc)
        self.assertIsNone(section)

    def test_short_non_ref_allele_plus_expanded_reference_allele_not_listed(self):
        # Allele1 (short, 10 copies) is AAGAG; Allele2 (expanded, 60 copies) is pure AAAAG
        mc = make_motif_section(
            {"AAAAG": (750, 50), "AAGAG": (140, 16)},
            {("AAAAG", "AAAAG"): (690, 48), ("AAGAG", "AAGAG"): (120, 15)},
        )
        mc["Allele1"] = make_motif_section({"AAGAG": (110, 12)}, {("AAGAG", "AAGAG"): (96, 12)})
        mc["Allele2"] = make_motif_section({"AAAAG": (520, 30)}, {("AAAAG", "AAAAG"): (480, 30)})
        doc = make_rfc1_json(genotype="10/60", genotype_ci="10-10/48-78", spanning="(10, 14)", motif_composition=mc)
        section, _, _ = self.run_check(doc)
        self.assertIsNone(section)

    def test_gc_dropout_biallelic_aaggg_still_diagnosed_with_low_depth_warning(self):
        # High flank coverage (50x), 55/55, 0 spanning reads, 100% AAGGG but only 55 units (1.1 units/cov < 1.5)
        mc = make_motif_section({"AAGGG": (55, 6)}, {("AAGGG", "AAGGG"): (46, 6)})
        doc = make_rfc1_json(
            genotype="55/55",
            genotype_ci="30-70/40-85",
            coverage=50.0,
            spanning="()",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "affected", "Description": "2 expanded pathogenic alleles"},
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertTrue(any("Low non-reference motif depth" in w for w in entry["Warnings"]))

    def test_biallelic_predominantly_non_ref_with_too_few_reads_goes_to_incomplete(self):
        # 55/55, 100% AAGGG but only 1 read (10 units) and no RFC1MotifAnalysis -> NOT normal!
        mc = make_motif_section({"AAGGG": (10, 1)}, {("AAGGG", "AAGGG"): (9, 1)})
        doc = make_rfc1_json(genotype="55/55", genotype_ci="30-70/40-85", spanning="()", motif_composition=mc)
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertIn("insufficient read", entry["Reason"])

    def test_rfc1_motif_analysis_fallback_with_weak_motif_composition_does_not_say_it_was_absent(self):
        # Same weak MotifComposition, but RFC1MotifAnalysis called 'affected', so the call falls back to it
        mc = make_motif_section({"AAGGG": (10, 1)}, {("AAGGG", "AAGGG"): (9, 1)})
        doc = make_rfc1_json(
            genotype="55/55",
            genotype_ci="30-70/40-85",
            spanning="()",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "affected", "Description": "2 expanded pathogenic alleles"},
        )
        section, method, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(method, rfc1.EVAL_METHOD_FALLBACK_AFTER_INSUFFICIENT_MOTIF_COMPOSITION)
        self.assertEqual(entry["EvaluationMethod"], rfc1.EVAL_METHOD_FALLBACK_AFTER_INSUFFICIENT_MOTIF_COMPOSITION)
        self.assertNotIn("without MotifComposition", entry["Reason"])
        self.assertFalse(any("absent" in w or "Re-run" in w for w in entry["Warnings"]))
        self.assertTrue(any("insufficient read or tandem-pair support" in w for w in entry["Warnings"]))

    def test_aaagg_dependency_and_low_continuity_warnings(self):
        # Biallelic AAAGG with 1-bp gaps (low continuity, like 6-bp AAAGGG artifact)
        mc = make_motif_section(
            {"AAAGG": (200, 25)},
            {("AAAGG", "AAAGG"): (100, 20)},  # continuity = 100 / (200 - 25) = 0.57 < 0.82
        )
        doc = make_rfc1_json(genotype="55/55", genotype_ci="35-70/45-85", spanning="()", motif_composition=mc)
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertTrue(entry["PathogenicLabelDependsOnAAAGG"])
        self.assertTrue(any("Depends on AAAGG" in w or "depends on AAAGG" in w for w in entry["Warnings"]))
        self.assertTrue(any("Low adjacent-pair continuity" in w for w in entry["Warnings"]))

    def test_low_coverage_het_carrier_with_one_spanning_read_and_strong_allele1_not_upgraded_to_biallelic(self):
        # 10/50 carrier where spanning reads happened to drop to 1 at 10, but Allele1 has strong pure AAAAG support
        mc = make_motif_section(
            {"AAGGG": (160, 12), "AAAAG": (35, 5)},
            {("AAGGG", "AAGGG"): (145, 11), ("AAAAG", "AAAAG"): (28, 5)},
        )
        mc["Allele1"] = make_motif_section({"AAAAG": (35, 5)}, {("AAAAG", "AAAAG"): (28, 5)})
        mc["Allele2"] = make_motif_section({"AAGGG": (140, 9)}, {("AAGGG", "AAGGG"): (130, 9)})
        doc = make_rfc1_json(
            genotype="10/50",
            genotype_ci="10-10/38-68",
            coverage=18.0,
            spanning="(10, 1)",
            motif_composition=mc,
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["NumExpandedAlleles"], 1)

    def test_fallback_without_motif_composition_and_require_flag(self):
        doc = make_rfc1_json(
            genotype="56/56",
            genotype_ci="30-70/40-85",
            spanning="()",
            motif_composition=None,
            rfc1_motif_analysis={"Call": "affected", "Description": "2 expanded pathogenic alleles"},
            consensus_sequences=["AAGGG" * 56, "AAGGG" * 56],
            consensus_support=["9" * 280, "9" * 280],
            command_line="ExpansionHunter --analysis-mode streaming",
        )
        section, method, entry = self.run_check(doc, require_mc=False)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(method, rfc1.EVAL_METHOD_FALLBACK)
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])

        section_req, method_req, _ = self.run_check(doc, require_mc=True)
        self.assertEqual(section_req, rfc1.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertEqual(method_req, rfc1.EVAL_METHOD_UNAVAILABLE)

        # The pooled consensus of a homozygous call, written once or repeated for each allele, gives the same counts
        doc_with_one_copy = make_rfc1_json(
            genotype="56/56",
            genotype_ci="30-70/40-85",
            spanning="()",
            motif_composition=None,
            rfc1_motif_analysis={"Call": "affected", "Description": "2 expanded pathogenic alleles"},
            consensus_sequences=["AAGGG" * 56],
            consensus_support=["9" * 280],
            command_line="ExpansionHunter --analysis-mode streaming",
        )
        _, _, entry_with_one_copy = self.run_check(doc_with_one_copy)
        self.assertEqual(entry["ConsensusMotifUnitCounts"], entry_with_one_copy["ConsensusMotifUnitCounts"])
        self.assertEqual(entry["ConsensusMotifUnitCounts"]["AAGGG"]["Count"], 56)

    def test_fallback_with_mixed_pooled_consensus_does_not_assign_a_reference_allele(self):
        # 53/53 without MotifComposition and with one consensus pooled from both alleles, holding AAAAG and AAGAG
        # stretches: nothing shows which allele is reference, so the result is not a carrier call.
        pooled_consensus = "AAAAG" * 3 + "AAGAG" * 16 + "AAAAG" * 34
        doc_kwargs = dict(
            genotype="53/53",
            genotype_ci="35-62/40-75",
            coverage=29.2,
            spanning="()",
            motif_composition=None,
            consensus_sequences=[pooled_consensus],
            consensus_support=["3" * len(pooled_consensus)],
            command_line="ExpansionHunter --analysis-mode streaming",
        )
        section, method, entry = self.run_check(make_rfc1_json(
            rfc1_motif_analysis={"Call": "normal", "Description": "2 expanded alleles (possibly reference)"},
            **doc_kwargs,
        ))
        self.assertEqual(section, rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)
        self.assertEqual(method, rfc1.EVAL_METHOD_FALLBACK)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_HYBRID_UNCERTAIN)
        self.assertNotIn("REFERENCE MOTIF /", entry["MotifGenotypeCall"])
        self.assertIn("no allele-specific evidence", entry["Reason"])

        # A carrier call from RFC1MotifAnalysis is independent evidence that one allele is not pathogenic
        section, _, entry = self.run_check(make_rfc1_json(
            rfc1_motif_analysis={"Call": "carrier", "Description": "1 expanded pathogenic allele, 1 expanded benign allele"},
            **doc_kwargs,
        ))
        self.assertEqual(section, rfc1.CARRIERS)

    def test_fallback_carrier_call_is_relabeled_only_by_a_non_reference_consensus_stretch(self):
        # A carrier call from RFC1MotifAnalysis without MotifComposition, whose expanded allele's consensus has a
        # single AAGAG unit (of uncertain significance) among 59 AAAAG units: one stray unit isn't a non-reference
        # stretch, so it doesn't turn the pathogenic carrier call into a mixed one
        def check_carrier_with_expanded_allele_consensus(expanded_allele_consensus):
            return self.run_check(make_rfc1_json(
                genotype="10/60",
                genotype_ci="10-10/45-80",
                spanning="(10, 15)",
                motif_composition=None,
                rfc1_motif_analysis={"Call": "carrier", "Description": "1 expanded pathogenic allele"},
                consensus_sequences=["AAAAG" * 10, expanded_allele_consensus],
                consensus_support=["9" * 50, "9" * len(expanded_allele_consensus)],
                command_line="ExpansionHunter --analysis-mode streaming",
            ))

        section, method, entry = check_carrier_with_expanded_allele_consensus("AAAAG" * 30 + "AAGAG" + "AAAAG" * 29)
        self.assertEqual((section, method), (rfc1.CARRIERS, rfc1.EVAL_METHOD_FALLBACK))
        self.assertEqual(entry["NumExpandedAlleles"], 1)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_PATHOGENIC)
        # a stretch of 20 AAGAG units does
        section, _, entry = check_carrier_with_expanded_allele_consensus("AAAAG" * 20 + "AAGAG" * 20 + "AAAAG" * 20)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_MIXED_PATHOGENIC_UNCERTAIN)

    def test_fallback_diagnosis_from_consensus_names_consensus_as_the_evidence(self):
        # Without MotifComposition, a diagnosis made from consensus sequences while the built-in caller said 'carrier'
        doc = make_rfc1_json(
            genotype="56/56",
            genotype_ci="30-70/40-85",
            spanning="()",
            motif_composition=None,
            rfc1_motif_analysis={"Call": "carrier", "Description": "1 expanded pathogenic allele"},
            consensus_sequences=["AAGGG" * 56],
            consensus_support=["9" * 280],
            command_line="ExpansionHunter --analysis-mode streaming",
        )
        section, method, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(method, rfc1.EVAL_METHOD_FALLBACK)
        disagreement_warnings = [w for w in entry["Warnings"] if "built-in RFC1MotifAnalysis" in w]
        self.assertEqual(len(disagreement_warnings), 1)
        self.assertIn("ConsensusSequences", disagreement_warnings[0])
        self.assertNotIn("MotifComposition", disagreement_warnings[0])

    def test_fallback_with_both_allele_consensus_sequences_non_reference_is_not_a_carrier(self):
        # 29/42 without MotifComposition: pooled consensus units are only 67% non-reference, but each allele's own
        # consensus has a long AAGAG stretch, so neither allele is reference.
        consensus_sequences = [
            "AAAAG" * 3 + "AAGAG" * 16 + "AAAAG" * 8,
            "AAAAG" * 3 + "AAGAG" * 30 + "AAAAG" * 9,
        ]
        doc = make_rfc1_json(
            genotype="29/42",
            genotype_ci="22-41/32-63",
            coverage=31.46,
            spanning="(29, 1)",
            inrepeat="(28, 1), (30, 1), (31, 2)",
            motif_composition=None,
            rfc1_motif_analysis={"Call": "normal", "Description": "2 expanded alleles (possibly reference)"},
            consensus_sequences=consensus_sequences,
            consensus_support=["3" * len(seq) for seq in consensus_sequences],
            command_line="ExpansionHunter --analysis-mode streaming",
        )
        section, method, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)
        self.assertEqual(method, rfc1.EVAL_METHOD_FALLBACK)
        self.assertEqual(entry["NumExpandedAlleles"], 2)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_HYBRID_UNCERTAIN)

    def test_borderline_unspanned_ci_expansion_detected(self):
        # 10/28 where 28 < 30, CI upper = 42 >= 30, spanning reads only at 10
        mc = make_motif_section(
            {"AAAAG": (180, 22), "AAGGG": (150, 14)},
            {("AAAAG", "AAAAG"): (155, 20), ("AAGGG", "AAGGG"): (132, 13)},
        )
        mc["Allele1"] = make_motif_section({"AAAAG": (110, 12)}, {("AAAAG", "AAAAG"): (98, 12)})
        mc["Allele2"] = make_motif_section({"AAGGG": (130, 10)}, {("AAGGG", "AAGGG"): (118, 10)})
        doc = make_rfc1_json(
            genotype="10/28",
            genotype_ci="10-10/24-42",
            spanning="(10, 15)",
            inrepeat="(28, 3)",
            motif_composition=mc,
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(entry["NumExpandedAlleles"], 1)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_REF_PATHOGENIC)

    def test_compound_pathogenic_aaggg_and_caggg_missed_by_builtin_rfc1_caller(self):
        # Biallelic: 47/47, AAGGG (77.5%) + CAGGG (15.7%) + AAAGG (5.7%), EH built-in calls 'carrier'
        mc = make_motif_section(
            {"AAGGG": (513, 64), "CAGGG": (104, 15), "AAAGG": (38, 32), "AAAAG": (7, 5)},
            {
                ("AAGGG", "AAGGG"): (434, 47),
                ("AAGGG", "CAGGG"): (1, 1),
                ("AAGGG", "AAAAG"): (1, 1),
                ("CAGGG", "CAGGG"): (78, 13),
                ("AAAGG", "AAAGG"): (4, 4),
                ("AAAAG", "AAAAG"): (1, 1),
            },
        )
        doc = make_rfc1_json(
            genotype="47/47",
            genotype_ci="28-54/39-74",
            coverage=50.2,
            read_length=151,
            spanning="(10, 1), (11, 1), (13, 1)",
            inrepeat="(30, 8), (31, 7)",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "carrier", "Description": "1 expanded pathogenic allele, 1 expanded benign allele"},
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_PATHOGENIC_PATHOGENIC)
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])
        self.assertTrue(any("built-in RFC1MotifAnalysis" in w for w in entry["Warnings"]))

    def test_biallelic_aaggg_caggg_and_aaggc_with_one_spanning_read_and_empty_allele1(self):
        # Biallelic: 16/55, Span=(16,1), Allele1={}, AAGGG + AAGGC(CAAGG) + CAGGG + AAAGG, 0.3% AAAAG
        mc = make_motif_section(
            {"AAGGG": (358, 54), "AAGGC": (330, 37), "CAGGG": (189, 17), "AAAGG": (38, 23), "AAAAG": (3, 3)},
            {
                ("AAGGG", "AAGGG"): (300, 37),
                ("AAGGG", "AAGGC"): (13, 13),
                ("AAGGC", "AAGGG"): (12, 12),
                ("AAGGC", "AAGGC"): (273, 21),
                ("CAGGG", "CAGGG"): (151, 16),
                ("AAAGG", "AAAGG"): (7, 3),
            },
        )
        mc["Allele1"] = {}
        mc["Allele2"] = make_motif_section(
            {"AAGGG": (141, 15), "AAGGC": (298, 17), "CAGGG": (127, 7), "AAAGG": (24, 9), "AAAAG": (3, 3)},
            {("AAGGG", "AAGGG"): (123, 9), ("AAGGC", "AAGGC"): (262, 14), ("CAGGG", "CAGGG"): (99, 7)},
        )
        doc = make_rfc1_json(
            genotype="16/55",
            genotype_ci="16-16/40-70",
            coverage=41.3,
            read_length=151,
            spanning="(16, 1)",
            inrepeat="(30, 2), (31, 6)",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "carrier", "Description": "1 expanded pathogenic allele, 1 expanded benign allele"},
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)
        self.assertEqual(entry["NumExpandedAlleles"], 2)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_PATHOGENIC_UNCERTAIN)
        self.assertTrue(entry["ContainsPathogenicMotif"])
        self.assertFalse(entry["PathogenicLabelDependsOnAAAGG"])
        self.assertIn("CAAGG", entry["MotifCompositionSummary"])
        self.assertEqual(entry["MotifCompositionSummary"]["CAAGG"]["ObservedRotations"], ["AAGGC"])

    def test_biallelic_aagag_with_minor_aaagg_and_aaggg_and_reference_flank_units(self):
        # Biallelic: 53/53, AAGAG=175(65%), AAAGG=35(13%), AAAAG=34(13%), AAGGG=24(9%)
        mc = make_motif_section(
            {"AAGAG": (175, 13), "AAAGG": (35, 13), "AAAAG": (34, 21), "AAGGG": (24, 6)},
            {
                ("AAGAG", "AAGAG"): (160, 12),
                ("AAGAG", "AAAAG"): (6, 6),
                ("AAAGG", "AAAGG"): (3, 3),
                ("AAAAG", "AAGAG"): (4, 4),
                ("AAAAG", "AAAGG"): (4, 4),
                ("AAAAG", "AAAAG"): (13, 7),
                ("AAGGG", "AAGGG"): (18, 5),
            },
        )
        doc = make_rfc1_json(
            genotype="53/53",
            genotype_ci="29-62/40-85",
            coverage=29.2,
            read_length=150,
            spanning="(22, 1), (24, 1)",
            inrepeat="(30, 5), (31, 2)",
            motif_composition=mc,
            rfc1_motif_analysis={"Call": "normal", "Description": "2 expanded alleles (possibly reference)"},
        )
        section, _, entry = self.run_check(doc)
        self.assertEqual(section, rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)
        self.assertEqual(entry["MotifGenotypeCall"], rfc1.CALL_PATHOGENIC_UNCERTAIN)
        self.assertTrue(entry["PathogenicLabelDependsOnAAAGG"])

    def test_heterozygous_aaggg_carrier_parent_and_biallelic_aaggg_child_without_spanning_reads(self):
        # Parent: 10/53 heterozygous AAGGG carrier. Child: 23/75 with no spanning reads and only AAGGG (biallelic).
        mc_parent = make_motif_section(
            {"AAGGG": (146, 16), "AAAAG": (103, 16)},
            {("AAGGG", "AAGGG"): (126, 15), ("AAAAG", "AAAAG"): (77, 14)},
        )
        mc_parent["Allele1"] = make_motif_section({"AAAAG": (34, 5)}, {("AAAAG", "AAAAG"): (23, 5)})
        mc_parent["Allele2"] = make_motif_section({"AAGGG": (101, 6)}, {("AAGGG", "AAGGG"): (91, 6)})
        sec_parent, _, ent_parent = self.run_check(
            make_rfc1_json(genotype="10/53", genotype_ci="10-10/37-78", coverage=32.7, read_length=151, spanning="(10, 7)", motif_composition=mc_parent)
        )
        self.assertEqual(sec_parent, rfc1.CARRIERS)
        self.assertEqual(ent_parent["MotifGenotypeCall"], rfc1.CALL_REF_PATHOGENIC)
        self.assertFalse(ent_parent["PathogenicLabelDependsOnAAAGG"])

        mc_child = make_motif_section({"AAGGG": (274, 28)}, {("AAGGG", "AAGGG"): (233, 26)})
        mc_child["Allele1"] = {}
        mc_child["Allele2"] = make_motif_section({"AAGGG": (147, 8)}, {("AAGGG", "AAGGG"): (130, 8)})
        sec_child, _, ent_child = self.run_check(
            make_rfc1_json(genotype="23/75", genotype_ci="18-67/46-109", coverage=27.2, read_length=150, spanning="()", motif_composition=mc_child)
        )
        self.assertEqual(sec_child, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(ent_child["NumExpandedAlleles"], 2)
        self.assertFalse(ent_child["PathogenicLabelDependsOnAAAGG"])


class TestStreamingAndEndToEndCLI(unittest.TestCase):
    def write_json(self, directory, filename, doc, compress=False):
        path = os.path.join(directory, filename)
        if compress:
            with gzip.open(path, "wt") as f:
                json.dump(doc, f)
        else:
            with open(path, "wt") as f:
                json.dump(doc, f)
        return path

    def test_single_pass_streaming_across_json_layouts_and_references(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            # 1. Modern layout with extra loci before & after RFC1, plus an AAAAG RFC1 locus that must be ignored
            extra_before = {
                "ATXN1": {
                    "LocusId": "ATXN1",
                    "Coverage": 40,
                    "ReadLength": 150,
                    "Variants": {
                        "ATXN1": {
                            "VariantId": "ATXN1",
                            "VariantType": "Repeat",
                            "ReferenceRegion": "chr6:16327633-16327723",
                            "RepeatUnit": "TGC",
                            "Genotype": "30/30",
                        }
                    },
                },
                "RFC1_AAAAG": {
                    "LocusId": "RFC1_AAAAG",
                    "Coverage": 40,
                    "ReadLength": 150,
                    "Variants": {
                        "RFC1_AAAAG": {
                            "VariantId": "RFC1_AAAAG",
                            "VariantType": "Repeat",
                            "ReferenceRegion": "chr4:39348424-39348479",
                            "RepeatUnit": "AAAAG",
                            "Genotype": "18/18",
                        }
                    },
                },
            }
            extra_after = {
                "HTT": {
                    "LocusId": "HTT",
                    "Coverage": 40,
                    "ReadLength": 150,
                    "Variants": {
                        "HTT": {
                            "VariantId": "HTT",
                            "VariantType": "Repeat",
                            "ReferenceRegion": "chr4:3074876-3074933",
                            "RepeatUnit": "CAG",
                            "Genotype": "17/17",
                        }
                    },
                }
            }
            mc_diag = make_motif_section({"AAGGG": (400, 38)}, {("AAGGG", "AAGGG"): (355, 36)})
            p1 = self.write_json(
                tmpdir,
                "s1.json.gz",
                make_rfc1_json(
                    sample_id="S_HG38",
                    genotype="58/58",
                    genotype_ci="35-72/45-90",
                    spanning="()",
                    motif_composition=mc_diag,
                    locus_id="RFC1_WITH_IUPAC",
                    extra_loci_before=extra_before,
                    extra_loci_after=extra_after,
                    order="modern",
                ),
                compress=True,
            )

            # 2. Legacy Illumina layout (LocusResults before SampleParameters, hg19 coords without chr, no RunInfo)
            p2 = self.write_json(
                tmpdir,
                "s2.json",
                make_rfc1_json(
                    sample_id="S_HG19_ILLUMINA",
                    genotype="54/54",
                    genotype_ci="32-68/42-84",
                    spanning="()",
                    reference_region="4:39350044-39350099",
                    motif_composition=None,
                    rfc1_motif_analysis={"Call": "affected", "Description": "2 expanded pathogenic alleles"},
                    extra_loci_after=extra_after,
                    order="legacy_illumina",
                ),
            )

            # 3. Legacy optimized-streaming layout (RunInfo after LocusResults, loci-with-non-ref-motifs mode, CHM13)
            p3 = self.write_json(
                tmpdir,
                "s3.json",
                make_rfc1_json(
                    sample_id="S_CHM13_NORMAL",
                    genotype="10/55",
                    genotype_ci="10-10/45-70",
                    spanning="(10, 15)",
                    reference_region="chr4:39318077-39318132",
                    motif_composition=None,
                    command_line="ExpansionHunter --output-motif-composition loci-with-non-ref-motifs",
                    extra_loci_after=extra_after,
                    order="legacy_opt_streaming",
                ),
            )

            # 4. Skipped RFC1 locus
            p4 = self.write_json(
                tmpdir,
                "s4.json",
                {
                    "SampleParameters": {"SampleId": "S_SKIPPED", "Sex": "Male"},
                    "RunInfo": {"CommandLine": "ExpansionHunter --output-motif-composition all-loci"},
                    "LocusResults": {
                        "RFC1": {"LocusId": "RFC1", "Status": "skipped", "Reason": "Low coverage (<10x)"}
                    },
                },
            )

            # 5. Excluded sample
            p5 = self.write_json(
                tmpdir,
                "s5.json",
                make_rfc1_json(sample_id="S_EXCLUDED", genotype="58/58", spanning="()", motif_composition=mc_diag),
            )
            exclude_path = os.path.join(tmpdir, "exclude.tsv")
            with open(exclude_path, "wt") as f:
                f.write("SampleId\tReasonsForExclusion\nS_EXCLUDED\tFailed QC\n")

            out_path = os.path.join(tmpdir, "results.json")
            rfc1.main(["-t", "2", "--samples-to-exclude", exclude_path, "-o", out_path, p1, p2, p3, p4, p5])

            with open(out_path) as f:
                out = json.load(f)

            self.assertEqual(out["Summary"]["NumSamplesChecked"], 4)
            self.assertEqual(out["Summary"]["NumSamplesExcluded"], 1)
            self.assertEqual([e["SampleId"] for e in out[rfc1.CANDIDATE_DIAGNOSES]], ["S_HG19_ILLUMINA", "S_HG38"])
            self.assertEqual(out["Summary"]["NumSamplesWithoutReportableExpansion"], 1)
            self.assertEqual([e["SampleId"] for e in out[rfc1.SAMPLES_WITHOUT_RFC1_CALL]], ["S_SKIPPED"])
            self.assertIn("Low coverage", out[rfc1.SAMPLES_WITHOUT_RFC1_CALL][0]["Reason"])

    def test_header_read_that_fails_once_is_retried(self):
        real_read_header = rfc1.read_expansion_hunter_json_header
        num_calls = []

        def read_header_failing_once(json_path):
            num_calls.append(json_path)
            if len(num_calls) == 1:
                raise TimeoutError("Read timed out. (read timeout=60)")
            return real_read_header(json_path)

        with tempfile.TemporaryDirectory() as tmpdir:
            path = self.write_json(tmpdir, "s1.json", make_rfc1_json(sample_id="S1"))
            with mock.patch.object(rfc1, "read_expansion_hunter_json_header", side_effect=read_header_failing_once), \
                    mock.patch.object(rfc1.time, "sleep") as sleep:
                result = rfc1.check_json((path, dict(rfc1.DEFAULT_THRESHOLDS), False, frozenset()))
        self.assertEqual(len(num_calls), 2)
        sleep.assert_called_once_with(10)
        self.assertIsNone(result["section"])
        self.assertEqual(result["entry"]["SampleId"], "S1")

    def test_unreadable_file_is_listed_without_complete_call_and_output_is_still_written(self):
        real_read_header = rfc1.read_expansion_hunter_json_header

        def read_header_always_failing_for_bad_file(json_path):
            if os.path.basename(json_path).startswith("BAD_SAMPLE"):
                raise TimeoutError("Read timed out. (read timeout=60)")
            return real_read_header(json_path)

        with tempfile.TemporaryDirectory() as tmpdir:
            good_path = self.write_json(tmpdir, "GOOD_SAMPLE.json", make_rfc1_json(sample_id="GOOD_SAMPLE"))
            bad_path = self.write_json(tmpdir, "BAD_SAMPLE.json.gz", make_rfc1_json(sample_id="BAD_SAMPLE"), compress=True)
            out_path = os.path.join(tmpdir, "out.json")
            with mock.patch.object(
                rfc1, "read_expansion_hunter_json_header", side_effect=read_header_always_failing_for_bad_file
            ), mock.patch.object(rfc1.time, "sleep") as sleep:
                rfc1.main(["-t", "1", "-o", out_path, good_path, bad_path])
            with open(out_path) as f:
                out = json.load(f)

        self.assertEqual([c.args[0] for c in sleep.call_args_list], [10, 20, 40])
        self.assertEqual(out["Summary"]["NumSamplesChecked"], 2)
        self.assertEqual(out["Summary"]["NumSamplesWithoutReportableExpansion"], 1)
        [unreadable_entry] = out[rfc1.SAMPLES_WITHOUT_RFC1_CALL]
        self.assertEqual(unreadable_entry["SampleId"], "BAD_SAMPLE")
        self.assertEqual(unreadable_entry["InputPath"], bad_path)
        self.assertEqual(unreadable_entry["EvaluationMethod"], rfc1.EVAL_METHOD_UNAVAILABLE)
        self.assertIn("could not be read", unreadable_entry["Reason"])
        self.assertIn("TimeoutError: Read timed out", unreadable_entry["Reason"])

    def test_inputs_with_the_same_sample_id_are_all_kept_with_a_warning(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            # Without a standard RFC1 record, both inputs are listed in SamplesWithoutRFC1Call
            paths = [
                self.write_json(tmpdir, file_name, make_rfc1_json(sample_id="DUP", reference_region="chr1:100-155"))
                for file_name in ("b.json", "a.json")
            ]
            out_path = os.path.join(tmpdir, "out.json")
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                rfc1.main(["-o", out_path, *paths])
            with open(out_path) as f:
                out = json.load(f)
        self.assertIn("1 SampleId(s) are in more than one input JSON, so tell their entries apart by InputPath: DUP",
                      stdout.getvalue())
        self.assertEqual(
            [entry["InputPath"] for entry in out[rfc1.SAMPLES_WITHOUT_RFC1_CALL]], sorted(paths))


if __name__ == "__main__":
    unittest.main()
