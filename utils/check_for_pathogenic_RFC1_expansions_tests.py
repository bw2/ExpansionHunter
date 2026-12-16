import contextlib
import gzip
import io
import json
import os
import tempfile
import unittest
from unittest import mock

import check_for_pathogenic_RFC1_expansions as m

RFC1_REGION = "chr4:39348424-39348479"


def motif_composition(motif_counts, pair_counts=None, allele2_motif_counts=None):
    """Returns a MotifComposition record.

    Args:
        motif_counts (dict): {motif: count} for the locus totals.
        pair_counts (dict): {(motif, next motif): count}.
        allele2_motif_counts (dict): {motif: count} for the long allele, if any.
    """
    motif_ids = {motif: str(i + 1) for i, motif in enumerate(motif_counts)}
    record = {
        "Motifs": {f"{motif_ids[motif]}:{motif}": {"count": count, "reads": 1} for motif, count in motif_counts.items()},
        "MotifPairs": {f"[{motif_ids[a]}][{motif_ids[b]}]": {"count": count, "reads": 1}
                       for (a, b), count in (pair_counts or {}).items()},
    }
    if allele2_motif_counts is not None:
        record["Allele1"] = {"Motifs": {}, "MotifPairs": {}}
        record["Allele2"] = {"Motifs": {f"{motif_ids[motif]}:{motif}": {"count": count, "reads": 1}
                                        for motif, count in allele2_motif_counts.items()}, "MotifPairs": {}}
    return record


def rfc1_records(genotype, composition, spanning_reads="()", coverage=40.0, read_length=150, rfc1_call=None):
    """Returns (locus record, variant record) for the RFC1 locus."""
    variant_record = {
        "VariantId": "RFC1", "VariantType": "Repeat", "ReferenceRegion": RFC1_REGION, "RepeatUnit": "AARRG",
        "CountsOfSpanningReads": spanning_reads, "CountsOfFlankingReads": "(5, 3)", "CountsOfInrepeatReads": "()",
    }
    if genotype is not None:
        variant_record["Genotype"] = genotype
    if composition is not None:
        variant_record["MotifComposition"] = composition
    if rfc1_call is not None:
        variant_record["RFC1MotifAnalysis"] = {"Call": rfc1_call, "Description": "test"}
    locus_record = {"LocusId": "RFC1", "Coverage": coverage, "ReadLength": read_length,
                    "Variants": {"RFC1": variant_record}}
    return locus_record, variant_record


def check(genotype, composition, **kwargs):
    return m.check_rfc1_record(*rfc1_records(genotype, composition, **kwargs), dict(m.DEFAULT_THRESHOLDS))


class MotifHelpersTests(unittest.TestCase):

    def test_classify_motif_ignores_rotation(self):
        self.assertEqual(m.classify_motif("AAAAG"), m.REFERENCE_MOTIF_CLASS)
        self.assertEqual(m.classify_motif("GAAAA"), m.REFERENCE_MOTIF_CLASS)
        self.assertEqual(m.classify_motif("AGGGA"), m.PATHOGENIC_MOTIF_CLASS)
        self.assertEqual(m.classify_motif("GGACA"), m.PATHOGENIC_MOTIF_CLASS)
        self.assertEqual(m.classify_motif("AAGAG"), m.UNKNOWN_SIGNIFICANCE_MOTIF_CLASS)
        self.assertEqual(m.classify_motif("ATTTT"), m.NOT_IN_STRCHIVE_MOTIF_CLASS)

    def test_sum_read_counts(self):
        self.assertEqual(m.sum_read_counts("(10, 30), (9, 1)"), 31)
        self.assertEqual(m.sum_read_counts("()"), 0)
        self.assertEqual(m.sum_read_counts(None), 0)

    def test_parse_motif_counts_skips_motifs_with_n(self):
        counts, motif_by_id = m.parse_motif_counts(motif_composition({"AAAAG": 5, "AANAG": 2}))
        self.assertEqual(counts, {"AAAAG": 5})
        self.assertEqual(motif_by_id, {"1": "AAAAG"})

    def test_mixed_motif_pair_fraction(self):
        pair_counts = {("AAGGG", "AAGGG"): 90, ("AAGGG", "AAAAG"): 10, ("AAAAG", "AAAAG"): 50}
        self.assertAlmostEqual(m.compute_mixed_motif_pair_fraction(pair_counts, m.is_pathogenic_motif), 0.1)
        self.assertIsNone(m.compute_mixed_motif_pair_fraction({("AAAAG", "AAAAG"): 5}, m.is_pathogenic_motif))


class CheckRfc1RecordTests(unittest.TestCase):

    def test_short_reference_alleles_are_not_listed(self):
        list_name, _ = check("10/28", motif_composition({"AAAAG": 400}), spanning_reads="(10, 30)")
        self.assertIsNone(list_name)

    def test_biallelic_reference_motif_expansion_is_not_listed(self):
        list_name, _ = check("74/74", motif_composition({"AAAAG": 1064, "AAGAG": 5}))
        self.assertIsNone(list_name)

    def test_biallelic_pathogenic_expansion_is_a_candidate_diagnosis(self):
        list_name, entry = check("40/40", motif_composition({"AAGGG": 1000, "AAAAG": 20}), rfc1_call="affected")
        self.assertEqual(list_name, m.CANDIDATE_DIAGNOSES)
        self.assertFalse(entry["DependsOnAAAGG"])
        self.assertEqual(entry["NumExpandedAlleles"], 2)
        self.assertEqual(entry["MotifCounts"]["AAGGG"], {"Count": 1000, "Class": m.PATHOGENIC_MOTIF_CLASS})

    def test_biallelic_aaagg_expansion_is_a_flagged_candidate_diagnosis(self):
        list_name, entry = check("40/40", motif_composition({"AAAGG": 1000}))
        self.assertEqual(list_name, m.CANDIDATE_DIAGNOSES)
        self.assertTrue(entry["DependsOnAAAGG"])

    def test_aaagg_flanking_an_aagg_expansion_is_not_flagged(self):
        list_name, entry = check("40/40", motif_composition({"AAGGG": 900, "AAAGG": 100}))
        self.assertEqual(list_name, m.CANDIDATE_DIAGNOSES)
        self.assertFalse(entry["DependsOnAAAGG"])

    def test_one_expanded_pathogenic_allele_uses_the_long_allele_counts(self):
        composition = motif_composition({"AAAAG": 300, "AAGGG": 600}, allele2_motif_counts={"AAGGG": 600})
        list_name, entry = check("11/60", composition, spanning_reads="(11, 20)")
        self.assertEqual(list_name, m.CARRIERS)
        self.assertEqual(entry["ExpandedAlleleMotifs"], "pathogenic")
        self.assertEqual(entry["MotifCountsSource"], "reads ExpansionHunter assigned to the long allele")
        self.assertEqual(entry["ShareOfMotifCounts"]["pathogenic"], 1.0)

    def test_one_expanded_allele_with_uncertain_motif(self):
        list_name, entry = check("11/60", motif_composition({"AAAAG": 300, "AAGAG": 600}), spanning_reads="(11, 20)")
        self.assertEqual(list_name, m.CARRIERS)
        self.assertEqual(entry["ExpandedAlleleMotifs"], "uncertain significance")

    def test_one_expanded_reference_motif_allele_is_not_listed(self):
        list_name, _ = check("11/60", motif_composition({"AAAAG": 900, "AAGAG": 20}), spanning_reads="(11, 20)")
        self.assertIsNone(list_name)

    def test_expansion_missed_by_allele_sizes_is_found_from_motif_counts(self):
        list_name, entry = check("11/12", motif_composition({"AAAAG": 300, "ACAGG": 800}),
                                 spanning_reads="(11, 10), (12, 10)")
        self.assertEqual(list_name, m.CARRIERS)
        self.assertEqual(entry["NumExpandedAlleles"], 1)
        self.assertEqual(entry["ExpandedAlleleMotifs"], "pathogenic")

    def test_expansion_without_spanning_reads_counts_as_biallelic(self):
        list_name, entry = check("11/12", motif_composition({"ACAGG": 1200}))
        self.assertEqual(list_name, m.CANDIDATE_DIAGNOSES)
        self.assertEqual(entry["NumExpandedAlleles"], 2)

    def test_both_expanded_pathogenic_and_reference_on_separate_alleles_is_a_carrier(self):
        composition = motif_composition(
            {"AAGGG": 500, "AAAAG": 500},
            pair_counts={("AAGGG", "AAGGG"): 480, ("AAAAG", "AAAAG"): 480, ("AAGGG", "AAAAG"): 5})
        list_name, entry = check("40/40", composition)
        self.assertEqual(list_name, m.CARRIERS)
        self.assertEqual(entry["ExpandedAlleleMotifs"], "pathogenic")
        self.assertEqual(entry["NumExpandedAlleles"], 2)

    def test_both_expanded_with_mixed_motifs_is_of_uncertain_significance(self):
        composition = motif_composition(
            {"AAGGG": 500, "AAAAG": 500},
            pair_counts={("AAGGG", "AAAAG"): 300, ("AAAAG", "AAGGG"): 300, ("AAGGG", "AAGGG"): 100})
        list_name, _ = check("40/40", composition)
        self.assertEqual(list_name, m.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)

    def test_both_expanded_with_uncertain_motifs(self):
        list_name, _ = check("40/40", motif_composition({"AAGAG": 900, "AAAAG": 50}))
        self.assertEqual(list_name, m.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)

    def test_both_expanded_uncertain_and_reference_on_separate_alleles_is_a_carrier(self):
        composition = motif_composition(
            {"AAGAG": 500, "AAAAG": 500},
            pair_counts={("AAGAG", "AAGAG"): 480, ("AAAAG", "AAAAG"): 480, ("AAGAG", "AAAAG"): 5})
        list_name, entry = check("40/40", composition)
        self.assertEqual(list_name, m.CARRIERS)
        self.assertEqual(entry["ExpandedAlleleMotifs"], "uncertain significance")

    def test_both_expanded_pathogenic_plus_uncertain_allele_is_biallelic_uncertain(self):
        # An AAGAG allele and an AAAGG allele: mostly non-reference, so biallelic of uncertain significance, even though
        # the pathogenic motifs sit apart from the others
        composition = motif_composition(
            {"AAAGG": 700, "AAGAG": 200, "AAAAG": 100},
            pair_counts={("AAAGG", "AAAGG"): 680, ("AAGAG", "AAGAG"): 190, ("AAAGG", "AAGAG"): 5})
        list_name, _ = check("61/61", composition, spanning_reads="(61, 1)")
        self.assertEqual(list_name, m.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)

    def test_diagnosis_needs_three_quarters_pathogenic_motifs(self):
        self.assertEqual(check("40/40", motif_composition({"AAGGG": 77, "AAAAG": 23}))[0], m.CANDIDATE_DIAGNOSES)
        self.assertNotEqual(check("40/40", motif_composition({"AAGGG": 70, "AAAAG": 30}))[0], m.CANDIDATE_DIAGNOSES)

    def test_one_expanded_allele_needs_a_third_non_reference_motifs(self):
        listed, _ = check("11/60", motif_composition({"AAAAG": 60, "AAGAG": 40}), spanning_reads="(11, 20)")
        not_listed, _ = check("11/60", motif_composition({"AAAAG": 80, "AAGAG": 20}), spanning_reads="(11, 20)")
        self.assertEqual(listed, m.CARRIERS)
        self.assertIsNone(not_listed)

    def test_estimated_pure_repeat_units(self):
        composition = motif_composition(
            {"AAGGG": 600, "AAAAG": 400},
            pair_counts={("AAGGG", "AAGGG"): 450, ("AAGGG", "AAAAG"): 50, ("AAAAG", "AAAAG"): 300})
        _, entry = check("40/40", composition)
        # 80 units x 0.6 of the counts x 0.9 of AAGGG's pairs continuing it
        self.assertEqual(entry["EstimatedPureRepeatUnitsOfBothAlleles"], {"AAGGG": 43})

    def test_empty_long_allele_counts_fall_back_to_the_locus_counts(self):
        composition = motif_composition({"AAAAG": 300})
        composition["Allele1"] = {"Motifs": {"1:AAAAG": {"count": 250, "reads": 20}}}
        composition["Allele2"] = {}
        list_name, _ = check("11/35", composition, spanning_reads="(11, 20)")
        self.assertIsNone(list_name)

    def test_expanded_allele_without_motif_counts_has_no_call(self):
        self.assertEqual(check("35/35", {})[0], m.SAMPLES_WITHOUT_RFC1_CALL)

    def test_both_consensus_sequences_with_non_reference_stretches_make_a_biallelic_call(self):
        # Separate AAAAG and AAGAG stretches give no mixed pairs, which alone would mean one non-reference allele and
        # one reference allele, but each allele's consensus has its own AAGAG stretch
        composition = motif_composition(
            {"AAAAG": 200, "AAGAG": 120},
            pair_counts={("AAAAG", "AAAAG"): 182, ("AAGAG", "AAGAG"): 107})
        locus_record, variant_record = rfc1_records("29/42", composition, spanning_reads="(29, 1)")
        variant_record["ConsensusSequences"] = ["AAAAG" * 3 + "AAGAG" * 16 + "AAAAG" * 10,
                                                "AAAAG" * 3 + "AAGAG" * 30 + "AAAAG" * 9]
        variant_record["ConsensusSequencesReadSupport"] = ["3" * 145, "3" * 210]
        list_name, _ = m.check_rfc1_record(locus_record, variant_record, dict(m.DEFAULT_THRESHOLDS))
        self.assertEqual(list_name, m.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE)
        del variant_record["ConsensusSequences"], variant_record["ConsensusSequencesReadSupport"]
        list_name, _ = m.check_rfc1_record(locus_record, variant_record, dict(m.DEFAULT_THRESHOLDS))
        self.assertEqual(list_name, m.CARRIERS)

    def test_identical_consensus_copies_of_a_homozygous_call_count_once(self):
        composition = motif_composition(
            {"AAAAG": 200, "AAGAG": 120},
            pair_counts={("AAAAG", "AAAAG"): 182, ("AAGAG", "AAGAG"): 107})
        locus_record, variant_record = rfc1_records("45/45", composition, spanning_reads="()")
        pooled_consensus = "AAAAG" * 15 + "AAGAG" * 30
        variant_record["ConsensusSequences"] = [pooled_consensus, pooled_consensus]
        variant_record["ConsensusSequencesReadSupport"] = ["3" * 225, "3" * 225]
        list_name, _ = m.check_rfc1_record(locus_record, variant_record, dict(m.DEFAULT_THRESHOLDS))
        self.assertEqual(list_name, m.CARRIERS)

    def test_longest_non_reference_run_needs_read_support(self):
        consensus = "AAAAG" + "AAGGG" * 6
        self.assertEqual(m.find_longest_non_reference_run_in_consensus(consensus, "5" * 35), 6)
        self.assertEqual(m.find_longest_non_reference_run_in_consensus(consensus, "5" * 20 + "1" * 15), 3)

    def test_samples_without_a_call(self):
        self.assertEqual(check(None, motif_composition({"AAAAG": 5}))[0], m.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertEqual(check("10/28", None)[0], m.SAMPLES_WITHOUT_RFC1_CALL)


def write_expansion_hunter_json(path, sample_id, locus_records):
    """Writes a gzipped ExpansionHunter output JSON with the given locus records."""
    contents = {
        "SampleParameters": {"SampleId": sample_id, "Sex": "Female"},
        "RunInfo": {"AnalysisMode": "optimized-streaming", "CommandLine": "ExpansionHunter --output-motif-composition"},
        "LocusResults": {record["LocusId"]: record for record in locus_records},
        "RunStats": {},
    }
    with gzip.open(path, "wt") as f:
        json.dump(contents, f)


class MainTests(unittest.TestCase):

    def test_main_writes_each_list(self):
        other_locus = {"LocusId": "OTHER", "Coverage": 40.0, "ReadLength": 150, "Variants": {"OTHER": {
            "VariantId": "OTHER", "VariantType": "Repeat", "ReferenceRegion": "chr1:100-120", "RepeatUnit": "CAG",
            "Genotype": "5/5"}}}
        with tempfile.TemporaryDirectory() as temp_dir:
            paths = [os.path.join(temp_dir, f"{name}.json.gz") for name in ("affected", "carrier", "normal", "none")]
            write_expansion_hunter_json(paths[0], "S_affected", [
                other_locus, rfc1_records("40/40", motif_composition({"AAGGG": 1000}), rfc1_call="affected")[0]])
            write_expansion_hunter_json(paths[1], "S_carrier", [rfc1_records(
                "11/60", motif_composition({"AAAAG": 300, "AAGGG": 600}), spanning_reads="(11, 20)")[0]])
            write_expansion_hunter_json(paths[2], "S_normal", [rfc1_records(
                "10/28", motif_composition({"AAAAG": 400}), spanning_reads="(10, 30)")[0]])
            write_expansion_hunter_json(paths[3], "S_none", [other_locus])
            output_path = os.path.join(temp_dir, "out.json")
            with contextlib.redirect_stdout(io.StringIO()):
                m.main(["-o", output_path] + paths)
            with open(output_path) as f:
                output = json.load(f)

        self.assertEqual(output["NumSamplesChecked"], 4)
        self.assertEqual([e["SampleId"] for e in output[m.CANDIDATE_DIAGNOSES]], ["S_affected"])
        self.assertEqual(output[m.CANDIDATE_DIAGNOSES][0]["ExpansionHunterRFC1Call"], "affected")
        self.assertEqual([e["SampleId"] for e in output[m.CARRIERS]], ["S_carrier"])
        self.assertEqual(output[m.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE], [])
        self.assertEqual([e["SampleId"] for e in output[m.SAMPLES_WITHOUT_RFC1_CALL]], ["S_none"])

    def test_unreadable_file_is_listed_without_a_call_instead_of_stopping_the_run(self):
        with mock.patch.object(m, "find_standard_rfc1_record", side_effect=TimeoutError("read timed out")), \
                mock.patch.object(m.time, "sleep"), contextlib.redirect_stdout(io.StringIO()):
            list_name, entry = m.check_json(("gs://bucket/S1.json.gz", "S1", dict(m.DEFAULT_THRESHOLDS)))
        self.assertEqual(list_name, m.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertEqual(entry["SampleId"], "S1")
        self.assertIn("read timed out", entry["Reason"])

    def test_a_read_that_fails_once_is_retried(self):
        reader = mock.Mock(side_effect=[TimeoutError("read timed out"), "header"])
        with mock.patch.object(m.time, "sleep"), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(m.call_with_retries(reader, "gs://bucket/S1.json.gz"), "header")
        self.assertEqual(reader.call_count, 2)

    def test_duplicate_sample_ids_are_an_error(self):
        with self.assertRaisesRegex(ValueError, "S1 is in both a.json and b.json"):
            m.check_that_sample_ids_are_unique(["S1", "S1"], ["a.json", "b.json"])


if __name__ == "__main__":
    unittest.main()
