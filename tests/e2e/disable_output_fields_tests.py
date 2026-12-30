"""End-to-end tests of the JSON fields that --disable-quality-metrics and --disable-consensus-sequences leave out, and
of what is written about the haplotypes of a locus with two repeats.

Run from the repo root with:  python3 tests/e2e/disable_output_fields_tests.py -v
"""

import json
import os
import unittest

from e2e_support import EndToEndTestCase

# The CAG repeat of the fixture's CHR1_CAG with the CGCG that follows 11 bases later as a second repeat
TWO_REPEATS_LOCUS = {
    "LocusId": "TWO_REPEATS",
    "LocusStructure": "(CAG)*CCTTAGTAGAG(CG)*",
    "ReferenceRegion": ["chr1:1500-1545", "chr1:1556-1560"],
    "VariantType": ["Repeat", "Repeat"],
    "VariantId": ["CAG", "CG"],
}
QUALITY_METRICS = {
    "Depth", "HighQualityUnambiguousReads", "LeftFlankNormalizedDepth", "MeanDeletedBasesWithinRepeats",
    "MeanInsertedBasesWithinRepeats", "PredictedLengthCorrectionFactor", "QD", "ReadRepeatPurity",
    "RightFlankNormalizedDepth", "StrandBiasBinomialPhred", "pOk", "pTooLong", "pTooShort",
}


class DisableOutputFieldsTest(EndToEndTestCase):
    def setUp(self):
        super().setUp()
        with open(os.path.join(self.fixture_dir, "variant_catalog.json")) as f:
            catalog = json.load(f)
        self.catalog = os.path.join(self.work_dir, "catalog.json")
        with open(self.catalog, "w") as f:
            json.dump(catalog + [TWO_REPEATS_LOCUS], f)

    def check_only_these_fields_are_left_out(self, disable_option, haplotype_fields, variant_fields=frozenset()):
        for name, options in (
                ("seeking", ["--analysis-mode", "seeking"]),
                ("auto", ["--analysis-mode", "optimized-streaming"]),
                ("only_full", ["--analysis-mode", "optimized-streaming", "--genotyping-approach", "only-full"])):
            with self.subTest(name=name):
                options += ["--output-motif-composition", "all-loci", "--output-flanking-variants"]
                with_fields = self.locus_results(self.run_eh(name, options, catalog=self.catalog))
                without_fields = self.locus_results(
                    self.run_eh(f"{name}_disabled", options + [disable_option], catalog=self.catalog))
                self.assertLessEqual(variant_fields, set(with_fields["CHR1_CAG"]["Variants"]["CHR1_CAG"]))
                # QD and the flank-normalized depths are only computed by the full genotyper
                self.assertLessEqual(
                    haplotype_fields - {"QD", "LeftFlankNormalizedDepth", "RightFlankNormalizedDepth"} | {"LPS"},
                    set(with_fields["CHR1_CAG"]["Haplotypes"][0]))
                for locus in with_fields.values():
                    haplotypes = locus.get("Haplotypes", [])
                    alleles = [allele for haplotype in haplotypes for allele in haplotype.get("Repeats", {}).values()]
                    for records, fields in ((locus["Variants"].values(), variant_fields),
                                            (haplotypes + alleles, haplotype_fields)):
                        for record in records:
                            for field in fields:
                                record.pop(field, None)
                self.assertEqual(without_fields, with_fields)

    def test_disable_quality_metrics(self):
        self.check_only_these_fields_are_left_out(
            "--disable-quality-metrics", QUALITY_METRICS, {"ReferenceRepeatPurity"})

    def test_disable_consensus_sequences(self):
        self.check_only_these_fields_are_left_out(
            "--disable-consensus-sequences", {"ConsensusSequence", "ConsensusSequenceReadSupport"})

    def test_locus_with_two_repeats_has_a_consensus_sequence_and_flanking_variants_of_each_haplotype(self):
        for analysis_mode in "seeking", "optimized-streaming":
            with self.subTest(analysis_mode=analysis_mode):
                options = ["--analysis-mode", analysis_mode, "--output-flanking-variants"]
                loci = self.locus_results(self.run_eh(analysis_mode, options, catalog=self.catalog))
                locus = loci["TWO_REPEATS"]
                # Both repeats are homozygous, so there is one haplotype
                [haplotype] = locus["Haplotypes"]
                self.assertEqual(
                    {variant_id: [allele["AlleleSize"]] * 2 for variant_id, allele in haplotype["Repeats"].items()},
                    {variant_id: [int(size) for size in variant["Genotype"].split("/")]
                     for variant_id, variant in locus["Variants"].items()})
                self.assertEqual(
                    haplotype["ConsensusSequence"],
                    "CAG" * haplotype["Repeats"]["CAG"]["AlleleSize"] + "CCTTAGTAGAG"
                    + "CG" * haplotype["Repeats"]["CG"]["AlleleSize"])
                self.assertEqual(len(haplotype["ConsensusSequence"]), len(haplotype["ConsensusSequenceReadSupport"]))
                # The reads don't differ from the reference in the flanks
                self.assertEqual(
                    (haplotype["FlankingVariants"], haplotype["FlankingVariantsRegion"]), ({}, "chr1:1445-1895"))


if __name__ == "__main__":
    unittest.main()
