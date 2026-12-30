"""End-to-end tests for MissingGenotypeReason, which says why a variant has no Genotype, and LocusSkippedReason, which
says why a locus was skipped.

The fixture has 5 variants at 4 loci. CHR3_GAA has no reads, and CHR4_MULTI has two variants, so the quick genotyper
can't genotype it.

Run from the repo root with:  python3 tests/e2e/missing_genotype_reason_tests.py -v
"""

import json
import os
import unittest

from e2e_support import EndToEndTestCase

SEEKING = ["--analysis-mode", "seeking"]
ONLY_FULL = ["--analysis-mode", "optimized-streaming", "--genotyping-approach", "only-full"]


class MissingGenotypeReasonTest(EndToEndTestCase):
    def reasons(self, name, extra_args):
        """Runs ExpansionHunter and returns {VariantId: its MissingGenotypeReason, or None if it has a Genotype}."""
        reasons = {}
        for locus in self.locus_results(self.run_eh(name, extra_args)).values():
            for variant_id, variant in locus["Variants"].items():
                self.assertNotEqual("Genotype" in variant, "MissingGenotypeReason" in variant, variant)
                reasons[variant_id] = variant.get("MissingGenotypeReason")
        return reasons

    def test_low_coverage(self):
        for mode in "seeking", "optimized-streaming":
            with self.subTest(mode=mode):
                reasons = self.reasons(mode, ["--analysis-mode", mode])
                self.assertEqual(len(reasons), 5)
                self.assertEqual({variant_id: reason for variant_id, reason in reasons.items() if reason},
                                 {"CHR3_GAA": "low_coverage"})

    def test_min_locus_coverage(self):
        for name, options in (
                ("seeking", SEEKING),
                ("only_full", ONLY_FULL)):
            with self.subTest(name=name):
                self.assertEqual(list(self.reasons(name, options + ["--min-locus-coverage", "1000"]).values()),
                                 ["low_coverage"] * 5)

    def test_locus_that_the_quick_genotyper_cannot_genotype(self):
        prefix = self.run_eh("only_quick", [
            "--analysis-mode", "optimized-streaming", "--genotyping-approach", "only-quick"])
        self.assertEqual(self.locus_results(prefix)["CHR4_MULTI"],
                         {"LocusId": "CHR4_MULTI", "LocusSkippedReason": "only_quick"})

    def test_loci_skipped_while_loading_the_catalog(self):
        catalog_path = os.path.join(self.work_dir, "catalog.json")
        with open(os.path.join(self.fixture_dir, "variant_catalog.json")) as f:
            catalog = json.load(f)
        # chr1 is 5,545 bp long, and the reads are 150 bp
        reasons = {}
        for locus_id, motif, region, reason in (
                ("A_NEAR_END", "CAG", "chr1:5000-5030", "too_close_to_contig_end"),
                ("LONG_MOTIF", 76 * "A", "chr1:2000-2076", "motif_is_too_long"),
                ("NO_CONTIG", "CAG", "chr9:2000-2030", "contig_not_in_reads_file"),
                ("WIDE", "CAG", "chr1:2000-2301", "reference_region_is_too_wide")):
            catalog.append({"LocusId": locus_id, "LocusStructure": f"({motif})*", "ReferenceRegion": region,
                            "VariantType": "Repeat"})
            reasons[locus_id] = reason
        with open(catalog_path, "w") as f:
            json.dump(catalog, f)
        expected = {locus_id: {"LocusId": locus_id, "LocusSkippedReason": reason}
                    for locus_id, reason in reasons.items()}
        for mode in "seeking", "optimized-streaming":
            for name, options, are_written in (
                    ("default", [], True), ("skip_hom_ref", ["--skip-hom-ref"], True),
                    ("skip_missing_genotypes", ["--skip-missing-genotypes"], False)):
                with self.subTest(mode=mode, name=name):
                    options = ["--analysis-mode", mode] + options
                    loci = self.locus_results(self.run_eh("with_them", options, catalog=catalog_path))
                    self.assertEqual({locus_id: loci.pop(locus_id) for locus_id in expected if locus_id in loci},
                                     expected if are_written else {})
                    self.assertEqual(loci, self.locus_results(self.run_eh("without_them", options)))
            for max_width, skipped in ("0", False), ("2.01", False), ("2", True), ("0.6", True):
                with self.subTest(mode=mode, max_width=max_width):
                    loci = self.locus_results(self.run_eh("max_width", [
                        "--analysis-mode", mode, "--max-locus-width-in-read-lengths", max_width], catalog=catalog_path))
                    self.assertEqual(loci["WIDE"] == expected["WIDE"], skipped)
                    self.assertEqual("Variants" in loci["WIDE"], not skipped)
                    self.assertEqual(loci["LONG_MOTIF"], expected["LONG_MOTIF"])

    def test_problems_with_the_catalog_record(self):
        with open(os.path.join(self.fixture_dir, "variant_catalog.json")) as f:
            catalog = {locus["LocusId"]: locus for locus in json.load(f)}
        for name, locus_id, fields, reason in (
                ("lowercase", "CHR1_CAG", {"LocusStructure": "(cag)*"},
                 "locus_definition_invalid_locus_structure"),
                ("lowercase_without_reads", "CHR3_GAA", {"LocusStructure": "(gaa)*"},
                 "locus_definition_invalid_locus_structure"),
                ("too_few_regions", "CHR1_CAG", {"LocusStructure": "(CAG)*(CCG)*"},
                 "locus_definition_lists_dont_match"),
                ("too_few_ids", "CHR4_MULTI", {"VariantId": ["SNV"]}, "locus_definition_lists_dont_match"),
                ("wrong_type", "CHR1_CAG", {"VariantType": "SmallVariant"}, "locus_definition_invalid_variant_type"),
                ("two_rare_repeats", "CHR4_MULTI", {
                    "LocusStructure": "(A)*CCCC(ATTCT)*", "VariantType": ["RareRepeat", "RareRepeat"]},
                 "locus_definition_invalid_variant_type"),
                ("on_two_contigs", "CHR4_MULTI", {"ReferenceRegion": ["chr4:1400-1401", "chr1:1405-1475"]},
                 "locus_definition_reference_regions_too_far_apart"),
                ("not_in_the_reference", "CHR1_CAG", {"LocusStructure": "(A|T)", "VariantType": "SmallVariant"},
                 "locus_definition_ref_bases_mismatch_reference"),
                ("error_rate", "CHR4_MULTI", {"ErrorRate": 2}, "locus_definition_invalid_genotyping_parameter")):
            catalog_path = os.path.join(self.work_dir, f"{name}_catalog.json")
            with open(catalog_path, "w") as f:
                json.dump(list({**catalog, locus_id: {**catalog[locus_id], **fields}}.values()), f)
            for mode, options in ("seeking", SEEKING), ("only_full", ONLY_FULL):
                with self.subTest(name=name, mode=mode):
                    loci = self.locus_results(self.run_eh(f"{name}_{mode}", options, catalog=catalog_path))
                    self.assertEqual(loci[locus_id], {"LocusId": locus_id, "LocusSkippedReason": reason})
                    self.assertEqual(set(loci), set(catalog))
                    loci = self.locus_results(self.run_eh(
                        f"{name}_{mode}_skip", options + ["--skip-missing-genotypes"], catalog=catalog_path))
                    self.assertNotIn(locus_id, loci)

    def test_problems_with_the_reference(self):
        # Ns in the left flank of CHR1_CAG, no chr2, and a chr3 that ends within CHR3_GAA, which has no reads
        with open(os.path.join(self.fixture_dir, "reference.fa")) as f:
            contigs = dict(contig.split("\n", 1) for contig in f.read().split(">")[1:])
        contigs = {name: sequence.replace("\n", "") for name, sequence in contigs.items()}
        contigs["chr1"] = contigs["chr1"][:1400] + 6 * "N" + contigs["chr1"][1406:]
        del contigs["chr2"]
        contigs["chr3"] = contigs["chr3"][:1210]
        fixture_dir = os.path.join(self.work_dir, "fixture")
        os.mkdir(fixture_dir)
        for name in "reads.bam", "reads.bam.bai", "variant_catalog.json":
            os.symlink(os.path.join(self.fixture_dir, name), os.path.join(fixture_dir, name))
        with open(os.path.join(fixture_dir, "reference.fa"), "w") as f:
            f.writelines(f">{name}\n{sequence}\n" for name, sequence in contigs.items())
        for mode, options in ("seeking", SEEKING), ("only_full", ONLY_FULL):
            with self.subTest(mode=mode):
                loci = self.locus_results(self.run_eh(f"reference_{mode}", options, fixture_dir=fixture_dir))
                self.assertEqual({locus_id: locus.get("LocusSkippedReason") for locus_id, locus in loci.items()}, {
                    "CHR1_CAG": "too_many_Ns_in_flanks", "CHR2_CCG": "contig_not_in_reference_fasta",
                    "CHR3_GAA": "contig_not_in_reference_fasta", "CHR4_MULTI": None})


if __name__ == "__main__":
    unittest.main()
