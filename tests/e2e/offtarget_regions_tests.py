"""End-to-end tests for catalog loci that list OfftargetRegions.

The in-repeat read pairs in these regions count only toward a second genotype, as at loci with off-target region
discovery, and the regions are always read, under every analysis mode, --genotyping-approach and --max-depth.

The fixture under ``tests/e2e/data/offtarget_regions_fixtures`` has a GGCCCC locus (C9LIKE) with an
expanded allele that is visible mostly through in-repeat read pairs placed in its off-target regions, and an
ordinary CAG locus (CHR2_CAG) without off-target regions. See its README.md.

Run from the repo root with:  python3 tests/e2e/offtarget_regions_tests.py -v
"""

import json
import os
import unittest

from e2e_support import (DATA_DIR, OFFTARGET_FIELDS, OFFTARGET_FORMAT_FIELDS, OFFTARGET_IMAGE_SUFFIX,
                         OFFTARGET_READ_VIZ_FIELD, EndToEndTestCase, read_processed_loci, vcf_sample_fields)


FIXTURE_DIR = os.path.join(DATA_DIR, "offtarget_regions_fixtures")
OFFTARGET_LOCUS_ID = "C9LIKE"
ORDINARY_LOCUS_ID = "CHR2_CAG"
# In-repeat read pairs placed in C9LIKE's off-target regions, and those placed at C9LIKE without aligning to it (see
# the fixture's README.md)
OFFTARGET_READ_PAIR_COUNT = 67
UNALIGNED_READ_PAIR_COUNT = 1


class OfftargetRegionsTest(EndToEndTestCase):
    fixture_dir = FIXTURE_DIR

    def write_modified_catalog(self, name, remove_offtarget_regions, offtarget_locus_variant_type=None):
        """Returns the path of a modified copy of the fixture catalog.

        Args:
            name: file name for the copy, inside the test's work directory.
            remove_offtarget_regions: if True, every OfftargetRegions field is removed.
            offtarget_locus_variant_type: if given, the VariantType to set on C9LIKE.
        """
        with open(os.path.join(FIXTURE_DIR, "variant_catalog.json")) as f:
            catalog = json.load(f)
        for locus in catalog:
            if remove_offtarget_regions:
                locus.pop("OfftargetRegions", None)
            if offtarget_locus_variant_type and locus["LocusId"] == OFFTARGET_LOCUS_ID:
                locus["VariantType"] = offtarget_locus_variant_type
        path = os.path.join(self.work_dir, name)
        with open(path, "w") as f:
            json.dump(catalog, f, indent=4)
        return path

    def write_catalog_without_offtarget_regions(self):
        return self.write_modified_catalog("catalog_without_offtarget_regions.json", remove_offtarget_regions=True)

    def offtarget_record(self, prefix):
        return self.locus_results(prefix)[OFFTARGET_LOCUS_ID]["Variants"][OFFTARGET_LOCUS_ID]

    def test_offtarget_regions_change_only_the_genotype_with_offtarget_reads(self):
        common_args = ["--plot-all", "--enable-bamlet-output", "--output-motif-composition", "all-loci"]
        for mode_args in (["--analysis-mode", "seeking"],
                          ["--analysis-mode", "streaming"],
                          ["--analysis-mode", "optimized-streaming"]):
            with self.subTest(mode_args=mode_args):
                name = mode_args[1]
                with_regions = self.run_eh(f"{name}_with_regions", mode_args + common_args)
                without_regions = self.run_eh(f"{name}_without_regions", mode_args + common_args,
                                              catalog=self.write_catalog_without_offtarget_regions())
                record = self.offtarget_record(with_regions)
                self.assertEqual(record["CountOfOfftargetReadPairs"],
                                 OFFTARGET_READ_PAIR_COUNT + UNALIGNED_READ_PAIR_COUNT)
                self.assertTrue(self.offtarget_record(without_regions).keys().isdisjoint(OFFTARGET_FIELDS))
                self.assertEqual(record["Genotype"], "5/41")
                self.assertEqual(record["GenotypeWithOfftargetReads"], "5/101")
                locus = self.locus_results(with_regions)[OFFTARGET_LOCUS_ID]
                self.assertIn("MotifsInAllReads", locus)
                self.assertEqual([haplotype["AlleleSize"] for haplotype in locus["Haplotypes"]], [5, 41])
                for haplotype in locus["Haplotypes"]:
                    self.assertIn("pOk", haplotype)
                outputs = self.outputs_without_offtarget_fields(with_regions)
                _, _, bamlet, images = outputs
                self.assertTrue(bamlet)
                self.assertIn(f".{OFFTARGET_LOCUS_ID}.svg", images)
                self.assertEqual(outputs, self.outputs_without_offtarget_fields(without_regions))

    def test_offtarget_regions_are_always_used(self):
        seeking_prefix = self.run_eh("seeking", ["--analysis-mode", "seeking", "--plot-all"])
        expected_record = self.offtarget_record(seeking_prefix)
        with open(f"{seeking_prefix}.{OFFTARGET_LOCUS_ID}{OFFTARGET_IMAGE_SUFFIX}") as f:
            expected_image = f.read()

        optimized_streaming_outputs = []
        for args in (["--genotyping-approach", "auto"],
                     ["--genotyping-approach", "only-full", "--threads", "2"],
                     ["--genotyping-approach", "only-quick"],
                     ["--genotyping-approach", "only-quick", "--max-depth", "1", "--threads", "2"]):
            with self.subTest(args=args):
                prefix = self.run_eh("optimized" + "".join(args),
                                     ["--analysis-mode", "optimized-streaming", "--plot-all"] + args)
                record = self.offtarget_record(prefix)
                for field in OFFTARGET_FIELDS:
                    self.assertEqual(record[field], expected_record[field])
                with open(f"{prefix}.{OFFTARGET_LOCUS_ID}{OFFTARGET_IMAGE_SUFFIX}") as f:
                    self.assertEqual(f.read(), expected_image)
                locus = self.locus_results(prefix)[OFFTARGET_LOCUS_ID]
                self.assertIn(OFFTARGET_READ_VIZ_FIELD, locus)
                optimized_streaming_outputs.append((locus, self.vcf_records(prefix)[OFFTARGET_LOCUS_ID]))
        for outputs in optimized_streaming_outputs[1:]:
            self.assertEqual(outputs, optimized_streaming_outputs[0])

    def test_vcf_has_the_genotype_with_offtarget_reads(self):
        for mode in ("seeking", "optimized-streaming"):
            with self.subTest(analysis_mode=mode):
                prefix = self.run_eh(mode, ["--analysis-mode", mode])
                record = self.offtarget_record(prefix)
                vcf_records = self.vcf_records(prefix)
                fields = vcf_sample_fields(vcf_records[OFFTARGET_LOCUS_ID])
                self.assertEqual(fields["REPCN"], record["Genotype"])
                self.assertEqual([fields[field] for field in OFFTARGET_FORMAT_FIELDS],
                                 [str(record[field]) for field in OFFTARGET_FIELDS])
                # A repeat that doesn't use off-target regions has none of the fields
                self.assertFalse(set(OFFTARGET_FORMAT_FIELDS)
                                 & set(vcf_sample_fields(vcf_records[ORDINARY_LOCUS_ID])))
                with open(prefix + ".vcf") as f:
                    header = [line for line in f if line.startswith("##FORMAT=")]
                for field in OFFTARGET_FORMAT_FIELDS:
                    self.assertEqual(sum(line.startswith(f"##FORMAT=<ID={field},") for line in header), 1)

    def test_resumed_run_matches_an_uninterrupted_one(self):
        expected_record = self.locus_results(
            self.run_eh("uninterrupted", ["--analysis-mode", "optimized-streaming"]))[OFFTARGET_LOCUS_ID]
        resume_args = ["--analysis-mode", "optimized-streaming", "--resume"]
        # After both loci, so that the resumed run takes the record of C9LIKE from the interrupted one
        aborted_prefix = self.run_eh("resumed", resume_args + ["--internal-abort-after-loci", "2"], expect_success=False)
        # A run that wasn't aborted would have finished and removed its processed-loci list
        self.assertEqual(sorted(read_processed_loci(aborted_prefix)), [OFFTARGET_LOCUS_ID, ORDINARY_LOCUS_ID])
        prefix = self.run_eh("resumed", resume_args)
        self.assertEqual(expected_record, self.locus_results(prefix)[OFFTARGET_LOCUS_ID])

    def test_locus_without_offtarget_regions_is_unaffected(self):
        # CHR2_CAG shares chr2 with one of C9LIKE's off-target regions; its record must not depend on whether
        # C9LIKE lists them.
        args = ["--analysis-mode", "optimized-streaming"]
        with_regions = self.locus_results(self.run_eh("optimized", args))
        without_regions = self.locus_results(self.run_eh(
            "optimized_without_offtarget_regions", args, catalog=self.write_catalog_without_offtarget_regions()))
        self.assertEqual(with_regions[ORDINARY_LOCUS_ID], without_regions[ORDINARY_LOCUS_ID])

    def test_offtarget_regions_of_a_common_repeat_are_ignored(self):
        # Off-target read pairs count only toward a RareRepeat, so optimized-streaming mode genotypes a plain Repeat
        # from its streamed reads as if it listed no off-target regions.
        args = ["--analysis-mode", "optimized-streaming", "--genotyping-approach", "only-full"]
        with_regions = self.locus_results(self.run_eh("with_regions", args, catalog=self.write_modified_catalog(
            "common_repeat_with_regions.json", remove_offtarget_regions=False, offtarget_locus_variant_type="Repeat")))
        without_regions = self.locus_results(self.run_eh("without_regions", args, catalog=self.write_modified_catalog(
            "common_repeat_without_regions.json", remove_offtarget_regions=True, offtarget_locus_variant_type="Repeat")))
        self.assertEqual(with_regions[OFFTARGET_LOCUS_ID], without_regions[OFFTARGET_LOCUS_ID])

    def test_a_rare_repeat_without_offtarget_regions_is_treated_as_a_repeat(self):
        for args in ([], ["--discover-offtarget-regions"]):
            with self.subTest(args=args):
                records = {}
                for variant_type in ("RareRepeat", "Repeat"):
                    record = self.offtarget_record(self.run_eh(
                        variant_type + "".join(args), ["--analysis-mode", "seeking"] + args,
                        catalog=self.write_modified_catalog(f"{variant_type}.json", remove_offtarget_regions=True,
                                                            offtarget_locus_variant_type=variant_type)))
                    self.assertEqual(record.pop("VariantSubtype"), variant_type)
                    records[variant_type] = record
                self.assertEqual(records["RareRepeat"], records["Repeat"])
                self.assertEqual("GenotypeWithOfftargetReads" in records["RareRepeat"], bool(args))

    def test_a_locus_that_cannot_be_decoded_does_not_abort_the_run(self):
        # LocusStructures aren't checked when the catalog is loaded, so the fast path's decode of a malformed one
        # (here lowercase, as when copied from soft-masked reference sequence) must leave the locus to the full
        # genotyper, which logs the error and gives the locus a LocusSkippedReason, instead of aborting the run.
        with open(os.path.join(FIXTURE_DIR, "variant_catalog.json")) as f:
            catalog = json.load(f)
        for locus in catalog:
            if locus["LocusId"] == ORDINARY_LOCUS_ID:
                locus["LocusStructure"] = locus["LocusStructure"].lower()
        catalog_path = os.path.join(self.work_dir, "catalog_with_a_malformed_locus.json")
        with open(catalog_path, "w") as f:
            json.dump(catalog, f)
        prefix = self.run_eh("malformed_locus", ["--analysis-mode", "optimized-streaming"], catalog=catalog_path)
        error_record = {"LocusId": ORDINARY_LOCUS_ID,
                        "LocusSkippedReason": "locus_definition_invalid_locus_structure"}
        self.assertEqual(self.locus_results(prefix)[ORDINARY_LOCUS_ID], error_record)
        self.assertIn("Genotype", self.locus_results(prefix)[OFFTARGET_LOCUS_ID]["Variants"][OFFTARGET_LOCUS_ID])
        prefix = self.run_eh("malformed_locus_skip_missing", [
            "--analysis-mode", "optimized-streaming", "--skip-missing-genotypes"], catalog=catalog_path)
        self.assertEqual(list(self.locus_results(prefix)), [OFFTARGET_LOCUS_ID])
        # The same under only-quick, which runs no full genotyper
        only_quick = ["--analysis-mode", "optimized-streaming", "--genotyping-approach", "only-quick"]
        prefix = self.run_eh("malformed_locus_only_quick", only_quick, catalog=catalog_path)
        self.assertEqual(self.locus_results(prefix)[ORDINARY_LOCUS_ID], error_record)
        prefix = self.run_eh("malformed_locus_only_quick_skip_missing", only_quick + ["--skip-missing-genotypes"],
                             catalog=catalog_path)
        self.assertEqual(list(self.locus_results(prefix)), [OFFTARGET_LOCUS_ID])

    def test_offtarget_regions_on_a_contig_missing_from_the_reads_are_ignored(self):
        # A region on a contig the BAM header lacks (e.g. a decoy contig) holds no reads, so the locus is genotyped
        # from its other regions instead of being skipped
        with open(os.path.join(FIXTURE_DIR, "variant_catalog.json")) as f:
            catalog = json.load(f)
        for locus in catalog:
            if locus["LocusId"] == OFFTARGET_LOCUS_ID:
                locus["OfftargetRegions"].append("chrUn_decoy:1000-1500")
        catalog_path = os.path.join(self.work_dir, "catalog_with_a_region_on_a_missing_contig.json")
        with open(catalog_path, "w") as f:
            json.dump(catalog, f)
        for mode in ("seeking", "optimized-streaming"):
            with self.subTest(analysis_mode=mode):
                args = ["--analysis-mode", mode]
                self.assertEqual(
                    self.locus_results(self.run_eh(f"{mode}_with_missing_contig", args, catalog=catalog_path)),
                    self.locus_results(self.run_eh(mode, args)))


if __name__ == "__main__":
    unittest.main()
