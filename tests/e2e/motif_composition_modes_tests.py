"""End-to-end tests for --output-motif-composition and the catalog's OutputMotifComposition in each analysis mode.

Uses the fixture under ``tests/e2e/data/parallel_processing_fixtures`` (see its README.md). Not every read pair there
lies inside its locus's window: one CHR1_CAG pair has a read about 1,500 bp upstream of the locus, beyond the default
1,000 bp region extension, and six CHR2_CCG pairs have their mates on chr5. Both modes recover these distant mates, so
seeking and optimized-streaming modes are expected to count motifs from the same read pairs on this fixture and must
write the same motif counts.

Run from the repo root with:  python3 tests/e2e/motif_composition_modes_tests.py -v
"""

import json
import os
import unittest

from e2e_support import EndToEndTestCase


# The fields that come with motif composition
LOCUS_FIELDS = ("MotifsInAllReads", "MotifPairsInAllReads")
HAPLOTYPE_FIELDS = ("Motifs", "MotifPairs", "LPS", "LPSRange")


def motif_counts(locus_results):
    """Returns {LocusId: the motif counts of all reads and of each allele, or None if there are none}."""
    return {
        locus_id: ([locus[field] for field in LOCUS_FIELDS],
                   [[haplotype.get(field) for field in ("Motifs", "MotifPairs")]
                    for haplotype in locus.get("Haplotypes", [])])
        if LOCUS_FIELDS[0] in locus else None
        for locus_id, locus in locus_results.items()
    }


class MotifCompositionModesTest(EndToEndTestCase):

    def test_seeking_mode_matches_optimized_streaming(self):
        seeking_prefix = self.run_eh("seeking", [
            "--output-motif-composition", "all-loci", "--analysis-mode", "seeking", "--threads", "2"])
        optimized_prefix = self.run_eh("optimized", [
            "--output-motif-composition", "all-loci", "--analysis-mode", "optimized-streaming"])

        seeking = motif_counts(self.locus_results(seeking_prefix))
        # CHR1_CAG, CHR2_CCG and the repeat of CHR4_MULTI have reads; CHR3_GAA has none and gets empty counts.
        for locus_id in "CHR1_CAG", "CHR2_CCG", "CHR4_MULTI":
            self.assertTrue(all(seeking[locus_id][0]), locus_id)
        self.assertEqual(seeking["CHR3_GAA"], ([{}, {}], []))
        self.assertEqual(seeking, motif_counts(self.locus_results(optimized_prefix)))

    def test_streaming_mode_matches_the_mode_it_runs_as(self):
        options = ["--output-motif-composition", "all-loci", "--analysis-mode"]
        streaming = self.locus_results(self.run_eh("streaming", options + ["streaming"]))
        self.assertTrue(all(motif_counts(streaming)["CHR1_CAG"][0]))
        self.assertEqual(streaming, self.locus_results(self.run_eh("optimized", options + [
            "optimized-streaming", "--genotyping-approach", "only-full", "--max-depth", "0"])))

    def write_catalog(self, **fields_of_loci):
        """Writes the fixture's catalog with fields added to some loci, given as LocusId={field: value}."""
        with open(os.path.join(self.fixture_dir, "variant_catalog.json")) as f:
            catalog = json.load(f)
        path = os.path.join(self.work_dir, "catalog.json")
        with open(path, "w") as f:
            json.dump([{**locus, **fields_of_loci.get(locus["LocusId"], {})} for locus in catalog], f)
        return path

    def test_catalog_chooses_the_loci_unless_the_option_is_given(self):
        catalog = self.write_catalog(
            CHR1_CAG={"OutputMotifComposition": True}, CHR2_CCG={"OutputMotifComposition": False})
        for mode in "seeking", "optimized-streaming", "streaming":
            with self.subTest(mode=mode):
                all_loci = self.locus_results(self.run_eh("all", [
                    "--analysis-mode", mode, "--output-motif-composition", "all-loci"]))

                def run(*options):
                    with open(self.run_eh("out", ["--analysis-mode", mode, *options], catalog=catalog) + ".json") as f:
                        output = json.load(f)
                    return output["LocusResults"], output["RunInfo"].get("MotifCompositionEnabled")

                # Only CHR1_CAG has the fields that come with motif composition, with the same values as in all-loci mode
                expected = json.loads(json.dumps(all_loci))
                for locus_id, locus in expected.items():
                    if locus_id != "CHR1_CAG":
                        for record, fields in [(locus, LOCUS_FIELDS), *(
                                (haplotype, HAPLOTYPE_FIELDS) for haplotype in locus.get("Haplotypes", []))]:
                            for field in fields:
                                record.pop(field, None)
                self.assertIn("LPS", expected["CHR1_CAG"]["Haplotypes"][0])
                self.assertEqual(run(), (expected, True))

                # The longest pure segments are still there without the consensus sequences they are estimated from
                for locus in expected.values():
                    for haplotype in locus.get("Haplotypes", []):
                        haplotype.pop("ConsensusSequence", None)
                        haplotype.pop("ConsensusSequenceReadSupport", None)
                self.assertEqual(run("--disable-consensus-sequences"), (expected, True))

                self.assertEqual(run("--output-motif-composition", "all-loci"), (all_loci, True))
                # No locus of the catalog has KnownMotifs, and none has reads with other motifs
                for option, expected_enabled in (
                        ("never", None), ("loci-with-known-motifs", None), ("loci-with-non-ref-motifs", True)):
                    results, enabled = run("--output-motif-composition", option)
                    self.assertEqual(
                        ([counts for counts in motif_counts(results).values() if counts], enabled),
                        ([], expected_enabled), option)

    def test_catalog_field_at_a_motif_too_long_for_the_reads_gets_a_warning(self):
        # The reads are 150 bp long
        catalog = self.write_catalog(CHR1_CAG={"LocusStructure": f"({'CAG' * 17})*", "OutputMotifComposition": True})
        prefix = os.path.join(self.work_dir, "out")
        result = self.run_process(prefix, [], catalog=catalog)
        self.assertIn('Locus CHR1_CAG: ignoring "OutputMotifComposition": true, since the motif (51 bp) is longer than a '
                      "third of the read length (150 bp)", result.stdout + result.stderr)
        self.assertIsNone(motif_counts(self.locus_results(prefix))["CHR1_CAG"])


if __name__ == "__main__":
    unittest.main()
