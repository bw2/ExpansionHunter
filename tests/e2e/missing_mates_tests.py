"""End-to-end tests for reads whose mate is mapped but missing from the read file.

Uses ``reads_missing_mates.bam`` from ``tests/e2e/data/parallel_processing_fixtures`` (see
make_missing_mates_fixture.py): reads.bam with one read of some pairs left out, as in a region-subset or MAPQ-filtered
file. Seeking mode analyzes a read whose mate it can't find on its own, so the streaming modes must use these reads too
and write the same records. --analysis-mode streaming runs as optimized-streaming with only-full genotyping,
which needs a coordinate-sorted, indexed file, so the C++ test of name-sorted input (which only
C++ streaming mode accepted) is gone.

Run from the repo root with:  python3 tests/e2e/missing_mates_tests.py -v
"""

import unittest

from e2e_support import EndToEndTestCase


class MissingMatesTest(EndToEndTestCase):
    reads = "reads_missing_mates.bam"

    def genotype(self, name, extra_args):
        """Runs ExpansionHunter on reads_missing_mates.bam and returns the LocusResults of its JSON output."""
        return self.locus_results(self.run_eh(name, extra_args))

    def test_streaming_matches_seeking(self):
        self.assertEqual(
            self.genotype("seeking", ["--analysis-mode", "seeking"]),
            self.genotype("streaming", ["--analysis-mode", "streaming"]))

    def test_optimized_streaming_full_genotyping_matches_seeking(self):
        seeking = self.genotype("seeking", ["--analysis-mode", "seeking"])
        # --threads 2 genotypes each contig separately, so a missing mate is also only known at the end of a contig
        for threads in ("1", "2"):
            with self.subTest(threads=threads):
                self.assertEqual(seeking, self.genotype(f"only_full_{threads}", [
                    "--analysis-mode", "optimized-streaming", "--genotyping-approach", "only-full",
                    "--threads", threads]))

    def test_optimized_streaming_fast_genotyping_uses_reads_with_missing_mates(self):
        seeking = self.genotype("seeking", ["--analysis-mode", "seeking"])
        auto = self.genotype("auto_1", ["--analysis-mode", "optimized-streaming", "--threads", "1"])
        self.assertEqual(auto, self.genotype("auto_2", ["--analysis-mode", "optimized-streaming", "--threads", "2"]))
        # The coverage check below would also pass if every locus fell back to full genotyping
        self.assertEqual(
            {variant_id for record in auto.values() for variant_id, variant in record["Variants"].items()
             if variant.get("QuickGenotype")},
            {"CHR1_CAG", "CHR2_CCG"})
        # The fast genotyper counts reads differently from the full one, but estimates the same coverage from the same
        # reads
        self.assertEqual(
            {locus_id: record["Coverage"] for locus_id, record in seeking.items()},
            {locus_id: record["Coverage"] for locus_id, record in auto.items()})


if __name__ == "__main__":
    unittest.main()
