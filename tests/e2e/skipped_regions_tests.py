"""End-to-end test that skipping the reads between loci doesn't change the results in optimized-streaming mode.

After its first pass over the whole file, this mode only streams the reads around the loci, and skips a gap between two
loci if it is longer than the average span of 10,000 reads, which is 50kb in ``tests/e2e/data/skipped_regions_fixtures``
(see make_fixture.py). The test compares the results for two loci 80kb apart with and without other loci between them that
leave no gap long enough to skip.

Run from the repo root with:  python3 tests/e2e/skipped_regions_tests.py -v
"""

import json
import os
import unittest

from e2e_support import DATA_DIR, EndToEndTestCase


LOCUS_STARTS = [10_000, 36_000, 63_000, 90_000]
REPEAT_COUNT = 15


class SkippedRegionsTest(EndToEndTestCase):
    fixture_dir = os.path.join(DATA_DIR, "skipped_regions_fixtures")
    reads = "reads.cram"

    def genotype(self, name, locus_starts, extra_args):
        """Genotypes the loci at the given positions and returns the LocusResults of the JSON output."""
        catalog = os.path.join(self.work_dir, f"{name}.catalog.json")
        with open(catalog, "w") as f:
            json.dump([{
                "LocusId": f"locus{start}",
                "LocusStructure": "(CAG)*",
                "ReferenceRegion": f"chr1:{start}-{start + 3 * REPEAT_COUNT}",
                "VariantType": "Repeat",
            } for start in locus_starts], f)
        return self.locus_results(self.run_eh(
            name, ["--analysis-mode", "optimized-streaming"] + extra_args, catalog=catalog))

    def test_results_are_the_same_with_and_without_skipping(self):
        for threads in "1", "2":
            for approach in "auto", "only-full":
                with self.subTest(threads=threads, approach=approach):
                    args = ["--threads", threads, "--genotyping-approach", approach]
                    outer_starts = [LOCUS_STARTS[0], LOCUS_STARTS[-1]]
                    with_skipping = self.genotype("skipping", outer_starts, args)
                    without_skipping = self.genotype("no_skipping", LOCUS_STARTS, args)
                    self.assertEqual(len(without_skipping), len(LOCUS_STARTS))
                    self.assertEqual(
                        with_skipping, {f"locus{start}": without_skipping[f"locus{start}"] for start in outer_starts})
                    for locus_results in with_skipping.values():
                        self.assertGreater(locus_results["Coverage"], 20)
                        for variant in locus_results["Variants"].values():
                            self.assertEqual(variant["Genotype"], f"{REPEAT_COUNT}/{REPEAT_COUNT}")


if __name__ == "__main__":
    unittest.main()
