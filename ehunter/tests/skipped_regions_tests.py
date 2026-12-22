"""End-to-end test that skipping the reads between loci doesn't change the results in optimized-streaming mode.

After its first pass over the whole file, this mode only streams the reads around the loci, and skips a gap between two
loci if it is longer than the average span of 10,000 reads, which is 50kb in ``ehunter/tests/data/skipped_regions_fixtures``
(see make_fixture.py). The test compares the results for two loci 80kb apart with and without other loci between them that
leave no gap long enough to skip.

Run from the repo root with:  python3 ehunter/tests/skipped_regions_tests.py -v
"""

import json
import os
import shutil
import subprocess
import tempfile
import unittest

from resume_tests import find_binary


FIXTURE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "skipped_regions_fixtures")
LOCUS_STARTS = [10_000, 36_000, 63_000, 90_000]
REPEAT_COUNT = 15


class SkippedRegionsTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.binary = find_binary()

    def setUp(self):
        self.work_dir = tempfile.mkdtemp(prefix="eh_skipped_regions_test_")
        self.addCleanup(shutil.rmtree, self.work_dir, ignore_errors=True)

    def run_eh(self, name, locus_starts, extra_args):
        """Genotypes the loci at the given positions and returns the LocusResults of the JSON output."""
        prefix = os.path.join(self.work_dir, name)
        with open(prefix + ".catalog.json", "w") as f:
            json.dump([{
                "LocusId": f"locus{start}",
                "LocusStructure": "(CAG)*",
                "ReferenceRegion": f"chr1:{start}-{start + 3 * REPEAT_COUNT}",
                "VariantType": "Repeat",
            } for start in locus_starts], f)
        result = subprocess.run([
            self.binary,
            "--reads", os.path.join(FIXTURE_DIR, "reads.cram"),
            "--reference", os.path.join(FIXTURE_DIR, "reference.fa"),
            "--variant-catalog", prefix + ".catalog.json",
            "--output-prefix", prefix,
            "--analysis-mode", "optimized-streaming",
        ] + extra_args, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with open(prefix + ".json") as f:
            return json.load(f)["LocusResults"]

    def test_results_are_the_same_with_and_without_skipping(self):
        for threads in "1", "2":
            for approach in "auto", "only-full":
                with self.subTest(threads=threads, approach=approach):
                    args = ["--threads", threads, "--genotyping-approach", approach]
                    with_skipping = self.run_eh("skipping", [LOCUS_STARTS[0], LOCUS_STARTS[-1]], args)
                    without_skipping = self.run_eh("no_skipping", LOCUS_STARTS, args)
                    self.assertEqual(len(without_skipping), len(LOCUS_STARTS))
                    self.assertEqual(with_skipping, {k: without_skipping[k] for k in with_skipping})
                    for locus_results in with_skipping.values():
                        self.assertGreater(locus_results["Coverage"], 20)
                        for variant in locus_results["Variants"].values():
                            self.assertEqual(variant["Genotype"], f"{REPEAT_COUNT}/{REPEAT_COUNT}")


if __name__ == "__main__":
    unittest.main()
