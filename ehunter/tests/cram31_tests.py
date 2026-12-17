"""End-to-end tests for reading CRAM 3.1 input on ExpansionHunter's worker threads.

Uses ``reads_cram31.cram`` from ``ehunter/tests/data/parallel_processing_fixtures`` (see make_cram31_fixture.py): the
reads of reads.bam as CRAM 3.1, with quality scores compressed by rANS 32x16 order-1. On macOS, decoding them on a
std::thread overflowed its 512 KB stack and crashed seeking mode, and optimized-streaming mode with --threads > 1, with
SIGBUS. Their worker threads are now LargeStackThreads.

Run from the repo root with:  python3 ehunter/tests/cram31_tests.py -v
"""

import json
import os
import shutil
import subprocess
import tempfile
import unittest

from resume_tests import find_binary


TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
FIXTURE_DIR = os.path.join(TESTS_DIR, "data", "parallel_processing_fixtures")

# The fixture's genotypes (README.md); CHR3_GAA has no reads and gets no Genotype
EXPECTED_GENOTYPES = {
    "CHR1_CAG": "15/15",
    "CHR2_CCG": "12/12",
    "CHR3_GAA": None,
    "CHR4_MULTI_chr4:1400-1401": "0/0",
    "CHR4_MULTI_chr4:1405-1475": "14/14",
}


def load_locus_results(prefix):
    """Returns the LocusResults record of a run's JSON output."""
    with open(prefix + ".json") as f:
        return json.load(f)["LocusResults"]


def genotypes(locus_results):
    """Returns {VariantId: Genotype or None} from a LocusResults record."""
    return {
        variant_id: variant.get("Genotype")
        for locus in locus_results.values()
        for variant_id, variant in locus["Variants"].items()
    }


class Cram31Test(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.binary = find_binary()
        print(f"\nTesting binary: {cls.binary}")
        if cls.binary is None:
            raise unittest.SkipTest("no ExpansionHunter binary found under ehunter/build*/")

    def setUp(self):
        self.work_dir = tempfile.mkdtemp(prefix="eh_cram31_test_")
        self.addCleanup(shutil.rmtree, self.work_dir, ignore_errors=True)

    def run_eh_on_cram31(self, analysis_mode, threads):
        """Runs ExpansionHunter on reads_cram31.cram, checks that it succeeded, and returns its LocusResults."""
        prefix = os.path.join(self.work_dir, f"{analysis_mode}_{threads}_threads")
        result = subprocess.run([
            self.binary,
            "--reads", os.path.join(FIXTURE_DIR, "reads_cram31.cram"),
            "--reference", os.path.join(FIXTURE_DIR, "reference.fa"),
            "--variant-catalog", os.path.join(FIXTURE_DIR, "variant_catalog.json"),
            "--output-prefix", prefix,
            "--analysis-mode", analysis_mode,
            "--threads", str(threads),
        ], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return load_locus_results(prefix)

    def test_seeking_mode_genotypes_cram31_input(self):
        # Seeking mode reads on a worker thread even with --threads 1
        self.assertEqual(genotypes(self.run_eh_on_cram31("seeking", 1)), EXPECTED_GENOTYPES)

    def test_multithreaded_optimized_streaming_matches_single_threaded_on_cram31_input(self):
        # --threads 1 reads on the main thread, --threads 2 on worker threads
        single_threaded = self.run_eh_on_cram31("optimized-streaming", 1)
        self.assertEqual(genotypes(single_threaded), EXPECTED_GENOTYPES)
        self.assertEqual(self.run_eh_on_cram31("optimized-streaming", 2), single_threaded)


if __name__ == "__main__":
    unittest.main()
