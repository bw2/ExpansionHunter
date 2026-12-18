"""End-to-end tests for reads whose mate is mapped but missing from the read file.

Uses ``reads_missing_mates.bam`` from ``ehunter/tests/data/parallel_processing_fixtures`` (see
make_missing_mates_fixture.py): reads.bam with one read of some pairs left out, as in a region-subset or MAPQ-filtered
file. Seeking mode analyzes a read whose mate it can't find on its own, so the streaming modes must use these reads too
and write the same records. Streaming mode must also keep waiting for mates in files not sorted by coordinate
(``ehunter/tests/data/unsorted_input_fixtures``).

Run from the repo root with:  python3 ehunter/tests/missing_mates_tests.py -v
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
UNSORTED_INPUT_FIXTURE_DIR = os.path.join(TESTS_DIR, "data", "unsorted_input_fixtures")
EXAMPLE_INPUT_DIR = os.path.join(TESTS_DIR, "..", "..", "example", "input")


class MissingMatesTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.binary = find_binary()

    def setUp(self):
        self.work_dir = tempfile.mkdtemp(prefix="eh_missing_mates_test_")
        self.addCleanup(shutil.rmtree, self.work_dir, ignore_errors=True)

    def run_eh(self, name, extra_args, reads=os.path.join(FIXTURE_DIR, "reads_missing_mates.bam"),
               reference=os.path.join(FIXTURE_DIR, "reference.fa"),
               catalog=os.path.join(FIXTURE_DIR, "variant_catalog.json")):
        """Runs ExpansionHunter (by default on reads_missing_mates.bam) and returns the LocusResults of its JSON output."""
        prefix = os.path.join(self.work_dir, name)
        command = [
            self.binary,
            "--reads", reads,
            "--reference", reference,
            "--variant-catalog", catalog,
            "--output-prefix", prefix,
        ] + extra_args
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with open(prefix + ".json") as f:
            return json.load(f)["LocusResults"]

    def test_streaming_matches_seeking(self):
        self.assertEqual(
            self.run_eh("seeking", ["--analysis-mode", "seeking"]),
            self.run_eh("streaming", ["--analysis-mode", "streaming"]))

    def test_streaming_waits_for_mates_in_a_file_not_sorted_by_coordinate(self):
        # In reads.nm_sorted.bam a mate often comes after reads at later positions, so passing its position doesn't
        # mean it's missing
        example_input_args = dict(reference=os.path.join(EXAMPLE_INPUT_DIR, "reference.fa"),
                                  catalog=os.path.join(EXAMPLE_INPUT_DIR, "variants.json"))
        self.assertEqual(
            self.run_eh("coordinate_sorted", ["--analysis-mode", "streaming"],
                        reads=os.path.join(UNSORTED_INPUT_FIXTURE_DIR, "reads.bam"), **example_input_args),
            self.run_eh("nm_sorted", ["--analysis-mode", "streaming"],
                        reads=os.path.join(UNSORTED_INPUT_FIXTURE_DIR, "reads.nm_sorted.bam"), **example_input_args))

    def test_optimized_streaming_full_genotyping_matches_seeking(self):
        seeking = self.run_eh("seeking", ["--analysis-mode", "seeking"])
        # --threads 2 genotypes each contig separately, so a missing mate is also only known at the end of a contig
        for threads in ("1", "2"):
            with self.subTest(threads=threads):
                self.assertEqual(seeking, self.run_eh(f"only_full_{threads}", [
                    "--analysis-mode", "optimized-streaming", "--genotyping-approach", "only-full",
                    "--threads", threads]))

    def test_optimized_streaming_fast_genotyping_uses_reads_with_missing_mates(self):
        seeking = self.run_eh("seeking", ["--analysis-mode", "seeking"])
        auto = self.run_eh("auto_1", ["--analysis-mode", "optimized-streaming", "--threads", "1"])
        self.assertEqual(auto, self.run_eh("auto_2", ["--analysis-mode", "optimized-streaming", "--threads", "2"]))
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
