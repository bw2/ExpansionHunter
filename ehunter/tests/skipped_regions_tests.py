"""End-to-end test that skipping the reads between loci doesn't change the results in optimized-streaming mode.

After its first pass over the whole file, this mode only streams the reads around the loci, and skips a gap between two
loci if it is longer than the average span of 10,000 reads. The test simulates a 300kb contig with 30,000 reads, so gaps
over 100kb are skipped, and compares the results for two loci 240kb apart with and without other loci between them that
leave no gap long enough to skip.

Run from the repo root with:  python3 ehunter/tests/skipped_regions_tests.py -v
"""

import json
import os
import random
import shutil
import subprocess
import tempfile
import unittest

import pysam

from resume_tests import find_binary


CONTIG_SIZE = 300_000
READ_PAIR_COUNT = 15_000
READ_LENGTH = 150
LOCUS_STARTS = [30_000, 110_000, 190_000, 270_000]
REPEAT = "CAG" * 15


class SkippedRegionsTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.binary = find_binary()
        cls.work_dir = tempfile.mkdtemp(prefix="eh_skipped_regions_test_")
        cls.addClassCleanup(shutil.rmtree, cls.work_dir, ignore_errors=True)

        rng = random.Random(1)
        sequence = "".join(rng.choices("ACGT", k=CONTIG_SIZE))
        for start in LOCUS_STARTS:
            sequence = sequence[:start] + REPEAT + sequence[start + len(REPEAT):]
        cls.reference = os.path.join(cls.work_dir, "reference.fa")
        with open(cls.reference, "w") as f:
            f.write(f">chr1\n{sequence}\n")
        pysam.faidx(cls.reference)

        reads = []
        for i in range(READ_PAIR_COUNT):
            start = rng.randrange(CONTIG_SIZE - 600)
            mate_start = start + rng.randrange(150, 450)
            for read_start, other_start, flag in (start, mate_start, 99), (mate_start, start, 147):
                read = pysam.AlignedSegment()
                read.query_name = f"pair{i}"
                read.flag = flag
                read.reference_id = read.next_reference_id = 0
                read.reference_start = read_start
                read.next_reference_start = other_start
                read.mapping_quality = 60
                read.cigarstring = f"{READ_LENGTH}M"
                read.query_sequence = sequence[read_start:read_start + READ_LENGTH]
                read.query_qualities = pysam.qualitystring_to_array("I" * READ_LENGTH)
                reads.append(read)
        cls.reads = os.path.join(cls.work_dir, "reads.cram")
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": CONTIG_SIZE}]}
        with pysam.AlignmentFile(cls.reads, "wc", header=header, reference_filename=cls.reference) as f:
            for read in sorted(reads, key=lambda r: r.reference_start):
                f.write(read)
        pysam.index(cls.reads)

    def run_eh(self, name, locus_starts, extra_args):
        """Genotypes the loci at the given positions and returns the LocusResults of the JSON output."""
        prefix = os.path.join(self.work_dir, name)
        with open(prefix + ".catalog.json", "w") as f:
            json.dump([{
                "LocusId": f"locus{start}",
                "LocusStructure": "(CAG)*",
                "ReferenceRegion": f"chr1:{start}-{start + len(REPEAT)}",
                "VariantType": "Repeat",
            } for start in locus_starts], f)
        result = subprocess.run([
            self.binary,
            "--reads", self.reads,
            "--reference", self.reference,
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
                        self.assertGreater(locus_results["Coverage"], 12)
                        for variant in locus_results["Variants"].values():
                            self.assertEqual(variant["Genotype"], "15/15")


if __name__ == "__main__":
    unittest.main()
