"""End-to-end tests for reading CRAM 3.1 input on ExpansionHunter's worker threads.

Uses ``reads_cram31.cram`` from ``tests/e2e/data/parallel_processing_fixtures`` (see make_cram31_fixture.py): the
reads of reads.bam as CRAM 3.1, with quality scores compressed by rANS 32x16 order-1. Decoding them needs more stack
than threads other than the main one get by default, so the worker threads that read the file have 8 MB stacks
(large_stack_thread in crates/ehunter/src/core/worker_threads.rs).

Run from the repo root with:  python3 tests/e2e/cram31_tests.py -v
"""

import unittest

from e2e_support import EndToEndTestCase


# The fixture's genotypes (README.md); CHR3_GAA has no reads and gets no Genotype
EXPECTED_GENOTYPES = {
    "CHR1_CAG": "15/15",
    "CHR2_CCG": "12/12",
    "CHR3_GAA": None,
    "CHR4_MULTI_chr4:1400-1401": "0/0",
    "CHR4_MULTI_chr4:1405-1475": "14/14",
}


def genotypes(locus_results):
    """Returns {VariantId: Genotype or None} from a LocusResults record."""
    return {
        variant_id: variant.get("Genotype")
        for locus in locus_results.values()
        for variant_id, variant in locus["Variants"].items()
    }


class Cram31Test(EndToEndTestCase):
    reads = "reads_cram31.cram"

    def run_eh_on_cram31(self, analysis_mode, threads):
        """Runs ExpansionHunter on reads_cram31.cram and returns its LocusResults."""
        return self.locus_results(self.run_eh(
            f"{analysis_mode}_{threads}_threads", ["--analysis-mode", analysis_mode, "--threads", str(threads)]))

    def test_seeking_mode_genotypes_cram31_input(self):
        # Seeking mode reads on a worker thread even with --threads 1
        self.assertEqual(genotypes(self.run_eh_on_cram31("seeking", 1)), EXPECTED_GENOTYPES)

    def test_multithreaded_optimized_streaming_matches_single_threaded_on_cram31_input(self):
        # The first pass over the file reads it on the main thread with --threads 1, and on large-stack worker threads
        # with --threads 2. Genotyping reads it on large-stack worker threads in both.
        single_threaded = self.run_eh_on_cram31("optimized-streaming", 1)
        self.assertEqual(genotypes(single_threaded), EXPECTED_GENOTYPES)
        self.assertEqual(self.run_eh_on_cram31("optimized-streaming", 2), single_threaded)


if __name__ == "__main__":
    unittest.main()
