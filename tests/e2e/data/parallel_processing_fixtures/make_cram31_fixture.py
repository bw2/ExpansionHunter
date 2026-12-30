#!/usr/bin/env python3
"""Writes reads_cram31.cram (+ .crai): the reads of reads.bam as CRAM 3.1, for cram31_tests.py.

Its base qualities are replaced by a seeded random walk and all reads go into one slice, so that htslib compresses the
quality scores with rANS 32x16 order-1 (shown as method "5" for QS by `samtools cram-size reads_cram31.cram`). Decoding
that codec needs more than the 512 KB of stack a std::thread gets on macOS, which crashed seeking and multi-threaded
optimized-streaming runs with SIGBUS before their worker threads became LargeStackThreads. reads.bam's constant
qualities, or one slice per contig, get other codecs, so they don't reproduce the crash.

Run with:  python3 ehunter/tests/data/parallel_processing_fixtures/make_cram31_fixture.py
"""

import os
import random

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
CRAM31 = os.path.join(HERE, "reads_cram31.cram")


def random_walk_qualities(rng, length):
    """Returns base qualities in [2, 40] that each differ from the previous one by 1 or 2."""
    qualities = [rng.randint(2, 40)]
    for _ in range(length - 1):
        qualities.append(min(40, max(2, qualities[-1] + rng.choice((-2, -1, 1, 2)))))
    return qualities


def main():
    rng = random.Random(1)
    with pysam.AlignmentFile(os.path.join(HERE, "reads.bam")) as bam, pysam.AlignmentFile(
            CRAM31, "wc", template=bam, reference_filename=os.path.join(HERE, "reference.fa"),
            format_options=[b"version=3.1", b"multi_seq_per_slice=1", b"seqs_per_slice=100000"]) as cram:
        for read in bam:
            read.query_qualities = random_walk_qualities(rng, read.query_length)
            cram.write(read)
    pysam.index(CRAM31)
    print(f"Wrote {CRAM31} ({os.path.getsize(CRAM31):,d} bytes)")


if __name__ == "__main__":
    main()
