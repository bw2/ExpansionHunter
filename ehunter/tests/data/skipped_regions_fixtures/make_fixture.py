#!/usr/bin/env python3
"""Writes reference.fa and reads.cram (+ indexes) for skipped_regions_tests.py.

In optimized-streaming mode, the second pass skips a gap between two loci if it is longer than the average span of 10,000
reads, which is 50kb here: 20,000 reads on one 100kb contig. The contig has a CAG repeat at each of 4 positions. The gap
between the first and last is long enough to skip, and the gaps between neighbors aren't. The reads match the reference,
so every locus is homozygous for the reference allele, at 30x coverage.

Run with:  python3 ehunter/tests/data/skipped_regions_fixtures/make_fixture.py
"""

import os
import random

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
REFERENCE = os.path.join(HERE, "reference.fa")
CRAM = os.path.join(HERE, "reads.cram")

CONTIG_SIZE = 100_000
READ_PAIR_COUNT = 10_000
READ_LENGTH = 150
LOCUS_STARTS = [10_000, 36_000, 63_000, 90_000]
REPEAT = "CAG" * 15


def main():
    rng = random.Random(1)  # fixed seed, so that the output is the same on every run
    sequence = "".join(rng.choices("ACGT", k=CONTIG_SIZE))
    for start in LOCUS_STARTS:
        sequence = sequence[:start] + REPEAT + sequence[start + len(REPEAT):]
    with open(REFERENCE, "w") as f:
        f.write(f">chr1\n{sequence}\n")
    pysam.faidx(REFERENCE)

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

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": CONTIG_SIZE}]}
    with pysam.AlignmentFile(CRAM, "wc", header=header, reference_filename=REFERENCE) as f:
        for read in sorted(reads, key=lambda r: r.reference_start):
            f.write(read)
    pysam.index(CRAM)
    for path in (REFERENCE, CRAM):
        print(f"Wrote {path} ({os.path.getsize(path):,d} bytes)")


if __name__ == "__main__":
    main()
