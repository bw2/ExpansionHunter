#!/usr/bin/env python3
"""Writes reads.bam and reads.nm_sorted.bam for missing_mates_tests.py: a sixth of the read pairs of
example/input/variants.bam, sorted by coordinate and sorted by the NM tag.

Streaming mode also accepts files that aren't sorted by coordinate. In reads.nm_sorted.bam (header SO:unknown) a read's
mate often comes after reads at later positions, so the mate isn't missing yet when the stream passes its position,
and it starts with an unplaced read pair (contig -1), which can come anywhere in such a file.

Run with:  python3 ehunter/tests/data/unsorted_input_fixtures/make_fixture.py
"""

import os
import zlib

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLE_BAM = os.path.join(HERE, "..", "..", "..", "..", "example", "input", "variants.bam")
SORTED_BAM = os.path.join(HERE, "reads.bam")
NM_SORTED_BAM = os.path.join(HERE, "reads.nm_sorted.bam")


def add_unplaced_pair_at_start(path):
    """Rewrites the BAM at path with an unplaced read pair (contig -1) before its first read. In a file not sorted by
    coordinate such reads can come anywhere, not only in a block at the end."""
    with pysam.AlignmentFile(path) as bam:
        header = bam.header
        reads = list(bam)
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for flag in (77, 141):  # paired, unmapped, mate unmapped; first and second read
            unplaced = pysam.AlignedSegment(header)
            unplaced.query_name = "unplaced_pair"
            unplaced.flag = flag
            unplaced.reference_id = unplaced.next_reference_id = -1
            unplaced.reference_start = unplaced.next_reference_start = -1
            unplaced.query_sequence = reads[0].query_sequence
            unplaced.query_qualities = reads[0].query_qualities
            out.write(unplaced)
        for read in reads:
            out.write(read)


def main():
    with pysam.AlignmentFile(EXAMPLE_BAM) as bam, pysam.AlignmentFile(SORTED_BAM, "wb", template=bam) as sorted_bam:
        for read in bam:
            # A sixth of the pairs keeps the files small and still has mates that come after reads at later positions
            if zlib.crc32(read.query_name.encode()) % 6 == 0:
                sorted_bam.write(read)
    pysam.sort("--no-PG", "-t", "NM", "-o", NM_SORTED_BAM, SORTED_BAM)
    add_unplaced_pair_at_start(NM_SORTED_BAM)
    for path in (SORTED_BAM, NM_SORTED_BAM):
        print(f"Wrote {path} ({os.path.getsize(path):,d} bytes)")


if __name__ == "__main__":
    main()
