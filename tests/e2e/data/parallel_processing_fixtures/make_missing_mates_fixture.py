#!/usr/bin/env python3
"""Writes reads_missing_mates.bam (+ .bai): reads.bam with one read of some pairs left out, for missing_mates_tests.py.

Region-subset and MAPQ-filtered files hold reads whose mate is mapped but absent. Seeking mode analyzes such a read on
its own, and the streaming modes must too. The reads left out cover each way a streaming mode meets a missing mate:
  - CHR1_CAG: the downstream mate of every 4th pair (the read waits for a mate that the stream passes without finding),
    and the upstream mate of the next pair in each 4 (the read arrives after the stream passed its mate's position)
  - chr1_farpair_000: the far-away upstream mate, so the in-locus read's far-away mate can't be found
  - chr2_crosscontig_*: the mates on chr5, so the reads spanning CHR2_CCG have a missing cross-contig mate
  - CHR2_CCG and CHR4_MULTI: the downstream mate of every 4th pair. These include the two last reads in the file, so
    their mates are only known to be missing at the end of the stream

Run with:  python3 ehunter/tests/data/parallel_processing_fixtures/make_missing_mates_fixture.py
"""

import os

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
MISSING_MATES_BAM = os.path.join(HERE, "reads_missing_mates.bam")


def is_left_out(read):
    """Says whether read is one of the reads left out of reads_missing_mates.bam."""
    if read.query_name == "chr1_farpair_000":
        return not read.is_reverse
    if read.query_name.startswith("chr2_crosscontig_"):
        return read.reference_name == "chr5"
    pair_index = int(read.query_name.rsplit("_", 1)[1])
    if read.query_name.startswith("chr1cag_"):
        return (pair_index % 4 == 0 and read.is_reverse) or (pair_index % 4 == 1 and not read.is_reverse)
    return pair_index % 4 == 1 and read.is_reverse


def main():
    with pysam.AlignmentFile(os.path.join(HERE, "reads.bam")) as bam, pysam.AlignmentFile(
            MISSING_MATES_BAM, "wb", template=bam) as missing_mates_bam:
        for read in bam:
            if not is_left_out(read):
                missing_mates_bam.write(read)
    pysam.index(MISSING_MATES_BAM)
    print(f"Wrote {MISSING_MATES_BAM} ({os.path.getsize(MISSING_MATES_BAM):,d} bytes)")


if __name__ == "__main__":
    main()
