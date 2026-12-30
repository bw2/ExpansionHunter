"""Derives a fixture on chromosome X, for the male genotyping run_gq_parity.sh checks: a copy of the reads, reference and
catalog of a fixture directory with chr1 renamed to chrX.

Usage: python3 make_chrx_fixture.py <fixture_dir> <output_dir>
"""

import os
import re
import sys

import pysam


def main(fixture_dir, output_dir):
    os.makedirs(output_dir, exist_ok=True)
    for name in ("reference.fa", "variant_catalog.json"):
        with open(os.path.join(fixture_dir, name)) as original, open(os.path.join(output_dir, name), "w") as renamed:
            renamed.write(re.sub(r"\bchr1\b", "chrX", original.read()))
    pysam.faidx(os.path.join(output_dir, "reference.fa"))

    reads_path = os.path.join(output_dir, "reads.bam")
    with pysam.AlignmentFile(os.path.join(fixture_dir, "reads.bam")) as original:
        header = pysam.AlignmentHeader.from_text(re.sub(r"\bSN:chr1\b", "SN:chrX", str(original.header)))
        with pysam.AlignmentFile(reads_path, "wb", header=header) as renamed:
            for read in original:
                renamed.write(read)
    pysam.index(reads_path)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
