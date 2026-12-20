#!/usr/bin/env python3
"""Cut a simulated RFC1 expansion down to a small ExpansionHunter fixture for off-target region discovery.

The input is a simulated BAM, not part of the repository, of a heterozygous RFC1 sample whose long allele is 1,800 bp of
AAGGG, aligned with BWA-MEM to hg38 chr4 (see README.md). The fixture keeps the reads in five windows
of chr4: the RFC1 locus and the four regions where BWA placed the in-repeat read pairs of the expansion. Each window
becomes a contig of its own, named after its start on chr4, so the reference stays small while keeping the real read
alignments. Read pairs with a read outside the windows, and secondary and supplementary alignments, are left out.

Usage:
    python3 make_fixture.py RFC1__het__1800bp__rep1.bam chr4.fa

Produces, under this script's directory: reference.fa (+ .fai), variant_catalog.json, and reads.bam (+ .bai).
"""

import argparse
import json
import os

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))

# 0-based, half-open windows of hg38 chr4: the RFC1 locus first, then the regions where the expansion's in-repeat read
# pairs aligned
WINDOWS = [(39344000, 39353000), (14640000, 14643000), (43136000, 43138500), (93447500, 93450000),
           (137894500, 137897000)]
RFC1_REPEAT = (39348424, 39348479)


def contig_name(window):
    return f"chr4_{window[0]}"


def find_window(reference_name, position):
    """Returns the index of the window that contains a chr4 position, or None."""
    if reference_name != "chr4":
        return None
    for index, (start, end) in enumerate(WINDOWS):
        if start <= position < end:
            return index
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("simulation_bam")
    parser.add_argument("chr4_fasta")
    args = parser.parse_args()

    reference_path = os.path.join(HERE, "reference.fa")
    with pysam.FastaFile(args.chr4_fasta) as chr4, open(reference_path, "w") as out:
        for window in WINDOWS:
            sequence = chr4.fetch("chr4", window[0], window[1])
            out.write(f">{contig_name(window)}\n")
            for line_start in range(0, len(sequence), 60):
                out.write(sequence[line_start:line_start + 60] + "\n")
    pysam.faidx(reference_path)

    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": contig_name(window), "LN": window[1] - window[0]} for window in WINDOWS],
        "RG": [{"ID": "RFC1__het__1800bp__rep1", "SM": "RFC1__het__1800bp__rep1"}],
    })
    unsorted_path = os.path.join(HERE, "reads.unsorted.bam")
    num_reads = 0
    with pysam.AlignmentFile(args.simulation_bam) as bam, pysam.AlignmentFile(unsorted_path, "wb", header=header) as out:
        for read in bam.fetch("chr4"):
            if read.is_secondary or read.is_supplementary or read.is_unmapped or read.mate_is_unmapped:
                continue
            read_window = find_window(read.reference_name, read.reference_start)
            mate_window = find_window(read.next_reference_name, read.next_reference_start)
            if read_window is None or mate_window is None:
                continue
            new_read = pysam.AlignedSegment(header)
            new_read.query_name = read.query_name
            new_read.flag = read.flag
            new_read.reference_id = read_window
            new_read.reference_start = read.reference_start - WINDOWS[read_window][0]
            new_read.mapping_quality = read.mapping_quality
            new_read.cigartuples = read.cigartuples
            new_read.next_reference_id = mate_window
            new_read.next_reference_start = read.next_reference_start - WINDOWS[mate_window][0]
            new_read.template_length = read.template_length if read_window == mate_window else 0
            new_read.query_sequence = read.query_sequence
            new_read.query_qualities = read.query_qualities
            new_read.set_tags([("RG", "RFC1__het__1800bp__rep1")])
            out.write(new_read)
            num_reads += 1
    reads_path = os.path.join(HERE, "reads.bam")
    pysam.sort("--no-PG", "-o", reads_path, unsorted_path)
    os.remove(unsorted_path)
    pysam.index(reads_path)

    locus_start = RFC1_REPEAT[0] - WINDOWS[0][0]
    locus_end = RFC1_REPEAT[1] - WINDOWS[0][0]
    catalog = [{"LocusId": "RFC1", "LocusStructure": "(AARRG)*",
                "ReferenceRegion": f"{contig_name(WINDOWS[0])}:{locus_start}-{locus_end}", "VariantType": "Repeat",
                "DiscoverOfftargetRegions": True}]
    with open(os.path.join(HERE, "variant_catalog.json"), "w") as out:
        json.dump(catalog, out, indent=4)
        out.write("\n")
    print(f"Wrote {num_reads} reads")


if __name__ == "__main__":
    main()
