#!/usr/bin/env python3
"""Generate a small ExpansionHunter fixture for the RFC1 motif analysis (RFC1MotifAnalysis in the JSON output).

The fixture has one reference, one catalog and several simulated samples whose RFC1 alleles were chosen so the RFC1
motif analysis makes different calls (normal, carrier, potential carrier, affected). See README.md for the alleles of
each sample and the calls ExpansionHunter makes on them.

Reference: a single contig named chr4 with the real hg38 chr4 length, all N except a 9 kb window of real hg38 sequence
around the RFC1 repeat (chr4:39,344,000-39,353,000), so the hg38 coordinates of RFC1 stay valid. The sequence is
written on a single line (no line wrapping) to keep the bgzipped file small: a 190 Mb run of N compresses about twice as
well without a newline every 60 bases.

Reads: for each sample, two haplotypes are built from the window by replacing the hg38 RFC1 repeat with the sample's
alleles. Paired-end 150 bp reads are simulated from fragments of 400 +/- 50 bp drawn uniformly from 2 kb on each side of
the repeat (plus the repeat itself), at 30x in total. Base qualities are mostly Q30-40, with Q <= 20 (which
ExpansionHunter treats as low quality) becoming more common toward the end of each read. Substitution errors are added
at each base with the probability given by its base quality. The reads are aligned with BWA-MEM to the 9 kb window
alone (named chr4), and the alignments are then shifted to hg38 chr4 coordinates and given a header with the real chr4
length. The output is deterministic for a given --seed and tool versions.

Usage:
    python3 make_rfc1_fixture.py --hg38 /path/to/hg38.fa

Produces, under --output-dir (default: this script's directory): reference.fa.gz (+ .fai, .gzi),
variant_catalog.json, and rfc1_<sample>.bam (+ .bai) for each sample.

Requires python3 with pysam, and bwa, bgzip and samtools on the PATH.
"""

import argparse
import json
import os
import random
import subprocess
import tempfile

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))

CHR4_LENGTH = 190214555
# 0-based, half-open window of hg38 chr4 that keeps its real sequence in the fixture reference
WINDOW = (39344000, 39353000)
# 0-based, half-open RFC1 repeat, as in the ExpansionHunter catalog: (AAAAG)11 in hg38
RFC1_REPEAT = (39348424, 39348479)

READ_LENGTH = 150
FRAGMENT_LENGTH_MEAN = 400
FRAGMENT_LENGTH_SD = 50
COVERAGE = 30
# Fragments are drawn from this many bp on each side of the repeat (plus the repeat itself)
SIMULATED_FLANK_LENGTH = 2000

# Base qualities: (qualities, weights). Q <= 20 is low quality for ExpansionHunter. Q20 and Q21 sit on either side of
# that cutoff.
HIGH_QUALITIES = ((21, 25, 30, 37, 40), (1, 3, 10, 70, 16))
LOW_QUALITIES = ((2, 12, 20), (2, 5, 3))

# Each allele is a list of (sequence, number of copies), or None for the hg38 reference repeat. The potential_carrier
# alleles interleave AAGGG and AAAGG, so every read has about half pathogenic motifs.
SAMPLES = {
    "normal": (None, None),
    "het_benign_expansion": (None, [("AAAAG", 60)]),
    "benign_expansion": ([("AAAAG", 150)], [("AAAGG", 200)]),
    "carrier": (None, [("AAGGG", 200)]),
    "expanded_carrier": ([("AAAGG", 150)], [("AAGGG", 200)]),
    "potential_carrier": ([("AAGGGAAAGG", 60)], [("AAGGGAAAGG", 80)]),
    "affected": ([("AAGGG", 200)], [("AAGGG", 300)]),
}

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def write_reference(window_sequence, work_dir, output_dir):
    """Writes the bgzipped fixture reference (+ .fai, .gzi): chr4 of its real length, N outside the window."""
    plain_path = os.path.join(work_dir, "reference.fa")
    n_block = "N" * 1_000_000
    with open(plain_path, "w") as out:
        out.write(">chr4\n")
        for start, end in ((0, WINDOW[0]), (WINDOW[1], CHR4_LENGTH)):
            for block_start in range(start, end, len(n_block)):
                out.write(n_block[:min(len(n_block), end - block_start)])
            if start == 0:
                out.write(window_sequence)
        out.write("\n")
    reference_path = os.path.join(output_dir, "reference.fa.gz")
    with open(reference_path, "wb") as out:
        subprocess.run(["bgzip", "-c", plain_path], stdout=out, check=True)
    pysam.faidx(reference_path)


def build_allele(allele, window_sequence):
    """Returns the repeat sequence of an allele (see SAMPLES)."""
    if allele is None:
        return window_sequence[RFC1_REPEAT[0] - WINDOW[0]:RFC1_REPEAT[1] - WINDOW[0]]
    return "".join(sequence * copies for sequence, copies in allele)


def simulate_read(fragment_strand_sequence, rng):
    """Adds base qualities and quality-dependent substitution errors to a read given in sequencing orientation.

    Args:
        fragment_strand_sequence (str): The true read sequence, 5' to 3' in sequencing order.
        rng (random.Random): The random number generator.

    Returns:
        tuple: The read sequence (with errors) and its base qualities, in sequencing order.
    """
    bases = []
    qualities = []
    for cycle, base in enumerate(fragment_strand_sequence):
        # Low quality gets more likely toward the end of the read: 1% at the first base, 21% at the last
        quality_choices = (LOW_QUALITIES if rng.random() < 0.01 + 0.2 * (cycle / (READ_LENGTH - 1)) ** 3
                           else HIGH_QUALITIES)
        quality = rng.choices(quality_choices[0], weights=quality_choices[1])[0]
        if rng.random() < 10 ** (-quality / 10):
            base = rng.choice([other for other in "ACGT" if other != base])
        bases.append(base)
        qualities.append(quality)
    return "".join(bases), qualities


def simulate_reads(sample, alleles, window_sequence, rng, fastq_paths):
    """Simulates paired-end reads from both haplotypes of a sample and writes them as two FASTQ files."""
    repeat_offset = RFC1_REPEAT[0] - WINDOW[0]
    with open(fastq_paths[0], "w") as out1, open(fastq_paths[1], "w") as out2:
        for haplotype_index, allele in enumerate(alleles):
            allele_sequence = build_allele(allele, window_sequence)
            haplotype = (window_sequence[:repeat_offset] + allele_sequence
                         + window_sequence[RFC1_REPEAT[1] - WINDOW[0]:])
            simulated_start = repeat_offset - SIMULATED_FLANK_LENGTH
            simulated_end = repeat_offset + len(allele_sequence) + SIMULATED_FLANK_LENGTH
            # Each haplotype contributes half the coverage
            num_pairs = round(COVERAGE / 2 * (simulated_end - simulated_start) / (2 * READ_LENGTH))
            for pair_index in range(num_pairs):
                fragment_length = max(READ_LENGTH, round(rng.gauss(FRAGMENT_LENGTH_MEAN, FRAGMENT_LENGTH_SD)))
                fragment_start = rng.randrange(simulated_start, simulated_end - fragment_length + 1)
                fragment = haplotype[fragment_start:fragment_start + fragment_length]
                reads = [fragment[:READ_LENGTH], reverse_complement(fragment[-READ_LENGTH:])]
                if rng.random() < 0.5:
                    reads.reverse()
                name = f"{sample}_h{haplotype_index + 1}_{pair_index:04d}"
                for out, read in zip((out1, out2), reads):
                    bases, qualities = simulate_read(read, rng)
                    out.write(f"@{name}\n{bases}\n+\n{''.join(chr(q + 33) for q in qualities)}\n")


def shift_tag_positions(tag_value, is_xa):
    """Shifts the positions in an SA or XA tag value from window to chr4 coordinates."""
    shifted = []
    for hit in tag_value.rstrip(";").split(";"):
        fields = hit.split(",")
        if is_xa:
            fields[1] = fields[1][0] + str(int(fields[1][1:]) + WINDOW[0])
        else:
            fields[1] = str(int(fields[1]) + WINDOW[0])
        shifted.append(",".join(fields))
    return ";".join(shifted) + ";"


def align_reads(read_group, fastq_paths, window_reference_path, work_dir, bam_path):
    """Aligns the reads to the window with BWA-MEM, shifts them to chr4 coordinates, and writes a sorted, indexed BAM.

    Args:
        read_group (str): The read group ID and sample name.
        fastq_paths (tuple): The R1 and R2 FASTQ paths.
        window_reference_path (str): The BWA-indexed FASTA of the window, as a contig named chr4.
        work_dir (str): The directory for intermediate files.
        bam_path (str): The output BAM path.
    """
    sam_path = os.path.join(work_dir, f"{read_group}.sam")
    with open(sam_path, "w") as out:
        subprocess.run(["bwa", "mem", "-t", "1", "-K", "100000000", "-R",
                        f"@RG\\tID:{read_group}\\tSM:{read_group}", window_reference_path, *fastq_paths],
                       stdout=out, stderr=subprocess.PIPE, check=True)

    unsorted_path = os.path.join(work_dir, f"{read_group}.unsorted.bam")
    with pysam.AlignmentFile(sam_path) as sam:
        header = pysam.AlignmentHeader.from_dict({
            "HD": {"VN": "1.6", "SO": "unsorted"},
            "SQ": [{"SN": "chr4", "LN": CHR4_LENGTH}],
            "RG": [{"ID": read_group, "SM": read_group}],
            "PG": [{"ID": "bwa", "PN": "bwa", "VN": sam.header.to_dict()["PG"][0]["VN"],
                    "CL": (f"bwa mem -t 1 -K 100000000 (reads aligned to chr4:{WINDOW[0] + 1}-{WINDOW[1]}, "
                           "then shifted)")}],
        })
        with pysam.AlignmentFile(unsorted_path, "wb", header=header) as out:
            for read in sam:
                fields = read.to_dict()
                for key in ("ref_pos", "next_ref_pos"):
                    if fields[key] != "0":
                        fields[key] = str(int(fields[key]) + WINDOW[0])
                fields["tags"] = [
                    tag[:5] + shift_tag_positions(tag[5:], tag.startswith("XA")) if tag[:2] in ("SA", "XA") else tag
                    for tag in fields["tags"]]
                out.write(pysam.AlignedSegment.from_dict(fields, header))

    pysam.sort("--no-PG", "-o", bam_path, unsorted_path)
    pysam.index(bam_path)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--hg38", required=True, help="hg38 FASTA (with .fai), with a contig named chr4")
    parser.add_argument("--output-dir", default=HERE, help="Where to write the fixture (default: %(default)s)")
    parser.add_argument("--seed", default=1, type=int, help="Random seed (default: %(default)s)")
    args = parser.parse_args()

    with pysam.FastaFile(args.hg38) as hg38:
        if hg38.get_reference_length("chr4") != CHR4_LENGTH:
            parser.error(f"chr4 in {args.hg38} is not {CHR4_LENGTH} bp long, so it is not hg38")
        window_sequence = hg38.fetch("chr4", WINDOW[0], WINDOW[1]).upper()

    os.makedirs(args.output_dir, exist_ok=True)
    with tempfile.TemporaryDirectory() as work_dir:
        print("Writing reference.fa.gz")
        write_reference(window_sequence, work_dir, args.output_dir)

        with open(os.path.join(args.output_dir, "variant_catalog.json"), "w") as out:
            json.dump([{
                "LocusId": "RFC1",
                "LocusStructure": "(AARRG)*",
                "ReferenceRegion": f"chr4:{RFC1_REPEAT[0]}-{RFC1_REPEAT[1]}",
                "VariantType": "Repeat",
            }], out, indent=4)
            out.write("\n")

        window_reference_path = os.path.join(work_dir, "window.fa")
        with open(window_reference_path, "w") as out:
            out.write(">chr4\n")
            for line_start in range(0, len(window_sequence), 60):
                out.write(window_sequence[line_start:line_start + 60] + "\n")
        subprocess.run(["bwa", "index", window_reference_path], check=True, capture_output=True)

        for sample, alleles in SAMPLES.items():
            read_group = f"rfc1_{sample}"
            print(f"Simulating {read_group}")
            fastq_paths = (os.path.join(work_dir, f"{read_group}_R1.fq"), os.path.join(work_dir, f"{read_group}_R2.fq"))
            simulate_reads(sample, alleles, window_sequence, random.Random(f"{args.seed}:{sample}"), fastq_paths)
            align_reads(read_group, fastq_paths, window_reference_path, work_dir,
                        os.path.join(args.output_dir, f"{read_group}.bam"))


if __name__ == "__main__":
    main()
