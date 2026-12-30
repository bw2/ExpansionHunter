"""Derives a catalog whose single-repeat loci are RareRepeat loci with OfftargetRegions, for run_seeking_parity.py
and parity/end_to_end/run_streaming_parity.py.

Each locus with one Repeat variant becomes a RareRepeat whose OfftargetRegions are windows around up to 8 other
single-repeat loci with the same motif, or, if there are none, around the next 3 single-repeat loci in catalog order. A
window is the locus's reference region with 500 bases on each side, since a read counts only if all of it lies inside.
The read pairs there (e.g. in-repeat pairs of the motif at another, expanded CAG locus) are then the locus's off-target
pairs. As in ExpansionHunter's own input rules, a read may lie in only one region of a locus, so a window is left out if
it overlaps the locus's target region or a window already taken. DiscoverOfftargetRegions is removed, since a locus with
OfftargetRegions cannot have it. Other loci, and those left without a window, are kept as they are.

Usage: python3 make_rare_repeat_catalog.py <catalog.json or catalog.json.gz> <output.json>
"""

import json
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import compare_eh_outputs  # noqa: E402

WINDOW_EXTENSION = 500
TARGET_EXTENSION = 1000  # the oracle's default --region-extension-length, which it adds to the target region


def single_repeat_motif(locus):
    """The motif of a locus whose structure is one repeat, e.g. "(CAG)*", or None."""
    match = re.fullmatch(r"\(([A-Z]+)\)[*+]", locus["LocusStructure"])
    if match and locus.get("VariantType") == "Repeat" and isinstance(locus["ReferenceRegion"], str):
        return match.group(1)
    return None


def window(region, extension):
    """The contig, start and end of a reference region "contig:start-end" with extension bases on each side."""
    contig, start, end = re.fullmatch(r"(.+):(\d+)-(\d+)", region).groups()
    return contig, max(0, int(start) - extension), int(end) + extension


def overlaps(window_a, window_b):
    return window_a[0] == window_b[0] and window_a[1] < window_b[2] and window_b[1] < window_a[2]


def offtarget_windows(locus, others):
    """The windows around the other loci that overlap neither the locus's target region nor each other."""
    windows = []
    for other in others:
        candidate = window(other["ReferenceRegion"], WINDOW_EXTENSION)
        if not any(overlaps(candidate, taken)
                   for taken in windows + [window(locus["ReferenceRegion"], TARGET_EXTENSION)]):
            windows.append(candidate)
    return windows


def main(input_path, output_path):
    with compare_eh_outputs.open_text(input_path) as input_file:
        catalog = json.load(input_file)
    # Motifs are taken before any locus is converted, since a converted locus no longer has a single-repeat motif
    single_repeat_loci = [(locus, motif) for locus in catalog if (motif := single_repeat_motif(locus))]
    for index, (locus, motif) in enumerate(single_repeat_loci):
        others = [other for other, other_motif in single_repeat_loci if other is not locus and other_motif == motif]
        if not others:
            others = [other for other, _ in (single_repeat_loci[index + 1:] + single_repeat_loci[:index])[:3]]
        windows = offtarget_windows(locus, others)[:8]
        if windows:
            locus["VariantType"] = "RareRepeat"
            locus["OfftargetRegions"] = [f"{contig}:{start}-{end}" for contig, start, end in windows]
            locus.pop("DiscoverOfftargetRegions", None)
    with open(output_path, "w") as output_file:
        json.dump(catalog, output_file, indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
