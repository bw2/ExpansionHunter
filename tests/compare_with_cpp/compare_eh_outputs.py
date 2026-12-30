"""Compares two ExpansionHunter outputs (JSON and optionally VCF) semantically.

Used to check the Rust port against the C++ oracle. Volatile fields (run metadata, timings) are masked. Each
(LocusId, VariantId) key gets a record state in each output: called, no-call, skipped or absent. The record of a skipped
locus doesn't name its variants, so their ids are read from the variant catalog of the runs. The summary counts state
changes, genotype and confidence-interval agreement, and lists every other differing field.

The Rust version's MissingGenotypeReason and LocusSkippedReason are compared as the fields that the C++ version
writes, and its CountOfOfftargetReadPairs isn't compared at the loci without reads in optimized-streaming mode, where
C++ leaves it out (see with_cpp_missing_genotype_fields).

What C++ writes about each allele in the records of the repeats and in RepeatAllelePhasing, the Rust version writes in
the Haplotypes of the locus, and the motif counts of all reads in the locus record. Both are compared in a common layout
(see with_common_layout_of_locus). The longest pure segments, the consensus sequences, the motif counts of each allele
and the flanking variants are not compared, as the Rust version computes them differently on purpose. Neither are the
fields that only C++ writes.

C++ genotypes a RareRepeat with its off-target reads, while the Rust version writes that genotype separately, as
GenotypeWithOfftargetReads (REPCN_OT in the VCF). The genotypes with off-target reads are compared, and the fields that
follow from the genotype or from the off-target reads are not (see with_cpp_rare_repeat_fields and
comparable_vcf_lines). A RareRepeat without OfftargetRegions can still differ: there too, C++ counts the in-repeat read
pairs at the locus that couldn't be aligned, which the Rust version doesn't count without off-target regions.

Fields that one side does not produce yet can be left out of the comparison with --ignore-fields: a name without a
dot is removed at any depth (e.g. RepeatAllelePhasing), and a dotted path from the top of the document is removed
only there, with * matching any key or list element (e.g. LocusResults.*.Variants.*.CountOfOfftargetReadPairs).

Example:
    python3 tests/compare_with_cpp/compare_eh_outputs.py --expected oracle.json --actual rust.json \
        --catalog catalog.json --expected-vcf oracle.vcf --actual-vcf rust.vcf \
        --require-identical --ignore-fields RepeatAllelePhasing
"""

import argparse
import collections
import gzip
import json
import re
import sys

MASKED_TOP_LEVEL_FIELDS = {"RunStats"}
# The Rust version writes the release as Version and the commit as Commit, C++ as ProgramVersion and Version. C++ doesn't
# write ReadLength or MotifCompositionEnabled.
MASKED_RUN_INFO_FIELDS = {"CommandLine", "Threads", "ReadLength", "MotifCompositionEnabled", "Version", "ProgramVersion",
                          "Commit", "Source"}
MASKED_FIELD_NAMES = {"GenotypingTimeMillis"}
# The Reason that the C++ version writes for each LocusSkippedReason
CPP_REASONS = {
    "only_quick": "genotyping_approach_only_quick",
    "locus_definition_invalid_locus_structure": "error",
    "locus_definition_lists_dont_match": "error",
    "locus_definition_invalid_variant_type": "error",
    "locus_definition_reference_regions_too_far_apart": "error",
    "locus_definition_ref_bases_mismatch_reference": "error",
    "locus_definition_invalid_genotyping_parameter": "error",
    "too_many_Ns_in_flanks": "error",
    "contig_not_in_reference_fasta": "error",
    "unexpected_error_during_genotyping": "error",
}
# The LocusSkippedReasons of the loci that the C++ version writes no record of in any mode
REASONS_WITHOUT_CPP_RECORD = {
    "contig_not_in_reads_file",
    "too_close_to_contig_end",
    "reference_region_is_too_wide",
    "motif_is_too_long",
}
# The fields that the Rust version computes differently than C++ on purpose, to be more accurate, in the records of the
# C++ version (of a repeat and of its MotifComposition) and in the Haplotypes of the Rust version
CPP_FIELDS_COMPUTED_DIFFERENTLY = [
    "LongestPureSegments", "ConsensusSequences", "ConsensusSequencesReadSupport", "Allele1", "Allele2",
    "FlankingVariants"]
RUST_FIELDS_COMPUTED_DIFFERENTLY = [
    "LPS", "LPSRange", "ConsensusSequence", "ConsensusSequenceReadSupport", "Motifs", "MotifPairs", "FlankingVariants",
    "FlankingVariantsRegion"]
# The record of a locus in the text of a JSON output, with the LocusId (group 1, quoted) and the record (group 2)
LOCUS_RECORD = re.compile(r'^ {4}("[^\n]*"): (\{\n.*?\n {4}\})', re.DOTALL | re.MULTILINE)
# The fields that C++ computes from the off-target reads of a RareRepeat, or from the genotype that includes them
FIELDS_WITH_OFFTARGET_READS_IN_CPP = [
    "AlleleQualityMetrics", "CountsOfHighQualityUnambiguousReads", "CountsOfInrepeatReads", "MotifComposition"]
# The VCF sample fields that only the Rust version writes
OFFTARGET_VCF_FIELDS = ["REPCN_OT", "REPCI_OT", "RP_OT"]


def open_text(path):
    """Opens a plain or gzipped text file for reading."""
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


class RawNumber:
    """A JSON number kept as written, so re-serializing it gives the same text."""

    def __init__(self, text):
        self.text = text

    def __float__(self):
        return float(self.text)

    def __str__(self):
        return self.text


def parse_keeping_text(text):
    """Parses JSON keeping key order and number text."""
    return json.loads(text, object_pairs_hook=collections.OrderedDict, parse_float=RawNumber, parse_int=RawNumber,
                      parse_constant=RawNumber)


def dump_like_nlohmann(value, indent=0, inline_motif_counts=False):
    """Serializes a value parsed by parse_keeping_text in nlohmann's dump(2) layout, keys in their parsed order. With
    inline_motif_counts, the counts of each motif are on one line, as in optimized-streaming mode."""
    if isinstance(value, dict):
        if not value:
            return "{}"
        if inline_motif_counts and list(value) == ["count", "reads"]:
            return f'{{ "count": {value["count"]}, "reads": {value["reads"]} }}'
        items = [" " * (indent + 2) + json.dumps(k, ensure_ascii=False) + ": "
                 + dump_like_nlohmann(v, indent + 2, inline_motif_counts) for k, v in value.items()]
        return "{\n" + ",\n".join(items) + "\n" + " " * indent + "}"
    if isinstance(value, list):
        if not value:
            return "[]"
        items = [" " * (indent + 2) + dump_like_nlohmann(v, indent + 2, inline_motif_counts) for v in value]
        return "[\n" + ",\n".join(items) + "\n" + " " * indent + "]"
    if isinstance(value, RawNumber):
        return value.text
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    return json.dumps(value, ensure_ascii=False)


def without_fields(record, names):
    """Returns a copy of a record without the fields with the given names."""
    return {name: value for name, value in record.items() if name not in names}


def cpp_repeat_in_common_layout(repeat):
    """Returns the record of a repeat of the C++ version in the common layout (see with_common_layout_of_locus). The
    record of the Rust version, which has none of these fields, stays as it is."""
    repeat = without_fields(repeat, CPP_FIELDS_COMPUTED_DIFFERENTLY)
    if "AlleleQualityMetrics" in repeat:
        repeat["AlleleQualityMetrics"] = sorted(
            (without_fields(allele, ["AlleleNumber", "ConfidenceIntervalDividedByAlleleSize"])
             for allele in repeat["AlleleQualityMetrics"]["Alleles"]), key=lambda allele: float(allele["AlleleSize"]))
    if "MotifComposition" in repeat:
        repeat["MotifComposition"] = without_fields(repeat["MotifComposition"], CPP_FIELDS_COMPUTED_DIFFERENTLY)
    return repeat


def add_rust_alleles_in_common_layout(repeat, alleles):
    """Adds what the Rust version writes about the alleles of a repeat in Haplotypes to the record of the repeat, in the
    common layout (see with_common_layout_of_locus)."""
    metrics = [without_fields(allele, RUST_FIELDS_COMPUTED_DIFFERENTLY) for allele in alleles]
    # The metrics of a size are only in the first haplotype that has it
    metrics = sorted((allele for allele in metrics if len(allele) > 1), key=lambda allele: float(allele["AlleleSize"]))
    if metrics:
        repeat["AlleleQualityMetrics"] = metrics
        read_counts = ", ".join(
            f"({allele['AlleleSize']}, {allele['HighQualityUnambiguousReads']})" for allele in metrics
            if float(allele["HighQualityUnambiguousReads"]) > 0)
        # C++ leaves the field out if there are no such reads
        if read_counts:
            repeat["CountsOfHighQualityUnambiguousReads"] = read_counts


def with_common_layout_of_locus(locus):
    """Returns a copy of the LocusResults record of either version in the layout in which they are compared.

    This is the layout of C++ with these changes: AlleleQualityMetrics is the list of alleles, the shorter one first,
    without the AlleleNumber and ConfidenceIntervalDividedByAlleleSize that only C++ writes; RepeatAllelePhasing has no
    NumberOfPossiblePairings and ChosenPairingIsTiedWithNextBest, which only C++ writes; and the fields that Rust
    computes differently on purpose are left out.
    """
    locus = dict(locus)
    haplotypes = locus.pop("Haplotypes", [])
    motifs, motif_pairs = (locus.pop(name, None) for name in ("MotifsInAllReads", "MotifPairsInAllReads"))
    variants = {variant_id: cpp_repeat_in_common_layout(variant)
                for variant_id, variant in locus.get("Variants", {}).items()}
    repeat_ids = [variant_id for variant_id, variant in variants.items() if variant.get("VariantType") == "Repeat"]
    phasing = locus.get("RepeatAllelePhasing", {})
    if "NumberOfPossiblePairings" in phasing:
        phasing = without_fields(phasing, ["ChosenPairingIsTiedWithNextBest", "NumberOfPossiblePairings"])
    elif haplotypes and len(repeat_ids) > 1:
        sizes = [{repeat_id: allele["AlleleSize"] for repeat_id, allele in haplotype["Repeats"].items()}
                 for haplotype in haplotypes]
        # Two equal haplotypes are written once
        phasing = {**phasing,
                   "RepeatSizesOnEachHaplotype": sizes * (2 if len(sizes) < float(locus["AlleleCount"]) else 1)}
    if phasing:
        locus["RepeatAllelePhasing"] = phasing
    for repeat_id in repeat_ids:
        add_rust_alleles_in_common_layout(variants[repeat_id], haplotypes if len(repeat_ids) == 1 else [
            haplotype["Repeats"][repeat_id] for haplotype in haplotypes])
        if motifs is not None:
            variants[repeat_id]["MotifComposition"] = {"MotifPairs": motif_pairs, "Motifs": motifs} if motifs else {}
    if variants:
        locus["Variants"] = {variant_id: dict(sorted(variant.items())) for variant_id, variant in variants.items()}
    return dict(sorted(locus.items()))


def with_common_layout(output):
    """Returns a copy of a JSON output of either version with its loci in the common layout (see
    with_common_layout_of_locus)."""
    output = dict(output)
    if "LocusResults" in output:
        output["LocusResults"] = {
            locus_id: with_common_layout_of_locus(locus) for locus_id, locus in output["LocusResults"].items()}
    return output


def with_common_layout_in_text(text):
    """The text of a JSON output of either version, or of a part of it, with its loci in the common layout (see
    with_common_layout_of_locus). A record that isn't laid out as either mode does it (see dump_like_nlohmann) stays as
    it is, so that it differs from that of the other version."""
    def convert(match):
        locus = parse_keeping_text(match[2])
        for inline_motif_counts in False, True:
            if dump_like_nlohmann(locus, 4, inline_motif_counts) == match[2]:
                locus = dump_like_nlohmann(with_common_layout_of_locus(locus), 4, inline_motif_counts)
                return f"    {match[1]}: {locus}"
        return match[0]

    return LOCUS_RECORD.sub(convert, text)


def load_json(path):
    """Loads an ExpansionHunter JSON output, optionally gzipped, in the common layout (see with_common_layout_of_locus)
    and without the volatile fields."""
    with open_text(path) as f:
        record = with_common_layout(json.load(f))
    for field in MASKED_TOP_LEVEL_FIELDS:
        record.pop(field, None)
    for field in MASKED_RUN_INFO_FIELDS:
        record.get("RunInfo", {}).pop(field, None)
    return remove_fields_named(record, MASKED_FIELD_NAMES)


def load_outputs(expected_path, actual_path, ignored_fields=()):
    """Loads the JSON outputs of the C++ and Rust versions so that they can be compared.

    Args:
        expected_path: the C++ output, optionally gzipped.
        actual_path: the Rust output, optionally gzipped.
        ignored_fields: field names (removed at any depth) and dotted paths (removed only there; see
            remove_ignored_fields).

    Returns:
        A list of the two outputs (see load_json and with_cpp_fields) without the ignored fields.
    """
    return [remove_ignored_fields(output, ignored_fields)
            for output in with_cpp_fields(load_json(expected_path), load_json(actual_path))]


def with_cpp_fields(expected, actual):
    """Replaces, in place, the fields of the Rust output that C++ writes in another way by what C++ writes, and removes
    from both outputs those that can't be compared.

    Args:
        expected: the JSON output of the C++ version.
        actual: the JSON output of the Rust version.

    Returns:
        A list of the two outputs.
    """
    without_added_pairs = rare_repeats_without_added_pairs(actual)
    return [with_cpp_rare_repeat_fields(with_cpp_missing_genotype_fields(output), without_added_pairs)
            for output in (expected, actual)]


def with_cpp_missing_genotype_fields(output):
    """Replaces the Rust version's MissingGenotypeReason and LocusSkippedReason by what C++ writes, in place.

    A locus that was not genotyped gets "Status": "skipped" and a Reason, or is removed if the catalog loader skipped it
    or it was skipped in seeking mode, and a variant without a genotype gets nothing. Outside of seeking mode, the
    CountOfOfftargetReadPairs of a locus without coverage is removed, since C++ doesn't write it at a locus without
    reads. A locus that failed in the full genotyper of optimized-streaming mode is still a difference: C++ leaves it
    out of the output.

    Args:
        output: the JSON output of either version.

    Returns:
        The same output, which is unchanged if the C++ version wrote it.
    """
    loci = output.get("LocusResults", {})
    is_seeking_mode = output.get("RunInfo", {}).get("AnalysisMode") == "seeking"
    for locus_id, locus in list(loci.items()):
        for variant in locus.get("Variants", {}).values():
            variant.pop("MissingGenotypeReason", None)
            if not is_seeking_mode and float(locus.get("Coverage", 1)) == 0:
                variant.pop("CountOfOfftargetReadPairs", None)
        reason = locus.pop("LocusSkippedReason", None)
        if reason in REASONS_WITHOUT_CPP_RECORD or reason and is_seeking_mode:
            del loci[locus_id]
        elif reason:
            locus.update({"Reason": CPP_REASONS[reason], "Status": "skipped"})
    return output


def rare_repeats(output):
    """The (LocusId, VariantId) of every RareRepeat with a record in a JSON output of either version."""
    return {(locus_id, variant_id) for locus_id, locus in output.get("LocusResults", {}).items()
            for variant_id, variant in locus.get("Variants", {}).items()
            if variant.get("VariantSubtype") == "RareRepeat"}


def rare_repeats_without_added_pairs(output):
    """The RareRepeats (see rare_repeats) of a Rust output in optimized-streaming mode whose genotype with off-target
    reads is their regular genotype, since no read pairs were added. Their confidence intervals can differ from those of
    C++, which computes the interval of every RareRepeat as in seeking mode."""
    repeats = set()
    if output.get("RunInfo", {}).get("AnalysisMode") == "optimized-streaming":
        for locus_id, variant_id in rare_repeats(output):
            variant = output["LocusResults"][locus_id]["Variants"][variant_id]
            if all(field in variant and variant[field] == variant.get(field + "WithOfftargetReads")
                   for field in ("Genotype", "GenotypeConfidenceInterval")):
                repeats.add((locus_id, variant_id))
    return repeats


def with_cpp_rare_repeat_fields(output, without_added_pairs):
    """Moves the genotype with off-target reads of each RareRepeat, and its read visualization, to the fields where C++
    writes them, and removes the other fields that depend on the off-target reads in C++, in place.

    Args:
        output: the JSON output of either version.
        without_added_pairs: the RareRepeats whose confidence interval is removed too (see
            rare_repeats_without_added_pairs).

    Returns:
        The same output.
    """
    for locus_id, variant_id in rare_repeats(output):
        locus = output["LocusResults"][locus_id]
        fields_to_remove = FIELDS_WITH_OFFTARGET_READS_IN_CPP + ["CountOfOfftargetReadPairs"]
        if (locus_id, variant_id) in without_added_pairs:
            fields_to_remove.append("GenotypeConfidenceInterval")
        for record in (locus, locus["Variants"][variant_id]):
            for cpp_field, field in (
                    ("Genotype", "GenotypeWithOfftargetReads"),
                    ("GenotypeConfidenceInterval", "GenotypeConfidenceIntervalWithOfftargetReads"),
                    ("CompressedReadViz", "CompressedReadVizWithOfftargetReads")):
                if field in record:
                    record[cpp_field] = record.pop(field)
            for field in fields_to_remove:
                record.pop(field, None)
    return output


def remove_path(value, path):
    """Removes, in place, the field at a path of keys from `value`, where "*" matches every key of an object and every
    element of a list."""
    if not path:
        return
    key, rest = path[0], path[1:]
    if isinstance(value, dict):
        children = list(value) if key == "*" else [key] if key in value else []
        for child in children:
            if rest:
                remove_path(value[child], rest)
            else:
                del value[child]
    elif isinstance(value, list) and key == "*" and rest:
        for element in value:
            remove_path(element, rest)


def remove_ignored_fields(value, ignored_fields):
    """Returns a copy of a JSON value without the ignored fields.

    Args:
        value: a JSON value.
        ignored_fields: field names and dotted paths. A name without a dot is removed at any depth; a dotted path such
            as "LocusResults.*.Variants.*.CountOfOfftargetReadPairs" is followed from the top of `value`, with "*"
            matching any key or list element, and only its last field is removed.

    Returns:
        The copy.
    """
    value = remove_fields_named(value, {field for field in ignored_fields if "." not in field})
    for field in ignored_fields:
        if "." in field:
            remove_path(value, field.split("."))
    return value


def remove_fields_named(value, names):
    """Returns a copy of a JSON value without the fields with the given names, at any depth."""
    if isinstance(value, dict):
        return {k: remove_fields_named(v, names) for k, v in value.items() if k not in names}
    if isinstance(value, list):
        return [remove_fields_named(v, names) for v in value]
    return value


def load_catalog_variant_ids(path):
    """Returns {LocusId: list of VariantIds} for a variant catalog, optionally gzipped.

    A locus without a VariantId field gets the ids that ExpansionHunter gives its variants: the LocusId for a single
    reference region, and otherwise "<LocusId>_<region>" for each region.
    """
    with open_text(path) as f:
        catalog = json.load(f)
    variant_ids = {}
    for locus in catalog:
        locus_id, regions = locus["LocusId"], locus["ReferenceRegion"]
        ids = locus.get("VariantId", locus_id)
        if "VariantId" not in locus and isinstance(regions, list) and len(regions) > 1:
            ids = [f"{locus_id}_{region}" for region in regions]
        variant_ids[locus_id] = ids if isinstance(ids, list) else [ids]
    return variant_ids


def variant_states(locus_results, catalog_variant_ids):
    """Maps (LocusId, VariantId) to (state, variant record) for every variant in LocusResults.

    The record of a skipped locus has no Variants, so each of the locus's variant ids in catalog_variant_ids (see
    load_catalog_variant_ids) gets the state "skipped" and an empty record.
    """
    states = {}
    for locus_id, locus in locus_results.items():
        if locus.get("Status") == "skipped":
            for variant_id in catalog_variant_ids[locus_id]:
                states[(locus_id, variant_id)] = ("skipped", {})
            continue
        for variant_id, variant in locus.get("Variants", {}).items():
            state = "called" if "Genotype" in variant else "no-call"
            states[(locus_id, variant_id)] = (state, variant)
    return states


def parse_ci(ci):
    """Parses a GenotypeConfidenceInterval like '2-2/10-12' into a list of (low, high) pairs."""
    return [tuple(int(x) for x in part.split("-")) for part in ci.split("/")]


def cis_overlap(expected_ci, actual_ci):
    """Returns True when every allele's confidence intervals overlap."""
    expected, actual = parse_ci(expected_ci), parse_ci(actual_ci)
    return len(expected) == len(actual) and all(
        e_low <= a_high and a_low <= e_high for (e_low, e_high), (a_low, a_high) in zip(expected, actual))


def differing_paths(expected, actual, path=""):
    """Lists the JSON paths whose values differ between two records (floats compared exactly)."""
    if isinstance(expected, dict) and isinstance(actual, dict):
        diffs = []
        for key in sorted(set(expected) | set(actual)):
            if key not in expected or key not in actual:
                diffs.append(f"{path}/{key}")
            else:
                diffs.extend(differing_paths(expected[key], actual[key], f"{path}/{key}"))
        return diffs
    return [] if expected == actual else [path or "/"]


def compare_locus_results(expected_json, actual_json, catalog_variant_ids):
    """Compares LocusResults and returns a summary dict with counts and the discordant keys.

    Variant records are compared per (LocusId, VariantId) key, under "<LocusId>/<VariantId>" in field_differences; the
    locus-level fields of a locus present in both (Coverage, ReadLength, RepeatAllelePhasing, a skipped locus's Reason,
    ...) under "<LocusId>". catalog_variant_ids holds the variant ids of each locus (see load_catalog_variant_ids).
    """
    expected_loci = expected_json.get("LocusResults", {})
    actual_loci = actual_json.get("LocusResults", {})
    expected = variant_states(expected_loci, catalog_variant_ids)
    actual = variant_states(actual_loci, catalog_variant_ids)
    summary = {
        "keys": 0, "state_changes": [], "called_by_both": 0, "genotype_identical": 0,
        "ci_comparable": 0, "ci_identical": 0, "ci_overlap": 0, "field_differences": {},
    }
    for key in sorted(set(expected) | set(actual)):
        summary["keys"] += 1
        expected_state, expected_record = expected.get(key, ("absent", None))
        actual_state, actual_record = actual.get(key, ("absent", None))
        if expected_state != actual_state:
            summary["state_changes"].append({"key": list(key), "expected": expected_state, "actual": actual_state})
            continue
        if expected_state == "called":
            summary["called_by_both"] += 1
            summary["genotype_identical"] += expected_record["Genotype"] == actual_record["Genotype"]
            expected_ci = expected_record.get("GenotypeConfidenceInterval")
            actual_ci = actual_record.get("GenotypeConfidenceInterval")
            if expected_ci is not None and actual_ci is not None:
                summary["ci_comparable"] += 1
                summary["ci_identical"] += expected_ci == actual_ci
                summary["ci_overlap"] += cis_overlap(expected_ci, actual_ci)
        diffs = differing_paths(expected_record, actual_record)
        if diffs:
            summary["field_differences"]["/".join(key)] = diffs
    for locus_id in sorted(set(expected_loci) & set(actual_loci)):
        diffs = differing_paths(
            {k: v for k, v in expected_loci[locus_id].items() if k != "Variants"},
            {k: v for k, v in actual_loci[locus_id].items() if k != "Variants"})
        if diffs:
            summary["field_differences"][locus_id] = diffs
    return summary


def compare_json_outside_locus_results(expected_json, actual_json):
    """Lists differing paths in everything except LocusResults (SampleParameters and the unmasked RunInfo)."""
    expected = {k: v for k, v in expected_json.items() if k != "LocusResults"}
    actual = {k: v for k, v in actual_json.items() if k != "LocusResults"}
    return differing_paths(expected, actual)


def rare_repeat_intervals(expected, actual):
    """The VariantId of every RareRepeat in the two outputs of load_outputs, with whether its confidence interval is
    compared."""
    return {variant_id: "GenotypeConfidenceInterval" in output["LocusResults"][locus_id]["Variants"][variant_id]
            for output in (expected, actual) for locus_id, variant_id in rare_repeats(output)}


def comparable_rare_repeat_sample(sample, with_interval):
    """The sample fields of a RareRepeat's VCF record that can be compared: LC, and the genotype with off-target reads
    as REPCN and, if asked for, REPCI. C++ has it in these fields, the Rust version in REPCN_OT and REPCI_OT. The
    alleles are in order of size, since their order in a record depends on which one has the reference size, in the Rust
    version without the off-target reads."""
    sizes, intervals = (sample.get(name + "_OT", sample[name]).split("/") for name in ("REPCN", "REPCI"))
    # The length comes first so that the sizes are in numerical order
    alleles = sorted(zip(sizes, intervals), key=lambda allele: (len(allele[0]), allele))
    comparable = {"LC": sample["LC"], "REPCN": "/".join(size for size, _ in alleles)}
    if with_interval:
        comparable["REPCI"] = "/".join(interval for _, interval in alleles)
    return comparable


def comparable_vcf_lines(path, rare_repeats_with_interval):
    """The lines of a VCF of either version without what differs on purpose.

    This is the OFFTARGET_VCF_FIELDS, in the header and in the records, and in the records of the RareRepeats, ALT and
    the sample fields that follow from the regular genotype, which includes the off-target reads only in the C++ version
    (see comparable_rare_repeat_sample), with the ##ALT lines of the alleles that only these records have.

    Args:
        path: the VCF, optionally gzipped.
        rare_repeats_with_interval: the VariantIds of the RareRepeats, with whether to keep their confidence interval
            (see rare_repeat_intervals).

    Returns:
        A list of lines, without their newlines.

    Raises:
        ValueError: if the last line has no newline, or a record doesn't have a value for each FORMAT field.
    """
    with open_text(path) as f:
        *lines, after_last_newline = f.read().split("\n")
    if after_last_newline:
        raise ValueError(f"{path} doesn't end with a newline")
    header, records, alleles, rare_repeat_alleles = [], [], set(), set()
    for line in lines:
        if line.startswith("#"):
            header.append(line)
            continue
        fields = line.split("\t")
        sample = dict(zip(fields[8].split(":"), fields[9].split(":"), strict=True))
        variant_id = re.search(r"(?:^|;)VARID=([^;]*)", fields[7])[1]
        if variant_id in rare_repeats_with_interval:
            rare_repeat_alleles.update(fields[4].split(","))
            fields[4] = "."
            sample = comparable_rare_repeat_sample(sample, rare_repeats_with_interval[variant_id])
        else:
            alleles.update(fields[4].split(","))
            sample = {name: value for name, value in sample.items() if name not in OFFTARGET_VCF_FIELDS}
        fields[8:10] = ":".join(sample), ":".join(sample.values())
        records.append("\t".join(fields))
    left_out = tuple(f"##FORMAT=<ID={name}," for name in OFFTARGET_VCF_FIELDS) + tuple(
        f"##ALT=<ID={allele.strip('<>')}," for allele in rare_repeat_alleles - alleles)
    return [line for line in header if not line.startswith(left_out)] + records


def load_vcf_body(path, rare_repeats_with_interval):
    """Returns the VCF's records keyed by (CHROM, POS, INFO) and all its header lines (see comparable_vcf_lines)."""
    records, header = {}, []
    for line in comparable_vcf_lines(path, rare_repeats_with_interval):
        if line.startswith("#"):
            header.append(line)
            continue
        fields = line.split("\t")
        records[(fields[0], fields[1], fields[7])] = line
    return records, header


def compare_vcfs(expected_path, actual_path, rare_repeats_with_interval):
    """Compares two VCFs record by record (see comparable_vcf_lines) and returns a summary dict."""
    expected, expected_header = load_vcf_body(expected_path, rare_repeats_with_interval)
    actual, actual_header = load_vcf_body(actual_path, rare_repeats_with_interval)
    missing = sorted(set(expected) - set(actual))
    extra = sorted(set(actual) - set(expected))
    changed = sorted(k for k in set(expected) & set(actual) if expected[k] != actual[k])
    return {
        "header_identical": expected_header == actual_header,
        "records_expected": len(expected), "records_actual": len(actual),
        "missing": [list(k) for k in missing], "extra": [list(k) for k in extra],
        "changed": [{"key": list(k), "expected": expected[k], "actual": actual[k]} for k in changed],
    }


def is_identical(summary):
    """Returns True when the comparison found no difference at all."""
    locus = summary["locus_results"]
    identical = (not locus["state_changes"] and not locus["field_differences"]
                 and not summary["outside_locus_results"])
    if "vcf" in summary:
        vcf = summary["vcf"]
        identical = identical and vcf["header_identical"] and not (vcf["missing"] or vcf["extra"] or vcf["changed"])
    return identical


def main():
    """Parses arguments, compares the outputs and prints a JSON summary."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--expected", required=True, help="expected (oracle) JSON output, optionally gzipped")
    parser.add_argument("--actual", required=True, help="actual (Rust) JSON output, optionally gzipped")
    parser.add_argument("--catalog", required=True, help="variant catalog of both runs, optionally gzipped")
    parser.add_argument("--expected-vcf", help="expected VCF output")
    parser.add_argument("--actual-vcf", help="actual VCF output")
    parser.add_argument("--require-identical", action="store_true", help="exit 1 unless the outputs are identical")
    parser.add_argument("--ignore-fields", action="extend", nargs="+", default=[], metavar="FIELD",
                        help="JSON fields to leave out of the comparison: a name (at any depth) or a dotted path from "
                             "the top of the document, with * matching any key")
    args = parser.parse_args()

    expected_json, actual_json = load_outputs(args.expected, args.actual, args.ignore_fields)
    summary = {
        "locus_results": compare_locus_results(expected_json, actual_json, load_catalog_variant_ids(args.catalog)),
        "outside_locus_results": compare_json_outside_locus_results(expected_json, actual_json),
    }
    if args.expected_vcf and args.actual_vcf:
        summary["vcf"] = compare_vcfs(
            args.expected_vcf, args.actual_vcf, rare_repeat_intervals(expected_json, actual_json))
    summary["identical"] = is_identical(summary)
    json.dump(summary, sys.stdout, indent=2)
    print()
    if args.require_identical and not summary["identical"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
