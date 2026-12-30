"""Tests for compare_eh_outputs."""

import json
import os
import tempfile
import unittest

import compare_eh_outputs as c

REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")


def locus(variants, **extra):
    """Builds a LocusResults entry with the given variants."""
    return dict({"Variants": variants}, **extra)


class VariantStatesTests(unittest.TestCase):
    def test_states_are_called_nocall_and_skipped(self):
        results = {
            "A": locus({"A": {"Genotype": "2/3", "GenotypeConfidenceInterval": "2-2/3-3"}, "A_SNV": {}}),
            "B": {"LocusId": "B", "Status": "skipped", "Reason": "error"},
        }
        states = c.variant_states(results, {"A": ["A", "A_SNV"], "B": ["B", "B_SNV"]})
        self.assertEqual(states[("A", "A")][0], "called")
        self.assertEqual(states[("A", "A_SNV")][0], "no-call")
        self.assertEqual(states[("B", "B")][0], "skipped")
        self.assertEqual(states[("B", "B_SNV")][0], "skipped")
        self.assertEqual(len(states), 4)


class CatalogVariantIdsTests(unittest.TestCase):
    def test_loci_without_variant_ids_get_the_default_ones(self):
        catalog = [
            {"LocusId": "A", "ReferenceRegion": "chr1:10-20"},
            {"LocusId": "B", "ReferenceRegion": ["chr1:30-40"]},
            {"LocusId": "C", "ReferenceRegion": ["chr1:50-51", "chr1:60-70"]},
            {"LocusId": "D", "ReferenceRegion": "chr1:80-90", "VariantId": "D_REPEAT"},
            {"LocusId": "E", "ReferenceRegion": ["chr1:100-101", "chr1:110-120"], "VariantId": ["E_SNV", "E_REPEAT"]},
        ]
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "catalog.json")
            with open(path, "w") as f:
                json.dump(catalog, f)
            self.assertEqual(c.load_catalog_variant_ids(path), {
                "A": ["A"], "B": ["B"], "C": ["C_chr1:50-51", "C_chr1:60-70"], "D": ["D_REPEAT"],
                "E": ["E_SNV", "E_REPEAT"]})


class SkippedLocusTests(unittest.TestCase):
    """The parallel_processing goldens: 5 variants at 4 loci, of which only-quick genotyping skips CHR4_MULTI, which has
    two."""

    def setUp(self):
        golden = os.path.join(REPO, "tests", "golden", "parallel_processing")
        self.auto = c.load_json(os.path.join(golden, "streaming_auto", "out.json"))
        self.only_quick = c.load_json(os.path.join(golden, "streaming_only_quick", "out.json"))
        self.variant_ids = c.load_catalog_variant_ids(
            os.path.join(REPO, "tests", "e2e", "data", "parallel_processing_fixtures", "variant_catalog.json"))

    def test_each_variant_of_a_locus_skipped_on_one_side_changes_state(self):
        for expected, actual, states in ((self.auto, self.only_quick, ("called", "skipped")),
                                         (self.only_quick, self.auto, ("skipped", "called"))):
            summary = c.compare_locus_results(expected, actual, self.variant_ids)
            self.assertEqual(summary["keys"], 5)
            self.assertEqual(summary["state_changes"], [
                {"key": ["CHR4_MULTI", variant_id], "expected": states[0], "actual": states[1]}
                for variant_id in ("CHR4_MULTI_chr4:1400-1401", "CHR4_MULTI_chr4:1405-1475")])

    def test_each_variant_of_a_locus_skipped_on_both_sides_is_counted(self):
        summary = c.compare_locus_results(self.only_quick, self.only_quick, self.variant_ids)
        self.assertEqual(summary["keys"], 5)
        self.assertEqual(summary["state_changes"], [])
        self.assertEqual(summary["field_differences"], {})

    def test_a_different_reason_for_skipping_is_a_difference_of_the_locus(self):
        other_reason = json.loads(json.dumps(self.only_quick))
        other_reason["LocusResults"]["CHR4_MULTI"]["Reason"] = "error"
        summary = c.compare_locus_results(self.only_quick, other_reason, self.variant_ids)
        self.assertEqual(summary["state_changes"], [])
        self.assertEqual(summary["field_differences"], {"CHR4_MULTI": ["/Reason"]})


class MissingGenotypeReasonTests(unittest.TestCase):
    def test_the_rust_fields_are_replaced_by_the_cpp_ones(self):
        rust = {"LocusResults": {
            "A": locus({"A": {"VariantId": "A", "MissingGenotypeReason": "low_coverage"}}),
            "B": {"LocusId": "B", "LocusSkippedReason": "only_quick"},
            "C": {"LocusId": "C", "LocusSkippedReason": "locus_definition_invalid_locus_structure"},
            "D": {"LocusId": "D", "LocusSkippedReason": "contig_not_in_reads_file"},
            "E": {"LocusId": "E", "LocusSkippedReason": "too_close_to_contig_end"},
            "F": {"LocusId": "F", "LocusSkippedReason": "reference_region_is_too_wide"},
            "G": {"LocusId": "G", "LocusSkippedReason": "motif_is_too_long"},
        }}
        cpp = {"LocusResults": {
            "A": locus({"A": {"VariantId": "A"}}),
            "B": {"LocusId": "B", "Reason": "genotyping_approach_only_quick", "Status": "skipped"},
            "C": {"LocusId": "C", "Reason": "error", "Status": "skipped"},
        }}
        # As text, since the order of the fields matters where outputs are compared as text
        self.assertEqual(json.dumps(c.with_cpp_missing_genotype_fields(rust)), json.dumps(cpp))
        self.assertEqual(json.dumps(c.with_cpp_missing_genotype_fields(json.loads(json.dumps(cpp)))), json.dumps(cpp))

    def test_the_count_of_offtarget_read_pairs_is_removed_at_loci_without_coverage_outside_of_seeking_mode(self):
        for mode, coverage, is_removed in (
                ("optimized-streaming", 0.0, True), ("optimized-streaming", 5.0, False), ("seeking", 0.0, False)):
            variant = {"CountOfOfftargetReadPairs": 0, "VariantId": "A"}
            output = {"RunInfo": {"AnalysisMode": mode},
                      "LocusResults": {"A": locus({"A": variant}, Coverage=coverage)}}
            c.with_cpp_missing_genotype_fields(output)
            self.assertEqual("CountOfOfftargetReadPairs" not in variant, is_removed, (mode, coverage))

    def test_the_loci_skipped_in_seeking_mode_are_removed(self):
        run_info = {"AnalysisMode": "seeking"}
        genotyped = {"A": locus({"A": {"VariantId": "A"}})}
        self.assertEqual(
            c.with_cpp_missing_genotype_fields({"RunInfo": run_info, "LocusResults": {
                **genotyped, "B": {"LocusId": "B", "LocusSkippedReason": "too_many_Ns_in_flanks"}}}),
            {"RunInfo": run_info, "LocusResults": genotyped})


class CommonLayoutTests(unittest.TestCase):
    """The same loci as C++ and Rust write them."""

    @staticmethod
    def metrics(allele_size, **more_fields):
        return {"AlleleSize": allele_size, "Depth": allele_size + 0.5, "HighQualityUnambiguousReads": allele_size * 2,
                "pOk": 0.9, **more_fields}

    def cpp_metrics(self, *allele_sizes_and_numbers):
        return {"Alleles": [self.metrics(size, AlleleNumber=number, ConfidenceIntervalDividedByAlleleSize=0.0)
                            for size, number in allele_sizes_and_numbers], "VariantId": "A"}

    def loci_with_one_repeat(self):
        """The records of a locus with one repeat and a small variant, with every field that is in another place."""
        motifs, motif_pairs = {"1:CAG": {"count": 50, "reads": 9}}, {"[1][1]": {"count": 41, "reads": 9}}
        snv = {"Genotype": "0/1", "VariantId": "A_SNV", "VariantType": "SmallVariant"}
        repeat = {"Genotype": "4/29", "VariantId": "A", "VariantType": "Repeat"}
        cpp = {
            "AlleleCount": 2, "LocusId": "A", "Variants": {"A_SNV": snv, "A": {
                **repeat,
                "AlleleQualityMetrics": self.cpp_metrics((4, 1), (29, 2)),
                "ConsensusSequences": ["C", "CC"], "ConsensusSequencesReadSupport": ["1", "11"],
                "CountsOfHighQualityUnambiguousReads": "(4, 8), (29, 58)",
                "FlankingVariants": [{"AlleleSize": 4, "HaplotypeRegion": "chr9:1-9", "Variants": []}],
                "LongestPureSegments": {"CAG": {"LPS": "4/.", "LPSRange": "4-4/20-29"}},
                "MotifComposition": {"Allele1": {"MotifPairs": {}, "Motifs": {}}, "Allele2": {},
                                     "MotifPairs": motif_pairs, "Motifs": motifs},
            }}}
        rust = {
            "AlleleCount": 2,
            "Haplotypes": [
                self.metrics(size, ConsensusSequence="G", ConsensusSequenceReadSupport="5", FlankingVariantsRegion=None,
                             FlankingVariants={"chr9:27573484-A-AG": "10,0,3"}, LPS={"CAG": None},
                             LPSRange={"CAG": "1-9"}, Motifs={"1:CAG": {}}, MotifPairs={})
                for size in (4, 29)],
            "LocusId": "A", "MotifPairsInAllReads": motif_pairs, "MotifsInAllReads": motifs,
            "Variants": {"A_SNV": snv, "A": repeat}}
        return cpp, rust

    def loci_with_two_repeats(self, sizes_on_each_haplotype=((17, 9), (17, 7)), number_of_possible_pairings=2):
        """The records of a locus with the repeats A and B with the given sizes on each haplotype."""
        def variants(**fields_by_repeat):
            return {repeat_id: {"Genotype": "2/3", "VariantId": repeat_id, "VariantType": "Repeat", **fields}
                    for repeat_id, fields in fields_by_repeat.items()}

        def cpp_fields(sizes):
            distinct_sizes = sorted(set(sizes))
            return {
                # C++ lists the alleles in the order of the haplotypes
                "AlleleQualityMetrics": self.cpp_metrics(
                    *((size, distinct_sizes.index(size) + 1) for size in dict.fromkeys(sizes))),
                "CountsOfHighQualityUnambiguousReads": ", ".join(f"({size}, {size * 2})" for size in distinct_sizes)}

        fragments = {}
        if number_of_possible_pairings > 1:
            fragments = {"FragmentsSupportingChosenPairingOverNextBest": 3,
                         "FragmentsSupportingNextBestPairingOverChosen": 1}
        cpp = {
            "AlleleCount": 2, "LocusId": "AB",
            "RepeatAllelePhasing": {
                **fragments, **({"ChosenPairingIsTiedWithNextBest": False} if fragments else {}),
                "NumberOfPossiblePairings": number_of_possible_pairings,
                "RepeatSizesOnEachHaplotype": [dict(zip("AB", sizes)) for sizes in sizes_on_each_haplotype]},
            "Variants": variants(**{repeat_id: cpp_fields(sizes)
                                    for repeat_id, sizes in zip("AB", zip(*sizes_on_each_haplotype))})}
        haplotypes, written = [], set()
        for sizes in dict.fromkeys(sizes_on_each_haplotype):
            repeats = {}
            for repeat_id, size in zip("AB", sizes):
                # The metrics are written once per size
                repeats[repeat_id] = {"AlleleSize": size} if (repeat_id, size) in written else self.metrics(size)
                written.add((repeat_id, size))
            haplotypes.append({"ConsensusSequence": "G", "Repeats": repeats})
        rust = {"AlleleCount": 2, "Haplotypes": haplotypes, "LocusId": "AB", "Variants": variants(A={}, B={})}
        if fragments:
            rust["RepeatAllelePhasing"] = fragments
        return cpp, rust

    def test_both_versions_of_a_locus_have_the_same_common_layout(self):
        for name, loci in (
                ("one repeat", self.loci_with_one_repeat()),
                ("two repeats, one of them homozygous", self.loci_with_two_repeats()),
                ("two homozygous repeats", self.loci_with_two_repeats(((17, 9), (17, 9)), 1))):
            with self.subTest(name=name):
                # Both versions write the fields in alphabetical order
                cpp, rust = json.loads(json.dumps(loci, sort_keys=True))
                expected, actual = c.with_common_layout_of_locus(cpp), c.with_common_layout_of_locus(rust)
                for inline_motif_counts in False, True:
                    # As text, since the order of the fields matters where outputs are compared as text
                    cpp_text, rust_text, expected_text, actual_text = (
                        '    "L": ' + c.dump_like_nlohmann(locus, 4, inline_motif_counts)
                        for locus in (cpp, rust, expected, actual))
                    self.assertEqual(expected_text, actual_text)
                    self.assertEqual(c.with_common_layout_in_text(cpp_text), expected_text)
                    self.assertEqual(c.with_common_layout_in_text(rust_text), expected_text)

    def test_what_both_versions_compute_the_same_way_is_compared(self):
        def differences(loci, change):
            cpp, rust = json.loads(json.dumps(loci))
            change(rust)
            return c.differing_paths(c.with_common_layout_of_locus(cpp), c.with_common_layout_of_locus(rust))

        for change, expected in (
                (lambda locus: locus["Haplotypes"][1].update(Depth=1), ["/AlleleQualityMetrics"]),
                (lambda locus: locus["Haplotypes"][0].update(NewField=1), ["/AlleleQualityMetrics"]),
                (lambda locus: locus["Haplotypes"].pop(),
                 ["/AlleleQualityMetrics", "/CountsOfHighQualityUnambiguousReads"]),
                (lambda locus: locus["MotifsInAllReads"]["1:CAG"].update(count=51),
                 ["/MotifComposition/Motifs/1:CAG/count"]),
                (lambda locus: locus.pop("MotifPairsInAllReads"), ["/MotifComposition/MotifPairs"])):
            self.assertEqual(
                differences(self.loci_with_one_repeat(), change), ["/Variants/A" + path for path in expected])

        def change_size(locus):
            locus["Haplotypes"][1]["Repeats"]["A"]["AlleleSize"] = 18

        self.assertEqual(differences(self.loci_with_two_repeats(), change_size),
                         ["/RepeatAllelePhasing/RepeatSizesOnEachHaplotype"])

    def test_alleles_without_high_quality_unambiguous_reads(self):
        cpp, rust = self.loci_with_one_repeat()
        del cpp["Variants"]["A"]["CountsOfHighQualityUnambiguousReads"]
        for allele in cpp["Variants"]["A"]["AlleleQualityMetrics"]["Alleles"] + rust["Haplotypes"]:
            allele["HighQualityUnambiguousReads"] = 0
        self.assertEqual(c.with_common_layout_of_locus(rust), c.with_common_layout_of_locus(cpp))

    def test_motif_composition_without_reads_is_empty(self):
        repeat = {"VariantId": "A", "VariantType": "Repeat"}
        self.assertEqual(
            c.with_common_layout_of_locus(
                {"MotifPairsInAllReads": {}, "MotifsInAllReads": {}, "Variants": {"A": repeat}}),
            {"Variants": {"A": {"MotifComposition": {}, **repeat}}})

    def test_a_record_with_another_layout_stays_as_it_is(self):
        _, rust = self.loci_with_two_repeats()
        text = json.dumps({"LocusResults": {"L": rust}}, indent=2, sort_keys=True)
        self.assertNotEqual(c.with_common_layout_in_text(text), text)
        text = text.replace('"AlleleCount": 2', '"AlleleCount":  2')
        self.assertEqual(c.with_common_layout_in_text(text), text)

    def test_the_golden_outputs_keep_their_other_fields(self):
        path = os.path.join(REPO, "tests", "golden", "offtarget_discovery", "seeking_annotations", "out.json")
        with open(path) as f:
            text = f.read()
        locus = c.load_json(path)["LocusResults"]["RFC1"]
        self.assertEqual(json.loads(c.with_common_layout_in_text(text))["LocusResults"]["RFC1"], locus)
        before = json.loads(text)["LocusResults"]["RFC1"]
        self.assertEqual(set(before), set(locus))
        self.assertEqual(set(before["Variants"]["RFC1"]) - set(locus["Variants"]["RFC1"]),
                         {"ConsensusSequences", "ConsensusSequencesReadSupport", "FlankingVariants", "LongestPureSegments"})


class RareRepeatTests(unittest.TestCase):
    @staticmethod
    def output(record, analysis_mode="seeking", **locus_fields):
        """An output with the RareRepeat A."""
        return {"RunInfo": {"AnalysisMode": analysis_mode}, "LocusResults": {
            "A": locus({"A": {"VariantId": "A", "VariantSubtype": "RareRepeat", **record}}, **locus_fields)}}

    def test_the_genotype_with_offtarget_reads_is_compared_with_the_cpp_genotype(self):
        for analysis_mode in "seeking", "optimized-streaming":
            cpp = self.output(
                {"AlleleQualityMetrics": [1, 2], "Genotype": "2/50", "GenotypeConfidenceInterval": "2-2/40-60",
                 "MotifComposition": {"Motifs": 9}}, analysis_mode, CompressedReadViz="large")
            rust = self.output(
                {"AlleleQualityMetrics": [3], "CountOfOfftargetReadPairs": 7, "Genotype": "2/20",
                 "GenotypeConfidenceInterval": "2-2/20-30",
                 "GenotypeConfidenceIntervalWithOfftargetReads": "2-2/40-60", "GenotypeWithOfftargetReads": "2/50",
                 "MotifComposition": {"Motifs": 5}},
                analysis_mode, CompressedReadViz="small", CompressedReadVizWithOfftargetReads="large")
            expected = self.output(
                {"Genotype": "2/50", "GenotypeConfidenceInterval": "2-2/40-60"}, analysis_mode,
                CompressedReadViz="large")
            self.assertEqual(c.rare_repeats(rust), {("A", "A")})
            # As text, since the order of the fields matters where outputs are compared as text
            self.assertEqual(
                [json.dumps(output) for output in c.with_cpp_fields(cpp, rust)], [json.dumps(expected)] * 2)

    def test_the_interval_is_left_out_only_in_optimized_streaming_mode_without_added_pairs(self):
        def intervals(analysis_mode, genotype, interval):
            """What is compared of the interval 2-2/20-40 of C++ and that of a Rust record with 2/20 and 2-2/20-25."""
            outputs = c.with_cpp_fields(
                self.output({"Genotype": genotype, "GenotypeConfidenceInterval": "2-2/20-40"}, analysis_mode),
                self.output({"CountOfOfftargetReadPairs": 0, "Genotype": "2/20",
                             "GenotypeConfidenceInterval": "2-2/20-25",
                             "GenotypeConfidenceIntervalWithOfftargetReads": interval,
                             "GenotypeWithOfftargetReads": genotype}, analysis_mode))
            variants = [output["LocusResults"]["A"]["Variants"]["A"] for output in outputs]
            self.assertEqual([variant["Genotype"] for variant in variants], [genotype] * 2)
            return [variant.get("GenotypeConfidenceInterval") for variant in variants]

        self.assertEqual(intervals("optimized-streaming", "2/20", "2-2/20-25"), [None, None])
        self.assertEqual(intervals("optimized-streaming", "2/20", "2-2/20-30"), ["2-2/20-40", "2-2/20-30"])
        self.assertEqual(intervals("optimized-streaming", "2/22", "2-2/20-25"), ["2-2/20-40", "2-2/20-25"])
        self.assertEqual(intervals("seeking", "2/20", "2-2/20-25"), ["2-2/20-40", "2-2/20-25"])

    def test_other_repeats_keep_their_two_genotypes(self):
        def output():
            return {"LocusResults": {"A": locus({"A": {
                "CountOfOfftargetReadPairs": 7, "Genotype": "2/20", "GenotypeWithOfftargetReads": "2/50",
                "VariantId": "A", "VariantSubtype": "Repeat"}})}}

        self.assertEqual(c.with_cpp_fields(output(), output()), [output(), output()])


class ComparableVcfLinesTests(unittest.TestCase):
    CPP_RECORDS = [("A", "<STR3>", "GT:REPCN:REPCI:LC", "0/1:2/3:2-2/3-3:30"),
                   ("RARE", "<STR4>,<STR50>", "GT:REPCN:REPCI:LC", "1/2:4/50:4-4/40-60:30")]
    # The genotype of RARE without off-target reads is 4/20, where 20 is the reference size
    RUST_RECORDS = [("A", "<STR3>", "GT:REPCN:REPCI:LC:REPCN_OT:REPCI_OT:RP_OT", "0/1:2/3:2-2/3-3:30:2/3:2-2/3-3:0"),
                    ("RARE", "<STR4>", "GT:REPCN:REPCI:LC:REPCN_OT:REPCI_OT:RP_OT",
                     "0/1:20/4:20-25/4-4:30:50/4:40-60/4-4:7")]

    @staticmethod
    def comparable_lines(alt_lines, records, format_lines=("GT", "LC"), with_interval=True):
        lines = ["##fileformat=VCFv4.1"] + [f"##FORMAT=<ID={name},Number=1>" for name in format_lines] + [
            f"##ALT=<ID={name},Description>" for name in alt_lines] + ["#CHROM\tPOS"] + [
            "\t".join(["chr1", "5", ".", "A", alt, ".", "PASS", f"END=9;VARID={variant_id};REPID=x", names, values])
            for variant_id, alt, names, values in records]
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "out.vcf")
            with open(path, "w") as f:
                f.write("\n".join(lines) + "\n")
            return c.comparable_vcf_lines(path, {"RARE": with_interval})

    def test_the_genotype_with_offtarget_reads_is_compared_with_the_cpp_genotype(self):
        for with_interval in True, False:
            cpp = self.comparable_lines(["STR3", "STR4", "STR50"], self.CPP_RECORDS, with_interval=with_interval)
            self.assertEqual(cpp, self.comparable_lines(
                ["STR3", "STR4"], self.RUST_RECORDS, ["GT", "LC", "REPCI_OT", "REPCN_OT", "RP_OT"], with_interval))
            self.assertEqual(cpp[-1].split("\t")[4:], [
                ".", ".", "PASS", "END=9;VARID=RARE;REPID=x"]
                + (["LC:REPCN:REPCI", "30:4/50:4-4/40-60"] if with_interval else ["LC:REPCN", "30:4/50"]))

    def test_differences_at_rare_repeats_are_found(self):
        cpp = self.comparable_lines([], self.CPP_RECORDS)
        self.assertNotEqual(cpp, self.comparable_lines([], self.RUST_RECORDS[:1]))
        for old, new in ("50/4", "51/4"), ("40-60/", "40-61/"), (":30:", ":31:"):
            changed = tuple(field.replace(old, new) for field in self.RUST_RECORDS[1])
            self.assertNotEqual(cpp, self.comparable_lines([], [self.RUST_RECORDS[0], changed]))

    def test_malformed_records_are_found(self):
        name, alt, names, values = self.CPP_RECORDS[0]
        for malformed_names, malformed_values in (names + ":RP_OT", values), (names, values + ":7"):
            with self.assertRaises(ValueError):
                self.comparable_lines([], [(name, alt, malformed_names, malformed_values)])
        self.assertNotEqual(self.comparable_lines([], [(name, alt, names, values)]),
                            self.comparable_lines([], [(name, alt, names, values + "\t")]))

    def test_alt_lines_are_left_out_only_for_alleles_that_only_rare_repeats_have(self):
        # No record has STR9
        self.assertEqual(
            [line for line in self.comparable_lines(["STR3", "STR4", "STR9"], self.CPP_RECORDS) if "##ALT" in line],
            ["##ALT=<ID=STR3,Description>", "##ALT=<ID=STR9,Description>"])


class CompareLocusResultsTests(unittest.TestCase):
    def test_identical_results_have_no_differences(self):
        record = {"LocusResults": {"A": locus({"A": {"Genotype": "2/3", "GenotypeConfidenceInterval": "2-2/3-3"}})}}
        summary = c.compare_locus_results(record, record, {})
        self.assertEqual(summary["called_by_both"], 1)
        self.assertEqual(summary["genotype_identical"], 1)
        self.assertEqual(summary["ci_identical"], 1)
        self.assertEqual(summary["state_changes"], [])
        self.assertEqual(summary["field_differences"], {})

    def test_state_change_and_ci_overlap_are_counted(self):
        expected = {"LocusResults": {
            "A": locus({"A": {"Genotype": "2/3", "GenotypeConfidenceInterval": "2-2/3-4"}}),
            "B": locus({"B": {"Genotype": "5/5", "GenotypeConfidenceInterval": "5-5/5-5"}}),
        }}
        actual = {"LocusResults": {
            "A": locus({"A": {"Genotype": "2/3", "GenotypeConfidenceInterval": "2-2/3-5"}}),
            "B": locus({"B": {}}),
        }}
        summary = c.compare_locus_results(expected, actual, {})
        self.assertEqual(summary["state_changes"], [{"key": ["B", "B"], "expected": "called", "actual": "no-call"}])
        self.assertEqual(summary["ci_identical"], 0)
        self.assertEqual(summary["ci_overlap"], 1)
        self.assertEqual(summary["field_differences"], {"A/A": ["/GenotypeConfidenceInterval"]})

    def test_locus_level_fields_are_compared(self):
        expected = {"LocusResults": {"A": locus({"A": {}}, Coverage=10.5, RepeatAllelePhasing={"x": 1})}}
        actual = {"LocusResults": {"A": locus({"A": {}}, Coverage=10.25)}}
        summary = c.compare_locus_results(expected, actual, {})
        self.assertEqual(summary["field_differences"], {"A": ["/Coverage", "/RepeatAllelePhasing"]})

    def test_variant_without_ci_is_not_ci_comparable(self):
        record = {"LocusResults": {"A": locus({"A_SNV": {"Genotype": "0/1"}})}}
        summary = c.compare_locus_results(record, record, {})
        self.assertEqual(summary["called_by_both"], 1)
        self.assertEqual(summary["ci_comparable"], 0)


class MaskingTests(unittest.TestCase):
    def test_masked_fields_are_removed_at_any_depth(self):
        value = {"A": {"GenotypingTimeMillis": 3.0, "B": [{"GenotypingTimeMillis": 1}]}}
        self.assertEqual(c.remove_fields_named(value, c.MASKED_FIELD_NAMES), {"A": {"B": [{}]}})


class IgnoredFieldsTests(unittest.TestCase):
    def test_a_field_name_is_removed_at_any_depth(self):
        value = {"A": {"RepeatAllelePhasing": {}, "B": [{"RepeatAllelePhasing": 1, "C": 2}]}, "RepeatAllelePhasing": 3}
        self.assertEqual(c.remove_ignored_fields(value, ["RepeatAllelePhasing"]), {"A": {"B": [{"C": 2}]}})

    def test_a_dotted_path_is_removed_only_there(self):
        value = {
            "RunInfo": {"GenotypeQualityModelVersion": "v1", "AnalysisMode": "seeking"},
            "LocusResults": {
                "L1": {"Variants": {"V1": {"CountOfOfftargetReadPairs": 0, "Genotype": "1/2"}},
                       "CountOfOfftargetReadPairs": 5},
                "L2": {"Variants": {"V2": {"Genotype": "3/3"}}},
            },
        }
        ignored = ["RunInfo.GenotypeQualityModelVersion", "LocusResults.*.Variants.*.CountOfOfftargetReadPairs"]
        self.assertEqual(c.remove_ignored_fields(value, ignored), {
            "RunInfo": {"AnalysisMode": "seeking"},
            "LocusResults": {
                "L1": {"Variants": {"V1": {"Genotype": "1/2"}}, "CountOfOfftargetReadPairs": 5},
                "L2": {"Variants": {"V2": {"Genotype": "3/3"}}},
            },
        })
        # The input is not changed
        self.assertIn("GenotypeQualityModelVersion", value["RunInfo"])

    def test_a_star_matches_list_elements_and_missing_paths_are_ignored(self):
        value = {"A": [{"x": 1, "y": 2}, {"x": 3}], "B": 4}
        self.assertEqual(c.remove_ignored_fields(value, ["A.*.x", "C.*.x", "B.z"]), {"A": [{"y": 2}, {}], "B": 4})

    def test_ignored_fields_make_otherwise_identical_outputs_compare_identical(self):
        expected = {"LocusResults": {"L": locus({"L": {"Genotype": "2/3", "RFC1MotifAnalysis": {"Call": "x"}}})}}
        actual = {"LocusResults": {"L": locus({"L": {"Genotype": "2/3"}})}}
        self.assertEqual(
            c.compare_locus_results(expected, actual, {})["field_differences"], {"L/L": ["/RFC1MotifAnalysis"]})
        self.assertEqual(c.compare_locus_results(
            c.remove_ignored_fields(expected, ["RFC1MotifAnalysis"]),
            c.remove_ignored_fields(actual, ["RFC1MotifAnalysis"]), {})["field_differences"], {})


if __name__ == "__main__":
    unittest.main()
