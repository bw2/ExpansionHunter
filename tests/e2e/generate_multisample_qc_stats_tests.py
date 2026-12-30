"""Tests of generate_multisample_qc_stats."""

import gzip
import json
import os
import tempfile
import unittest

from multisample_support import OPEN_FILE_LIMIT_FOR_TWO_INPUTS_PER_MERGE, run_tool

QC_STATS_SUFFIX = ".qc_stats.tsv.gz"


def run(*args, **kwargs):
    return run_tool("generate_multisample_qc_stats", args, **kwargs)


def repeat_record(variant_id, region, motif, genotype=None, counts_of_spanning_reads=None):
    """Returns an ExpansionHunter repeat record."""
    record = {"VariantId": variant_id, "VariantType": "Repeat", "ReferenceRegion": region, "RepeatUnit": motif}
    if genotype is not None:
        record["Genotype"] = genotype
    if counts_of_spanning_reads is not None:
        record["CountsOfSpanningReads"] = counts_of_spanning_reads
    return record


def expansion_hunter_json(sample_id, sex, records, read_length=None):
    """Returns an optimized-streaming ExpansionHunter output JSON with one single-repeat locus per record, laid out the
    way ExpansionHunter writes it: SampleParameters, RunInfo, LocusResults, RunStats. Each locus gets the given
    ReadLength, if any."""
    locus_results = {}
    for record in records:
        locus_record = {"LocusId": record["VariantId"], "Variants": {record["VariantId"]: record}}
        if read_length is not None:
            locus_record["ReadLength"] = read_length
        locus_results[record["VariantId"]] = locus_record
    return {
        "SampleParameters": {"SampleId": sample_id, "Sex": sex},
        "RunInfo": {"AnalysisMode": "optimized-streaming", "CommandLine": "ExpansionHunter",
                    "ReadLength": read_length or 150},
        "LocusResults": locus_results,
        "RunStats": {},
    }


# L1: D has the only allele of size 20, larger than the most common size (10).
# L2: C has the only allele of size 7, smaller than the most common size (8). D has no call there.
# L3: A and B share the largest allele (9).
SAMPLE_JSONS = [
    expansion_hunter_json("A", "Female", [
        repeat_record("L1", "chr1:100-130", "CAG", "10/10"),
        repeat_record("L2", "chr1:500-530", "GCC", "8/8"),
        repeat_record("L3", "chr2:100-120", "AAT", "9/9"),
    ]),
    expansion_hunter_json("B", "Male", [
        repeat_record("L1", "chr1:100-130", "CAG", "10/12"),
        repeat_record("L2", "chr1:500-530", "GCC", "8/8"),
        repeat_record("L3", "chr2:100-120", "AAT", "5/9"),
    ]),
    expansion_hunter_json("C", "Female", [
        repeat_record("L1", "chr1:100-130", "CAG", "10/10"),
        repeat_record("L2", "chr1:500-530", "GCC", "7/8"),
        repeat_record("L3", "chr2:100-120", "AAT", "5/5"),
    ]),
    expansion_hunter_json("D", "Male", [
        repeat_record("L1", "chr1:100-130", "CAG", "10/20"),
        repeat_record("L2", "chr1:500-530", "GCC"),
        repeat_record("L3", "chr2:100-120", "AAT", "5/5"),
    ]),
]


# The sample columns that have a value for both samples of make_sample_jsons_and_catalog
SAMPLE_COLUMNS_WITH_VALUES = [
    "RepeatRecords", "GenotypedRepeats", "CallRate", "MostCommonReadLength", "MedianLocusCoverage", "ChrXCoverageRatio",
    "ChrYCoverageRatio", "MeanDifferenceFromReference", "AutosomalDiploidGenotypes", "HeterozygosityRate"]


def make_sample_jsons_and_catalog():
    """Returns the JSONs of a female sample, A, and a male one, B, that have a record for every repeat that 150 bp reads
    can be used for, and the catalog. The reference size is 10 at every repeat."""
    # LocusId, ReferenceRegion, motif, and the genotypes of A and B
    repeats = [
        ("REF", "chr1:40-70", "CAG", "10/10", "10/10"),
        ("HET", "chr1:100-130", "CAG", "10/12", "10/10"),
        ("MISSING_IN_A", "chr1:200-230", "CAG", None, "10/11"),
        ("MISSING_IN_BOTH", "chr2:200-232", "CAG", None, None),
        ("LAST_AUTOSOMAL", "chr10:200-220", "AT", "10/10", "9/9"),
        ("PSEUDOAUTOSOMAL", "chrX:20000-20030", "CAG", "10/10", "10/10"),
        ("X", "chrX:5000000-5000030", "CAG", "10/10", "10"),
        ("X_HET", "chrX:6000000-6000030", "CAG", "10/11", "11"),
        ("Y", "chrY:5000000-5000030", "CAG", None, "10"),
        ("Y_ALT", "chrY:6000000-6000030", "CAG", "12", "12"),
    ]
    sample_jsons = [
        expansion_hunter_json(sample_id, sex, [
            repeat_record(repeat[0], repeat[1], repeat[2], repeat[genotype_index]) for repeat in repeats],
                              read_length=150)
        for sample_id, sex, genotype_index in [("A", "Female", 3), ("B", "Male", 4)]]
    # A locus with two repeats. ExpansionHunter leaves it out only if both would be: in neither sample with
    # --skip-hom-ref, and in A with --skip-missing-genotypes
    regions = ["chr1:300-330", "chr1:333-343"]
    for sample_json, genotypes in zip(sample_jsons, [(None, None), ("10/10", None)]):
        locus_results = sample_json["LocusResults"]
        locus_results["TWO"] = {"LocusId": "TWO", "ReadLength": 150, "Variants": {
            f"TWO_{region}": repeat_record(f"TWO_{region}", region, motif, genotype)
            for region, motif, genotype in zip(regions, ["CAG", "A"], genotypes)}}
        for locus in locus_results.values():
            locus["Coverage"] = 30
        # in genomic order, as in optimized-streaming mode
        order = ["REF", "HET", "MISSING_IN_A", "TWO"] + [repeat[0] for repeat in repeats[3:]]
        sample_json["LocusResults"] = {locus_id: locus_results[locus_id] for locus_id in order}
    catalog = [{"LocusId": locus_id, "LocusStructure": f"({motif})*", "ReferenceRegion": region,
                "VariantType": "Repeat"}
               for locus_id, region, motif, _, _ in repeats]
    catalog[5]["IsInsidePseudoautosomalRegion"] = True
    catalog += [
        {"LocusId": "TWO", "LocusStructure": "(CAG)*CAA(A)+", "ReferenceRegion": regions,
         "VariantType": ["Repeat", "Repeat"]},
        # ExpansionHunter doesn't genotype these with 150 bp reads
        {"LocusId": "TOO_WIDE", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:1000-1301",
         "VariantType": "Repeat"},
        {"LocusId": "MOTIF_TOO_LONG", "LocusStructure": f"({'ACGT' * 19})*", "ReferenceRegion": "chr1:2000-2076",
         "VariantType": "Repeat"}]
    return sample_jsons, catalog


def run_with_options(sample_json, options):
    """Returns the JSON that ExpansionHunter would have written with these options, given the one it writes without
    them. With only-quick, the loci without a call are the ones that it doesn't resolve."""
    sample_json = json.loads(json.dumps(sample_json))
    sample_json["RunInfo"]["CommandLine"] = f"ExpansionHunter --analysis-mode optimized-streaming {options}"
    for locus_id, locus in list(sample_json["LocusResults"].items()):
        genotypes = [variant.get("Genotype") for variant in locus["Variants"].values()]
        has_only_reference_calls = all(genotype in ("10", "10/10") for genotype in genotypes)
        has_no_calls = not any(genotypes)
        if ("--skip-hom" in options and has_only_reference_calls) or ("--skip-missing" in options and has_no_calls):
            del sample_json["LocusResults"][locus_id]
        elif "only-quick" in options and has_no_calls:
            sample_json["LocusResults"][locus_id] = {
                "LocusId": locus_id, "LocusSkippedReason": "only_quick"}
    return sample_json


def read_text(path):
    with gzip.open(path, "rt") as f:
        return f.read()


def read_qc_stats_file(path):
    """Returns (SampleIds of the header, {VariantId: locus row}, {SampleId: sample row}) of a QC stats file."""
    sample_ids = None
    locus_rows = {}
    sample_rows = {}
    for line in read_text(path).splitlines():
        fields = line.split("\t")
        if fields[0] == "##SampleIds":
            sample_ids = fields[1:]
        elif fields[0] == "#Loci":
            locus_columns = fields[1:]
        elif fields[0] == "#Samples":
            sample_columns = fields[1:]
        elif fields[0] == "L":
            row = dict(zip(locus_columns, fields[1:]))
            locus_rows[row["VariantId"]] = row
        elif fields[0] == "S":
            row = dict(zip(sample_columns, fields[1:]))
            sample_rows[row["SampleId"]] = row
    return sample_ids, locus_rows, sample_rows


def write_json(directory, name, data):
    """Writes an ExpansionHunter JSON to <directory>/<name>.json.gz, and returns its path."""
    path = os.path.join(directory, name + ".json.gz")
    with gzip.open(path, "wt") as f:
        json.dump(data, f)
    return path


def write_sample_jsons(directory, sample_jsons):
    """Writes each ExpansionHunter JSON to <directory>/<its SampleId>.json.gz, and returns their paths."""
    return [write_json(directory, data["SampleParameters"]["SampleId"], data) for data in sample_jsons]


def run_generate_multisample_qc_stats(directory, output_name, *args, **kwargs):
    """Runs generate_multisample_qc_stats with -o <directory>/<output_name>, and returns the output path."""
    output_prefix = os.path.join(directory, output_name)
    run("-o", output_prefix, *args, **kwargs)
    return output_prefix + QC_STATS_SUFFIX


class GenerateMultisampleQcStatsTests(unittest.TestCase):

    def setUp(self):
        self.temp_dir_object = tempfile.TemporaryDirectory()
        self.temp_dir = self.temp_dir_object.name

    def tearDown(self):
        self.temp_dir_object.cleanup()

    def write_json(self, name, data):
        return write_json(self.temp_dir, name, data)

    def write_sample_jsons(self, sample_jsons):
        return write_sample_jsons(self.temp_dir, sample_jsons)

    def run_main(self, output_name, *args, **kwargs):
        return run_generate_multisample_qc_stats(self.temp_dir, output_name, *args, **kwargs)

    def test_file_layout(self):
        lines = read_text(self.run_main("out", *self.write_sample_jsons(SAMPLE_JSONS))).splitlines()
        self.assertEqual(lines[:2], ["##ExpansionHunterMultisampleQcStats\tversion=1", "##SampleIds\tA\tB\tC\tD"])
        self.assertEqual(lines[2].split("\t")[:5], ["#Loci", "LocusId", "VariantId", "ReferenceRegion", "Motif"])
        self.assertEqual([line.split("\t")[0] for line in lines[3:]], ["L", "L", "L", "#Samples", "S", "S", "S", "S"])

    def test_locus_rows(self):
        _, locus_rows, _ = read_qc_stats_file(self.run_main("out", *self.write_sample_jsons(SAMPLE_JSONS)))
        self.assertEqual(list(locus_rows), ["L1", "L2", "L3"])
        l1 = locus_rows["L1"]
        self.assertEqual((l1["LocusId"], l1["ReferenceRegion"], l1["Motif"], l1["SampleCount"],
                          l1["GenotypedSampleCount"]), ("L1", "chr1:100-130", "CAG", "4", "4"))
        self.assertEqual(l1["AlleleSizeHistogram"], "10x:6,12x:1,20x:1")
        self.assertEqual((l1["LargestAlleleSize"], l1["NumSamplesWithLargestAllele"],
                          l1["OnlySampleWithLargestAllele"]), ("20", "1", "D"))
        # the smallest allele (10) is shared by all four samples
        self.assertEqual((l1["SmallestAlleleSize"], l1["NumSamplesWithSmallestAllele"],
                          l1["OnlySampleWithSmallestAllele"]), ("10", "4", ""))
        # B (10/12) and D (10/20) of the 4 two-allele calls are heterozygous
        self.assertEqual((l1["DiploidGenotypedSampleCount"], l1["HeterozygousSampleCount"]), ("4", "2"))
        l2 = locus_rows["L2"]
        self.assertEqual((l2["SampleCount"], l2["GenotypedSampleCount"], l2["OnlySampleWithSmallestAllele"]),
                         ("4", "3", "C"))
        self.assertEqual((locus_rows["L3"]["LargestAlleleSize"], locus_rows["L3"]["NumSamplesWithLargestAllele"]),
                         ("9", "2"))

    def test_sample_rows(self):
        _, _, sample_rows = read_qc_stats_file(self.run_main("out", *self.write_sample_jsons(SAMPLE_JSONS)))
        self.assertEqual(list(sample_rows), ["A", "B", "C", "D"])
        d = sample_rows["D"]
        # D has no call at L2
        self.assertEqual((d["Sex"], d["RepeatRecords"], d["GenotypedRepeats"], d["CallRate"]),
                         ("Male", "3", "2", "0.66666667"))
        self.assertTrue(d["Path"].endswith("D.json.gz"))
        # SAMPLE_JSONS has no Coverage, ReadLength or FragmentLength
        self.assertEqual((d["MedianLocusCoverage"], d["MostCommonReadLength"], d["MedianFragmentLength"]), ("", "", ""))
        self.assertEqual({sample_id: (row["AutosomalDiploidGenotypes"], row["HeterozygosityRate"])
                          for sample_id, row in sample_rows.items()},
                         {"A": ("3", "0"), "B": ("3", "0.66666667"), "C": ("3", "0.33333333"), "D": ("2", "0.5")})
        # The reference sizes of L1 and L2 are 30 / 3 = 10 repeat units, and of L3 20 / 3 = 6 (rounded down, as in
        # ExpansionHunter's VCF REF). A's alleles differ from them by 0, 0, -2, -2, 3 and 3, and D's by 0, 10, -1, -1.
        self.assertEqual((sample_rows["A"]["MeanDifferenceFromReference"], d["MeanDifferenceFromReference"]),
                         ("0.33333333", "2"))

    def test_coverage_read_length_and_heterozygosity_rate(self):
        sample = expansion_hunter_json("A", "Male", [
            repeat_record("L1", "chr1:100-130", "CAG", "10/12"),
            repeat_record("L2", "chr1:500-530", "CAG", "10/10"),
            repeat_record("L3", "chr2:100-130", "CAG", "9/10"),
            # chrX calls don't count toward HeterozygosityRate, even with two alleles (as in a pseudoautosomal region)
            repeat_record("X1", "chrX:100-130", "CAG", "7/8"),
        ], read_length=151)
        for locus_id, coverage in [("L1", 30.4), ("L2", 34.6), ("L3", 12.0), ("X1", 20.0)]:
            sample["LocusResults"][locus_id]["Coverage"] = coverage
        # ExpansionHunter writes a ReadLength of 0 at loci without reads, which isn't a read length
        for locus_id in ("L2", "L3"):
            sample["LocusResults"][locus_id]["ReadLength"] = 0
        _, _, sample_rows = read_qc_stats_file(self.run_main("out", self.write_json("A", sample)))
        row = sample_rows["A"]
        # coverages rounded to 30, 35, 12 and 20: the median is (20 + 30) / 2
        self.assertEqual((row["MostCommonReadLength"], row["MedianLocusCoverage"]), ("151", "25"))
        self.assertEqual((row["AutosomalDiploidGenotypes"], row["HeterozygosityRate"]), ("3", "0.66666667"))

    def test_sex_check_coverage_ratios(self):
        def sample_with_coverage(sample_id, sex, chr_x_coverage, chr_y_coverage):
            # autosomal repeats at 30x, and a chrX repeat in a pseudoautosomal region, also at 30x, which the sex
            # check leaves out (an XY sample's chrX median would otherwise be (15 + 30) / 2, or 0.75 of the autosomes')
            coverage_by_locus = {"A1": 30, "A2": 30, "A3": 30, "XPAR": 30, "X1": chr_x_coverage, "Y1": chr_y_coverage}
            sample = expansion_hunter_json(sample_id, sex, [
                repeat_record("A1", "chr1:1000-1030", "CAG", "10/10"),
                repeat_record("A2", "chr2:1000-1030", "CAG", "10/10"),
                repeat_record("A3", "chr3:1000-1030", "CAG", "10/10"),
                repeat_record("XPAR", "chrX:100000-100030", "CAG", "10/10"),
                repeat_record("X1", "chrX:5000000-5000030", "CAG", "10/10"),
                repeat_record("Y1", "chrY:5000000-5000030", "CAG"),
            ])
            for locus_id, coverage in coverage_by_locus.items():
                sample["LocusResults"][locus_id]["Coverage"] = coverage
            return sample

        _, _, sample_rows = read_qc_stats_file(self.run_main("out", *self.write_sample_jsons([
            sample_with_coverage("XY", "Male", 15, 15), sample_with_coverage("XX", "Female", 30, 0)])))
        self.assertEqual({sample_id: (row["ChrXCoverageRatio"], row["ChrYCoverageRatio"])
                          for sample_id, row in sample_rows.items()},
                         {"XY": ("0.5", "0.5"), "XX": ("1", "0")})

    def test_only_chr1_to_chr22_count_as_autosomes(self):
        # chrM and unplaced or alt contigs count toward neither the autosomal totals nor the chrX and chrY ones
        other_contigs = ["chrM", "chrUn_KI270302v1", "chr1_KI270706v1_random", "chrX_KI270880v1_alt",
                         "chrY_KI270740v1_random"]
        sample = expansion_hunter_json("XY", "Male", [
            repeat_record("A1", "chr1:1000-1030", "CAG", "10/10"),
            repeat_record("A2", "2:1000-1030", "CAG", "10/12"),
            repeat_record("A3", "chr3:1000-1030", "CAG", "10/10"),
            repeat_record("X1", "chrX:5000000-5000030", "CAG", "10"),
            repeat_record("Y1", "chrY:5000000-5000030", "CAG", "10"),
        ] + [repeat_record(f"OTHER{index}", f"{contig}:1000-1030", "CAG", "10/14")
             for index, contig in enumerate(other_contigs)])
        for locus_id, locus_record in sample["LocusResults"].items():
            locus_record["Coverage"] = {"A": 30, "X": 15, "Y": 15}.get(locus_id[0], 1000)
        _, _, sample_rows = read_qc_stats_file(self.run_main("out", self.write_json("XY", sample)))
        row = sample_rows["XY"]
        self.assertEqual((row["ChrXCoverageRatio"], row["ChrYCoverageRatio"]), ("0.5", "0.5"))
        self.assertEqual((row["AutosomalDiploidGenotypes"], row["HeterozygosityRate"]), ("3", "0.33333333"))

    def test_read_count_metrics_and_fragment_length(self):
        sample = expansion_hunter_json("A", "Male", [
            # 1 of the 20 spanning reads is more than 1 repeat unit from the call (the read of size 11 is stutter)
            repeat_record("HOM", "chr1:1000-1030", "CAG", "10/10",
                          counts_of_spanning_reads="(10, 18), (11, 1), (14, 1)"),
            # left out: 30 CAG repeats are 90 bp, more than half of the 150 bp reads
            repeat_record("HOM_LONG", "chr1:2000-2030", "CAG", "30/30", counts_of_spanning_reads="(25, 5)"),
            # the longer allele has 8 of the 20 reads at the two allele sizes
            repeat_record("HET", "chr2:1000-1030", "CAG", "10/14", counts_of_spanning_reads="(10, 12), (14, 8)"),
            # left out: alleles 1 unit apart, whose reads include each other's stutter
            repeat_record("HET_ADJACENT", "chr2:2000-2030", "CAG", "10/11",
                          counts_of_spanning_reads="(10, 10), (11, 10)"),
            # left out: fewer than 10 reads at the two allele sizes
            repeat_record("HET_FEW_READS", "chr3:1000-1030", "CAG", "10/12",
                          counts_of_spanning_reads="(10, 3), (12, 2)"),
            # left out: not autosomal
            repeat_record("X1", "chrX:5000000-5000030", "CAG", "10", counts_of_spanning_reads="(10, 5), (20, 5)"),
        ], read_length=150)
        # ExpansionHunter writes a FragmentLength of 0 at loci without reads
        for locus_id, fragment_length in [("HOM", 300), ("HOM_LONG", 310), ("HET", 320), ("HET_ADJACENT", 330),
                                          ("HET_FEW_READS", 340), ("X1", 0)]:
            sample["LocusResults"][locus_id]["FragmentLength"] = fragment_length
        _, _, sample_rows = read_qc_stats_file(self.run_main("out", self.write_json("A", sample)))
        row = sample_rows["A"]
        self.assertEqual((row["FractionOfReadsDisagreeingWithHomozygousCalls"],
                          row["MeanLongerAlleleReadFractionAtHeterozygousCalls"], row["MedianFragmentLength"]),
                         ("0.05", "0.4", "320"))

    def test_call_rates_leave_out_female_samples_at_chrY_repeats(self):
        sample_jsons = [
            expansion_hunter_json("F", "Female", [
                repeat_record("L1", "chr1:100-130", "CAG", "10/10"),
                repeat_record("L2", "chr1:500-530", "CAG"),
                repeat_record("Y1", "chrY:100-130", "CAG"),
            ]),
            expansion_hunter_json("M1", "Male", [
                repeat_record("L1", "chr1:100-130", "CAG", "10/10"),
                repeat_record("L2", "chr1:500-530", "CAG", "10/10"),
                repeat_record("Y1", "chrY:100-130", "CAG", "10"),
            ]),
            expansion_hunter_json("M2", "Male", [
                repeat_record("L1", "chr1:100-130", "CAG", "10/10"),
                repeat_record("L2", "chr1:500-530", "CAG", "10/10"),
                repeat_record("Y1", "chrY:100-130", "CAG"),
            ]),
        ]
        _, locus_rows, sample_rows = read_qc_stats_file(self.run_main("out", *self.write_sample_jsons(sample_jsons)))
        self.assertEqual({sample_id: row["CallRate"] for sample_id, row in sample_rows.items()},
                         {"F": "0.5", "M1": "1", "M2": "0.66666667"})
        self.assertEqual({variant_id: (row["SampleCount"], row["CallRateSampleCount"],
                                       row["CallRateGenotypedSampleCount"])
                          for variant_id, row in locus_rows.items()},
                         {"L1": ("3", "3", "3"), "L2": ("3", "3", "2"), "Y1": ("3", "2", "1")})

    def test_combining_qc_stats_files_gives_the_same_file_as_combining_the_jsons(self):
        inputs = self.write_sample_jsons(SAMPLE_JSONS)
        expected = read_text(self.run_main("all", *inputs))
        first_half = self.run_main("first_half", inputs[0], inputs[2])
        second_half = self.run_main("second_half", inputs[1], inputs[3])
        self.assertEqual(read_text(self.run_main("tree", first_half, second_half)), expected)
        # QC stats files and JSONs can be combined together
        self.assertEqual(read_text(self.run_main("mixed", inputs[3], first_half, inputs[1])), expected)

    def test_threads_and_shards_give_the_same_file(self):
        # With at most 2 inputs per merge, the 5 inputs make 3 shards, which are written to temporary files first
        inputs = self.write_sample_jsons(SAMPLE_JSONS + [
            {**SAMPLE_JSONS[0], "SampleParameters": {"SampleId": "E", "Sex": "Female"}}])
        expected = read_text(self.run_main("direct", *inputs))
        for threads in (1, 2, 5):
            for open_file_limit in (None, OPEN_FILE_LIMIT_FOR_TWO_INPUTS_PER_MERGE):
                with self.subTest(threads=threads, open_file_limit=open_file_limit):
                    path = self.run_main("out", "--threads", threads, *inputs, open_file_limit=open_file_limit)
                    self.assertEqual(read_text(path), expected)

    def test_duplicate_sample_ids_are_rejected(self):
        inputs = self.write_sample_jsons(SAMPLE_JSONS)
        with self.assertRaisesRegex(ValueError, "both have SampleId A"):
            self.run_main("out", inputs[0], self.write_json("A_copy", SAMPLE_JSONS[0]))
        qc_stats_path = self.run_main("first_two", inputs[0], inputs[1])
        with self.assertRaisesRegex(ValueError, "both have SampleId B"):
            self.run_main("out", qc_stats_path, inputs[1])

    def test_samples_to_exclude(self):
        inputs = self.write_sample_jsons(SAMPLE_JSONS)
        samples_to_exclude = os.path.join(self.temp_dir, "samples_to_exclude.tsv")
        with open(samples_to_exclude, "w") as f:
            f.write("SampleId\tReasonsForExclusion\nB\tCall rate 0.5 < 0.9\nZ\tnot an input\n")
        sample_ids, _, sample_rows = read_qc_stats_file(
            self.run_main("out", "--samples-to-exclude", samples_to_exclude, *inputs))
        self.assertEqual((sample_ids, list(sample_rows)), (["A", "C", "D"], ["A", "C", "D"]))
        # a sample in a QC stats file input can't be left out, since the file's totals include it
        qc_stats_path = self.run_main("first_two", inputs[0], inputs[1])
        with self.assertRaisesRegex(ValueError, "Only JSON inputs can be left out"):
            self.run_main("out", "--samples-to-exclude", samples_to_exclude, qc_stats_path, inputs[2])

    def test_incomplete_or_other_files_are_rejected(self):
        inputs = self.write_sample_jsons(SAMPLE_JSONS)
        qc_stats_path = self.run_main("first_two", inputs[0], inputs[1])
        lines = read_text(qc_stats_path).splitlines(keepends=True)
        for name, text, error_text in [
                ("truncated_loci", "".join(lines[:4]), "ends before its sample rows"),
                ("truncated_samples", "".join(lines[:-1]), "fewer sample rows than SampleIds"),
                ("other", "LocusId\tVariantId\n", "isn't a QC stats file")]:
            path = os.path.join(self.temp_dir, name + QC_STATS_SUFFIX)
            with gzip.open(path, "wt") as f:
                f.write(text)
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, error_text):
                self.run_main("out", path, inputs[2])

    def test_jsons_from_every_analysis_mode_give_the_same_output(self):
        optimized_streaming_directory = os.path.join(self.temp_dir, "optimized_streaming")
        mixed_modes_directory = os.path.join(self.temp_dir, "mixed_modes")
        os.mkdir(optimized_streaming_directory)
        os.mkdir(mixed_modes_directory)
        expected_text = read_text(run_generate_multisample_qc_stats(
            optimized_streaming_directory, "out", *write_sample_jsons(optimized_streaming_directory, SAMPLE_JSONS)))
        # Seeking mode writes the loci sorted by LocusId: here, reversed, so that L3 (chr2) comes first
        mixed_mode_jsons = json.loads(json.dumps(SAMPLE_JSONS))
        for sample, analysis_mode in zip(mixed_mode_jsons, ["seeking", "seeking", "optimized-streaming", "seeking"]):
            sample["RunInfo"]["AnalysisMode"] = analysis_mode
            if analysis_mode == "seeking":
                sample["LocusResults"] = dict(reversed(list(sample["LocusResults"].items())))
        for threads in (1, 2):
            with self.subTest(threads=threads):
                output_path = run_generate_multisample_qc_stats(
                    mixed_modes_directory, f"out_{threads}", "--threads", str(threads),
                    *write_sample_jsons(mixed_modes_directory, mixed_mode_jsons))
                # the sample rows' Path column names each JSON's directory
                self.assertEqual(read_text(output_path).replace(mixed_modes_directory, optimized_streaming_directory),
                                 expected_text)
                self.assertEqual([name for name in os.listdir(mixed_modes_directory) if ".tmp_" in name], [])

    def run_and_read(self, *args):
        """Returns (the locus lines, {SampleId: sample row} without the paths, what was printed) of a run."""
        output_prefix = os.path.join(self.temp_dir, "out")
        printed = run("-o", output_prefix, *args)
        output_path = output_prefix + QC_STATS_SUFFIX
        sample_rows = read_qc_stats_file(output_path)[2]
        for row in sample_rows.values():
            del row["Path"]
        return [line for line in read_text(output_path).splitlines() if line[0] == "L"], sample_rows, printed

    def test_metrics_that_need_left_out_records_are_blank(self):
        complete, _ = make_sample_jsons_and_catalog()
        inputs = [self.write_json("B", complete[1])]
        blank_columns = {
            "--skip-hom-ref": ["CallRate", "ChrYCoverageRatio", "MeanDifferenceFromReference", "HeterozygosityRate"],
            "--skip-missing-genotypes": ["CallRate", "ChrYCoverageRatio"],
            "--genotyping-approach only-quick": ["CallRate"]}
        for option, option_name in [("--skip-missing-genotypes", "--skip-missing-genotypes"),
                                    ("--skip-hom-ref", "--skip-hom-ref"),
                                    ("--genotyping-approach only-quick", "--genotyping-approach only-quick"),
                                    ("--genotyping-approach=only-quick", "--genotyping-approach only-quick"),
                                    # ExpansionHunter also accepts the start of an option's name
                                    ("--skip-hom", "--skip-hom-ref")]:
            sample = run_with_options(complete[0], option)
            with self.subTest(option=option):
                _, sample_rows, printed = self.run_and_read(self.write_json("A", sample), *inputs)
                self.assertIn(f"for 1 sample run with ExpansionHunter's {option_name}, which leaves repeat records "
                              "out (e.g. A). To add them, pass the catalog", printed)
                self.assertEqual([column for column in SAMPLE_COLUMNS_WITH_VALUES if not sample_rows["A"][column]],
                                 blank_columns[option_name])
                self.assertEqual([column for column in SAMPLE_COLUMNS_WITH_VALUES if not sample_rows["B"][column]],
                                 [])
                # HET is the only repeat with a record in every case; B's call is 10/10 there
                row = read_qc_stats_file(os.path.join(self.temp_dir, "out" + QC_STATS_SUFFIX))[1]["HET"]
                self.assertEqual((row["SampleCount"], row["CallRateSampleCount"], row["AlleleSizeHistogram"]),
                                 ("2", "1", "10x:3,12x:1"))
                self.assertEqual((row["DiploidGenotypedSampleCount"], row["HeterozygousSampleCount"]),
                                 ("1", "0") if option_name == "--skip-hom-ref" else ("2", "1"))
        # The default genotyping approach writes every repeat's record, and a word that only starts with an option's
        # name (a made-up one here) isn't that option
        sample = run_with_options(complete[0], "--genotyping-approach auto --skip-hom-ref-made-up-option")
        self.assertNotIn("WARNING", self.run_and_read(self.write_json("A", sample), *inputs)[2])

    def test_catalog_adds_the_left_out_records(self):
        complete, catalog = make_sample_jsons_and_catalog()
        catalog_path = self.write_json("catalog", catalog)
        expected_locus_lines, expected_sample_rows, _ = self.run_and_read(*self.write_sample_jsons(complete))
        for options in [("--skip-hom-ref", "--skip-hom-ref"), ("--skip-missing-genotypes", "--skip-missing-genotypes"),
                        ("--skip-hom-ref", "--genotyping-approach only-quick"), ("", "--skip-hom-ref")]:
            samples = [run_with_options(sample, option) for sample, option in zip(complete, options)]
            sorted_by_locus_id = json.loads(json.dumps(samples))
            for sample in sorted_by_locus_id:
                sample["RunInfo"]["AnalysisMode"] = "seeking"
                sample["LocusResults"] = dict(sorted(sample["LocusResults"].items()))
            for mode, data in [("optimized-streaming", samples), ("seeking", sorted_by_locus_id)]:
                for threads in (1, 2):
                    with self.subTest(options=options, mode=mode, threads=threads):
                        locus_lines, sample_rows, printed = self.run_and_read(
                            "--catalog", catalog_path, "--threads", threads, *self.write_sample_jsons(data))
                        self.assertEqual(locus_lines, expected_locus_lines)
                        for sample_id, option in zip("AB", options):
                            expected_row = dict(expected_sample_rows[sample_id])
                            if option.startswith("--skip"):
                                # chrY's coverage at the left out repeats isn't known
                                expected_row["ChrYCoverageRatio"] = ""
                            self.assertEqual(sample_rows[sample_id], expected_row)
                        self.assertNotIn("WARNING", printed)

    def test_records_that_the_catalog_cannot_add(self):
        complete, catalog = make_sample_jsons_and_catalog()
        catalog_path = self.write_json("catalog", catalog)
        for options in ["--skip-hom-ref --skip-missing-genotypes", "--skip-hom-ref --region chr1",
                        "--skip-missing-genotypes -L chr1"]:
            with self.subTest(options=options):
                sample_path = self.write_json("A", run_with_options(complete[0], options))
                locus_lines, sample_rows, printed = self.run_and_read("--catalog", catalog_path, sample_path)
                self.assertEqual((locus_lines, sample_rows), self.run_and_read(sample_path)[:2])
                self.assertEqual(sample_rows["A"]["CallRate"], "")
                self.assertIn("--catalog can't add the records", printed)
        # a catalog without one of the JSON's repeats isn't the one that ExpansionHunter was run with
        sample_path = self.write_json("A", run_with_options(complete[0], "--skip-hom-ref"))
        other_catalog_path = self.write_json("other", [locus for locus in catalog if locus["LocusId"] != "HET"])
        with self.assertRaisesRegex(ValueError, r"isn't in the --catalog: HET \(CAG at chr1:100-130\)"):
            self.run_main("out", "--catalog", other_catalog_path, sample_path)
        # but it doesn't matter for a JSON that has every record
        self.run_main("out", "--catalog", other_catalog_path, self.write_json("A", complete[0]))

    def test_a_locus_that_could_not_be_genotyped_is_not_added(self):
        complete, catalog = make_sample_jsons_and_catalog()
        catalog_path = self.write_json("catalog", catalog)
        locus_lines = []
        for option in "", "--skip-hom-ref", "--genotyping-approach only-quick":
            sample = run_with_options(complete[0], option)
            sample["LocusResults"]["HET"] = {"LocusId": "HET", "LocusSkippedReason": "too_many_Ns_in_flanks"}
            locus_lines.append(self.run_and_read("--catalog", catalog_path, self.write_json("A", sample))[0])
        self.assertEqual(locus_lines[1:], locus_lines[:1] * 2)

    def test_samples_run_with_different_catalogs(self):
        # L1 has another motif in C and D's catalog and L3 other coordinates. L4 is only in theirs.
        other_catalog_jsons = [
            expansion_hunter_json(sample_id, "Female", [
                repeat_record("L1", "chr1:100-130", "CAGCAG", "5/5"),
                repeat_record("L2", "chr1:500-530", "GCC", "8/8"),
                repeat_record("L3", "chr2:97-120", "AAT", "7/8"),
                repeat_record("L4", "chr3:1-9", "GC", "4/4"),
            ]) for sample_id in ("C", "D")]
        inputs = self.write_sample_jsons(SAMPLE_JSONS[:2] + other_catalog_jsons)
        expected_rows = [
            ("L1", "chr1:100-130", "CAG", "2", "10x:3,12x:1"), ("L1", "chr1:100-130", "CAGCAG", "2", "5x:4"),
            ("L2", "chr1:500-530", "GCC", "4", "8x:8"),
            ("L3", "chr2:97-120", "AAT", "2", "7x:2,8x:2"), ("L3", "chr2:100-120", "AAT", "2", "5x:1,9x:3"),
            ("L4", "chr3:1-9", "GC", "2", "4x:4")]
        batches = [self.run_main("batch_1", inputs[0], inputs[2]), self.run_main("batch_2", inputs[1], inputs[3])]
        for args in (inputs, ["--threads", 2] + inputs, batches):
            with self.subTest(args=args):
                locus_lines, _, printed = self.run_and_read(*args)
                rows = [line.split("\t") for line in locus_lines]
                self.assertEqual([(row[1], row[3], row[4], row[5], row[9]) for row in rows], expected_rows)
                self.assertIn("WARNING: the inputs were made with different catalogs: 2 repeats (e.g. L1) with more "
                              "than one definition", printed)
        self.assertNotIn("different catalogs", self.run_and_read(*inputs[:2])[2])

    def test_input_paths_file_and_default_output_name(self):
        inputs = self.write_sample_jsons(SAMPLE_JSONS)
        input_paths_file = os.path.join(self.temp_dir, "inputs.txt")
        with open(input_paths_file, "w") as f:
            f.write("# JSONs\n" + "\n".join(inputs[1:]) + "\n\n")
        current_directory = os.getcwd()
        os.chdir(self.temp_dir)
        try:
            run("--input-paths-file", input_paths_file, inputs[0])
        finally:
            os.chdir(current_directory)
        self.assertEqual(read_text(os.path.join(self.temp_dir, "combined.4_samples" + QC_STATS_SUFFIX)),
                         read_text(self.run_main("from_command_line", *inputs)))


if __name__ == "__main__":
    unittest.main()
