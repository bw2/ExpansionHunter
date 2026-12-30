"""Tests of generate_multisample_tsv."""

import contextlib
import gzip
import io
import json
import os
import random
import signal
import subprocess
import tempfile
import unittest

from e2e_support import EndToEndTestCase
from generate_multisample_qc_stats_tests import make_sample_jsons_and_catalog, run_with_options
from multisample_support import FakeGcsServer, OPEN_FILE_LIMIT_FOR_TWO_INPUTS_PER_MERGE, find_tool, run_tool

BASE_COLUMNS = [
    "LocusId",
    "VariantId",
    "ReferenceRegion",
    "Motif",
    "SampleCount",
    "CalledAlleleCount",
    "AllAlleleHistogram",
    "ShortAlleleHistogram",
    "HemizygousAlleleHistogram",
    "BiallelicHistogram",
]
OUTLIER_COLUMNS = [
    "OutlierSampleIds_AllAlleles",
    "OutlierSampleIds_ShortAlleles",
    "OutlierSampleIds_HemizygousAlleles",
]
MOTIF_COMPOSITION_COLUMNS = ["MotifComposition", "MotifPairs"]
MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN = "MotifOccurrenceDistributions"
ALLELE_SEQUENCES_COLUMN = "AlleleSequences"


def run(*args, **kwargs):
    return run_tool("generate_multisample_tsv", args, **kwargs)


def repeat_record(variant_id, region, motif, genotype=None, motif_composition=None, consensus_sequences=None):
    """Returns the record of a repeat, with the motif composition and consensus sequences that expansion_hunter_json moves
    to the locus record."""
    record = {"VariantId": variant_id, "VariantType": "Repeat", "ReferenceRegion": region, "RepeatUnit": motif}
    if genotype is not None:
        record["Genotype"] = genotype
    if motif_composition is not None:
        record["motif_composition"] = motif_composition
    if consensus_sequences is not None:
        record["consensus_sequences"] = consensus_sequences
    return record


def locus_record(locus_id, records):
    """Returns the LocusResults record of a locus with the given variant records."""
    locus = {"LocusId": locus_id, "Variants": {}}
    for record in records:
        record = dict(record)
        if "motif_composition" in record:
            motif_composition = record.pop("motif_composition")
            locus["MotifsInAllReads"] = motif_composition["Motifs"]
            locus["MotifPairsInAllReads"] = motif_composition["MotifPairs"]
        if "consensus_sequences" in record:
            locus["Haplotypes"] = [{"AlleleSize": int(size), "ConsensusSequence": sequence} for size, sequence in zip(
                record["Genotype"].split("/"), record.pop("consensus_sequences"))]
        locus["Variants"][record["VariantId"]] = record
    return locus


def expansion_hunter_json(sample_id, sex, loci):
    """Returns a JSON laid out the way ExpansionHunter's optimized-streaming mode writes it. loci: list of
    (locus_id, [variant records])."""
    run_info = {"AnalysisMode": "optimized-streaming", "CommandLine": "ExpansionHunter", "ReadLength": 150}
    if any("motif_composition" in record for _, records in loci for record in records):
        run_info["MotifCompositionEnabled"] = True
    return {
        "SampleParameters": {"SampleId": sample_id, "Sex": sex},
        "RunInfo": run_info,
        "LocusResults": {locus_id: locus_record(locus_id, records) for locus_id, records in loci},
        "RunStats": {"Started": "2026-11-03 18:00:00", "PeakRssMemoryMb": 100.0},
    }


def counts(count, reads):
    return {"count": count, "reads": reads}


def in_seeking_mode(data):
    """Returns the JSON the way ExpansionHunter's seeking mode writes it, with the loci sorted by LocusId."""
    return {
        **data,
        "RunInfo": {**data["RunInfo"], "AnalysisMode": "seeking"},
        "LocusResults": dict(sorted(data["LocusResults"].items())),
    }


def with_sample_id(data, sample_id):
    copy = json.loads(json.dumps(data))
    copy["SampleParameters"]["SampleId"] = sample_id
    return copy


SAMPLE_A = expansion_hunter_json("A", "Male", [
    ("L1", [repeat_record("L1", "chr1:100-130", "CAG", "10/12",
                          {"Motifs": {"1:CAG": counts(30, 5), "2:CAA": counts(2, 2)},
                           "MotifPairs": {"[1][1]": counts(25, 5), "[1][2]": counts(2, 2)}},
                          ["CAG" * 10, "CAG" * 11 + "CAA"])]),
    ("M", [repeat_record("M_CAG", "chr2:200-230", "CAG", "10/10"),
           repeat_record("M_CCG", "chr2:233-260", "CCG", "9/9"),
           {"VariantId": "M_SNV", "VariantType": "SmallVariant", "ReferenceRegion": "chr2:231-232"}]),
    ("L2", [repeat_record("L2", "chrX:500-530", "GCC", "8",
                          {"Motifs": {"1:GCC": counts(8, 3)}, "MotifPairs": {"[1][1]": counts(7, 3)}},
                          ["GCC" * 8])]),
])
SAMPLE_B = expansion_hunter_json("B", "Female", [
    ("L1", [repeat_record("L1", "chr1:100-130", "CAG", "12/12",
                          {"Motifs": {"1:CAA": counts(40, 6), "2:CAG": counts(10, 4)},
                           "MotifPairs": {"[1][1]": counts(30, 6), "[2][1]": counts(5, 3)}},
                          ["CAG" * 11 + "CAA"])]),
    ("M", [repeat_record("M_CAG", "chr2:200-230", "CAG", "10/11"),
           repeat_record("M_CCG", "chr2:233-260", "CCG")]),
    ("L2", [repeat_record("L2", "chrX:500-530", "GCC", "8/9",
                          {"Motifs": {"1:GCC": counts(17, 6)}, "MotifPairs": {"[1][1]": counts(15, 6)}},
                          ["GCC" * 8, "GCC" * 9])]),
])
SAMPLE_C = expansion_hunter_json("C", "Male", [
    ("L1", [repeat_record("L1", "chr1:100-130", "CAG", "11/40",
                          {"Motifs": {"1:CAG": counts(50, 7)}, "MotifPairs": {"[1][1]": counts(45, 7)}},
                          ["CAG" * 11, "CAG" * 40])]),
    ("M", [repeat_record("M_CAG", "chr2:200-230", "CAG", "10/10"),
           repeat_record("M_CCG", "chr2:233-260", "CCG", "9/10")]),
    ("L2", [repeat_record("L2", "chrX:500-530", "GCC", "20",
                          {"Motifs": {}, "MotifPairs": {}}, ["GCC" * 20])]),
])
SAMPLE_WITHOUT_EXTRA_FIELDS = expansion_hunter_json("D", "Female", [
    ("L1", [repeat_record("L1", "chr1:100-130", "CAG", "10/10")]),
    ("M", [repeat_record("M_CAG", "chr2:200-230", "CAG", "10/10"),
           repeat_record("M_CCG", "chr2:233-260", "CCG", "9/9")]),
    ("L2", [repeat_record("L2", "chrX:500-530", "GCC", "8/8")]),
])

class GenerateMultisampleTsvTests(unittest.TestCase):

    def setUp(self):
        self.temp_dir_object = tempfile.TemporaryDirectory()
        self.temp_dir = self.temp_dir_object.name

    def tearDown(self):
        self.temp_dir_object.cleanup()

    def write_json(self, name, data, compress=True):
        path = os.path.join(self.temp_dir, name + (".json.gz" if compress else ".json"))
        with (gzip.open(path, "wt") if compress else open(path, "w")) as f:
            json.dump(data, f)
        return path

    def run_main_and_capture_output(self, output_name, *args, **kwargs):
        """Runs the tool and returns (output prefix, what it printed)."""
        output_prefix = os.path.join(self.temp_dir, output_name)
        return output_prefix, run("-o", output_prefix, *args, **kwargs)

    def run_main(self, output_name, *args, **kwargs):
        return self.run_main_and_capture_output(output_name, *args, **kwargs)[0]

    def read_output(self, output_prefix):
        with gzip.open(output_prefix + ".tsv.gz", "rt") as f:
            header = f.readline().rstrip("\n").split("\t")
            rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]
        return header, {row["VariantId"]: row for row in rows}

    def read_output_text(self, output_prefix):
        with gzip.open(output_prefix + ".tsv.gz", "rt") as f:
            return f.read()

    def test_histograms_and_counts(self):
        output_prefix = self.run_main(
            "out", self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B, compress=False))
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, BASE_COLUMNS + MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(list(rows), ["L1", "M_CAG", "M_CCG", "L2"])

        self.assertEqual(rows["L1"]["SampleCount"], "2")
        self.assertEqual(rows["L1"]["CalledAlleleCount"], "4")
        self.assertEqual(rows["L1"]["AllAlleleHistogram"], "10x:1,12x:3")
        self.assertEqual(rows["L1"]["ShortAlleleHistogram"], "10x:1,12x:1")
        self.assertEqual(rows["L1"]["HemizygousAlleleHistogram"], "")
        self.assertEqual(rows["L1"]["BiallelicHistogram"], "10/12:1,12/12:1")

        # B has no genotype at M_CCG: it is counted as a sample but adds no called alleles
        self.assertEqual(rows["M_CCG"]["SampleCount"], "2")
        self.assertEqual(rows["M_CCG"]["CalledAlleleCount"], "2")
        self.assertEqual(rows["M_CCG"]["AllAlleleHistogram"], "9x:2")
        self.assertEqual(rows["M_CCG"]["BiallelicHistogram"], "9/9:1")

        # A is male, so its one-allele chrX call is hemizygous; B is female and diploid there
        self.assertEqual(rows["L2"]["CalledAlleleCount"], "3")
        self.assertEqual(rows["L2"]["AllAlleleHistogram"], "8x:2,9x:1")
        self.assertEqual(rows["L2"]["ShortAlleleHistogram"], "8x:2")
        self.assertEqual(rows["L2"]["HemizygousAlleleHistogram"], "8x:1")
        # A's hemizygous 8 is written as 8/8
        self.assertEqual(rows["L2"]["BiallelicHistogram"], "8/8:1,8/9:1")

    def test_only_calls_with_one_allele_are_hemizygous(self):
        # In a male sample, PAR is a chrX locus in a pseudoautosomal region, which ExpansionHunter genotypes with two
        # alleles, and NON_PAR is a chrX locus it genotypes with one
        sample = expansion_hunter_json("A", "Male", [
            ("PAR", [repeat_record("PAR", "chrX:100-130", "GCC", "8/10")]),
            ("NON_PAR", [repeat_record("NON_PAR", "chrX:5000000-5000030", "GCC", "8")]),
        ])
        _, rows = self.read_output(self.run_main("out", self.write_json("A", sample)))
        self.assertEqual(rows["PAR"]["HemizygousAlleleHistogram"], "")
        self.assertEqual(rows["PAR"]["BiallelicHistogram"], "8/10:1")
        self.assertEqual(rows["NON_PAR"]["HemizygousAlleleHistogram"], "8x:1")

    def test_motif_composition_counts_samples_by_sequence_and_renumbers_motifs(self):
        output_prefix = self.run_main("out", self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B))
        header, rows = self.read_output(output_prefix)
        self.assertNotIn(MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN, header)
        # CAG and CAA are each in 2 samples, so the tie goes to CAA, motif 1, although A called it motif 2
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAA:2,2:CAG:2")
        # A: CAG-CAG, CAG-CAA; B: CAA-CAA, CAG-CAA (its [2][1])
        self.assertEqual(rows["L1"]["MotifPairs"], "[1][1]:1,[2][1]:2,[2][2]:1")
        self.assertEqual(rows["M_CAG"]["MotifComposition"], "")

        # C has only CAG at L1, so CAG, in 3 samples, comes before CAA, in 2. C's L2 record is empty, so GCC is in
        # 2 of the 3 samples there
        _, rows = self.read_output(self.run_main(
            "out_with_C", self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B),
            self.write_json("C", SAMPLE_C)))
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAG:3,2:CAA:2")
        self.assertEqual(rows["L1"]["MotifPairs"], "[1][1]:2,[1][2]:2,[2][2]:1")
        self.assertEqual(rows["L2"]["SampleCount"], "3")
        self.assertEqual(rows["L2"]["MotifComposition"], "1:GCC:2")

    def test_motif_occurrence_distributions(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        output_prefix, printed = self.run_main_and_capture_output(
            "out", "--output-motif-occurrence-distributions", "--add-consensus-sequence-column", *inputs)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, BASE_COLUMNS + MOTIF_COMPOSITION_COLUMNS
                         + [MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN, ALLELE_SEQUENCES_COLUMN])
        # CAG: 30 in A, 10 in B, 50 in C; CAA: 2 in A, 40 in B
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAG:3,2:CAA:2")
        self.assertEqual(rows["L1"]["MotifOccurrenceDistributions"], "1:CAG:10x:1,30x:1,50x:1|2:CAA:2x:1,40x:1")
        self.assertEqual(rows["L2"]["MotifOccurrenceDistributions"], "1:GCC:8x:1,17x:1")
        self.assertEqual(rows["M_CAG"]["MotifOccurrenceDistributions"], "")
        self.assertIn(f"(with motif composition, {MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN}, AlleleSequences columns)",
                      printed)

        # Two samples with the same number of occurrences are counted together
        _, rows = self.read_output(self.run_main(
            "same_counts", "--output-motif-occurrence-distributions", "--allow-overlapping-samples", inputs[0],
            self.write_json("A_again", SAMPLE_A)))
        self.assertEqual(rows["L1"]["MotifOccurrenceDistributions"], "1:CAA:2x:2|2:CAG:30x:2")

    def test_motif_occurrence_distributions_without_motif_composition_in_the_inputs_get_a_warning(self):
        output_prefix, printed = self.run_main_and_capture_output(
            "out", "--output-motif-occurrence-distributions", self.write_json("D", SAMPLE_WITHOUT_EXTRA_FIELDS))
        self.assertIn("WARNING: --output-motif-occurrence-distributions was given, but no input has motif "
                      "composition", printed)
        self.assertEqual(self.read_output(output_prefix)[0], BASE_COLUMNS)

    def test_motif_occurrence_distributions_cannot_be_combined_with_skipping_motif_composition(self):
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()) as stderr:
            self.run_main("out", "--output-motif-occurrence-distributions", "--skip-motif-composition-columns",
                          self.write_json("A", SAMPLE_A))
        self.assertIn("can't be combined with --skip-motif-composition-columns", stderr.getvalue())

    def test_tsv_input_without_motif_occurrence_distributions_raises_when_they_are_requested(self):
        batch = self.run_main("batch", self.write_json("A", SAMPLE_A))
        with self.assertRaisesRegex(ValueError, "has motif composition columns but no MotifOccurrenceDistributions"):
            self.run_main("out", "--output-motif-occurrence-distributions", batch + ".tsv.gz",
                          self.write_json("B", SAMPLE_B))
        # A TSV without any motif composition columns only gets the usual warning
        batch_without_motif_composition = self.run_main(
            "batch_without_motif_composition", "--skip-motif-composition-columns", self.write_json("A", SAMPLE_A))
        output_prefix, printed = self.run_main_and_capture_output(
            "out", "--output-motif-occurrence-distributions", batch_without_motif_composition + ".tsv.gz",
            self.write_json("B", SAMPLE_B))
        self.assertIn("WARNING: Motif composition is missing from 1 input", printed)
        _, rows = self.read_output(output_prefix)
        self.assertEqual(rows["L1"]["MotifOccurrenceDistributions"], "1:CAA:40x:1|2:CAG:10x:1")

    def test_tsv_input_from_an_earlier_version_with_occurrence_and_read_counts_raises(self):
        batch = self.run_main("batch", self.write_json("A", SAMPLE_A))
        with gzip.open(batch + ".tsv.gz", "rt") as f:
            text = f.read()
        self.assertIn("\t1:CAA:1,2:CAG:1\t[2][1]:1,[2][2]:1", text)
        with gzip.open(batch + ".tsv.gz", "wt") as f:
            f.write(text.replace("\t1:CAA:1,2:CAG:1\t[2][1]:1,[2][2]:1",
                                 "\t1:CAG:30:5,2:CAA:2:2\t[1][1]:25:5,[1][2]:2:2"))
        with self.assertRaisesRegex(ValueError, "TSVs made by earlier versions of this script"):
            self.run_main("out", batch + ".tsv.gz", self.write_json("B", SAMPLE_B))
        # without the motif composition columns, the earlier TSV can still be combined
        _, rows = self.read_output(self.run_main(
            "out", "--skip-motif-composition-columns", batch + ".tsv.gz", self.write_json("B", SAMPLE_B)))
        self.assertEqual(rows["L1"]["SampleCount"], "2")

    def test_allele_sequences_are_haplotype_counts(self):
        output_prefix = self.run_main("out", "--add-consensus-sequence-column",
                                      self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B))
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header[-1], ALLELE_SEQUENCES_COLUMN)
        # the single consensus sequence of B's homozygous 12/12 call counts twice
        self.assertEqual(rows["L1"]["AlleleSequences"], f"{'CAG' * 11 + 'CAA'}:3,{'CAG' * 10}:1")
        self.assertEqual(rows["L2"]["AlleleSequences"], f"{'GCC' * 8}:2,{'GCC' * 9}:1")

    def test_consensus_sequences_are_not_counted_if_their_number_does_not_match_the_genotype(self):
        sample = expansion_hunter_json("A", "Female", [
            ("L1", [repeat_record("L1", "chr1:100-130", "CAG", "12/13", consensus_sequences=["CAG" * 12])])])
        output_prefix, printed = self.run_main_and_capture_output(
            "out", "--add-consensus-sequence-column", self.write_json("A", sample))
        self.assertEqual(self.read_output(output_prefix)[1]["L1"]["AlleleSequences"], "")
        self.assertIn("WARNING: 1 genotype whose number of consensus sequences doesn't match the genotype", printed)

    def test_homozygous_call_with_two_different_consensus_sequences_counts_both(self):
        # Same-length sequence-heterozygous diploid call (e.g. from fast-path haplotype splitting):
        # Genotype is 12/12 while the two haplotypes differ in sequence.
        seq_a = "CAG" * 12
        seq_b = "CAG" * 11 + "CAA"
        # End-to-end JSON merge preserves both haplotype sequences alongside another sample
        sample_split, sample_hom = [
            expansion_hunter_json(sample_id, "Female", [
                ("L1", [repeat_record("L1", "chr1:100-130", "CAG", "12/12", consensus_sequences=sequences)])])
            for sample_id, sequences in [("S_SPLIT", [seq_a, seq_b]), ("S_HOM", [seq_a])]]
        output_prefix = self.run_main(
            "out_split", "--add-consensus-sequence-column", "--skip-motif-composition-columns",
            self.write_json("S_SPLIT", sample_split), self.write_json("S_HOM", sample_hom))
        _, rows = self.read_output(output_prefix)
        # seq_a: 1 from the split call and 2 from the homozygous one
        self.assertEqual(rows["L1"]["AlleleSequences"], f"{seq_a}:3,{seq_b}:1")

    def test_input_without_consensus_sequences_gets_a_warning(self):
        output_prefix, printed = self.run_main_and_capture_output(
            "out", "--add-consensus-sequence-column", "--skip-motif-composition-columns",
            self.write_json("A", SAMPLE_A), self.write_json("D", SAMPLE_WITHOUT_EXTRA_FIELDS))
        self.assertEqual(printed.count("WARNING: --add-consensus-sequence-column was given, but consensus sequences "
                                       "are missing from 1 input (e.g. "), 1)
        _, rows = self.read_output(output_prefix)
        self.assertEqual(rows["L1"]["SampleCount"], "2")
        self.assertEqual(rows["L1"]["AlleleSequences"], f"{'CAG' * 10}:1,{'CAG' * 11 + 'CAA'}:1")

    def test_inputs_that_differ_in_motif_composition_get_a_warning(self):
        inputs = [self.write_json("A", SAMPLE_A), self.write_json("D", SAMPLE_WITHOUT_EXTRA_FIELDS)]
        output_prefix, printed = self.run_main_and_capture_output("out", *inputs)
        self.assertEqual(printed.count("WARNING: Motif composition is missing from 1 input"), 1)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, BASE_COLUMNS + MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAA:1,2:CAG:1")
        output_prefix, printed = self.run_main_and_capture_output("out2", "--skip-motif-composition-columns", *inputs)
        self.assertNotIn("Motif composition is missing", printed)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, BASE_COLUMNS)
        self.assertEqual(rows["L1"]["AllAlleleHistogram"], "10x:3,12x:1")

    def test_tsv_input_without_motif_composition_columns_gets_a_warning(self):
        batch = self.run_main("batch", "--skip-motif-composition-columns", self.write_json("A", SAMPLE_A))
        output_prefix, printed = self.run_main_and_capture_output("out", batch + ".tsv.gz",
                                                                  self.write_json("B", SAMPLE_B))
        self.assertIn("WARNING: Motif composition is missing from 1 input (e.g. " + batch + ".tsv.gz)", printed)
        _, rows = self.read_output(output_prefix)
        self.assertEqual(rows["L1"]["SampleCount"], "2")
        # Only B's motif composition is counted
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAA:1,2:CAG:1")

    def test_run_info_decides_whether_a_json_has_motif_composition(self):
        # In loci-with-non-ref-motifs mode, a sample without non-reference motifs has no motif counts
        sample_without_records = with_sample_id(SAMPLE_WITHOUT_EXTRA_FIELDS, "D")
        sample_without_records["RunInfo"]["MotifCompositionEnabled"] = True
        output_prefix, printed = self.run_main_and_capture_output(
            "out", self.write_json("A", SAMPLE_A), self.write_json("D", sample_without_records))
        self.assertNotIn("Motif composition is missing", printed)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, BASE_COLUMNS + MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAA:1,2:CAG:1")

        output_prefix, printed = self.run_main_and_capture_output(
            "out2", self.write_json("D", sample_without_records),
            self.write_json("E", with_sample_id(SAMPLE_WITHOUT_EXTRA_FIELDS, "E")))
        self.assertIn("WARNING: Motif composition is missing from 1 input (e.g. "
                      + os.path.join(self.temp_dir, "E.json.gz") + ") but present in 1 other input (e.g. "
                      + os.path.join(self.temp_dir, "D.json.gz") + ")", printed)
        header, _ = self.read_output(output_prefix)
        self.assertEqual(header, BASE_COLUMNS + MOTIF_COMPOSITION_COLUMNS)

    def test_a_command_line_of_hundreds_of_kilobytes_is_read_to_its_end(self):
        sample = with_sample_id(SAMPLE_A, "A")
        sample["RunInfo"]["CommandLine"] = ("ExpansionHunter --locus " + ",".join(
            f"chr1-{index}-{index + 30}-CAG" for index in range(20_000)) + " --skip-hom-ref")
        self.assertGreater(len(sample["RunInfo"]["CommandLine"]), 300_000)
        _, printed = self.run_main_and_capture_output("out", self.write_json("A", sample))
        self.assertIn("1 sample run with ExpansionHunter's --skip-hom-ref", printed)

    def test_the_output_of_earlier_versions_is_rejected(self):
        # Version 6.0.0 didn't write ReadLength in RunInfo. Before it, RunInfo came after the loci in optimized-streaming
        # mode, and the keys were sorted in the other modes. Illumina's ExpansionHunter doesn't write RunInfo.
        sample = with_sample_id(SAMPLE_A, "A")
        del sample["RunInfo"]["ReadLength"]
        for keys in (["SampleParameters", "RunInfo", "LocusResults"], ["SampleParameters", "LocusResults", "RunInfo"],
                     ["LocusResults", "RunInfo", "SampleParameters"], ["LocusResults", "SampleParameters"]):
            path = self.write_json("A", {key: sample[key] for key in keys})
            with self.subTest(keys=keys), self.assertRaisesRegex(
                    ValueError, f"{path} .* isn't the output of ExpansionHunter 7.0.0 or later"):
                self.run_main("out", path)

    def test_consensus_sequence_columns_accept_an_input_without_any_called_repeat(self):
        uncalled = expansion_hunter_json("U", "Female", [("L1", [repeat_record("L1", "chr1:100-130", "CAG")])])
        _, rows = self.read_output(self.run_main(
            "out", "--add-consensus-sequence-column", "--skip-motif-composition-columns",
            self.write_json("A", SAMPLE_A), self.write_json("U", uncalled)))
        self.assertEqual(rows["L1"]["SampleCount"], "2")
        self.assertEqual(rows["L1"]["AlleleSequences"], f"{'CAG' * 10}:1,{'CAG' * 11 + 'CAA'}:1")

    def test_no_motif_composition_columns_when_no_input_has_them(self):
        header, _ = self.read_output(self.run_main("out", self.write_json("D", SAMPLE_WITHOUT_EXTRA_FIELDS)))
        self.assertEqual(header, BASE_COLUMNS)

    def test_outlier_columns(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        header, rows = self.read_output(self.run_main("out", *inputs))
        self.assertFalse(set(OUTLIER_COLUMNS) & set(header))
        header, rows = self.read_output(
            self.run_main("out", "--add-outlier-sample-id-columns", "--n-outlier-sample-ids", "2", *inputs))
        self.assertTrue(set(OUTLIER_COLUMNS) <= set(header))
        # largest first; 12x has 2 samples, which is n, so the walk stops there
        self.assertEqual(rows["L1"]["OutlierSampleIds_AllAlleles"], "40x:C")
        self.assertEqual(rows["L2"]["OutlierSampleIds_HemizygousAlleles"], "20x:C,8x:A")

    def test_tsvs_from_earlier_runs_give_the_same_output_as_the_json_files(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        options = ["--add-outlier-sample-id-columns", "--n-outlier-sample-ids", "2", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        direct = self.run_main("direct", *options, *inputs)
        batch = self.run_main("batch", *options, inputs[0], inputs[1])
        combined = self.run_main("combined", *options, batch + ".tsv.gz", inputs[2])
        self.assertEqual(self.read_output_text(direct), self.read_output_text(combined))
        # 12x at L1 is in 2 samples of the batch, so the batch lists nobody there; the combined walk has to recognize
        # it as common from the histogram alone
        _, batch_rows = self.read_output(batch)
        self.assertEqual(batch_rows["L1"]["OutlierSampleIds_AllAlleles"], "")
        _, combined_rows = self.read_output(combined)
        self.assertEqual(combined_rows["L1"]["OutlierSampleIds_AllAlleles"], "40x:C")
        self.assertEqual(combined_rows["L2"]["OutlierSampleIds_HemizygousAlleles"], "20x:C,8x:A")
        self.assertEqual(combined_rows["L1"]["MotifOccurrenceDistributions"],
                         "1:CAG:10x:1,30x:1,50x:1|2:CAA:2x:1,40x:1")

    def test_samples_run_with_different_catalogs(self):
        # L1 has another motif in E's catalog, and M_CCG other coordinates. L4 is only in that one.
        sample_e = expansion_hunter_json("E", "Female", [
            ("L1", [repeat_record("L1", "chr1:100-130", "CAGCAG", "5/6")]),
            ("M", [repeat_record("M_CAG", "chr2:200-230", "CAG", "10/10"),
                   repeat_record("M_CCG", "chr2:230-260", "CCG", "10/10")]),
            ("L4", [repeat_record("L4", "chr3:1-9", "GC", "4/4")]),
        ])
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("E", sample_e)]]
        batches = [self.run_main("batch_1", inputs[0]) + ".tsv.gz", self.run_main("batch_2", *inputs[1:]) + ".tsv.gz"]
        for args in (inputs, ["--threads", "2"] + inputs, batches):
            with self.subTest(args=args):
                output_prefix, printed = self.run_main_and_capture_output("out", *args)
                rows = [line.split("\t") for line in self.read_output_text(output_prefix).splitlines()]
                columns = [rows[0].index(column) for column in (
                    "VariantId", "ReferenceRegion", "Motif", "SampleCount", "AllAlleleHistogram")]
                self.assertEqual([tuple(row[column] for column in columns) for row in rows[1:]], [
                    ("L1", "chr1:100-130", "CAG", "2", "10x:1,12x:3"),
                    ("L1", "chr1:100-130", "CAGCAG", "1", "5x:1,6x:1"),
                    ("M_CAG", "chr2:200-230", "CAG", "3", "10x:5,11x:1"),
                    ("M_CCG", "chr2:230-260", "CCG", "1", "10x:2"), ("M_CCG", "chr2:233-260", "CCG", "2", "9x:2"),
                    ("L4", "chr3:1-9", "GC", "1", "4x:2"),
                    ("L2", "chrX:500-530", "GCC", "2", "8x:2,9x:1")])
                self.assertIn("WARNING: the inputs were made with different catalogs: 2 repeats (e.g. L1) with more "
                              "than one definition", printed)
        self.assertNotIn("different catalogs", self.run_main_and_capture_output("out", *inputs[:2])[1])

    def test_threads_give_the_same_output(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        options = ["--add-outlier-sample-id-columns", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        single = self.run_main("single", *options, *inputs)
        threaded = self.run_main("threaded", "--threads", "2", *options, *inputs)
        self.assertEqual(self.read_output_text(single), self.read_output_text(threaded))
        self.assertEqual([name for name in os.listdir(self.temp_dir) if ".tmp_" in name], [])

    def test_seeking_mode_gives_the_same_output(self):
        options = ["--add-outlier-sample-id-columns", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        optimized_streaming = self.run_main(
            "optimized_streaming", *options, self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B))
        # sorted by LocusId, L2 (chrX) comes before M (chr2)
        seeking = self.run_main(
            "seeking", *options, self.write_json("A_seeking", in_seeking_mode(SAMPLE_A)),
            self.write_json("B_seeking", in_seeking_mode(SAMPLE_B), compress=False))
        self.assertEqual(self.read_output_text(optimized_streaming), self.read_output_text(seeking))

    def write_text_file(self, name, text):
        path = os.path.join(self.temp_dir, name)
        with open(path, "w") as f:
            f.write(text)
        return path

    def test_samples_and_loci_to_exclude(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        # Without B, and without either repeat of locus M (M_CAG and M_CCG), the output is that of A and C. Loci are
        # matched by LocusId only, so the export's row for one of M's repeats leaves out both.
        expected_header, expected_rows = self.read_output(self.run_main("A_and_C", inputs[0], inputs[2]))
        del expected_rows["M_CAG"]
        del expected_rows["M_CCG"]
        # the TSVs that start_multisample_qc_dashboard.py exports, and plain lists of IDs
        qc_report_tsvs = (
            self.write_text_file("samples_to_exclude.tsv",
                                 "SampleId\tReasonsForExclusion\nB\tCall rate 0.5 < 0.9\n"),
            self.write_text_file("loci_to_exclude.tsv",
                                 "LocusId\tVariantId\tReasonsForExclusion\nM\tM_CCG\tCall rate 0.6 < 0.9\n"))
        plain_lists = (self.write_text_file("samples.txt", "B\n"),
                       self.write_text_file("loci.txt", "# loci to leave out\nM\n\n"))
        for description, (samples_to_exclude, loci_to_exclude) in [("QC report TSVs", qc_report_tsvs),
                                                                    ("plain lists", plain_lists)]:
            for threads in (1, 2):
                with self.subTest(description=description, threads=threads):
                    output_prefix, printed = self.run_main_and_capture_output(
                        "out", "--threads", threads, "--samples-to-exclude", samples_to_exclude, "--loci-to-exclude",
                        loci_to_exclude, *inputs, open_file_limit=OPEN_FILE_LIMIT_FOR_TWO_INPUTS_PER_MERGE)
                    self.assertEqual(self.read_output(output_prefix), (expected_header, expected_rows))
                    self.assertIn(f"Leaving out 1 JSON input of the 1 sample listed in {samples_to_exclude}", printed)
                    self.assertIn(f"Left out the repeats of 1 of the 1 locus listed in {loci_to_exclude}", printed)
                    self.assertNotIn("WARNING", printed)

    def test_listed_samples_and_loci_that_are_not_in_the_inputs_are_reported(self):
        # a VariantId (M_CCG) isn't a LocusId, so it matches nothing
        _, printed = self.run_main_and_capture_output(
            "out", "--samples-to-exclude", self.write_text_file("samples.txt", "B\nZ\n"),
            "--loci-to-exclude", self.write_text_file("loci.txt", "L1\nM_CCG\nNOT_IN_THE_CATALOG\n"),
            self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B))
        self.assertIn("WARNING: 1 sample listed in", printed)
        self.assertIn("is not among the inputs (e.g. Z)", printed)
        self.assertIn("Left out the repeats of 1 of the 3 loci listed in", printed)
        self.assertIn("WARNING: 2 loci listed in", printed)
        self.assertIn("are not in the inputs (e.g. M_CCG)", printed)

    def test_n_counts_only_the_rows_that_are_kept(self):
        output_prefix = self.run_main("out", "-n", 2, "--loci-to-exclude", self.write_text_file("loci.txt", "L1\n"),
                                      self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B))
        self.assertEqual(list(self.read_output(output_prefix)[1]), ["M_CAG", "M_CCG"])

    def test_loci_option_keeps_only_the_repeats_of_the_given_loci(self):
        # an optimized-streaming JSON, a seeking-mode JSON (sorted into a temporary TSV first) and a TSV
        options = ["--add-outlier-sample-id-columns", "--output-motif-occurrence-distributions"]
        inputs = [self.write_json("A", SAMPLE_A), self.write_json("B_seeking", in_seeking_mode(SAMPLE_B)),
                  self.run_main("batch", *options, self.write_json("C", SAMPLE_C)) + ".tsv.gz"]
        # header, L1, M_CAG, M_CCG, L2
        all_lines = self.read_output_text(self.run_main("all", *options, *inputs)).splitlines()
        self.assertEqual(len(all_lines), 5)
        for threads in (1, 2):
            for loci_arguments in (["-L", "M", "-L", "L2"], ["-L", "M,L2"], ["--loci", "L2,M"]):
                with self.subTest(threads=threads, loci_arguments=loci_arguments):
                    output_prefix, printed = self.run_main_and_capture_output(
                        "out", "--threads", threads, *options, *loci_arguments, *inputs)
                    self.assertEqual(self.read_output_text(output_prefix).splitlines(),
                                     [all_lines[0]] + all_lines[2:])
                    self.assertIn("Keeping only the repeats of the 2 LocusIds given with -L", printed)
                    self.assertNotIn("WARNING", printed)

        # A VariantId (M_CCG) is not a LocusId. A repeat listed in --loci-to-exclude outside the -L loci isn't
        # reported as missing from the inputs.
        output_prefix, printed = self.run_main_and_capture_output(
            "missing", "-L", "L1,NOT_IN_THE_CATALOG", "-L", "M_CCG", "--loci-to-exclude",
            self.write_text_file("loci.txt", "L2\n"), *inputs)
        self.assertIn("WARNING: 2 LocusIds given with -L have no rows in the output (e.g. M_CCG)", printed)
        self.assertNotIn("not in the inputs", printed)
        self.assertEqual(list(self.read_output(output_prefix)[1]), ["L1"])

        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            self.run_main("out", "-L", ",", inputs[0])

    def test_consensus_sequences_of_loci_with_several_repeats_are_left_out(self):
        # The consensus sequences of a locus with several repeats, such as M, cover all of the repeats, so they aren't
        # counted for any of them. A's M has them and B's doesn't, which isn't reported as missing either.
        sample_a = json.loads(json.dumps(SAMPLE_A))
        sample_a["LocusResults"]["M"]["Haplotypes"] = [
            {"ConsensusSequence": "CAG" * 10 + "TTT" + "CCG" * 9,
             "Repeats": {"M_CAG": {"AlleleSize": 10}, "M_CCG": {"AlleleSize": 9}}}
            for _ in range(2)]
        output_prefix, printed = self.run_main_and_capture_output(
            "out", "-L", "M", "--add-consensus-sequence-column", "--skip-motif-composition-columns",
            self.write_json("A", sample_a), self.write_json("B", SAMPLE_B))
        self.assertEqual({variant_id: row[ALLELE_SEQUENCES_COLUMN]
                          for variant_id, row in self.read_output(output_prefix)[1].items()},
                         {"M_CAG": "", "M_CCG": ""})
        self.assertNotIn("WARNING", printed)

    def test_input_paths_file(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        # blank lines and lines that start with # are skipped
        input_paths_file = self.write_text_file("inputs.txt", "# JSONs\n" + "\n".join(inputs[1:]) + "\n\n")
        from_file = self.run_main("from_file", "--input-paths-file", input_paths_file, inputs[0])
        from_command_line = self.run_main("from_command_line", *inputs)
        self.assertEqual(self.read_output_text(from_file), self.read_output_text(from_command_line))
        output_prefix = os.path.join(self.temp_dir, "out")
        for argv in (["-o", output_prefix],
                     ["-o", output_prefix, "--input-paths-file", os.path.join(self.temp_dir, "missing.txt")],
                     ["-o", output_prefix, "--input-paths-file", input_paths_file, inputs[1]]):
            with self.subTest(argv=argv), self.assertRaises(SystemExit), \
                    contextlib.redirect_stderr(io.StringIO()):
                run(*argv)

    def test_samples_cannot_be_left_out_of_tsv_inputs(self):
        tsv_input = self.run_main("batch", self.write_json("A", SAMPLE_A)) + ".tsv.gz"
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()) as stderr:
            self.run_main("out", "--samples-to-exclude", self.write_text_file("samples.txt", "A\n"), tsv_input,
                          self.write_json("B", SAMPLE_B))
        self.assertIn("--samples-to-exclude can only leave out JSON inputs", stderr.getvalue())

    def test_many_inputs_are_merged_in_shards_that_stay_under_the_open_file_limit(self):
        inputs = [self.write_json(f"S{index}", with_sample_id(data, f"S{index}"))
                  for index, data in enumerate([SAMPLE_A, SAMPLE_B, SAMPLE_C, SAMPLE_A, SAMPLE_B])]
        options = ["--add-outlier-sample-id-columns", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        direct = self.run_main("direct", *options, *inputs)
        for threads in (1, 2):
            with self.subTest(threads=threads):
                in_shards = self.run_main(f"in_shards_{threads}", "--threads", threads, *options, *inputs,
                                          open_file_limit=OPEN_FILE_LIMIT_FOR_TWO_INPUTS_PER_MERGE)
                self.assertEqual(self.read_output_text(direct), self.read_output_text(in_shards))

    def test_n_writes_the_first_rows_of_the_full_output(self):
        # Five inputs make three shards with --threads 2 and at most two inputs per merge, so the shards are written to
        # temporary files first.
        inputs = [self.write_json(f"S{index}", with_sample_id(data, f"S{index}"))
                  for index, data in enumerate([SAMPLE_A, SAMPLE_B, SAMPLE_C, SAMPLE_A])]
        inputs.append(self.write_json("D_seeking", in_seeking_mode(SAMPLE_WITHOUT_EXTRA_FIELDS)))
        options = ["--add-outlier-sample-id-columns", "--skip-motif-composition-columns"]
        full_lines = self.read_output_text(self.run_main("full", *options, *inputs)).splitlines()
        self.assertEqual(len(full_lines), 5)
        for n in (1, 3):
            with self.subTest(n=n):
                first_lines = self.read_output_text(self.run_main(f"first_{n}", "-n", n, *options, *inputs))
                self.assertEqual(first_lines.splitlines(), full_lines[:n + 1])
                first_lines_in_shards = self.read_output_text(
                    self.run_main(f"first_{n}_in_shards", "-n", n, "--threads", "2", *options, *inputs,
                                  open_file_limit=OPEN_FILE_LIMIT_FOR_TWO_INPUTS_PER_MERGE))
                self.assertEqual(first_lines_in_shards.splitlines(), full_lines[:n + 1])

    def test_gcs_inputs_give_the_same_output_as_local_ones(self):
        options = ["--add-outlier-sample-id-columns", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        batch_prefix = self.run_main("batch", *options, self.write_json("C", SAMPLE_C))
        local_inputs = [self.write_json("A", SAMPLE_A),
                        self.write_json("B_seeking", in_seeking_mode(SAMPLE_B), compress=False),
                        batch_prefix + ".tsv.gz"]
        local_output = self.run_main("local", *options, *local_inputs)
        local_path_by_gcs_path = {f"gs://bucket/runs/{os.path.basename(path)}": path for path in local_inputs}
        gcs_inputs = [f"gs://bucket/runs/{os.path.basename(path)}" for path in local_inputs]
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.temp_dir)
        with FakeGcsServer(local_path_by_gcs_path) as gcs_server:
            gcs_output = self.run_main("gcs", *options, *gcs_inputs, gcs_server=gcs_server)
            self.assertEqual(self.read_output_text(local_output), self.read_output_text(gcs_output))
            for args in (["-o", "missing", "gs://bucket/runs/missing.json.gz"],
                         ["-o", "gs://bucket/out", gcs_inputs[0]]):
                with self.subTest(args=args), self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                    run(*args, gcs_server=gcs_server)
            # Without -o, the output of a gs:// input goes to the current directory
            os.mkdir("empty")
            os.chdir("empty")
            run(gcs_inputs[0], gcs_server=gcs_server)
            self.assertEqual(os.listdir(), ["A.tsv.gz"])

    def test_a_large_gcs_file_is_read_in_chunks(self):
        sample = with_sample_id(SAMPLE_A, "A")
        # Random digits barely compress, so the file is larger than two 2 MB chunks
        sample["LocusResults"]["L1"]["Unused"] = random.Random(0).randbytes(3_000_000).hex()
        path = self.write_json("A", sample)
        self.assertGreater(os.path.getsize(path), 3_000_000)
        with FakeGcsServer({"gs://bucket/A.json.gz": path}) as gcs_server:
            output_prefix = self.run_main("gcs", "gs://bucket/A.json.gz", gcs_server=gcs_server)
        self.assertEqual(self.read_output_text(output_prefix), self.read_output_text(self.run_main("local", path)))
        self.assertIn((0, 2 * 1024 ** 2 - 1), gcs_server.ranges_by_path["gs://bucket/A.json.gz"])
        self.assertIn((2 * 1024 ** 2, os.path.getsize(path) - 1), gcs_server.ranges_by_path["gs://bucket/A.json.gz"])

    def test_an_interrupted_run_deletes_its_temporary_files(self):
        sample = with_sample_id(SAMPLE_A, "A")
        sample["LocusResults"]["L1"]["Unused"] = random.Random(0).randbytes(3_000_000).hex()
        path = self.write_json("A", sample)
        for signal_number in (signal.SIGINT, signal.SIGTERM):
            # Only the merge reads as far as the second chunk, so the run waits for it with its temporary folder there
            with self.subTest(signal_number=signal_number), \
                    FakeGcsServer({"gs://bucket/A.json.gz": path}, first_byte_held_back=2 * 1024 ** 2) as gcs_server, \
                    subprocess.Popen(
                        [find_tool("generate_multisample_tsv"), "-o", os.path.join(self.temp_dir, "out"),
                         "gs://bucket/A.json.gz"],
                        env={**os.environ, "STORAGE_EMULATOR_HOST": gcs_server.url},
                        stdout=subprocess.DEVNULL,
                        # Programs that a shell script starts in the background ignore SIGINT, as these tests may be
                        preexec_fn=lambda: signal.signal(signal_number, signal.SIG_DFL)) as process:
                try:
                    self.assertTrue(gcs_server.is_holding_back.wait(timeout=60))
                    self.assertIn(f"out.tmp_{process.pid}", os.listdir(self.temp_dir))
                    process.send_signal(signal_number)
                    self.assertEqual(process.wait(timeout=60), -signal_number)
                    self.assertEqual(os.listdir(self.temp_dir), ["A.json.gz"])
                finally:
                    process.kill()

    def test_many_inputs_can_be_merged_with_few_open_files(self):
        # The loci are on 22 chromosomes, in the order of their names, so the JSONs are sorted through 22 files
        loci = [(f"L{name}", [repeat_record(f"L{name}", f"chr{name}:100-130", "CAG", "10/12")])
                for name in sorted(map(str, range(1, 23)))]
        samples = [expansion_hunter_json(f"S{index}", "Female", loci) for index in range(120)]
        for mode, samples_of_mode in [("optimized-streaming", samples), ("seeking", map(in_seeking_mode, samples))]:
            inputs = [self.write_json(f"S{index}", sample) for index, sample in enumerate(samples_of_mode)]
            expected = self.read_output_text(self.run_main("without_limit", *inputs))
            self.assertEqual(expected.count("10x:120,12x:120"), 22)
            for threads in (1, 16):
                with self.subTest(mode=mode, threads=threads):
                    self.assertEqual(
                        self.read_output_text(
                            self.run_main("with_limit", "--threads", threads, *inputs, open_file_limit=128)),
                        expected)
        # Each connection to Google Cloud Storage takes several open files
        local_path_by_gcs_path = {f"gs://bucket/{index}.json.gz": path for index, path in enumerate(inputs[:40])}
        with FakeGcsServer(local_path_by_gcs_path) as gcs_server:
            output_prefix = self.run_main("gcs", *local_path_by_gcs_path, gcs_server=gcs_server, open_file_limit=128)
        self.assertEqual(self.read_output_text(output_prefix),
                         self.read_output_text(self.run_main("local", *inputs[:40])))

    def test_default_output_names_and_output_path_checks(self):
        sample_a = self.write_json("A", SAMPLE_A)
        run(sample_a)
        self.assertTrue(os.path.exists(os.path.join(self.temp_dir, "A.tsv.gz")))
        batch1 = self.run_main("batch1", sample_a, self.write_json("B", SAMPLE_B)) + ".tsv.gz"
        batch2 = self.run_main("batch2", self.write_json("C", SAMPLE_C)) + ".tsv.gz"
        # Without -o, a single TSV input's output would be the input itself
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            run(batch1)
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            run("-o", os.path.join(self.temp_dir, "missing_folder", "out"), sample_a)
        # 2 samples in batch1, 1 in batch2 and 1 in D's JSON
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.temp_dir)
        run(batch1, batch2, self.write_json("D", SAMPLE_WITHOUT_EXTRA_FIELDS))
        _, rows = self.read_output(os.path.join(self.temp_dir, "combined.4_samples.4_rows"))
        self.assertEqual(len(rows), 4)

    def test_default_combined_name_counts_per_chromosome_tsvs_of_the_same_samples_once(self):
        def one_locus_sample(sample_id, chrom):
            return expansion_hunter_json(sample_id, "Female", [
                (f"L_{chrom}", [repeat_record(f"L_{chrom}", f"{chrom}:100-130", "CAG", "10/10")])])
        chr1_batch = self.run_main("chr1", self.write_json("A_chr1", one_locus_sample("A", "chr1")),
                                   self.write_json("B_chr1", one_locus_sample("B", "chr1"))) + ".tsv.gz"
        chr2_batch = self.run_main("chr2", self.write_json("A_chr2", one_locus_sample("A", "chr2")),
                                   self.write_json("B_chr2", one_locus_sample("B", "chr2"))) + ".tsv.gz"
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.temp_dir)
        run("--threads", "2", chr1_batch, chr2_batch)
        self.assertTrue(os.path.exists(os.path.join(self.temp_dir, "combined.2_samples.2_rows.tsv.gz")))

    def test_default_combined_name_never_overwrites_an_input(self):
        # No repeat has both samples, so the batch's largest SampleCount (1) undercounts its 2 samples, and adding a
        # third sample at a locus the batch has gives the batch's own name: 2 samples and 2 rows
        sample_a = expansion_hunter_json("A", "Female", [("L1", [repeat_record("L1", "chr1:100-130", "CAG", "10/10")])])
        sample_b = expansion_hunter_json("B", "Female", [("L2", [repeat_record("L2", "chr2:100-130", "CAG", "10/10")])])
        sample_c = expansion_hunter_json("C", "Female", [("L1", [repeat_record("L1", "chr1:100-130", "CAG", "11/11")])])
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.temp_dir)
        run(self.write_json("A", sample_a), self.write_json("B", sample_b))
        batch_text = self.read_output_text("combined.2_samples.2_rows")
        with self.assertRaisesRegex(ValueError, "would overwrite an input"):
            run("combined.2_samples.2_rows.tsv.gz", self.write_json("C", sample_c))
        self.assertEqual(self.read_output_text("combined.2_samples.2_rows"), batch_text)

    def test_failing_worker_raises_its_error_and_leaves_no_temporary_files(self):
        # "earliest" comes more than the reorder window after "far", which starts later on the same chromosome
        bad_sample = expansion_hunter_json("bad", "Female", [
            ("first", [repeat_record("first", "chr1:1000-1030", "CA", "5/5")]),
            ("far", [repeat_record("far", "chr1:900000-900050", "CA", "5/5")]),
            ("earliest", [repeat_record("earliest", "chr1:100-130", "CA", "6/6")]),
        ])
        with self.assertRaisesRegex(ValueError, "after repeats that start later"):
            self.run_main("out", "--threads", "2", "--skip-motif-composition-columns",
                          self.write_json("bad", bad_sample), self.write_json("A", SAMPLE_A))
        self.assertEqual([name for name in os.listdir(self.temp_dir) if ".tmp_" in name], [])

    def test_tsv_made_with_a_smaller_outlier_limit_raises(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        batch = self.run_main("batch", "--add-outlier-sample-id-columns", "--n-outlier-sample-ids", "2",
                              inputs[0], inputs[1])
        with self.assertRaises(ValueError):
            self.run_main("out", "--add-outlier-sample-id-columns", batch + ".tsv.gz", inputs[2])

    def test_outlier_limit_below_2_is_rejected(self):
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            self.run_main("out", "--add-outlier-sample-id-columns", "--n-outlier-sample-ids", "1",
                          self.write_json("A", SAMPLE_A))

    def test_tsv_made_with_a_larger_outlier_limit_gives_the_same_output(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        direct = self.run_main("direct", "--add-outlier-sample-id-columns", "--n-outlier-sample-ids", "2", *inputs)
        batch = self.run_main("batch", "--add-outlier-sample-id-columns", inputs[0], inputs[1])
        combined = self.run_main("combined", "--add-outlier-sample-id-columns", "--n-outlier-sample-ids", "2",
                                 batch + ".tsv.gz", inputs[2])
        self.assertEqual(self.read_output_text(direct), self.read_output_text(combined))
        _, rows = self.read_output(combined)
        self.assertEqual(rows["L1"]["OutlierSampleIds_AllAlleles"], "40x:C")

    def test_tsv_input_with_columns_this_script_does_not_write_raises(self):
        batch = self.run_main("batch", self.write_json("A", SAMPLE_A))
        with gzip.open(batch + ".tsv.gz", "rt") as f:
            lines = f.readlines()
        with gzip.open(batch + ".tsv.gz", "wt") as f:
            f.write(lines[0].replace("\tMotifPairs\t", "\tMotifPairsComposition\t", 1)
                    .replace("\tMotifPairs\n", "\tMotifPairsComposition\n", 1))
            f.writelines(lines[1:])
        with self.assertRaisesRegex(ValueError, "doesn't have the columns of a TSV written by this script"):
            self.run_main("out", batch + ".tsv.gz", self.write_json("B", SAMPLE_B))

    def test_tsv_input_without_allele_sequences_gets_a_warning_when_they_are_requested(self):
        batch = self.run_main("batch", self.write_json("A", SAMPLE_A))
        output_prefix, printed = self.run_main_and_capture_output(
            "out", "--add-consensus-sequence-column", batch + ".tsv.gz", self.write_json("B", SAMPLE_B))
        self.assertIn("WARNING: --add-consensus-sequence-column was given, but consensus sequences are missing from 1 "
                      "input (e.g. " + batch + ".tsv.gz)", printed)
        _, rows = self.read_output(output_prefix)
        self.assertEqual(rows["L1"]["SampleCount"], "2")
        # Only B's homozygous 12/12 call is counted, twice
        self.assertEqual(rows["L1"]["AlleleSequences"], f"{'CAG' * 11 + 'CAA'}:2")

    def test_sample_in_two_json_inputs_raises_unless_allowed(self):
        inputs = [self.write_json("A", SAMPLE_A), self.write_json("A_again", SAMPLE_A)]
        with self.assertRaisesRegex(ValueError, "have the same SampleId, A"):
            self.run_main("out", *inputs)
        _, rows = self.read_output(self.run_main("out", "--allow-overlapping-samples", *inputs))
        self.assertEqual(rows["L1"]["SampleCount"], "2")

    def test_samples_whose_jsons_lack_records_get_a_warning(self):
        complete, _ = make_sample_jsons_and_catalog()
        complete_b_path = self.write_json("B", complete[1])
        for option in "--skip-hom-ref", "--skip-missing-genotypes", "--genotyping-approach only-quick":
            with self.subTest(option=option):
                _, printed = self.run_main_and_capture_output(
                    "out", self.write_json("A", run_with_options(complete[0], option)), complete_b_path)
                self.assertIn("WARNING: SampleCount (and after --skip-hom-ref, CalledAlleleCount and the histograms) "
                              f"doesn't count every repeat of 1 sample run with ExpansionHunter's {option}, which "
                              "leaves repeat records out (e.g. A). To add them, pass the catalog", printed)
        self.assertNotIn("leaves repeat records out", self.run_main_and_capture_output("out", complete_b_path)[1])
        # a sample with several JSONs is counted once, and --catalog can't be combined with --allow-overlapping-samples
        paths = [self.write_json(name, run_with_options(complete[0], "--skip-hom-ref")) for name in ("A1", "A2")]
        _, printed = self.run_main_and_capture_output("out", "--allow-overlapping-samples", *paths)
        self.assertRegex(printed, "doesn't count every repeat of 1 sample run with .* without --allow-overlapping-samples")

    def test_catalog_adds_the_left_out_records(self):
        complete, catalog = make_sample_jsons_and_catalog()
        catalog_path = self.write_json("catalog", catalog)
        complete_paths = [self.write_json(f"complete_{index}", sample) for index, sample in enumerate(complete)]
        loci_to_exclude = self.write_text_file("loci.txt", "MISSING_IN_BOTH\nHET\n")
        for args in ["--threads", 2], ["-L", "REF,TWO,X"], ["-n", 5], ["--loci-to-exclude", loci_to_exclude]:
            args = ["--add-outlier-sample-id-columns"] + args
            expected_text = self.read_output_text(self.run_main("complete", *args, *complete_paths))
            for options in [("--skip-hom-ref", "--skip-hom-ref"),
                            ("--skip-missing-genotypes", "--skip-missing-genotypes"),
                            ("--skip-hom-ref", "--genotyping-approach only-quick"), ("", "--skip-hom-ref")]:
                samples = [run_with_options(sample, option) for sample, option in zip(complete, options)]
                for mode, samples_of_mode in [("optimized-streaming", samples),
                                              ("seeking", map(in_seeking_mode, samples))]:
                    with self.subTest(args=args, options=options, mode=mode):
                        paths = [self.write_json(f"sample_{index}", sample)
                                 for index, sample in enumerate(samples_of_mode)]
                        output_prefix, printed = self.run_main_and_capture_output(
                            "out", "--catalog", catalog_path, *args, *paths)
                        self.assertEqual(self.read_output_text(output_prefix), expected_text)
                        self.assertNotIn("leaves repeat records out", printed)
                        self.assertRegex(printed, r"\d added from the catalog")
                # batches, and then the resulting TSVs
                with self.subTest(args=args, options=options):
                    batches = [self.run_main(f"batch_{index}", "--catalog", catalog_path, *args, path) + ".tsv.gz"
                               for index, path in enumerate(paths)]
                    self.assertEqual(self.read_output_text(self.run_main("out", *args, *batches)), expected_text)

    def test_catalog_whose_chromosome_names_differ_from_the_reads_files_by_the_chr_prefix(self):
        complete, catalog = make_sample_jsons_and_catalog()
        # ExpansionHunter writes the reads file's chromosome names, and VariantIds with the catalog's
        next(locus for locus in catalog if locus["LocusId"] == "TWO")["VariantId"] = list(
            complete[0]["LocusResults"]["TWO"]["Variants"])
        complete_without_chr, catalog_without_chr = json.loads(
            json.dumps([complete, catalog]).replace('"chr', '"'))
        # each sample has its reads file's names, so a cohort can have both kinds
        for samples, other_catalog in [(complete, catalog_without_chr), (complete_without_chr, catalog),
                                       ([complete[0], complete_without_chr[1]], catalog),
                                       ([complete_without_chr[0], complete[1]], catalog)]:
            complete_paths = [self.write_json(f"complete_{index}", sample) for index, sample in enumerate(samples)]
            catalog_path = self.write_json("catalog", other_catalog)
            # with -L HET and --skip-hom-ref, none of the second JSON's repeats are kept
            for args in [], ["-L", "HET"]:
                expected_text = self.read_output_text(self.run_main("complete", *args, *complete_paths))
                for option in "--skip-hom-ref", "--skip-missing-genotypes":
                    with self.subTest(samples=[list(sample["LocusResults"]["HET"]["Variants"].values())[0]
                                               ["ReferenceRegion"] for sample in samples],
                                      catalog=other_catalog[0]["ReferenceRegion"], args=args, option=option):
                        paths = [self.write_json(f"sample_{index}", run_with_options(sample, option))
                                 for index, sample in enumerate(samples)]
                        self.assertEqual(
                            self.read_output_text(self.run_main("out", "--catalog", catalog_path, *args, *paths)),
                            expected_text)

    def test_a_locus_that_could_not_be_genotyped_is_not_added(self):
        complete, catalog = make_sample_jsons_and_catalog()
        samples = {option: run_with_options(complete[0], option) for option in (
            "", "--skip-hom-ref", "--genotyping-approach only-quick", "--skip-missing-genotypes")}
        failed_record = {"LocusId": "HET", "LocusSkippedReason": "too_many_Ns_in_flanks"}

        def merged_text(option, record):
            samples[option]["LocusResults"].pop("HET", None)
            if record is not None:
                samples[option]["LocusResults"]["HET"] = record
            return self.read_output_text(self.run_main(
                "out", "--catalog", self.write_json("catalog", catalog), self.write_json("A", samples[option])))

        expected_text = merged_text("", failed_record)
        for option in "--skip-hom-ref", "--genotyping-approach only-quick":
            with self.subTest(option=option):
                self.assertEqual(merged_text(option, failed_record), expected_text)
        # --skip-missing-genotypes also leaves out the record of a locus whose definition isn't valid
        for structure in "(CAG)*(CCG)*", "(cag)*":
            next(locus for locus in catalog if locus["LocusId"] == "HET")["LocusStructure"] = structure
            with self.subTest(structure=structure):
                self.assertEqual(merged_text("--skip-missing-genotypes", None), expected_text)

    def test_records_that_the_catalog_cannot_add(self):
        complete, catalog = make_sample_jsons_and_catalog()
        catalog_path = self.write_json("catalog", catalog)
        for options in "--skip-hom-ref --skip-missing-genotypes", "--skip-hom-ref --region chr1":
            with self.subTest(options=options):
                sample_path = self.write_json("A", run_with_options(complete[0], options))
                output_prefix, printed = self.run_main_and_capture_output("out", "--catalog", catalog_path, sample_path)
                self.assertEqual(self.read_output_text(output_prefix),
                                 self.read_output_text(self.run_main("without_catalog", sample_path)))
                self.assertIn("--catalog can't add the records", printed)
        # each of a sample's JSONs would get the records of the loci in the others
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            self.run_main("out", "--catalog", catalog_path, "--allow-overlapping-samples", sample_path)
        with self.assertRaisesRegex(ValueError, "have the same SampleId, A.* combine the JSONs that cover the same loci"):
            self.run_main("out", "--catalog", catalog_path, sample_path, self.write_json("A_again", complete[0]))

    def test_tsv_input_without_outlier_columns_raises_when_they_are_requested(self):
        batch = self.run_main("batch", self.write_json("A", SAMPLE_A))
        with self.assertRaises(ValueError):
            self.run_main("out", "--add-outlier-sample-id-columns", batch + ".tsv.gz", self.write_json("B", SAMPLE_B))

    def test_records_slightly_out_of_order_are_put_in_order(self):
        sample = expansion_hunter_json("A", "Female", [
            ("late", [repeat_record("late", "chr1:900-950", "CA", "5/5")]),
            ("early", [repeat_record("early", "chr1:100-130", "CA", "6/6")]),
        ])
        _, rows = self.read_output(self.run_main("out", self.write_json("A", sample)))
        self.assertEqual(list(rows), ["early", "late"])

    def test_records_far_out_of_order_raise(self):
        # "first" is written once "far" is more than the reorder window past it, so "earliest" comes too late
        sample = expansion_hunter_json("A", "Female", [
            ("first", [repeat_record("first", "chr1:1000-1030", "CA", "5/5")]),
            ("far", [repeat_record("far", "chr1:900000-900050", "CA", "5/5")]),
            ("earliest", [repeat_record("earliest", "chr1:100-130", "CA", "6/6")]),
        ])
        with self.assertRaisesRegex(ValueError, "after repeats that start later"):
            self.run_main("out", self.write_json("A", sample))
        # a chromosome whose repeats are in two places can't be put back in order
        sample = expansion_hunter_json("A", "Female", [
            ("on_chr1", [repeat_record("on_chr1", "chr1:100-130", "CA", "5/5")]),
            ("on_chr2", [repeat_record("on_chr2", "chr2:100-130", "CA", "5/5")]),
            ("on_chr1_again", [repeat_record("on_chr1_again", "chr1:900-930", "CA", "6/6")]),
        ])
        with self.assertRaisesRegex(ValueError, "lists the repeats of chr1 in more than one place"):
            self.run_main("split", self.write_json("split", sample))

    def test_chromosomes_in_the_order_of_a_header_sorted_by_name_are_put_in_order(self):
        # A BAM or CRAM header sorted by name lists chr1, chr10, ..., chr19, chr2, ..., chrM, chrX, chrY, and
        # optimized-streaming output follows it
        def sample_with_chromosomes(sample_id, chromosomes):
            return expansion_hunter_json(sample_id, "Female", [
                (f"on_{chromosome}", [repeat_record(f"on_{chromosome}", f"{chromosome}:100-130", "CA", "5/6")])
                for chromosome in chromosomes])
        standard_order = ["chr1", "chr2", "chr10", "chrX", "chrY", "chrM"]
        header_sorted_by_name = ["chr1", "chr10", "chr2", "chrM", "chrX", "chrY"]
        expected = self.read_output_text(self.run_main(
            "standard", self.write_json("A_standard", sample_with_chromosomes("A", standard_order)),
            self.write_json("B_standard", sample_with_chromosomes("B", standard_order))))
        for threads in (1, 2):
            with self.subTest(threads=threads):
                output_prefix = self.run_main(
                    f"sorted_by_name_{threads}", "--threads", threads,
                    self.write_json("A_by_name", sample_with_chromosomes("A", header_sorted_by_name)),
                    self.write_json("B_standard", sample_with_chromosomes("B", standard_order)))
                self.assertEqual(self.read_output_text(output_prefix), expected)
                self.assertEqual(list(self.read_output(output_prefix)[1]),
                                 ["on_chr1", "on_chr2", "on_chr10", "on_chrX", "on_chrY", "on_chrM"])
        self.assertEqual([name for name in os.listdir(self.temp_dir) if ".tmp_" in name], [])


class LociThatExpansionHunterSkippedTests(EndToEndTestCase):

    def test_catalog_does_not_add_them(self):
        with open(os.path.join(self.fixture_dir, "variant_catalog.json")) as f:
            catalog = json.load(f)
        # The reads are 150 bp long, and chr1 is 5,545 bp
        for locus_id, region in (
                ("TOO_WIDE", "chr1:2000-2301"), ("NEAR_END", "chr1:5000-5030"), ("NO_CONTIG", "chr9:2000-2030")):
            catalog.append({"LocusId": locus_id, "LocusStructure": "(CAG)*", "ReferenceRegion": region,
                            "VariantType": "Repeat"})
        catalog_path = os.path.join(self.work_dir, "catalog.json")
        with open(catalog_path, "w") as f:
            json.dump(catalog, f)
        for mode in "seeking", "optimized-streaming":
            with self.subTest(mode=mode):
                tables = []
                for name, options in ("complete", []), ("without_hom_ref", ["--skip-hom-ref"]):
                    prefix = self.run_eh(name, ["--analysis-mode", mode] + options, catalog=catalog_path)
                    run("-o", prefix, "--catalog", catalog_path, prefix + ".json")
                    with gzip.open(prefix + ".tsv.gz", "rt") as f:
                        tables.append(f.read())
                with open(prefix + ".json") as f:
                    data = json.load(f)
                self.assertEqual(data["RunInfo"]["ReadLength"], 150)
                # the only locus left with variants has no reads, so its own ReadLength doesn't tell
                self.assertEqual({locus_id: locus.get("ReadLength") for locus_id, locus in data["LocusResults"].items()},
                                 {"CHR3_GAA": 0, "NEAR_END": None, "NO_CONTIG": None, "TOO_WIDE": None})
                self.assertEqual(tables[1], tables[0])

    def test_catalog_adds_only_loci_within_the_width_limit(self):
        # chr3 has no reads, so its loci have no genotype whether or not they are too wide for the 150 bp reads
        catalog = [{"LocusId": f"WIDTH_{width}", "LocusStructure": "(CAG)*", "VariantType": "Repeat",
                    "ReferenceRegion": f"chr3:1500-{1500 + width}"} for width in (30, 240, 301)]
        catalog_path = os.path.join(self.work_dir, "catalog.json")
        with open(catalog_path, "w") as f:
            json.dump(catalog, f)
        for options, expected_widths in (
                ([], [30, 240]), (["--max-locus-width-in-read-lengths", "1.5"], [30]),
                (["--max-locus-width-in-read-lengths=0"], [30, 240, 301])):
            with self.subTest(options=options):
                prefix = self.run_eh("out", ["--analysis-mode", "optimized-streaming", "--skip-missing-genotypes"]
                                     + options, catalog=catalog_path)
                self.assertEqual(self.locus_results(prefix), {})
                run("-o", prefix, "--catalog", catalog_path, prefix + ".json")
                with gzip.open(prefix + ".tsv.gz", "rt") as f:
                    self.assertEqual([line.split("\t")[0] for line in f][1:],
                                     [f"WIDTH_{width}" for width in expected_widths])


if __name__ == "__main__":
    unittest.main()
