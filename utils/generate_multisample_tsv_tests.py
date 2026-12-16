import contextlib
import gzip
import io
import json
import os
import tempfile
import unittest
from unittest import mock

import expansion_hunter_json_streaming_utils as streaming_utils
import generate_multisample_tsv as m


def repeat_record(variant_id, region, motif, genotype=None, motif_composition=None, consensus_sequences=None):
    record = {"VariantId": variant_id, "VariantType": "Repeat", "ReferenceRegion": region, "RepeatUnit": motif}
    if genotype is not None:
        record["Genotype"] = genotype
    if motif_composition is not None:
        record["MotifComposition"] = motif_composition
    if consensus_sequences is not None:
        record["ConsensusSequences"] = consensus_sequences
    return record


def expansion_hunter_json(sample_id, sex, loci):
    """Returns a JSON laid out like the optimized-streaming output of older ExpansionHunter versions, with RunInfo
    after the loci. loci: list of (locus_id, [variant records])."""
    return {
        "SampleParameters": {"SampleId": sample_id, "Sex": sex},
        "LocusResults": {
            locus_id: {"LocusId": locus_id, "Variants": {record["VariantId"]: record for record in records}}
            for locus_id, records in loci
        },
        "RunInfo": {"AnalysisMode": "optimized-streaming"},
    }


def counts(count, reads):
    return {"count": count, "reads": reads}


def in_older_seeking_mode_layout(data):
    """Returns the JSON the way older ExpansionHunter versions' seeking mode wrote it, with AnalysisMode set to seeking
    and the top-level keys sorted (nlohmann::json sorts them): LocusResults (sorted by LocusId), then RunInfo, then
    SampleParameters."""
    return {
        "LocusResults": dict(sorted(data["LocusResults"].items())),
        "RunInfo": {**data["RunInfo"], "AnalysisMode": "seeking"},
        "SampleParameters": data["SampleParameters"],
    }


def in_current_layout(data, analysis_mode="optimized-streaming"):
    """Returns the JSON the way ExpansionHunter now writes it in every mode: SampleParameters, RunInfo (with
    AnalysisMode set to analysis_mode), LocusResults (sorted by LocusId unless in optimized-streaming mode), then
    RunStats."""
    locus_results = data["LocusResults"]
    if analysis_mode != "optimized-streaming":
        locus_results = dict(sorted(locus_results.items()))
    return {
        "SampleParameters": data["SampleParameters"],
        "RunInfo": {**data["RunInfo"], "AnalysisMode": analysis_mode},
        "LocusResults": locus_results,
        "RunStats": {"Started": "2026-11-03 18:00:00", "PeakRssMemoryMb": 100.0},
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
# Only the second repeat record has MotifComposition, as in ExpansionHunter's sparse motif composition modes.
SAMPLE_WITH_MOTIF_COMPOSITION_ONLY_IN_SECOND_RECORD = expansion_hunter_json("A", "Female", [
    ("first", [repeat_record("first", "chr1:100-130", "A", "30/30")]),
    ("second", [repeat_record("second", "chr1:200-230", "CA", "15/15",
                              {"Motifs": {"1:CA": counts(15, 2)}, "MotifPairs": {}})]),
])


class FakeGcsBlob:
    """Stands in for a google.cloud.storage Blob by serving a local file."""

    def __init__(self, local_path):
        self.local_path = local_path
        self.size = os.path.getsize(local_path)

    def open(self, mode, chunk_size):
        assert mode == "rb" and chunk_size == streaming_utils.GCS_READ_CHUNK_BYTES
        return open(self.local_path, "rb")


def serve_local_files_as_gcs_blobs(local_path_by_gcs_path):
    """Returns a patch that makes the script read these gs:// paths from the local files they map to."""
    return mock.patch.object(streaming_utils, "get_gcs_blob", lambda path: FakeGcsBlob(local_path_by_gcs_path[path])
                             if path in local_path_by_gcs_path else None)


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

    def run_main_and_capture_output(self, output_name, *args):
        """Runs main and returns (output prefix, what it printed)."""
        output_prefix = os.path.join(self.temp_dir, output_name)
        with contextlib.redirect_stdout(io.StringIO()) as stdout:
            m.main(["-o", output_prefix] + [str(arg) for arg in args])
        return output_prefix, stdout.getvalue()

    def run_main(self, output_name, *args):
        return self.run_main_and_capture_output(output_name, *args)[0]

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
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)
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

    def test_the_locus_allele_count_decides_which_calls_are_hemizygous(self):
        # In a male sample, PAR is a chrX locus in a pseudoautosomal region, which ExpansionHunter genotypes with two
        # alleles (AlleleCount 2), and NON_PAR is a chrX locus it genotypes with one
        sample = expansion_hunter_json("A", "Male", [
            ("PAR", [repeat_record("PAR", "chrX:100-130", "GCC", "8/10")]),
            ("NON_PAR", [repeat_record("NON_PAR", "chrX:5000000-5000030", "GCC", "8")]),
        ])
        sample["LocusResults"]["PAR"]["AlleleCount"] = 2
        sample["LocusResults"]["NON_PAR"]["AlleleCount"] = 1
        output_prefix, printed = self.run_main_and_capture_output("out", self.write_json("A", sample))
        _, rows = self.read_output(output_prefix)
        self.assertEqual(rows["PAR"]["HemizygousAlleleHistogram"], "")
        self.assertEqual(rows["PAR"]["BiallelicHistogram"], "8/10:1")
        self.assertEqual(rows["NON_PAR"]["HemizygousAlleleHistogram"], "8x:1")
        self.assertNotIn("doesn't match the sample's sex", printed)

        # Without AlleleCount, a male's two-allele chrX call is counted as not matching the sample's sex
        del sample["LocusResults"]["PAR"]["AlleleCount"]
        _, printed = self.run_main_and_capture_output("without_allele_count", self.write_json("A", sample))
        self.assertIn("WARNING: 1 genotype with an allele count that doesn't match the sample's sex", printed)

    def test_motif_composition_counts_samples_by_sequence_and_renumbers_motifs(self):
        output_prefix = self.run_main("out", self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B))
        header, rows = self.read_output(output_prefix)
        self.assertNotIn(m.MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN, header)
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
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS
                         + [m.MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN, m.ALLELE_SEQUENCES_COLUMN])
        # CAG: 30 in A, 10 in B, 50 in C; CAA: 2 in A, 40 in B
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAG:3,2:CAA:2")
        self.assertEqual(rows["L1"]["MotifOccurrenceDistributions"], "1:CAG:10x:1,30x:1,50x:1|2:CAA:2x:1,40x:1")
        self.assertEqual(rows["L2"]["MotifOccurrenceDistributions"], "1:GCC:8x:1,17x:1")
        self.assertEqual(rows["M_CAG"]["MotifOccurrenceDistributions"], "")
        self.assertIn(f"(with motif composition, {m.MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN}, AlleleSequences columns)",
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
        self.assertEqual(self.read_output(output_prefix)[0], m.BASE_COLUMNS)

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
            f.write(text.replace("\t1:CAA:1,2:CAG:1\t[2][1]:1,[2][2]:1", "\t1:CAG:30:5,2:CAA:2:2\t[1][1]:25:5,[1][2]:2:2"))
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
        self.assertEqual(header[-1], m.ALLELE_SEQUENCES_COLUMN)
        # B's homozygous 12/12 call has one consensus sequence, which counts twice
        self.assertEqual(rows["L1"]["AlleleSequences"], f"{'CAG' * 11 + 'CAA'}:3,{'CAG' * 10}:1")
        self.assertEqual(rows["L2"]["AlleleSequences"], f"{'GCC' * 8}:2,{'GCC' * 9}:1")

    def test_homozygous_call_with_its_consensus_repeated_for_each_allele_counts_the_same(self):
        # ExpansionHunter now writes a homozygous call's consensus once per allele; older versions wrote it once
        consensus = "CAG" * 11 + "CAA"
        old_summary = m.RepeatSummary("CAG", "chr1:100-130", track_outlier_sample_ids=False)
        new_summary = m.RepeatSummary("CAG", "chr1:100-130", track_outlier_sample_ids=False)
        self.assertTrue(m.add_consensus_sequences(old_summary, [12, 12], [consensus]))
        self.assertTrue(m.add_consensus_sequences(new_summary, [12, 12], [consensus, consensus]))
        self.assertEqual(new_summary.allele_sequence_counts, old_summary.allele_sequence_counts)
        self.assertFalse(m.add_consensus_sequences(new_summary, [12, 13], [consensus]))

    def test_homozygous_call_with_two_different_consensus_sequences_counts_both(self):
        # Same-length sequence-heterozygous diploid call (e.g. from fast-path haplotype splitting):
        # Genotype is 12/12 while the two haplotypes differ in sequence.
        seq_a = "CAG" * 12
        seq_b = "CAG" * 11 + "CAA"
        summary = m.RepeatSummary("CAG", "chr1:100-130", track_outlier_sample_ids=False)
        self.assertTrue(m.add_consensus_sequences(summary, [12, 12], [seq_a, seq_b]))
        self.assertEqual(summary.allele_sequence_counts, {seq_a: 1, seq_b: 1})

        # End-to-end JSON merge preserves both haplotype sequences alongside another sample
        sample_split = {
            "SampleParameters": {"SampleId": "S_SPLIT", "Sex": "Female"},
            "LocusResults": {
                "L1": {
                    "LocusId": "L1",
                    "Variants": {
                        "L1": repeat_record(
                            "L1", "chr1:100-130", "CAG", genotype="12/12",
                            consensus_sequences=[seq_a, seq_b]),
                    },
                },
            },
        }
        sample_hom = {
            "SampleParameters": {"SampleId": "S_HOM", "Sex": "Female"},
            "LocusResults": {
                "L1": {
                    "LocusId": "L1",
                    "Variants": {
                        "L1": repeat_record(
                            "L1", "chr1:100-130", "CAG", genotype="12/12",
                            consensus_sequences=[seq_a, seq_a]),
                    },
                },
            },
        }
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
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAA:1,2:CAG:1")
        output_prefix, printed = self.run_main_and_capture_output("out2", "--skip-motif-composition-columns", *inputs)
        self.assertNotIn("Motif composition is missing", printed)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS)
        self.assertEqual(rows["L1"]["AllAlleleHistogram"], "10x:3,12x:1")

    def test_a_late_motif_composition_rerun_prints_the_mismatch_warning_once(self):
        # The sample's RunInfo has no CommandLine, so the first merge runs without the motif composition columns
        # and finds the late record, and the merge is rerun with them.
        inputs = [self.write_json("A", SAMPLE_WITH_MOTIF_COMPOSITION_ONLY_IN_SECOND_RECORD),
                  self.write_json("D", SAMPLE_WITHOUT_EXTRA_FIELDS)]
        with mock.patch.object(m, "MOTIF_COMPOSITION_CHECK_RECORDS", 1):
            output_prefix, printed = self.run_main_and_capture_output("out", *inputs)
        self.assertIn("merging again with the motif composition columns", printed)
        self.assertEqual(printed.count("WARNING: Motif composition is missing from 1 input"), 1)
        header, _ = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)

    def test_tsv_input_without_motif_composition_columns_gets_a_warning(self):
        batch = self.run_main("batch", "--skip-motif-composition-columns", self.write_json("A", SAMPLE_A))
        output_prefix, printed = self.run_main_and_capture_output("out", batch + ".tsv.gz",
                                                                  self.write_json("B", SAMPLE_B))
        self.assertIn("WARNING: Motif composition is missing from 1 input (e.g. " + batch + ".tsv.gz)", printed)
        _, rows = self.read_output(output_prefix)
        self.assertEqual(rows["L1"]["SampleCount"], "2")
        # Only B's motif composition is counted
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAA:1,2:CAG:1")

    def test_motif_composition_found_only_late_in_a_file_reruns_the_merge_with_its_columns(self):
        # The sample's RunInfo has no CommandLine, so only the full read finds its motif composition
        with mock.patch.object(m, "MOTIF_COMPOSITION_CHECK_RECORDS", 1):
            output_prefix, printed = self.run_main_and_capture_output(
                "out", self.write_json("A", SAMPLE_WITH_MOTIF_COMPOSITION_ONLY_IN_SECOND_RECORD))
        self.assertIn("merging again", printed)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(rows["second"]["MotifComposition"], "1:CA:1")
        self.assertEqual(rows["first"]["MotifComposition"], "")

    def test_command_line_of_a_sparse_motif_composition_mode_avoids_rerunning_the_merge(self):
        sample = with_sample_id(SAMPLE_WITH_MOTIF_COMPOSITION_ONLY_IN_SECOND_RECORD, "A")
        sample["RunInfo"]["CommandLine"] = "ExpansionHunter --output-motif-composition loci-with-known-motifs"
        with mock.patch.object(m, "MOTIF_COMPOSITION_CHECK_RECORDS", 1):
            output_prefix, printed = self.run_main_and_capture_output("out", self.write_json("A", sample))
        self.assertNotIn("merging again", printed)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(rows["second"]["MotifComposition"], "1:CA:1")

    def test_any_json_command_line_read_with_its_header_avoids_rerunning_the_merge(self):
        # The smaller JSON was run without motif composition; the larger one's command line says it has it
        sample_with_motif_composition = in_current_layout(
            with_sample_id(SAMPLE_WITH_MOTIF_COMPOSITION_ONLY_IN_SECOND_RECORD, "A"))
        sample_with_motif_composition["RunInfo"]["CommandLine"] = (
            "ExpansionHunter --output-motif-composition loci-with-known-motifs")
        sample_without_motif_composition = in_current_layout(expansion_hunter_json("B", "Female", [
            ("first", [repeat_record("first", "chr1:100-130", "A", "30/30")])]))
        sample_without_motif_composition["RunInfo"]["CommandLine"] = "ExpansionHunter"
        inputs = [self.write_json("A", sample_with_motif_composition),
                  self.write_json("B", sample_without_motif_composition)]
        self.assertLess(os.path.getsize(inputs[1]), os.path.getsize(inputs[0]))
        with mock.patch.object(m, "MOTIF_COMPOSITION_CHECK_RECORDS", 1):
            output_prefix, printed = self.run_main_and_capture_output("out", *inputs)
        self.assertNotIn("merging again", printed)
        header, _ = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)

    def test_command_line_decides_whether_a_json_has_motif_composition(self):
        # In loci-with-non-ref-motifs mode, a sample without non-reference motifs has no MotifComposition record
        sample_without_records = with_sample_id(SAMPLE_WITHOUT_EXTRA_FIELDS, "D")
        sample_without_records["RunInfo"]["CommandLine"] = "ExpansionHunter --output-motif-composition loci-with-non-ref-motifs"
        header, rows = self.read_output(
            self.run_main("out", self.write_json("A", SAMPLE_A), self.write_json("D", sample_without_records)))
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAA:1,2:CAG:1")

        sample_run_without_motif_composition = with_sample_id(SAMPLE_WITHOUT_EXTRA_FIELDS, "E")
        sample_run_without_motif_composition["RunInfo"]["CommandLine"] = "ExpansionHunter --analysis-mode seeking"
        output_prefix, printed = self.run_main_and_capture_output(
            "out2", self.write_json("D", sample_without_records),
            self.write_json("E", sample_run_without_motif_composition))
        self.assertIn("WARNING: Motif composition is missing from 1 input (e.g. "
                      + os.path.join(self.temp_dir, "E.json.gz") + ") but present in 1 other input (e.g. "
                      + os.path.join(self.temp_dir, "D.json.gz") + ")", printed)
        header, _ = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)

    def test_motif_composition_records_count_even_if_the_command_line_abbreviates_the_option(self):
        # A has motif composition only through its records, D only through its command line; if A's records didn't
        # count, the two would differ and main would warn.
        sample_with_abbreviated_option = with_sample_id(SAMPLE_A, "A")
        sample_with_abbreviated_option["RunInfo"]["CommandLine"] = "ExpansionHunter --output-motif-comp all-loci"
        sample_without_records = with_sample_id(SAMPLE_WITHOUT_EXTRA_FIELDS, "D")
        sample_without_records["RunInfo"]["CommandLine"] = "ExpansionHunter --output-motif-composition loci-with-non-ref-motifs"
        output_prefix, printed = self.run_main_and_capture_output(
            "out", self.write_json("A", sample_with_abbreviated_option), self.write_json("D", sample_without_records))
        self.assertNotIn("Motif composition is missing", printed)
        header, _ = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)

    def test_a_command_line_of_hundreds_of_kilobytes_is_still_read(self):
        long_command_line = ("ExpansionHunter --output-motif-composition loci-with-non-ref-motifs --locus "
                             + ",".join(f"chr1-{index}-{index + 30}-CAG" for index in range(20_000)))
        self.assertGreater(len(long_command_line), 300_000)
        sample_with_records = with_sample_id(SAMPLE_A, "A")
        sample_with_records["RunInfo"]["CommandLine"] = long_command_line
        # In seeking-mode layout, SampleParameters comes after RunInfo
        seeking_sample_without_records = in_older_seeking_mode_layout(with_sample_id(SAMPLE_WITHOUT_EXTRA_FIELDS, "D"))
        seeking_sample_without_records["RunInfo"]["CommandLine"] = long_command_line
        output_prefix, printed = self.run_main_and_capture_output(
            "out", self.write_json("A", sample_with_records), self.write_json("D", seeking_sample_without_records))
        # D has no MotifComposition record, so only its command line says it has motif composition
        self.assertNotIn("Motif composition is missing", printed)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CAA:1,2:CAG:1")

    def test_run_info_keeping_reader_finds_a_key_split_between_reads(self):
        json_bytes = json.dumps({"LocusResults": {"L": {}}, "RunInfo": {"CommandLine": "x" * 1000}}).encode()
        reader = streaming_utils.RunInfoKeepingReader(io.BytesIO(json_bytes))
        while reader.read(3):
            pass
        self.assertEqual(streaming_utils.parse_records_from_run_info_on(reader.tail),
                         {"RunInfo": {"CommandLine": "x" * 1000}})
        with mock.patch.object(streaming_utils, "MAX_RUN_INFO_BYTES", 100):
            reader = streaming_utils.RunInfoKeepingReader(io.BytesIO(json_bytes))
            while reader.read(3):
                pass
        self.assertEqual(streaming_utils.parse_records_from_run_info_on(reader.tail), {})

    def test_consensus_sequence_columns_accept_an_input_without_any_called_repeat(self):
        uncalled = expansion_hunter_json("U", "Female", [("L1", [repeat_record("L1", "chr1:100-130", "CAG")])])
        _, rows = self.read_output(self.run_main(
            "out", "--add-consensus-sequence-column", "--skip-motif-composition-columns",
            self.write_json("A", SAMPLE_A), self.write_json("U", uncalled)))
        self.assertEqual(rows["L1"]["SampleCount"], "2")
        self.assertEqual(rows["L1"]["AlleleSequences"], f"{'CAG' * 10}:1,{'CAG' * 11 + 'CAA'}:1")

    def test_no_motif_composition_columns_when_no_input_has_them(self):
        header, _ = self.read_output(self.run_main("out", self.write_json("D", SAMPLE_WITHOUT_EXTRA_FIELDS)))
        self.assertEqual(header, m.BASE_COLUMNS)

    def test_outlier_columns(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        header, rows = self.read_output(self.run_main("out", *inputs))
        self.assertFalse(set(m.OUTLIER_COLUMNS) & set(header))
        header, rows = self.read_output(
            self.run_main("out", "--add-outlier-sample-id-columns", "--n-outlier-sample-ids", "2", *inputs))
        self.assertTrue(set(m.OUTLIER_COLUMNS) <= set(header))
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

    def test_threads_give_the_same_output(self):
        inputs = [self.write_json(name, data) for name, data in [("A", SAMPLE_A), ("B", SAMPLE_B), ("C", SAMPLE_C)]]
        options = ["--add-outlier-sample-id-columns", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        single = self.run_main("single", *options, *inputs)
        threaded = self.run_main("threaded", "--threads", "2", *options, *inputs)
        self.assertEqual(self.read_output_text(single), self.read_output_text(threaded))
        self.assertEqual([name for name in os.listdir(self.temp_dir) if ".tmp_" in name], [])

    def test_older_seeking_mode_layout_gives_the_same_output(self):
        options = ["--add-outlier-sample-id-columns", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        optimized_streaming = self.run_main(
            "optimized_streaming", *options, self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B))
        # sorted by LocusId, L2 (chrX) comes before M (chr2)
        seeking = self.run_main(
            "seeking", *options, self.write_json("A_seeking", in_older_seeking_mode_layout(SAMPLE_A)),
            self.write_json("B_seeking", in_older_seeking_mode_layout(SAMPLE_B), compress=False))
        self.assertEqual(self.read_output_text(optimized_streaming), self.read_output_text(seeking))

    def test_current_layout_gives_the_same_output_as_older_layouts(self):
        options = ["--add-outlier-sample-id-columns", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        older = self.run_main("older", *options, self.write_json("A", SAMPLE_A),
                              self.write_json("B", in_older_seeking_mode_layout(SAMPLE_B)))
        # In seeking mode, sorted by LocusId, L2 (chrX) comes before M (chr2), so only RunInfo.AnalysisMode tells
        # that B's loci have to be sorted.
        current = self.run_main(
            "current", *options, self.write_json("A_current", in_current_layout(SAMPLE_A)),
            self.write_json("B_current", in_current_layout(SAMPLE_B, "seeking"), compress=False))
        self.assertEqual(self.read_output_text(older), self.read_output_text(current))

    def test_current_layout_command_line_is_read_before_the_merge_without_keeping_the_tail(self):
        sample = with_sample_id(SAMPLE_WITH_MOTIF_COMPOSITION_ONLY_IN_SECOND_RECORD, "A")
        sample["RunInfo"]["CommandLine"] = "ExpansionHunter --output-motif-composition loci-with-known-motifs"
        # The shared module reads the header, streams the records and reads a JSON's tail
        with mock.patch.object(m, "MOTIF_COMPOSITION_CHECK_RECORDS", 1), \
                mock.patch.object(streaming_utils, "RunInfoKeepingReader") as run_info_keeping_reader:
            output_prefix, printed = self.run_main_and_capture_output(
                "out", self.write_json("A", in_current_layout(sample)))
        run_info_keeping_reader.assert_not_called()
        self.assertNotIn("merging again", printed)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(rows["second"]["MotifComposition"], "1:CA:1")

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
                with self.subTest(description=description, threads=threads), \
                        mock.patch.object(streaming_utils, "get_max_inputs_per_merge", lambda: 2):
                    output_prefix, printed = self.run_main_and_capture_output(
                        "out", "--threads", threads, "--samples-to-exclude", samples_to_exclude, "--loci-to-exclude",
                        loci_to_exclude, *inputs)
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
        inputs = [self.write_json("A", SAMPLE_A), self.write_json("B_seeking", in_older_seeking_mode_layout(SAMPLE_B)),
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

    def test_loci_with_several_repeats_do_not_count_as_missing_consensus_sequences(self):
        # ExpansionHunter writes no ConsensusSequences at a locus with several repeats, such as M
        inputs = [self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B)]
        _, printed = self.run_main_and_capture_output(
            "out", "-L", "M", "--add-consensus-sequence-column", "--skip-motif-composition-columns", *inputs)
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
                m.parse_args(argv)

    def test_samples_cannot_be_left_out_of_tsv_inputs(self):
        tsv_input = self.run_main("batch", self.write_json("A", SAMPLE_A)) + ".tsv.gz"
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()) as stderr:
            self.run_main("out", "--samples-to-exclude", self.write_text_file("samples.txt", "A\n"), tsv_input,
                          self.write_json("B", SAMPLE_B))
        self.assertIn("--samples-to-exclude can only leave out JSON inputs", stderr.getvalue())

    def test_many_inputs_are_merged_in_rounds_that_stay_under_the_open_file_limit(self):
        inputs = [self.write_json(f"S{index}", with_sample_id(data, f"S{index}"))
                  for index, data in enumerate([SAMPLE_A, SAMPLE_B, SAMPLE_C, SAMPLE_A, SAMPLE_B])]
        options = ["--add-outlier-sample-id-columns", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        direct = self.run_main("direct", *options, *inputs)
        with mock.patch.object(streaming_utils, "get_max_inputs_per_merge", lambda: 2):
            in_rounds = self.run_main("in_rounds", *options, *inputs)
            in_rounds_threaded = self.run_main("in_rounds_threaded", "--threads", "2", *options, *inputs)
        self.assertEqual(self.read_output_text(direct), self.read_output_text(in_rounds))
        self.assertEqual(self.read_output_text(direct), self.read_output_text(in_rounds_threaded))

    def test_n_writes_the_first_rows_of_the_full_output(self):
        # Five inputs make three shards with --threads 2 and at most two inputs per merge, so the shards' TSVs are
        # merged in a round first.
        inputs = [self.write_json(f"S{index}", with_sample_id(data, f"S{index}"))
                  for index, data in enumerate([SAMPLE_A, SAMPLE_B, SAMPLE_C, SAMPLE_A])]
        inputs.append(self.write_json("D_seeking", in_older_seeking_mode_layout(SAMPLE_WITHOUT_EXTRA_FIELDS)))
        options = ["--add-outlier-sample-id-columns", "--skip-motif-composition-columns"]
        full_lines = self.read_output_text(self.run_main("full", *options, *inputs)).splitlines()
        self.assertEqual(len(full_lines), 5)
        for n in (1, 3):
            with self.subTest(n=n):
                first_lines = self.read_output_text(self.run_main(f"first_{n}", "-n", n, *options, *inputs))
                self.assertEqual(first_lines.splitlines(), full_lines[:n + 1])
                with mock.patch.object(streaming_utils, "get_max_inputs_per_merge", lambda: 2):
                    first_lines_in_rounds = self.read_output_text(
                        self.run_main(f"first_{n}_in_rounds", "-n", n, "--threads", "2", *options, *inputs))
                self.assertEqual(first_lines_in_rounds.splitlines(), full_lines[:n + 1])

    def test_n_limits_the_motif_composition_check_before_the_merge(self):
        inputs = [self.write_json("A", SAMPLE_A), self.write_json("B", SAMPLE_B)]
        with mock.patch.object(m, "json_has_motif_composition_in_first_records", return_value=False) as check:
            self.run_main("first_rows", "-n", "2", "--skip-motif-composition-columns", *inputs)
            check.assert_not_called()
            self.run_main("first_rows_with_motifs", "-n", "2", *inputs)
        self.assertEqual([call.args[1] for call in check.call_args_list], [2, 2])

    def test_older_seeking_json_command_line_is_read_with_its_header_so_n_merges_once(self):
        # Reading the header of such a JSON means reading up to SampleParameters, its last record, past RunInfo
        inputs = []
        for sample_id in ("A", "B"):
            sample = in_older_seeking_mode_layout(
                with_sample_id(SAMPLE_WITH_MOTIF_COMPOSITION_ONLY_IN_SECOND_RECORD, sample_id))
            sample["RunInfo"]["CommandLine"] = "ExpansionHunter --output-motif-composition loci-with-non-ref-motifs"
            inputs.append(self.write_json(sample_id, sample))
        # SampleParameters and RunInfo are taken from the end of the file without parsing the loci
        with mock.patch.object(streaming_utils.ijson, "items") as parse_items:
            self.assertEqual(m.read_expansion_hunter_json_header(inputs[0]), (
                "A", "Female", True, "ExpansionHunter --output-motif-composition loci-with-non-ref-motifs"))
        parse_items.assert_not_called()
        # Illumina ExpansionHunter's output has no RunInfo, so its SampleParameters is found by parsing the loci
        illumina_layout_sample = in_older_seeking_mode_layout(with_sample_id(SAMPLE_A, "Illumina"))
        del illumina_layout_sample["RunInfo"]
        self.assertEqual(m.read_expansion_hunter_json_header(self.write_json("Illumina", illumina_layout_sample)),
                         ("Illumina", "Male", True, None))
        output_prefix, printed = self.run_main_and_capture_output("first_row", "-n", "1", *inputs)
        self.assertNotIn("merging again", printed)
        header, _ = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)

    def test_sample_without_sex_in_several_json_inputs_is_listed_once_in_the_missing_sex_warning(self):
        inputs = [self.write_json(name, with_sample_id(SAMPLE_WITHOUT_EXTRA_FIELDS, "U")) for name in ("U1", "U2")]
        for path in inputs:
            with gzip.open(path, "rt") as f:
                data = json.load(f)
            data["SampleParameters"]["Sex"] = ""
            with gzip.open(path, "wt") as f:
                json.dump(data, f)
        _, printed = self.run_main_and_capture_output("out", "--allow-overlapping-samples", *inputs)
        self.assertIn("WARNING: no Sex in SampleParameters for 1 sample (e.g. ", printed)

    def test_n_leaves_out_a_part_read_older_json_when_checking_for_motif_composition(self):
        # A has motif composition records; B has none, and only its command line, at the end of the file, says it was
        # run with --output-motif-composition. With -n 1 B is not read that far, so it must not count as lacking
        # motif composition.
        def three_loci(sample_id, motif_composition):
            return expansion_hunter_json(sample_id, "Female", [
                (f"L{index}", [repeat_record(f"L{index}", f"chr{index}:100-130", "CA", "15/15", motif_composition)])
                for index in (1, 2, 3)])
        sample_with_records = three_loci("A", {"Motifs": {"1:CA": counts(15, 2)}, "MotifPairs": {}})
        sample_without_records = three_loci("B", None)
        sample_without_records["RunInfo"]["CommandLine"] = "ExpansionHunter --output-motif-composition loci-with-non-ref-motifs"
        inputs = [self.write_json("A", sample_with_records), self.write_json("B", sample_without_records)]
        output_prefix, printed = self.run_main_and_capture_output("first_row", "-n", "1", *inputs)
        self.assertIn("WARNING: Motif composition couldn't be checked for 1 JSON input from older ExpansionHunter "
                      "versions", printed)
        self.assertIn("B.json.gz", printed)
        header, rows = self.read_output(output_prefix)
        self.assertEqual(header, m.BASE_COLUMNS + m.MOTIF_COMPOSITION_COLUMNS)
        self.assertEqual(list(rows), ["L1"])
        self.assertEqual(rows["L1"]["MotifComposition"], "1:CA:1")

    def test_gcs_inputs_give_the_same_output_as_local_ones(self):
        options = ["--add-outlier-sample-id-columns", "--add-consensus-sequence-column",
                   "--output-motif-occurrence-distributions"]
        batch_prefix = self.run_main("batch", *options, self.write_json("C", SAMPLE_C))
        local_inputs = [self.write_json("A", SAMPLE_A),
                        self.write_json("B_seeking", in_older_seeking_mode_layout(SAMPLE_B), compress=False),
                        batch_prefix + ".tsv.gz"]
        local_output = self.run_main("local", *options, *local_inputs)
        local_path_by_gcs_path = {f"gs://bucket/runs/{os.path.basename(path)}": path for path in local_inputs}
        gcs_inputs = [f"gs://bucket/runs/{os.path.basename(path)}" for path in local_inputs]
        with serve_local_files_as_gcs_blobs(local_path_by_gcs_path):
            gcs_output = self.run_main("gcs", *options, *gcs_inputs)
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                self.run_main("missing", "gs://bucket/runs/missing.json.gz")
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                m.parse_args(["-o", "gs://bucket/out", gcs_inputs[0]])
            self.assertEqual(m.parse_args([gcs_inputs[0]]).output_prefix, "A")
        self.assertEqual(self.read_output_text(local_output), self.read_output_text(gcs_output))

    def test_default_output_names_and_output_path_checks(self):
        sample_a = self.write_json("A", SAMPLE_A)
        self.assertEqual(m.parse_args([sample_a]).output_prefix, os.path.join(self.temp_dir, "A"))
        batch1 = self.run_main("batch1", sample_a, self.write_json("B", SAMPLE_B)) + ".tsv.gz"
        batch2 = self.run_main("batch2", self.write_json("C", SAMPLE_C)) + ".tsv.gz"
        # Without -o, a single TSV input's output would be the input itself
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            m.parse_args([batch1])
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            m.parse_args(["-o", os.path.join(self.temp_dir, "missing_folder", "out"), sample_a])
        # 2 samples in batch1, 1 in batch2 and 1 in D's JSON
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.temp_dir)
        with contextlib.redirect_stdout(io.StringIO()):
            m.main([batch1, batch2, self.write_json("D", SAMPLE_WITHOUT_EXTRA_FIELDS)])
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
        with contextlib.redirect_stdout(io.StringIO()):
            m.main(["--threads", "2", chr1_batch, chr2_batch])
        self.assertTrue(os.path.exists(os.path.join(self.temp_dir, "combined.2_samples.2_rows.tsv.gz")))

    def test_default_combined_name_never_overwrites_an_input(self):
        # No repeat has both samples, so the batch's largest SampleCount (1) undercounts its 2 samples, and adding a
        # third sample at a locus the batch has gives the batch's own name: 2 samples and 2 rows
        sample_a = expansion_hunter_json("A", "Female", [("L1", [repeat_record("L1", "chr1:100-130", "CAG", "10/10")])])
        sample_b = expansion_hunter_json("B", "Female", [("L2", [repeat_record("L2", "chr2:100-130", "CAG", "10/10")])])
        sample_c = expansion_hunter_json("C", "Female", [("L1", [repeat_record("L1", "chr1:100-130", "CAG", "11/11")])])
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.temp_dir)
        with contextlib.redirect_stdout(io.StringIO()):
            m.main([self.write_json("A", sample_a), self.write_json("B", sample_b)])
        batch_text = self.read_output_text("combined.2_samples.2_rows")
        with self.assertRaisesRegex(ValueError, "would overwrite an input"), contextlib.redirect_stdout(io.StringIO()):
            m.main(["combined.2_samples.2_rows.tsv.gz", self.write_json("C", sample_c)])
        self.assertEqual(self.read_output_text("combined.2_samples.2_rows"), batch_text)

    def test_gzip_reader_closes_the_file_it_decompresses(self):
        source = io.BytesIO(gzip.compress(b"text"))
        with streaming_utils.GzipFileThatClosesItsSource(source) as f:
            self.assertEqual(f.read(), b"text")
        self.assertTrue(source.closed)

    def test_failing_worker_raises_its_error_and_leaves_no_temporary_files(self):
        # "earliest" comes more than the reorder window after "far", which starts later on the same chromosome
        bad_sample = expansion_hunter_json("bad", "Female", [
            ("first", [repeat_record("first", "chr1:1000-1030", "CA", "5/5")]),
            ("far", [repeat_record("far", "chr1:900000-900050", "CA", "5/5")]),
            ("earliest", [repeat_record("earliest", "chr1:100-130", "CA", "6/6")]),
        ])
        with self.assertRaisesRegex(ValueError, "after repeats that start later"):
            self.run_main("out", "--threads", "2", "--skip-motif-composition-columns", self.write_json("bad", bad_sample),
                          self.write_json("A", SAMPLE_A))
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


class FormattingTests(unittest.TestCase):

    def test_format_count_with_noun(self):
        self.assertEqual(m.format_count_with_noun(1, "input"), "1 input")
        self.assertEqual(m.format_count_with_noun(2, "TSV file"), "2 TSV files")
        self.assertEqual(m.format_count_with_noun(0, "row"), "0 rows")
        self.assertEqual(m.format_count_with_noun(1024, "row"), "1,024 rows")

    def test_default_combined_output_prefix(self):
        def json_spec(path, sample_id):
            return m.InputSpec(path, "json", sample_id, "Female", False, None)
        # JSON inputs count their distinct SampleIds, even when no repeat has every sample
        self.assertEqual(m.get_default_combined_output_prefix(
            [json_spec("A.json.gz", "A"), json_spec("B.json.gz", "B")], 1, 2), "combined.2_samples.2_rows")
        # Per-chromosome runs of one sample (--allow-overlapping-samples)
        self.assertEqual(m.get_default_combined_output_prefix(
            [json_spec("A_chr1.json.gz", "A"), json_spec("A_chr2.json.gz", "A")], 1, 1), "combined.1_sample.1_row")
        # TSV inputs count as many samples as the most complete output row has; no thousands separators
        self.assertEqual(m.get_default_combined_output_prefix(
            [m.tsv_input_spec("batch1.tsv.gz"), m.tsv_input_spec("batch2.tsv.gz"), json_spec("A.json.gz", "A")], 56,
            1351341), "combined.56_samples.1351341_rows")

    def test_parse_genotype(self):
        self.assertEqual(m.parse_genotype("15/17"), [15, 17])
        self.assertEqual(m.parse_genotype("15"), [15])
        self.assertIsNone(m.parse_genotype(None))
        self.assertIsNone(m.parse_genotype("./."))

    def test_histogram_round_trip(self):
        self.assertEqual(m.format_histogram({16: 3, 15: 120}), "15x:120,16x:3")
        self.assertEqual(m.parse_histogram("15x:120,16x:3"), {15: 120, 16: 3})
        self.assertEqual(m.parse_histogram(""), {})

    def test_biallelic_histogram_round_trip(self):
        self.assertEqual(m.format_biallelic_histogram({(15, 16): 3, (15, 15): 58, (8, 30): 1}), "8/30:1,15/15:58,15/16:3")
        self.assertEqual(m.parse_biallelic_histogram("8/30:1,15/15:58,15/16:3"), {(8, 30): 1, (15, 15): 58, (15, 16): 3})
        self.assertEqual(m.parse_biallelic_histogram(""), {})

    def test_motif_composition_round_trip(self):
        motif_sample_counts = {"GCA": 20, "GCG": 23}
        pair_sample_counts = {("GCG", "GCG"): 23, ("GCG", "GCA"): 18}
        motif_ids = m.get_motif_ids(motif_sample_counts)
        self.assertEqual(motif_ids, {"GCG": 1, "GCA": 2})
        motifs_value, pairs_value = m.format_motif_composition(motif_sample_counts, pair_sample_counts, motif_ids)
        self.assertEqual(motifs_value, "1:GCG:23,2:GCA:20")
        self.assertEqual(pairs_value, "[1][1]:23,[1][2]:18")
        self.assertEqual(m.parse_motif_composition_columns(motifs_value, pairs_value, "batch.tsv.gz"),
                         (motif_sample_counts, pair_sample_counts))
        # ties go by motif sequence
        self.assertEqual(m.get_motif_ids({"AT": 5, "AC": 5}), {"AC": 1, "AT": 2})
        self.assertEqual(m.format_motif_composition({}, {}, {}), ("", ""))

    def test_motif_occurrence_distributions_round_trip(self):
        distributions = {"GCG": {235: 6, 10: 5, 11: 12}, "GCA": {1: 18, 2: 2}}
        value = m.format_motif_occurrence_distributions(distributions, {"GCG": 1, "GCA": 2})
        self.assertEqual(value, "1:GCG:10x:5,11x:12,235x:6|2:GCA:1x:18,2x:2")
        self.assertEqual(m.parse_motif_occurrence_distributions(value), distributions)
        self.assertEqual(m.parse_motif_occurrence_distributions(""), {})

    def test_allele_sequences_round_trip(self):
        value = m.format_allele_sequences({"TGCTGA": 56, "TGCTGC": 86})
        self.assertEqual(value, "TGCTGC:86,TGCTGA:56")
        self.assertEqual(m.parse_allele_sequences(value), {"TGCTGA": 56, "TGCTGC": 86})

    def test_outlier_walk_stops_at_common_allele_sizes(self):
        histogram = {10: 40, 30: 1, 31: 2}
        outlier_sample_ids = {10: ["s1", "s2"], 30: ["s3"], 31: ["s4"]}
        # 10x has 40 alleles but only 2 listed samples, so it is common in inputs that didn't list it
        self.assertEqual(m.get_outlier_sample_ids_string(outlier_sample_ids, histogram, 3), "31x:s4,30x:s3")

    def test_genomic_sort_key_orders_chromosomes_naturally(self):
        regions = ["chrX:1-2", "chr10:1-2", "chr2:5-6", "chr2:1-2", "chrM:1-2", "chrUn_x:1-2", "chrY:1-2"]
        ordered = sorted(regions, key=lambda region: m.get_genomic_sort_key("id", "id", region))
        self.assertEqual(ordered, ["chr2:1-2", "chr2:5-6", "chr10:1-2", "chrX:1-2", "chrY:1-2", "chrM:1-2",
                                   "chrUn_x:1-2"])


if __name__ == "__main__":
    unittest.main()
