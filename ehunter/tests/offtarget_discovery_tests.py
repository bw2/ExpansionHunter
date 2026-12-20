"""End-to-end tests for off-target region discovery ("DiscoverOfftargetRegions": true, --discover-offtarget-regions).

The fixture under ``ehunter/tests/data/offtarget_discovery_fixtures`` holds the RFC1 locus of a simulated sample with
a 1,800 bp AAGGG expansion, and the four regions where BWA placed the expansion's in-repeat read pairs. See its
README.md.

Run from the repo root with:  python3 ehunter/tests/offtarget_discovery_tests.py -v
"""

import glob
import json
import os
import shutil
import subprocess
import tempfile
import unittest

from resume_tests import find_binary


TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
FIXTURE_DIR = os.path.join(TESTS_DIR, "data", "offtarget_discovery_fixtures")
# A fixture with no in-repeat reads away from its loci
OFFTARGET_REGIONS_FIXTURE_DIR = os.path.join(TESTS_DIR, "data", "offtarget_regions_fixtures")
DISCOVERY_FIELDS = ("GenotypeWithOfftargetReads", "GenotypeConfidenceIntervalWithOfftargetReads",
                    "CountOfOfftargetReadPairs")
# The locus field and image suffix of the read visualizations of the genotype with off-target reads
READ_VIZ_FIELD = "CompressedReadVizWithOfftargetReads"
IMAGE_SUFFIX = ".with_offtarget_reads.svg"
# The fill of off-target reads in the images (kOfftargetReadColor)
OFFTARGET_READ_COLOR = "#9edae5"
READ_VIZ_DECODER = os.path.join(TESTS_DIR, "..", "..", "utils", "compressed_read_viz.js")
# The fixture's read pairs whose reads are both in-repeat reads, in the regions discovery finds
DISCOVERED_PAIR_COUNT = 75
# RFC1's AAGGG units in a 450 bp fragment
UNITS_IN_A_FRAGMENT = 90
# The simulated long allele: 1,800 bp of AAGGG
TRUE_LONG_ALLELE_UNITS = 360


def decode_read_viz(encoded):
    """Decodes a CompressedReadViz string with utils/compressed_read_viz.js.

    Args:
        encoded: the CompressedReadViz string.

    Returns:
        A list with, for each panel, a dict with the number of repeat units on its haplotype path ("RepeatUnits"),
        and its numbers of reads ("Reads") and of reads from off-target in-repeat read pairs ("OfftargetReads").

    Raises:
        unittest.SkipTest: if node isn't installed.
    """
    node = shutil.which("node")
    if node is None:
        raise unittest.SkipTest("node is needed to decode CompressedReadViz")
    script = """
const viz = require(process.argv[1]).decodeCompressedReadViz(process.argv[2]);
console.log(JSON.stringify(viz.panels.map(panel => ({
    RepeatUnits: panel.runs.filter(run => run.nodeId === 1).reduce((sum, run) => sum + run.count, 0),
    Reads: panel.reads.length,
    OfftargetReads: panel.reads.filter(read => read.isOfftarget).length,
}))));
"""
    result = subprocess.run([node, "-e", script, os.path.abspath(READ_VIZ_DECODER), encoded],
                            capture_output=True, text=True, check=True)
    return json.loads(result.stdout)


class OfftargetDiscoveryTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.binary = find_binary()

    def setUp(self):
        self.work_dir = tempfile.mkdtemp(prefix="eh_offtarget_discovery_test_")
        self.addCleanup(shutil.rmtree, self.work_dir, ignore_errors=True)

    def run_eh(self, name, extra_args, fixture_dir=FIXTURE_DIR, catalog=None):
        """Runs ExpansionHunter on a fixture, with its catalog unless `catalog` names another, and returns the output
        prefix."""
        prefix = os.path.join(self.work_dir, name)
        command = [
            self.binary,
            "--reads", os.path.join(fixture_dir, "reads.bam"),
            "--reference", os.path.join(fixture_dir, "reference.fa"),
            "--variant-catalog", catalog or os.path.join(fixture_dir, "variant_catalog.json"),
            "--output-prefix", prefix,
        ] + extra_args
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != 0:
            self.fail(f"{' '.join(command)}\nfailed with exit code {result.returncode}:\n{result.stderr}")
        return prefix

    def rfc1_locus(self, prefix):
        with open(prefix + ".json") as f:
            return json.load(f)["LocusResults"]["RFC1"]

    def rfc1_record(self, prefix):
        return self.rfc1_locus(prefix)["Variants"]["RFC1"]

    def outputs_without_discovery_fields(self, prefix):
        """Returns everything a run wrote that doesn't depend on the run itself, minus the discovery fields and the
        images with off-target reads."""
        with open(prefix + ".json") as f:
            locus_results = json.load(f)["LocusResults"]
        for locus in locus_results.values():
            locus.pop(READ_VIZ_FIELD, None)
            for variant in locus.get("Variants", {}).values():
                for field in DISCOVERY_FIELDS:
                    variant.pop(field, None)
        with open(prefix + ".vcf") as f:
            vcf = f.read()
        with open(prefix + "_realigned.bam", "rb") as f:
            bamlet = f.read()
        images = {}
        for path in glob.glob(prefix + ".*.svg"):
            if path.endswith(IMAGE_SUFFIX):
                continue
            with open(path) as f:
                images[os.path.basename(path)[len(os.path.basename(prefix)):]] = f.read()
        return locus_results, vcf, bamlet, images

    def write_catalog_with_plot_condition(self, condition):
        """Writes the fixture's catalog with `condition` as RFC1's only PlotReadVisualization condition, and returns
        its path."""
        with open(os.path.join(FIXTURE_DIR, "variant_catalog.json")) as f:
            catalog = json.load(f)
        catalog[0]["PlotReadVisualization"] = [condition]
        path = os.path.join(self.work_dir, "catalog_with_plot_condition.json")
        with open(path, "w") as f:
            json.dump(catalog, f)
        return path

    def write_catalog_with_two_repeats(self, plot_condition=None):
        """Writes a catalog that defines RFC1 as two repeats, the 2 bp poly-A before its repeat and the repeat, with
        discovery for the second and, if given, `plot_condition` as its only PlotReadVisualization condition, and
        returns its path."""
        locus = {
            "LocusId": "RFC1",
            "LocusStructure": "(A)*(AARRG)*",
            "ReferenceRegion": ["chr4_39344000:4422-4424", "chr4_39344000:4424-4479"],
            "VariantId": ["RFC1_PolyA", "RFC1"],
            "VariantType": ["Repeat", "Repeat"],
            "DiscoverOfftargetRegions": [False, True],
        }
        if plot_condition:
            locus["PlotReadVisualization"] = [plot_condition]
        path = os.path.join(self.work_dir, "catalog_with_two_repeats.json")
        with open(path, "w") as f:
            json.dump([locus], f)
        return path

    def test_turning_discovery_on_only_adds_its_fields(self):
        common_args = ["--plot-all", "--enable-bamlet-output"]
        for mode_args in (["--analysis-mode", "seeking"],
                          ["--analysis-mode", "optimized-streaming"],
                          ["--analysis-mode", "optimized-streaming", "--genotyping-approach", "only-full"]):
            with self.subTest(mode_args=mode_args):
                name = "_".join(mode_args[1::2])
                with_discovery = self.run_eh(f"{name}_on", mode_args + common_args)
                without_discovery = self.run_eh(
                    f"{name}_off", mode_args + common_args + ["--disable-offtarget-discovery"])
                self.assertEqual(self.rfc1_record(with_discovery)["CountOfOfftargetReadPairs"], DISCOVERED_PAIR_COUNT)
                for field in DISCOVERY_FIELDS:
                    self.assertNotIn(field, self.rfc1_record(without_discovery))
                self.assertIn(READ_VIZ_FIELD, self.rfc1_locus(with_discovery))
                self.assertNotIn(READ_VIZ_FIELD, self.rfc1_locus(without_discovery))
                self.assertTrue(os.path.exists(with_discovery + ".RFC1" + IMAGE_SUFFIX))
                self.assertFalse(glob.glob(without_discovery + "*" + IMAGE_SUFFIX))
                outputs = self.outputs_without_discovery_fields(with_discovery)
                _, _, bamlet, images = outputs
                self.assertTrue(bamlet)
                self.assertTrue(images)
                self.assertEqual(outputs, self.outputs_without_discovery_fields(without_discovery))

    def test_second_genotype_goes_past_the_fragment_length(self):
        for mode in ("seeking", "optimized-streaming"):
            with self.subTest(analysis_mode=mode):
                record = self.rfc1_record(self.run_eh(mode, ["--analysis-mode", mode]))
                regular_long_allele = int(record["Genotype"].split("/")[1])
                long_allele_with_offtarget_reads = int(record["GenotypeWithOfftargetReads"].split("/")[1])
                self.assertLess(regular_long_allele, UNITS_IN_A_FRAGMENT)
                self.assertGreater(long_allele_with_offtarget_reads, 2 * UNITS_IN_A_FRAGMENT)
                self.assertLess(abs(long_allele_with_offtarget_reads - TRUE_LONG_ALLELE_UNITS),
                                abs(regular_long_allele - TRUE_LONG_ALLELE_UNITS))
                self.assertEqual(record["CountOfOfftargetReadPairs"], DISCOVERED_PAIR_COUNT)

    def test_genotype_with_offtarget_reads_gets_its_own_read_visualizations(self):
        for mode in ("seeking", "optimized-streaming"):
            with self.subTest(analysis_mode=mode):
                prefix = self.run_eh(mode, ["--analysis-mode", mode, "--plot-all"])
                locus = self.rfc1_locus(prefix)
                self.assertNotEqual(locus[READ_VIZ_FIELD], locus["CompressedReadViz"])
                with open(prefix + ".RFC1.svg") as f:
                    self.assertNotIn(OFFTARGET_READ_COLOR, f.read())
                with open(prefix + ".RFC1" + IMAGE_SUFFIX) as f:
                    self.assertIn(OFFTARGET_READ_COLOR, f.read())

    def test_read_visualization_with_offtarget_reads_draws_them_on_the_long_allele(self):
        locus = self.rfc1_locus(self.run_eh("seeking", ["--analysis-mode", "seeking"]))
        record = locus["Variants"]["RFC1"]
        regular_panels = decode_read_viz(locus["CompressedReadViz"])
        panels = decode_read_viz(locus[READ_VIZ_FIELD])
        self.assertEqual(sum(panel["OfftargetReads"] for panel in regular_panels), 0)
        # Both reads of every off-target pair are drawn, all on the haplotype of the long allele
        self.assertEqual([panel["RepeatUnits"] for panel in panels],
                         [int(size) for size in record["GenotypeWithOfftargetReads"].split("/")])
        self.assertEqual([panel["OfftargetReads"] for panel in panels], [0, 2 * DISCOVERED_PAIR_COUNT])
        # The reads at the locus are the same in both
        self.assertEqual(sum(panel["Reads"] - panel["OfftargetReads"] for panel in panels),
                         sum(panel["Reads"] for panel in regular_panels))

    def test_plot_conditions_hold_for_either_genotype(self):
        # The regular long allele is shorter than a fragment, and the one with off-target reads over twice as long
        for condition, expected_images in (
                ({"If": "LongAllele", "Is": ">=", "Threshold": 2 * UNITS_IN_A_FRAGMENT}, [IMAGE_SUFFIX]),
                ({"If": "LongAllele", "Is": "<", "Threshold": UNITS_IN_A_FRAGMENT}, [".svg", IMAGE_SUFFIX]),
                ({"If": "LongAllele", "Is": ">", "Threshold": 100 * UNITS_IN_A_FRAGMENT}, [])):
            with self.subTest(condition=condition):
                prefix = self.run_eh("conditions", ["--analysis-mode", "seeking"],
                                     catalog=self.write_catalog_with_plot_condition(condition))
                self.assertEqual(sorted(path[len(prefix + ".RFC1"):] for path in glob.glob(prefix + ".*.svg")),
                                 sorted(expected_images))
                for path in glob.glob(prefix + ".*.svg"):
                    os.remove(path)

    def test_plot_conditions_for_the_image_with_offtarget_reads_check_the_repeat_with_discovery(self):
        # The regular image checks the first repeat, the 2/2 poly-A; the image with off-target reads checks RFC1's
        # genotypes, both with a long allele over 20 units
        for condition, expected_images in (
                ({"If": "LongAllele", "Is": "<=", "Threshold": 20}, [".svg"]),
                ({"If": "LongAllele", "Is": ">=", "Threshold": 2 * UNITS_IN_A_FRAGMENT}, [IMAGE_SUFFIX])):
            with self.subTest(condition=condition):
                prefix = self.run_eh("two_repeat_conditions", ["--analysis-mode", "seeking"],
                                     catalog=self.write_catalog_with_two_repeats(condition))
                self.assertEqual(sorted(path[len(prefix + ".RFC1"):] for path in glob.glob(prefix + ".*.svg")),
                                 sorted(expected_images))
                for path in glob.glob(prefix + ".*.svg"):
                    os.remove(path)

    def test_disabling_compressed_read_viz_leaves_the_image(self):
        prefix = self.run_eh(
            "no_viz", ["--analysis-mode", "seeking", "--plot-all", "--disable-compressed-readviz-output"])
        self.assertNotIn(READ_VIZ_FIELD, self.rfc1_locus(prefix))
        self.assertTrue(os.path.exists(prefix + ".RFC1" + IMAGE_SUFFIX))

    def test_a_list_picks_the_repeat_at_a_locus_with_two_repeats(self):
        for mode in ("seeking", "optimized-streaming"):
            with self.subTest(analysis_mode=mode):
                one_repeat = self.rfc1_record(self.run_eh(f"{mode}_one_repeat", ["--analysis-mode", mode]))
                prefix = self.run_eh(f"{mode}_two_repeats", ["--analysis-mode", mode, "--plot-all"],
                                     catalog=self.write_catalog_with_two_repeats())
                locus = self.rfc1_locus(prefix)
                for field in DISCOVERY_FIELDS:
                    self.assertNotIn(field, locus["Variants"]["RFC1_PolyA"])
                record = locus["Variants"]["RFC1"]
                self.assertEqual(record["CountOfOfftargetReadPairs"], DISCOVERED_PAIR_COUNT)
                self.assertEqual(record["GenotypeWithOfftargetReads"], one_repeat["GenotypeWithOfftargetReads"])
                # The read visualizations of the genotype with off-target reads draw both repeats
                self.assertIn(READ_VIZ_FIELD, locus)
                self.assertTrue(os.path.exists(prefix + ".RFC1" + IMAGE_SUFFIX))

    def test_seeking_and_optimized_streaming_find_the_same_read_pairs(self):
        seeking = self.rfc1_record(self.run_eh("seeking", ["--analysis-mode", "seeking"]))
        optimized = self.rfc1_record(self.run_eh("optimized", ["--analysis-mode", "optimized-streaming"]))
        self.assertEqual(seeking["CountOfOfftargetReadPairs"], optimized["CountOfOfftargetReadPairs"])
        self.assertEqual(seeking["GenotypeWithOfftargetReads"], optimized["GenotypeWithOfftargetReads"])

    def test_discovery_is_skipped_at_a_reservoir_sampled_locus(self):
        record = self.rfc1_record(self.run_eh("sampled", ["--analysis-mode", "optimized-streaming", "--max-depth", "10"]))
        self.assertTrue(record["ReservoirSampling"])
        for field in DISCOVERY_FIELDS:
            self.assertNotIn(field, record)

    def test_streaming_mode_leaves_the_fields_out(self):
        record = self.rfc1_record(self.run_eh("streaming", ["--analysis-mode", "streaming"]))
        for field in DISCOVERY_FIELDS:
            self.assertNotIn(field, record)

    def test_locus_without_offtarget_reads_gets_a_count_of_zero(self):
        # CHR2_CAG has no in-repeat reads mapped away from it, so discovery finds nothing and both genotypes agree
        prefix = self.run_eh(
            "no_offtarget_reads", ["--analysis-mode", "seeking", "--discover-offtarget-regions", "--plot-all"],
            fixture_dir=OFFTARGET_REGIONS_FIXTURE_DIR)
        with open(prefix + ".json") as f:
            locus_results = json.load(f)["LocusResults"]
        record = locus_results["CHR2_CAG"]["Variants"]["CHR2_CAG"]
        self.assertEqual(record["CountOfOfftargetReadPairs"], 0)
        self.assertEqual(record["GenotypeWithOfftargetReads"], record["Genotype"])
        self.assertEqual(
            record["GenotypeConfidenceIntervalWithOfftargetReads"], record["GenotypeConfidenceInterval"])
        # Its read visualizations would only repeat the regular ones
        self.assertNotIn(READ_VIZ_FIELD, locus_results["CHR2_CAG"])
        self.assertTrue(os.path.exists(prefix + ".CHR2_CAG.svg"))
        self.assertFalse(glob.glob(prefix + "*" + IMAGE_SUFFIX))
        # --discover-offtarget-regions skips the RareRepeat that lists OfftargetRegions
        for field in DISCOVERY_FIELDS:
            self.assertNotIn(field, locus_results["C9LIKE"]["Variants"]["C9LIKE"])


if __name__ == "__main__":
    unittest.main()
