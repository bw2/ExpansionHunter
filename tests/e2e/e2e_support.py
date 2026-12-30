"""What the end-to-end tests share: finding the binary, running it on a fixture and reading its output."""

import glob
import json
import os
import shutil
import subprocess
import tempfile
import unittest


TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(os.path.dirname(TESTS_DIR))
DATA_DIR = os.path.join(TESTS_DIR, "data")
RELEASE_BINARY = os.path.join(REPO_DIR, "build", "release", "ExpansionHunter")

# What the genotype of a repeat with off-target reads adds to the outputs: the variant fields, the locus field and image
# suffix of its read visualizations, and the VCF FORMAT fields
OFFTARGET_FIELDS = ("GenotypeWithOfftargetReads", "GenotypeConfidenceIntervalWithOfftargetReads",
                    "CountOfOfftargetReadPairs")
OFFTARGET_READ_VIZ_FIELD = "CompressedReadVizWithOfftargetReads"
OFFTARGET_IMAGE_SUFFIX = ".with_offtarget_reads.svg"
OFFTARGET_FORMAT_FIELDS = ("REPCN_OT", "REPCI_OT", "RP_OT")


def supports_resume(path):
    help_text = subprocess.run([path, "--help"], capture_output=True, text=True)
    return "--resume" in help_text.stdout + help_text.stderr


def find_binary():
    """Returns the ExpansionHunter binary for the end-to-end tests to run, after printing it.

    That is $EH_BINARY if it is set, and otherwise the cargo release build, build/release/ExpansionHunter. A binary
    without --resume (such as an older C++ build named in $EH_BINARY) is reported here rather than failing every test
    with an unhelpful "unrecognised option" error.

    Raises:
        RuntimeError: if $EH_BINARY is set but isn't an executable file, or if the binary doesn't support --resume. A
            binary that can't be tested is a mistake to report, not a reason to skip the tests.
        unittest.SkipTest: if $EH_BINARY isn't set and there is no release build.
    """
    explicit_binary = os.environ.get("EH_BINARY")
    binary = explicit_binary or RELEASE_BINARY
    if not (os.path.isfile(binary) and os.access(binary, os.X_OK)):
        if explicit_binary:
            raise RuntimeError(f"EH_BINARY={explicit_binary} is not an executable file")
        raise unittest.SkipTest(f"no ExpansionHunter binary at {RELEASE_BINARY}; build it with "
                                "`cargo build --release -p ehunter --bin ExpansionHunter` or set EH_BINARY")
    if not supports_resume(binary):
        raise RuntimeError(f"{binary} doesn't support --resume")
    print(f"\nTesting binary: {binary}")
    return binary


def read_processed_loci(prefix):
    """Returns the locus ids listed in a run's processed-loci list, in order.

    The list's first line is "#" plus the run signature; every other line is
    "<LocusId>\t<json file size>\t<vcf file size>".
    """
    with open(prefix + ".processed_loci.txt") as f:
        lines = f.read().splitlines()
    assert lines and lines[0].startswith("#"), "the processed-loci list must start with its signature line"
    return [line.split("\t")[0] for line in lines[1:]]


def vcf_sample_fields(record):
    """Returns {FORMAT field: value} for a VCF data line."""
    format_field, sample = record.rstrip("\n").split("\t")[8:10]
    return dict(zip(format_field.split(":"), sample.split(":")))


def vcf_lines_without_offtarget_fields(path):
    """Returns the lines of a VCF without the FORMAT fields of the genotype with off-target reads."""
    lines = []
    with open(path) as f:
        for line in f:
            if line.startswith(tuple(f"##FORMAT=<ID={field}," for field in OFFTARGET_FORMAT_FIELDS)):
                continue
            if not line.startswith("#"):
                fields = {field: value for field, value in vcf_sample_fields(line).items()
                          if field not in OFFTARGET_FORMAT_FIELDS}
                line = "\t".join(line.split("\t")[:8] + [":".join(fields), ":".join(fields.values())]) + "\n"
            lines.append(line)
    return lines


class EndToEndTestCase(unittest.TestCase):
    """Runs the binary on a fixture. Each test gets a work directory of its own, removed when the test ends.

    Attributes:
        fixture_dir: the fixture's directory, with reference.fa and variant_catalog.json.
        reads: the name of the reads file in it.
    """
    fixture_dir = os.path.join(DATA_DIR, "parallel_processing_fixtures")
    reads = "reads.bam"

    @classmethod
    def setUpClass(cls):
        cls.binary = find_binary()

    def setUp(self):
        self.work_dir = tempfile.mkdtemp(prefix="eh_e2e_test_")
        self.addCleanup(shutil.rmtree, self.work_dir, ignore_errors=True)

    def run_process(self, prefix, extra_args, fixture_dir=None, catalog=None, expect_success=True):
        """Runs ExpansionHunter and, unless expect_success is False, fails the test if the run fails.

        Args:
            prefix: the output prefix.
            extra_args: the arguments besides the input files and the output prefix.
            fixture_dir: a fixture directory other than the class's.
            catalog: the path of a catalog other than the fixture's.
            expect_success: whether a nonzero exit code fails the test.

        Returns:
            The CompletedProcess.
        """
        fixture_dir = fixture_dir or self.fixture_dir
        command = [
            self.binary,
            "--reads", os.path.join(fixture_dir, self.reads),
            "--reference", os.path.join(fixture_dir, "reference.fa"),
            "--variant-catalog", catalog or os.path.join(fixture_dir, "variant_catalog.json"),
            "--output-prefix", prefix,
        ] + extra_args
        result = subprocess.run(command, capture_output=True, text=True)
        if expect_success and result.returncode != 0:
            self.fail(f"{' '.join(command)}\nfailed with exit code {result.returncode}:\n"
                      f"{result.stdout}{result.stderr}")
        return result

    def run_eh(self, name, extra_args, **options):
        """Runs ExpansionHunter with the output prefix <work_dir>/<name>, which it returns (see run_process)."""
        prefix = os.path.join(self.work_dir, name)
        self.run_process(prefix, extra_args, **options)
        return prefix

    def locus_results(self, prefix):
        """Returns the LocusResults of a run's JSON output."""
        with open(prefix + ".json") as f:
            return json.load(f)["LocusResults"]

    def vcf_records(self, prefix):
        """Returns {VARID: data line} for the records of a run's VCF, whose ID column is "." for every record."""
        records = {}
        with open(prefix + ".vcf") as f:
            for line in f:
                if not line.startswith("#"):
                    info = dict(field.split("=", 1) for field in line.split("\t")[7].split(";") if "=" in field)
                    records[info["VARID"]] = line
        return records

    def outputs_without_offtarget_fields(self, prefix):
        """Returns what a run wrote that doesn't depend on the run itself, without what the genotypes with off-target
        reads add.

        Args:
            prefix: the output prefix of a run with --enable-bamlet-output.

        Returns:
            The LocusResults, the VCF lines, the contents of the bamlet and {file name after the prefix: contents} for
            the images.
        """
        locus_results = self.locus_results(prefix)
        for locus in locus_results.values():
            locus.pop(OFFTARGET_READ_VIZ_FIELD, None)
            for variant in locus.get("Variants", {}).values():
                for field in OFFTARGET_FIELDS:
                    variant.pop(field, None)
        with open(prefix + "_realigned.bam", "rb") as f:
            bamlet = f.read()
        images = {}
        for path in glob.glob(prefix + ".*.svg"):
            if not path.endswith(OFFTARGET_IMAGE_SUFFIX):
                with open(path) as f:
                    images[path[len(prefix):]] = f.read()
        return locus_results, vcf_lines_without_offtarget_fields(prefix + ".vcf"), bamlet, images
