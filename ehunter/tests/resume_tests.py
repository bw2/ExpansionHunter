"""End-to-end tests for ExpansionHunter's --resume flag.

Each test interrupts a run at a chosen point (via the internal --internal-abort-after-loci
hook, which kills the process without unwinding, exactly as an external kill would), resumes
it, and checks that the final output is identical to an uninterrupted run's.

Everything the tests need is in the repo: the fixture under
``ehunter/tests/data/parallel_processing_fixtures`` is a 5-contig synthetic reference with 4
loci, so no external reference genome or read data is required.

Run from the repo root with:  python3 ehunter/tests/resume_tests.py -v
"""

import glob
import gzip
import os
import re
import shutil
import subprocess
import tempfile
import unittest


TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
EHUNTER_DIR = os.path.dirname(TESTS_DIR)
REPO_DIR = os.path.dirname(EHUNTER_DIR)
FIXTURE_DIR = os.path.join(TESTS_DIR, "data", "parallel_processing_fixtures")


def is_sanitizer_build(binary_path):
    """True if the binary's build directory was configured with a sanitizer.

    This repo keeps ASan/TSan build directories alongside the normal ones. Those binaries run
    roughly 10x slower and are not what these tests mean to measure, so they are skipped unless
    named explicitly through $EH_BINARY.
    """
    cache = os.path.join(os.path.dirname(binary_path), "CMakeCache.txt")
    try:
        with open(cache) as f:
            return "-fsanitize" in f.read()
    except OSError:
        return False


def binary_candidates():
    """Returns the ExpansionHunter binaries to consider when $EH_BINARY isn't set, newest first.

    Every ehunter/build*/ExpansionHunter is considered, since this repo keeps several build
    directories side by side, and so are the superbuild's build/install/bin/ExpansionHunter and its
    build directory's copy, which an incremental build can leave newer than the installed one. Newest
    first, so that a fresh build beats a stale one.
    """
    paths = (glob.glob(os.path.join(EHUNTER_DIR, "build*", "ExpansionHunter"))
             + glob.glob(os.path.join(REPO_DIR, "build", "install", "bin", "ExpansionHunter"))
             + glob.glob(os.path.join(REPO_DIR, "build", "ehunter-prefix", "src", "ehunter-build", "ExpansionHunter")))
    return sorted(paths, key=os.path.getmtime, reverse=True)


def supports_resume(path):
    help_text = subprocess.run([path, "--help"], capture_output=True, text=True)
    return "--resume" in help_text.stdout + help_text.stderr


def find_binary():
    """Returns the ExpansionHunter binary for the end-to-end tests to run, after printing it.

    That is $EH_BINARY if it is set, and otherwise the newest non-sanitizer binary that supports
    --resume. The --resume check matters because a stale binary from an older build directory would
    otherwise be picked up and fail every test with an unhelpful "unrecognised option" error. The
    binary is printed because several build directories coexist here and silently testing the
    wrong binary would make every result meaningless.

    Raises:
        RuntimeError: if $EH_BINARY is set but isn't an executable file or doesn't support
            --resume. A binary named explicitly that can't be tested is a mistake to report, not a
            reason to skip the tests.
        unittest.SkipTest: if $EH_BINARY isn't set and no binary qualifies.
    """
    explicit_binary = os.environ.get("EH_BINARY")
    if explicit_binary:
        if not (os.path.isfile(explicit_binary) and os.access(explicit_binary, os.X_OK)):
            raise RuntimeError(f"EH_BINARY={explicit_binary} is not an executable file")
        if not supports_resume(explicit_binary):
            raise RuntimeError(f"EH_BINARY={explicit_binary} doesn't support --resume")
    binary = explicit_binary or next(
        (path for path in binary_candidates()
         if os.access(path, os.X_OK) and not is_sanitizer_build(path) and supports_resume(path)),
        None)
    if binary is None:
        raise unittest.SkipTest(
            "no ExpansionHunter binary supporting --resume found; looked at "
            + (", ".join(binary_candidates()) or "(nothing)"))
    print(f"\nTesting binary: {binary}")
    return binary


def read_maybe_gzipped(path):
    """Returns the text content of path, decompressing it when it ends in .gz."""
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as f:
            return f.read()
    with open(path) as f:
        return f.read()


def read_processed_loci(prefix):
    """Returns the locus ids listed in a run's processed-loci list, in order.

    The list's first line is "#" plus the run signature; every other line is
    "<LocusId>\t<json file size>\t<vcf file size>".
    """
    with open(prefix + ".processed_loci.txt") as f:
        lines = f.read().splitlines()
    assert lines and lines[0].startswith("#"), "the processed-loci list must start with its signature line"
    return [line.split("\t")[0] for line in lines[1:]]


def last_finished_contig_json(prefix):
    """Returns the per-contig JSON temp file that the last listed locus wrote to.

    The abort hook kills the process without unwinding, so that file ends exactly at the size
    listed for the last locus, which is how it is identified.
    """
    with open(prefix + ".processed_loci.txt") as f:
        last_json_size = int(f.read().splitlines()[-1].split("\t")[1])
    matches = [p for p in glob.glob(prefix + ".contig*.json") if os.path.getsize(p) == last_json_size]
    assert len(matches) == 1, f"expected one temp file of {last_json_size} bytes, found {matches}"
    return matches[0]


def output_body(path):
    """Returns an output file's content without its RunInfo record and its trailing RunStats record.

    RunInfo holds the command line and thread count, which differ between a resumed run and the
    uninterrupted run it is compared to, and RunStats holds timestamps, a runtime and a peak-memory
    figure, none of which can match across two separate runs.
    """
    text = read_maybe_gzipped(path).split('\n  "RunStats"')[0]
    text_without_run_info, num_run_info_records = re.subn(r'\n  "RunInfo": \{.*?\n  \},', "", text, count=1,
                                                          flags=re.S)
    assert num_run_info_records == 1, f"no RunInfo record in {path}"
    return text_without_run_info


class ResumeTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.binary = find_binary()

    def setUp(self):
        self.work_dir = tempfile.mkdtemp(prefix="eh_resume_test_")
        self.addCleanup(shutil.rmtree, self.work_dir, ignore_errors=True)

    def run_eh(self, prefix, extra_args, expect_success=True):
        """Runs ExpansionHunter on the fixture and returns the CompletedProcess."""
        command = [
            self.binary,
            "--reads", os.path.join(FIXTURE_DIR, "reads.bam"),
            "--reference", os.path.join(FIXTURE_DIR, "reference.fa"),
            "--catalog", os.path.join(FIXTURE_DIR, "variant_catalog.json"),
            "--output-prefix", prefix,
        ] + extra_args
        if "--analysis-mode" not in extra_args:
            command += ["--analysis-mode", "optimized-streaming"]
        result = subprocess.run(command, capture_output=True, text=True)
        if expect_success and result.returncode != 0:
            self.fail(f"{' '.join(command)}\nfailed with exit code {result.returncode}:\n{result.stderr}")
        return result

    def baseline(self, extra_args=()):
        """Runs to completion without --resume and returns (json_body, vcf_text)."""
        prefix = os.path.join(self.work_dir, "baseline")
        self.run_eh(prefix, list(extra_args))
        suffix = ".gz" if "-z" in extra_args else ""
        return output_body(prefix + ".json" + suffix), read_maybe_gzipped(prefix + ".vcf" + suffix)

    def run_until_aborted(self, prefix, abort_after, extra_args=()):
        """Runs with --resume until abort_after loci are checkpointed, and checks that the run was
        aborted then: it exited with the abort hook's code 137 and its processed-loci list holds abort_after loci."""
        result = self.run_eh(prefix, list(extra_args) + ["--resume", "--internal-abort-after-loci", str(abort_after)],
                             expect_success=False)
        self.assertEqual(result.returncode, 137,
                         f"--internal-abort-after-loci {abort_after} didn't abort the run:\n{result.stderr}")
        self.assertEqual(len(read_processed_loci(prefix)), abort_after)

    def interrupt_and_resume(self, prefix, abort_after, extra_args=()):
        """Runs until abort_after loci are checkpointed, then resumes to completion."""
        self.run_until_aborted(prefix, abort_after, extra_args)
        return self.run_eh(prefix, list(extra_args) + ["--resume"])

    def assert_matches_baseline(self, prefix, extra_args=()):
        expected_json, expected_vcf = self.baseline(extra_args)
        suffix = ".gz" if "-z" in extra_args else ""
        self.assertEqual(expected_json, output_body(prefix + ".json" + suffix))
        self.assertEqual(expected_vcf, read_maybe_gzipped(prefix + ".vcf" + suffix))

    def assert_no_leftover_files(self, prefix):
        leftovers = [os.path.basename(p) for p in glob.glob(prefix + "*")
                     if ".processed_loci" in p or ".contig" in p]
        self.assertEqual(leftovers, [], f"checkpoint/temp files left behind: {leftovers}")

    def test_resumed_output_matches_uninterrupted_output(self):
        # The fixture has 4 loci, so this covers interrupting before, during and after each of them,
        # at one thread and at several.
        for threads in (1, 2, 3):
            for abort_after in (1, 2, 3, 4):
                with self.subTest(threads=threads, abort_after=abort_after):
                    prefix = os.path.join(self.work_dir, f"t{threads}_a{abort_after}")
                    self.interrupt_and_resume(prefix, abort_after, ["--threads", str(threads)])
                    self.assert_matches_baseline(prefix)
                    self.assert_no_leftover_files(prefix)

    def test_resume_with_compressed_output(self):
        prefix = os.path.join(self.work_dir, "compressed")
        self.interrupt_and_resume(prefix, 2, ["--threads", "2", "-z"])
        self.assert_matches_baseline(prefix, ["--threads", "2", "-z"])
        self.assert_no_leftover_files(prefix)

    def test_resume_with_only_full_genotyping_approach(self):
        prefix = os.path.join(self.work_dir, "onlyfull")
        args = ["--threads", "2", "--genotyping-approach", "only-full"]
        self.interrupt_and_resume(prefix, 2, args)
        self.assert_matches_baseline(prefix, args)

    def test_resume_keeps_loci_that_produced_no_record(self):
        # --skip-hom-ref genotypes a locus and then emits nothing for it. Those loci have to be
        # remembered as finished anyway, or every resume would genotype them again.
        args = ["--threads", "2", "--skip-hom-ref"]
        prefix = os.path.join(self.work_dir, "skip_hom_ref")
        self.run_until_aborted(prefix, 2, args)
        finished = read_processed_loci(prefix)
        self.assertEqual(len(finished), 2)

        result = self.run_eh(prefix, args + ["--resume"])
        # Every finished locus here is one --skip-hom-ref emitted no record for, so seeing them counted as
        # already genotyped is the whole point: without the processed-loci list they would all be redone.
        self.assertIn(f"{len(finished)} of 4 loci were already genotyped", result.stdout + result.stderr)
        self.assert_matches_baseline(prefix, args)

    def test_resume_across_a_change_in_thread_count(self):
        # Every --resume run genotypes through one temp file per contig, whatever --threads is, so a
        # run can be resumed with any other thread count, including switching to or from 1.
        for first, second in ((3, 2), (3, 1), (1, 3)):
            with self.subTest(first=first, second=second):
                prefix = os.path.join(self.work_dir, f"threads_{first}_then_{second}")
                self.run_until_aborted(prefix, 2, ["--threads", str(first)])
                self.run_eh(prefix, ["--threads", str(second), "--resume"])
                self.assert_matches_baseline(prefix)
                self.assert_no_leftover_files(prefix)

    def test_resume_across_a_change_in_compression(self):
        # The temp files are uncompressed either way and -z only affects the final merge, so -z may
        # differ between the interrupted run and its resume.
        prefix = os.path.join(self.work_dir, "compression_changed")
        self.run_until_aborted(prefix, 2, ["--threads", "2"])
        self.run_eh(prefix, ["--threads", "2", "-z", "--resume"])
        self.assert_matches_baseline(prefix, ["--threads", "2", "-z"])
        self.assert_no_leftover_files(prefix)

    def test_resume_without_a_checkpoint_runs_normally(self):
        for threads in (1, 2):
            with self.subTest(threads=threads):
                prefix = os.path.join(self.work_dir, f"fresh_t{threads}")
                self.run_eh(prefix, ["--threads", str(threads), "--resume"])
                self.assert_matches_baseline(prefix)
                self.assert_no_leftover_files(prefix)

    def test_a_run_without_resume_leaves_no_temp_files(self):
        for threads in (1, 2):
            with self.subTest(threads=threads):
                prefix = os.path.join(self.work_dir, f"no_resume_t{threads}")
                self.run_eh(prefix, ["--threads", str(threads)])
                self.assert_no_leftover_files(prefix)

    def test_a_truncated_temp_file_is_recovered(self):
        # Cut bytes off the end of a temp file the list already counts, which is what losing
        # buffered writes to a dying machine looks like. Whatever survives has to be used, and the
        # rest genotyped again.
        for keep_fraction in (0.4, 0.7, 0.95):
            with self.subTest(keep_fraction=keep_fraction):
                prefix = os.path.join(self.work_dir, f"truncated_{keep_fraction}")
                self.run_until_aborted(prefix, 3, ["--threads", "2"])
                temp_file = last_finished_contig_json(prefix)
                with open(temp_file, "rb") as f:
                    content = f.read()
                with open(temp_file, "wb") as f:
                    f.write(content[:int(len(content) * keep_fraction)])

                self.run_eh(prefix, ["--threads", "2", "--resume"])
                self.assert_matches_baseline(prefix)

    def test_a_multi_variant_locus_missing_one_vcf_line_is_regenotyped(self):
        # CHR4_MULTI in the fixture has two variants and so writes two VCF lines. Losing only the
        # second one must not leave the locus counted as finished, or that variant would silently
        # be missing from the final output.
        prefix = os.path.join(self.work_dir, "multi_variant")
        self.run_until_aborted(prefix, 4, ["--threads", "1"])

        chr4_temps = [p for p in glob.glob(prefix + ".contig*.vcf") if "\nchr4\t" in read_maybe_gzipped(p)]
        self.assertEqual(len(chr4_temps), 1, "expected one temp VCF holding CHR4_MULTI's lines")
        with open(chr4_temps[0]) as f:
            lines = f.read().splitlines(keepends=True)
        self.assertTrue(lines[-1].startswith("chr4") and lines[-2].startswith("chr4"),
                        "expected the temp VCF to end with CHR4_MULTI's two lines")
        with open(chr4_temps[0], "w") as f:
            f.write("".join(lines[:-1]))

        self.run_eh(prefix, ["--threads", "1", "--resume"])
        self.assert_matches_baseline(prefix)

    def test_a_truncated_temp_file_only_costs_the_loci_it_lost(self):
        # Asserting only that the final output is correct would not catch a resume that silently
        # threw the whole checkpoint away and re-genotyped everything. So check how many loci the
        # resumed run actually skipped: losing one byte of the last locus's output costs that one
        # locus and nothing else.
        for compress in (False, True):
            with self.subTest(compressed=compress):
                args = ["--threads", "1"] + (["-z"] if compress else [])
                prefix = os.path.join(self.work_dir, f"progress_{int(compress)}")
                self.run_until_aborted(prefix, 3, args)
                finished = read_processed_loci(prefix)

                temp_file = last_finished_contig_json(prefix)
                with open(temp_file, "rb") as f:
                    content = f.read()
                with open(temp_file, "wb") as f:
                    f.write(content[:-1])   # lose a single trailing byte

                result = self.run_eh(prefix, args + ["--resume"])
                self.assertIn(f"Resuming: {len(finished) - 1} of 4 loci were already genotyped",
                              result.stdout + result.stderr)
                self.assert_matches_baseline(prefix, args)

    def test_a_checkpoint_from_a_different_run_is_rejected(self):
        prefix = os.path.join(self.work_dir, "mismatch")
        self.run_until_aborted(prefix, 2, ["--threads", "2"])

        other_catalog = os.path.join(self.work_dir, "other_catalog.json")
        shutil.copy(os.path.join(FIXTURE_DIR, "variant_catalog.json"), other_catalog)
        result = subprocess.run([
            self.binary,
            "--reads", os.path.join(FIXTURE_DIR, "reads.bam"),
            "--reference", os.path.join(FIXTURE_DIR, "reference.fa"),
            "--catalog", other_catalog,
            "--output-prefix", prefix,
            "--analysis-mode", "optimized-streaming",
            "--threads", "2", "--resume",
        ], capture_output=True, text=True)

        self.assertNotEqual(result.returncode, 0)
        self.assertIn("written by a different run", result.stdout + result.stderr)
        # The checkpoint is left alone rather than silently discarded, so the run can still be resumed.
        self.assertEqual(len(read_processed_loci(prefix)), 2)
        self.assertTrue(glob.glob(prefix + ".contig*.json"))

    def test_an_unreadable_checkpoint_starts_over(self):
        prefix = os.path.join(self.work_dir, "corrupt")
        self.run_until_aborted(prefix, 2, ["--threads", "2"])
        with open(prefix + ".processed_loci.txt", "w") as f:
            f.write("this is not a processed-loci list\n")

        result = self.run_eh(prefix, ["--threads", "2", "--resume"])
        self.assertIn("starting from the beginning", result.stdout + result.stderr)
        self.assert_matches_baseline(prefix)

    def test_resume_is_rejected_in_seeking_and_streaming_modes(self):
        # These modes write their output only once every locus is done, so there is nothing to resume.
        for mode in ("seeking", "streaming"):
            with self.subTest(mode=mode):
                prefix = os.path.join(self.work_dir, mode)
                result = self.run_eh(prefix, ["--analysis-mode", mode, "--resume"], expect_success=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(
                    f"--resume only works in optimized-streaming mode, not in {mode} mode",
                    result.stdout + result.stderr)
                self.assertEqual(glob.glob(prefix + "*"), [], "a rejected run must not write anything")


if __name__ == "__main__":
    unittest.main()
