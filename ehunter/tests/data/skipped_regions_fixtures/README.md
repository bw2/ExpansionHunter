# Skipped regions fixtures

Read by `ehunter/tests/skipped_regions_tests.py`. Written by `make_fixture.py` (needs pysam).

| File | Contents |
|---|---|
| `reference.fa` (+ `.fai`) | One random 100 kb contig with 15 CAG repeats at 0-based positions 10,000, 36,000, 63,000 and 90,000. |
| `reads.cram` (+ `.crai`) | 20,000 simulated 150 bp paired reads (30x) that match the reference, in 2 slices. |
