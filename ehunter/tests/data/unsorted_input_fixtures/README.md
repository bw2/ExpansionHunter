# Unsorted input fixtures

Read by `ehunter/tests/missing_mates_tests.py` with the reference and catalog in `example/input/`. Written by
`make_fixture.py` (needs pysam).

| File | Contents |
|---|---|
| `reads.bam` | A sixth of the read pairs of `example/input/variants.bam`, sorted by coordinate. |
| `reads.nm_sorted.bam` | The same reads sorted by the NM tag (header `SO:unknown`), as streaming mode allows. A read's mate often comes after reads at later positions. |
