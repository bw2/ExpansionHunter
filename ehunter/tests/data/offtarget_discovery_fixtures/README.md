# `offtarget_discovery_fixtures`: a simulated RFC1 expansion for off-target region discovery

A small ExpansionHunter fixture for checking off-target region discovery (`"DiscoverOfftargetRegions": true`). Used by
`ehunter/tests/offtarget_discovery_tests.py`.

It is cut from simulated reads of a heterozygous RFC1 sample whose alleles are 55 bp (the reference length) and
1,800 bp of AAGGG, simulated at 30x with 150 bp reads and 450 ± 80 bp fragments and aligned with BWA-MEM to hg38 chr4 (sample
`RFC1__het__1800bp__rep1`). That simulated BAM is not part of the repository. Regenerate from it with:

```
python3 ehunter/tests/data/offtarget_discovery_fixtures/make_fixture.py RFC1__het__1800bp__rep1.bam chr4.fa
```

## Files

| File | Description |
|------|-------------|
| `reference.fa` (+ `.fai`) | 5 contigs, each a window of hg38 chr4 named after its start (eg. `chr4_39344000` is chr4:39,344,000-39,353,000). |
| `variant_catalog.json` | `RFC1`: `(AARRG)*` at `chr4_39344000:4424-4479` (hg38 chr4:39,348,424-39,348,479), with `"DiscoverOfftargetRegions": true`. |
| `reads.bam` (+ `.bai`) | 1,386 reads: the simulation's primary alignments whose read and mate both fall in the windows. |
| `make_fixture.py` | The script that cuts the simulation down. |

The first window holds the RFC1 locus. The other four are where BWA placed the in-repeat read pairs of the expansion
(chr4:14,640,000, 43,136,000, 93,447,500 and 137,894,500), with AAGGG-like sequence in the reference.

## Expected results (verified)

- Discovery finds 24 seeds and 4 regions, and counts 75 in-repeat read pairs, in `seeking` and `optimized-streaming`
  mode.
- `seeking` calls `Genotype` 11/87 (the long allele is capped near the fragment length) and
  `GenotypeWithOfftargetReads` 11/447 (CI 375-655). `optimized-streaming` calls 11/87 and 11/447 (CI 378-659). These
  are the calls made on the whole simulation.
- With discovery turned off (`--disable-offtarget-discovery`), the three new fields of the repeat's record, the
  locus-level `CompressedReadVizWithOfftargetReads` and (when plotting) the image `<prefix>.RFC1.with_offtarget_reads.svg`
  are left out. Everything else is the same: the rest of the locus results, the VCF, the bamlet and the regular images.
