# `rfc1_fixtures`: simulated RFC1 samples for the RFC1 motif analysis

A small, fully simulated ExpansionHunter fixture for the RFC1 motif analysis (the `RFC1MotifAnalysis` record, with its
`Call` and `Description`, that ExpansionHunter adds to the RFC1 repeat in the JSON output). It has seven samples whose
RFC1 alleles were chosen so the analysis makes all four calls (`normal`, `carrier`, `potential carrier`, `affected`)
with seven different descriptions. All reads are simulated, so the fixture contains no real sample data.

## How it was generated

From the repository root, with hg38 (eg. `Homo_sapiens_assembly38.fasta` or UCSC `hg38.fa`, with a `.fai`):

```
python3 tests/e2e/data/rfc1_fixtures/make_rfc1_fixture.py --hg38 hg38.fa
```

The default `--seed` is 1 and the default `--output-dir` is this directory. It takes about 2 seconds and needs pysam,
`bwa`, `bgzip` and `samtools`. With Python 3.11, pysam 0.23.3, bwa 0.7.19-r1273, samtools 1.21 and bgzip 1.25, running it
twice gives byte-identical files.

- **Reference**: one contig, `chr4`, with the real hg38 chr4 length (190,214,555 bp), all `N` except the real hg38
  sequence of chr4:39,344,001-39,353,000 (1-based), the 9 kb around RFC1. So the hg38 coordinates of RFC1 are valid. The
  sequence is on a single line (no line wrapping): wrapped at 60 bases, the bgzipped file was 714 KB; on one line it is
  311 KB.
- **Haplotypes**: for each sample, two copies of the 9 kb window, with the hg38 RFC1 repeat (chr4:39,348,424-39,348,479
  in 0-based, half-open catalog coordinates: `(AAAAG)11`) replaced by each of the sample's alleles.
- **Reads**: paired-end, 150 bp, from fragments of 400 +/- 50 bp drawn uniformly from 2 kb on each side of the repeat
  (plus the repeat), 30x in total (15x per haplotype). Most base qualities are Q30-40; Q <= 20, which ExpansionHunter
  treats as low quality (lowercase), is drawn at 1% of the bases at the start of a read rising to 21% at the end (6% on
  average). Q20 and Q21 both occur, on either side of that cutoff. Each base gets a substitution error with the
  probability given by its quality, which makes about 1% of the bases errors, nearly all of them low quality.
- **Alignment**: BWA-MEM to the 9 kb window alone (as a contig named `chr4`); the alignments (including the positions in
  `SA` and `XA` tags) are then shifted to hg38 chr4 coordinates, given a header with the full chr4 length, and sorted
  and indexed. bwa's `MC` and `MQ` tags are kept. Read group ID and sample name are `rfc1_<sample>`. Reads of the
  expanded alleles that BWA cannot align are kept: unmapped reads with an aligned mate sit at the mate's position, and
  in-repeat pairs with neither read aligned are at the end of the file, without a position.

## Files

| File | Size | Description |
|------|------|-------------|
| `reference.fa.gz` (+ `.fai`, `.gzi`) | 311 KB (+ 37 B, 46 KB) | The bgzipped reference described above. |
| `variant_catalog.json` | 166 B | `RFC1`: `(AARRG)*` at `chr4:39348424-39348479`, as in the ExpansionHunter hg38 catalog of known disease loci (only the fields ExpansionHunter needs). |
| `rfc1_<sample>.bam` (+ `.bai`) | 69-90 KB (+ 19 KB) each | The reads of each sample (812-1,114 reads). |
| `make_rfc1_fixture.py` | | The generator. |

## Samples and expected results (verified)

Allele 1 and allele 2 replace the 55 bp hg38 repeat. Results are from the patched C++ ExpansionHunter in seeking mode:

```
ExpansionHunter --reads rfc1_<sample>.bam --reference reference.fa.gz --variant-catalog variant_catalog.json \
    --output-prefix <sample> --analysis-mode seeking
```

`Call` and `Description` are `LocusResults.RFC1.Variants.RFC1.RFC1MotifAnalysis`.

| Sample | Allele 1 | Allele 2 | `Genotype` (CI) | `Call` | `Description` |
|--------|----------|----------|-----------------|--------|---------------|
| `normal` | hg38 `(AAAAG)11` | hg38 `(AAAAG)11` | 11/11 (11-11/11-11) | normal | no expanded allele |
| `het_benign_expansion` | hg38 `(AAAAG)11` | `(AAAAG)60` | 11/54 (11-11/42-69) | normal | 1 expanded benign allele, 1 short reference allele |
| `benign_expansion` | `(AAAAG)150` | `(AAAGG)200` | 94/94 (59-106/70-123) | normal | 2 expanded alleles (possibly reference) |
| `carrier` | hg38 `(AAAAG)11` | `(AAGGG)200` | 11/94 (11-11/65-116) | carrier | 1 expanded pathogenic allele, 1 short reference allele |
| `expanded_carrier` | `(AAAGG)150` | `(AAGGG)200` | 76/76 (54-100/65-118) | carrier | 1 expanded pathogenic allele, 1 expanded benign allele |
| `potential_carrier` | `(AAGGGAAAGG)60` (120 units) | `(AAGGGAAAGG)80` (160 units) | 77/77 (50-90/60-105) | potential carrier | 2 expanded alleles with >30% pathogenic kmers |
| `affected` | `(AAGGG)200` | `(AAGGG)300` | 72/72 (48-88/59-105) | affected | 2 expanded pathogenic alleles |

- The `potential_carrier` alleles interleave the pathogenic AAGGG with the benign AAAGG, so about half of the motifs of
  every read are pathogenic: no read reaches the 70% that would make it a carrier read.
- Expanded alleles are all longer than the fragments, and seeking mode only sees the in-repeat read pairs that have a
  read near the flanks, so their sizes are called near the fragment length, and two expanded alleles get the same size
  (eg. 94/94). Each is still well above the 30 units (read length / 5) that the RFC1 analysis counts as expanded.
- `het_benign_expansion` and `carrier` are told apart from double expansions by their spanning reads of the short
  allele: the analysis needs at least 2 (it looks at one read of each pair). Going by the BWA alignments, these samples
  have 3-5 such reads, depending on which read of the pair is looked at. With other seeds, the count can drop to 1 at 30x: seed 3 calls `het_benign_expansion` "2 expanded alleles
  (possibly reference)". Every other call is the same for seeds 1-7.
- With `--output-motif-composition all-loci`, every sample runs and gets motif counts, also for each allele in
  `het_benign_expansion` and `carrier`; the genotypes and calls do not change.
- `--analysis-mode optimized-streaming` gives the same genotypes and calls; only some confidence intervals differ
  slightly.
