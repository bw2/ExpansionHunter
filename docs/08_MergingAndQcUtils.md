# Merging and QC utils

`generate_multisample_qc_stats` and `generate_multisample_tsv` combine one or more ExpansionHunter output JSONs. The intended order is:

1. **Compute QC stats**: `generate_multisample_qc_stats` combines ExpansionHunter's per-sample output JSONs into one QC stats file.
2. **Choose samples or loci to exclude from downstream analyses**: [`start_multisample_qc_dashboard.py`](../utils/README.md) opens that QC stats file in an interactive dashboard, where you set thresholds, review outliers, and export the samples and loci to exclude from subsequent analyses.
3. **Generate combined table**: `generate_multisample_tsv` combines the ExpansionHunter per-sample output JSONs into a single table with one row per repeat, optionally excluding samples and/or loci that failed QC.

`generate_multisample_qc_stats`, `generate_multisample_tsv` and `check_for_pathogenic_RFC1_expansions` are in the Docker image, and `cargo build --release` puts them in `build/release` (see [Installation](02_Installation.md)). Each program's `--help` describes its options and output columns in full.

## Inputs and memory use

This applies to both `generate_multisample_qc_stats` and `generate_multisample_tsv`:

- **Input**: output JSONs (`.json`, `.json.gz` or `.json.bgz`) of ExpansionHunter 7.0.0 or later and/or output files from an earlier run of the same program. `--input-paths-file` takes a file that contains one path per line.
- **Google Cloud Storage**: `gs://` paths are streamed rather than downloaded. In the Docker image, they need an access token - `GCS_OAUTH_TOKEN` - which can be passed to the container by specifying `-e GCS_OAUTH_TOKEN` after `docker run`.
- **Different catalogs**: the samples don't need to have been run with the same catalog. Repeats are matched by LocusId and VariantId. If catalogs define a repeat differently (in terms of `ReferenceRegion` or motif), each definition gets its own row, which counts only the samples genotyped with it, and a warning says how many repeats this affects. If you use `--catalog` (see below), first combine the samples of each catalog separately, then combine the resulting files.
- **Large cohorts**: each program's output file can itself be provided as input to the same program, so you can run one job per batch of JSONs and then combine the batch output files. The result is the same as if the program was run on all the JSONs.
- **Threads**: with `--threads N`, N threads each merge a share of the inputs.
- **Memory** grows with the number of files open at once, which is at most 256 per thread. That is up to about 0.1 GB per thread for local files and 0.6 GB per thread for `gs://` files, plus about 35 MB per million repeats in the output and, with `--catalog`, 150 MB per million repeats in the catalog.
- **Sample IDs**: each sample ID should not appear in more than one input JSON. You can pass in `--allow-overlapping-samples` to `generate_multisample_tsv` to override this (for example, to handle samples that were run one chromosome at a time).

## 1. Compute QC stats: `generate_multisample_qc_stats`

```
generate_multisample_qc_stats --threads 8 --show-progress-bar -o cohort_name --input-paths-file json_paths.txt
```

The output, `<prefix>.qc_stats.tsv.gz`, is a gzipped text file containing two tables with:

- one row per repeat that stores summary stats across the samples, such as how many samples were genotyped and the allele sizes seen
- one row per sample containing metrics computed from that sample's JSON, such as call rate, coverage, fragment length, chrX and chrY coverage, heterozygosity, and read-based estimates of contamination and allele balance

To run a large cohort in batches:

```
generate_multisample_qc_stats --threads 16 -o batch1 --input-paths-file batch1_json_paths.txt
generate_multisample_qc_stats --threads 16 -o batch2 --input-paths-file batch2_json_paths.txt
generate_multisample_qc_stats -o cohort batch1.qc_stats.tsv.gz batch2.qc_stats.tsv.gz
```

### Samples run with options that leave loci out

Some ExpansionHunter options intentionally drop loci from the output JSON. The metrics that need those loci are blank for the samples run with them, and a warning is printed:

| ExpansionHunter option | Blank metrics |
|---|---|
| `--skip-hom-ref` | `CallRate`, `HeterozygosityRate`, `MeanDifferenceFromReference`, `ChrYCoverageRatio` |
| `--skip-missing-genotypes` | `CallRate`, `ChrYCoverageRatio` |
| `--genotyping-approach only-quick` | `CallRate` |

To compute them (except `ChrYCoverageRatio`), pass in the catalog that was used to run ExpansionHunter:

```
generate_multisample_qc_stats --catalog catalog.json -o cohort --input-paths-file json_paths.txt
```

- A catalog locus that isn't in the JSON then counts as a reference call for samples run with `--skip-hom-ref`, and as a missing call for samples run with the other two options. Loci whose reference region or motif is too long for the sample's reads aren't counted.
- Other loci that ExpansionHunter skipped without writing a record can't be recognized, so these are wrongly counted the same way. With `--skip-missing-genotypes`, these are the loci that couldn't be genotyped (for example, because the reference has `N`s next to them), those on contigs that aren't in the reads file and those less than `--region-extension-length` from the end of a contig. ExpansionHunter prints a message about each. To avoid counting them, leave them out of the catalog.
- The metrics stay blank for samples run with `--skip-hom-ref` and one of the other two options, since a locus can then be missing for either reason, and for samples run on part of the catalog (such as with `--region`).

## 2. Choose samples and loci to exclude: `start_multisample_qc_dashboard.py`

See the [utils README](../utils/README.md).

## 3. Generate combined table: `generate_multisample_tsv`

```
generate_multisample_tsv --threads 8 --show-progress-bar -o cohort --input-paths-file json_paths.txt \
    --samples-to-exclude cohort.samples_to_exclude.tsv --loci-to-exclude cohort.loci_to_exclude.tsv
```

The output, `<prefix>.tsv.gz`, has one row per repeat, sorted by position. Its main columns are:

| Column | Description | Example |
|---|---|---|
| `LocusId`, `VariantId`, `ReferenceRegion`, `Motif` | The repeat | `HTT`, `HTT_CCG`, `chr4:3074939-3074966`, `CCG` |
| `SampleCount` | Samples whose JSON includes this repeat, with or without a genotype | `100` |
| `CalledAlleleCount` | Called alleles: 2 per diploid genotype, 1 per hemizygous one | `196` |
| `AllAlleleHistogram` | Allele size distribution | `15x:180,16x:16` |
| `ShortAlleleHistogram` | The same, but only counting each sample's shorter allele | `15x:95,16x:3` |
| `HemizygousAlleleHistogram` | The same, but for hemizygous calls (on chrX and chrY) | `15x:40,16x:2` |
| `BiallelicHistogram` | Number of samples with each biallelic genotype (a hemizygous `15` counts as `15/15`) | `15/15:85,15/16:10,16/16:3` |

These options add columns:

- **`--add-outlier-sample-id-columns`**: the IDs of the samples with the largest alleles, such as `20x:sampleA,18x:sampleB`.
- **`--add-consensus-sequence-column`**: how often each consensus allele sequence was seen. The column is empty at loci with more than one repeat, such as HTT, whose [consensus sequences](05_OutputJsonFiles.md#consensus-sequences) cover all of the repeats.
- **`--output-motif-occurrence-distributions`**: how many samples had each number of occurrences of each motif.

If ExpansionHunter was run with [motif composition](05_OutputJsonFiles.md#motif-composition) enabled, the table also has `MotifComposition` and `MotifPairs` columns.

To leave out samples or loci:

- **`--samples-to-exclude`** takes a TSV with a `SampleId` column (like the dashboard's export) or one ID per line. When you run a cohort in batches, pass it to each batch run.
- **`--loci-to-exclude`** takes a TSV with a `LocusId` column or one LocusId per line, and leaves out each listed locus.
- **`-L HTT,ATXN1`** keeps only the listed loci.

`SampleCount` and the histograms don't include samples whose JSON lacks a given locus, which is common if ExpansionHunter was run with `--skip-hom-ref`, `--skip-missing-genotypes` or `--genotyping-approach only-quick`. A warning is printed for these samples. To include them, pass in the catalog that was used to run ExpansionHunter:

```
generate_multisample_tsv --catalog catalog.json -o cohort --input-paths-file json_paths.txt
```

- A catalog locus that isn't in the JSON then counts as a reference call or a missing call, [the same way as in `generate_multisample_qc_stats`](#samples-run-with-options-that-leave-loci-out). The motif composition and consensus sequence columns still include only the samples whose JSON has the locus.
- When you run a cohort in batches, pass `--catalog` to each batch run.
- `--catalog` can't be combined with `--allow-overlapping-samples`.

To run a large cohort in batches:

```
generate_multisample_tsv -o batch1 --samples-to-exclude ... --loci-to-exclude ... --input-paths-file batch1_json_paths.txt
generate_multisample_tsv -o batch2 --samples-to-exclude ... --loci-to-exclude ... --input-paths-file batch2_json_paths.txt
generate_multisample_tsv -o cohort batch1.tsv.gz batch2.tsv.gz
```

## Check for pathogenic RFC1 expansions: `check_for_pathogenic_RFC1_expansions`

```
check_for_pathogenic_RFC1_expansions --threads 8 -o rfc1_check.json --input-paths-file json_paths.txt
```

- **Input**: output JSONs of ExpansionHunter 7.0.0 or later, as local or `gs://` paths, from a run with:
  - a catalog that has the RFC1 locus with motif `AARRG`, such as this repository's [known disease loci catalogs](../catalogs) for hg38, hg19 or CHM13
  - `--output-motif-composition all-loci` (or `loci-with-non-ref-motifs`), or `"OutputMotifComposition": true` at the RFC1 locus in the catalog.
- **Output**: a JSON file with a summary and these lists, based on STRchive's CANVAS_RFC1 motif annotations:
  - `CandidateDiagnoses`: both alleles expanded with pathogenic motifs (AAGGG, ACAGG, AAAGG, CAGGG)
  - `BiallelicExpansionsOfUncertainSignificance`: both alleles expanded with non-reference motifs of uncertain significance
  - `Carriers`: one expanded allele with a non-reference motif
  - `SamplesWithoutRFC1Call`: samples whose RFC1 record (or JSON) couldn't be assessed
- **Caveats**: short reads can't accurately tell apart intermediate expansions from pathogenic ones, so confirm candidate diagnoses orthogonally. Calls that rely on AAAGG are flagged with `PathogenicLabelDependsOnAAAGG`.
- **Long reads**: [str-analysis](https://github.com/broadinstitute/str-analysis) has a similar program for TRGT VCFs, `check_TRGT_vcf_for_pathogenic_RFC1_expansions.py`.
