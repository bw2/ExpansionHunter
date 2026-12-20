# Multi-sample utilities

Scripts for turning many samples' ExpansionHunter output JSONs into one cohort table, after leaving out the samples
and loci that fail quality control (QC). The intended order is:

1. **QC stats**: `generate_multisample_qc_stats.py` combines ExpansionHunter's per-sample output JSONs into one
   QC stats file.
2. **Choose what to exclude**: `start_multisample_qc_dashboard.py` opens that QC stats file in an interactive dashboard,
   where you set thresholds, review outliers, and export the samples and loci to exclude from subsequent analyses.
3. **Combine**: `generate_multisample_tsv.py` combines the same ExpansionHunter per-sample output JSONs into one table with a row per locus, optionally leaving out QC-failing samples and loci.

Each script's `--help` describes its options and output columns in full. Install the packages they need with
`pip3 install -r requirements.txt`.

## 1. Compute QC stats: `generate_multisample_qc_stats.py`

```
python3 generate_multisample_qc_stats.py --threads 8 --show-progress-bar -o cohort --input-paths-file json_paths.txt
```

- **Input**: ExpansionHunter output JSONs (`.json`, `.json.gz`, `.json.bgz`) from any of its analysis modes, as local
  paths or `gs://` paths, which are streamed rather than downloaded. `--input-paths-file` takes a file with one path
  per line.
- **Output**: `<prefix>.qc_stats.tsv.gz`, a gzipped text file with:
  
  - one row per repeat: totals across the samples, such as how many samples were genotyped and the allele sizes seen
  - one row per sample: metrics computed from that sample's JSON, such as call rate, coverage, fragment length, chrX and
    chrY coverage, heterozygosity, and read-based estimates of contamination and allele balance
- **Memory** does not grow with the number of samples. With `--threads N`, N processes each merge a share of the inputs, and their results are then merged.
- **Large cohorts**: a QC stats file can itself be an input, so you can run one job per batch of JSONs and then combine
  the batch files. The result is the same as one run over all the ExpansionHunter JSONs:

  ```
  python3 generate_multisample_qc_stats.py --threads 16 -o batch1 --input-paths-file batch1_json_paths.txt
  python3 generate_multisample_qc_stats.py --threads 16 -o batch2 --input-paths-file batch2_json_paths.txt
  python3 generate_multisample_qc_stats.py -o cohort batch1.qc_stats.tsv.gz batch2.qc_stats.tsv.gz
  ```

- A sample ID that appears in more than one input is an error.

## 2. Choose samples and loci to exclude: `start_multisample_qc_dashboard.py`

```
python3 start_multisample_qc_dashboard.py cohort.qc_stats.tsv.gz
```

The script reads the QC stats file and starts a local web server (no data is shared with any remote or 3rd party servers). It prints a URL to open in your browser.

- **What it shows**: one plot per metric, for samples and for loci. 
- **Thresholds**: drag a plot's red threshold lines to exclude the points beyond them, or click "Use suggested
  thresholds". A sample or locus is excluded if any plot's threshold excludes it. "Reset thresholds" turns a plot's
  thresholds off, and "Reset all sample thresholds" and "Reset all locus thresholds", under the excluded samples and
  loci tables, turn off all of them. "Reset manually excluded samples" (or loci) undoes every choice made by hand.
- **Overriding the thresholds**: shift-click on a point, or shift-drag to select multiple points, then right-click and choose
  "Toggle whether these samples are on the Excluded list". This includes or excludes those points regardless of the thresholds.
- **Reasons**: each exclusion gets a reason, such as "Call rate 0.62 < 0.9". You can edit it in the exclusion tables
  (pencil icon) before exporting.
- **Exports**: the "Export excluded samples" and "Export excluded loci" buttons write:
  - `<prefix>.samples_to_exclude.tsv`, with columns `SampleId`, `ReasonsForExclusion`
  - `<prefix>.loci_to_exclude.tsv`, with columns `LocusId`, `ReasonsForExclusion`
- **Saved state**: thresholds, toggles, edited reasons and selections are saved to `<prefix>.qc_dashboard_state.json`
  after every change. Starting the dashboard again with the same output prefix restores them.
- **Default prefix**: the QC stats file's path without `.qc_stats.tsv.gz`. Use `-o` to change it.

Things to know:

- **Loci with more than one repeat are left out of the dashboard.** These are compound locus definitions, such as
  HTT's CAG and CCG repeats. `generate_multisample_tsv.py --loci-to-exclude` leaves out whole loci, so excluding one
  of their repeats would also drop the others. To exclude such a locus, add its LocusId to the loci TSV by hand.
- **The locus metrics include every sample in the QC stats file**, including samples you exclude in the dashboard. To
  recompute them without the excluded samples:
  1. Rerun step 1 with `--samples-to-exclude cohort.samples_to_exclude.tsv` and a new `-o`.
  2. Open that file in the dashboard and choose the loci there.
  3. Use the samples TSV from the first dashboard and the loci TSV from the second in step 3.
- **The server listens on 127.0.0.1 only** and answers only requests that carry the token in the printed URL. To use
  the dashboard on a remote machine, forward the port over SSH (`ssh -L <port>:127.0.0.1:<port> <host>`).

## 3. Combine the samples: `generate_multisample_tsv.py`

```
python3 generate_multisample_tsv.py --threads 8 --show-progress-bar -o cohort --input-paths-file json_paths.txt \
    --samples-to-exclude cohort.samples_to_exclude.tsv --loci-to-exclude cohort.loci_to_exclude.tsv
```

- **Output**: `<prefix>.tsv.gz`, with one row per repeat. It has allele size histograms across the samples, and
  optional columns for outlier sample IDs, motif composition and consensus sequences.
- **`--samples-to-exclude`** takes a TSV with a `SampleId` column (like the dashboard's export) or one ID per line.
  - It can only leave samples out of JSON inputs, since an earlier run's TSV has its samples merged already.
  - When you combine a large cohort in batches, pass it to each batch run.
- **`--loci-to-exclude`** takes a TSV with a `LocusId` column or one LocusId per line. It matches loci by LocusId only
  and leaves out every repeat of each listed locus.
- **Warnings**: listed samples or loci that aren't in the inputs are reported.
- **Large cohorts**: as in step 1, the outputs can be combined again, so a cohort can be run in batches:

  ```
  python3 generate_multisample_tsv.py -o batch1 --samples-to-exclude ... --loci-to-exclude ... --input-paths-file batch1_json_paths.txt
  python3 generate_multisample_tsv.py -o cohort batch1.tsv.gz batch2.tsv.gz
  ```

## Other scripts

### Screen for pathogenic RFC1 expansions: `check_for_pathogenic_RFC1_expansions.py`

```
python3 check_for_pathogenic_RFC1_expansions.py --threads 8 -o rfc1_check.json \
    --input-paths-file json_paths.txt
```

- **Input**: ExpansionHunter output JSONs whose catalog has the standard RFC1 locus (`AARRG` at Illumina's RFC1
  coordinates on hg38, hg19 or CHM13), as local or `gs://` paths. Run ExpansionHunter with
  `--output-motif-composition all-loci` (or `loci-with-non-ref-motifs`): without MotifComposition, the script falls back
  to RFC1MotifAnalysis and ConsensusSequences and can miss motifs such as CAGGG and AAAGG. `--require-motif-composition`
  turns that fallback off.
- **Output**: a JSON file (default `RFC1_pathogenic_expansions.<N>_samples.json`) with a summary and these lists,
  based on STRchive's CANVAS_RFC1 motif annotations:
  - `CandidateDiagnoses`: both alleles expanded with pathogenic motifs (AAGGG, ACAGG, AAAGG, CAGGG)
  - `BiallelicExpansionsOfUncertainSignificance`: both alleles expanded with non-reference motifs of uncertain
    significance
  - `Carriers`: one expanded allele with a non-reference motif
  - `SamplesWithoutRFC1Call`: samples whose RFC1 record (or JSON) couldn't be assessed
- **Caveats**: short reads can't tell intermediate expansions from pathogenic ones, so confirm candidate diagnoses
  orthogonally. Calls that rely on AAAGG are flagged with `PathogenicLabelDependsOnAAAGG`.
- **Long-read counterpart**: `check_TRGT_vcf_for_pathogenic_RFC1_expansions.py` in
  [str-analysis](https://github.com/broadinstitute/str-analysis) writes the same sections from TRGT VCFs. Its
  `CandidateDiagnoses` need both alleles at STRchive's pathogenic size (400 repeat units, 600 with AAAGG), so a sample
  in `CandidateDiagnoses` here can be in its `BiallelicExpansionsOfUncertainSignificance`. Its `MotifGenotypeCall`
  joins per-allele labels such as `NO OUTLIER EXPANSION / PATHOGENIC EXPANSION` (see this script's docstring for how
  they map).
- `--samples-to-exclude` skips listed samples; the classification thresholds are options too (see `--help`).

### Score LongestPureSegments against truth: `evaluate_longest_pure_segments_vs_truth.py`

```
python3 evaluate_longest_pure_segments_vs_truth.py --truth HG002.tandem_repeat_genotypes.tsv.gz \
    --output-tsv per_value.tsv HG002.json.gz
```

- **Input**: ExpansionHunter JSONs with the `LongestPureSegments` field, and a truth TSV with `LocusId`,
  `Allele1Sequence` and `Allele2Sequence` columns (and optionally `Zygosity`). Only two-allele calls are scored.
- **Output**: printed tables of how often each per-allele LPS (longest pure segment) matches the truth haplotype's,
  how often the truth lies in `LPSRange`, and the mean absolute error. They are grouped by call source (fast path or
  full genotyper) and by whether the allele's MotifComposition contradicts its consensus sequence
  (`--min-occurrences-for-contradiction`, `--min-reads-for-contradiction`), and then by truth allele size minus
  reference size. `--output-tsv` also writes every scored value.

### Render `CompressedReadViz` read visualizations: `compressed_read_viz_viewer.html` and `compressed_read_viz.js`

- **`compressed_read_viz.js`**: Zero-dependency browser and Node.js decoder and SVG renderer for the
  `CompressedReadViz` field in ExpansionHunter output JSONs (`decodeCompressedReadViz`, `hydrateToLanePlots`,
  `renderSvg`). Supports classic REViewer colors, strand arrows, IGV-style strand coloring, softclip dimming,
  and an optional 2-panel split for collapsed homozygous loci.
- **`compressed_read_viz_viewer.html`**: Standalone browser viewer (open directly or serve alongside
  `compressed_read_viz.js`). Supports loading/dragging ExpansionHunter `.json` or `.json.gz` files (where a
  locus's `CompressedReadVizWithOfftargetReads` is listed as `<LocusId>.with_offtarget_reads`), pasting
  a single `CompressedReadViz` string, sharing via URL hash (`#<string>`), zooming, toggling strand views,
  and downloading SVGs.
- **`compressed_read_viz_tests.js`**: Unit and end-to-end SVG parity tests (`node utils/compressed_read_viz_tests.js`).

