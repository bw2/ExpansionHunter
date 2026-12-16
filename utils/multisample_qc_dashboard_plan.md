# Plan: multi-sample QC stats file and interactive QC dashboard

Replaces `generate_multisample_qc_report.py` (static HTML report) with two scripts:

1. `generate_multisample_qc_stats.py`: combines ExpansionHunter JSONs into one QC stats file holding everything the plots
   need. Its outputs can be inputs again (tree combine).
2. `start_multisample_qc_dashboard.py`: reads one QC stats file and starts a local web server with an interactive
   dashboard for choosing the samples and loci to exclude, then exporting them as TSVs.

## Decisions made with the user (2026-11-10)

- Plots: only the ones in the 8 screenshots.
  - Samples: median locus coverage, median fragment length, read lengths table, call rate, reads disagreeing with
    homozygous calls, allele balance at heterozygous calls, sex check scatter, mean allele size minus reference size,
    heterozygosity rate, loci with the largest expansion, loci with the largest contraction, expansion to
    contraction ratio.
  - Loci: call rate and observed vs. expected heterozygosity.
  - Dropped: the pOk plots and the allele sizes by reference length plot. The data file therefore has no pOk
    histograms.
- Cutoffs always apply. A sample (locus) is excluded if any plot's cutoff excludes it. The exclusion list is the
  union over all plots.
- 2026-11-13: plots only get cutoffs on the sides where values point to a problem. The sample and locus call rates
  have only a lower cutoff; median fragment length and observed vs. expected (HWE) heterozygosity have none; median
  locus coverage keeps both (the user restored its upper cutoff). The read lengths table (MostCommonReadLength, now a
  sample metric) has an upper and a lower dashed red line that snap to the boundaries between its rows.
- 2026-11-13: the page and the docs call the cutoffs "thresholds" (the user's decision). The code keeps the word
  cutoff in its names and in the saved state's keys, so existing state files still load. The "Use every suggested
  sample/locus cutoff" buttons were dropped; "Reset every filtering threshold" turns every threshold off.
- 2026-11-15: "Reset every filtering threshold" was replaced by "Reset all sample thresholds" and "Reset all locus
  thresholds" under the excluded samples and loci tables, each next to a "Reset manually excluded samples" (or loci)
  button that undoes every hand choice, kept or excluded (the user's decision).
- Cutoff lines start at the plot edges, so nothing is excluded at first. The suggested cutoffs (Tukey fences with k =
  3, or 0.9 for the locus call rate) are drawn as faint guide lines, and the points beyond them are orange. A "Use
  suggested thresholds" button moves the lines onto them.
- Colors on each plot:
  - dark red: excluded by this plot's cutoff
  - pink: excluded by another plot's cutoff, or by hand
  - orange: beyond a suggested cutoff but not excluded
  - gray: everything else
- Selection: click, shift-click, box select and lasso select fill a separate list of selected points. Selected points
  are blue on every plot of their kind (sample plots or locus plots).
- Right-clicking a point (or a selection containing it) opens a menu with "Toggle exclusion status". Toggling sets a
  manual status that overrides the cutoffs, even when they move later, until it is toggled again or cleared ("Clear
  manual status"). Manually set points get a black outline. Their exported reason is "manually excluded".
- The reason text of each excluded sample or locus can be edited in the exclusion tables (pencil icon) before
  export, and reverted to the automatic text.
- The dashboard state is saved automatically for each input and restored when the dashboard is restarted on the same
  input. The state covers cutoffs, manual statuses, edited reasons, the sex check switch and the selection.

## Design changes I made (open to revision)

- Exported loci TSV: `LocusId`, `ReasonsForExclusion` (VariantId dropped 2026-11-15, the user's decision, since it
  always equals the LocusId once compound loci are left out). `generate_multisample_tsv.py --loci-to-exclude`
  matches the LocusId column only (user's decision, 2026-11-11), so excluding any repeat of a locus leaves out all of
  its repeats. Because of that, loci with more than one repeat (compound locus definitions, such as HTT's CAG and CCG
  repeats; 9 loci in the GREGoR catalog) are left out of the dashboard, including its expansion and contraction counts
  (user's decision, 2026-11-13). Exported samples TSV: `SampleId`, `ReasonsForExclusion`, which
  `--samples-to-exclude` reads.
- Sex check: there is no line to drag. Instead, a switch "Exclude samples whose coverage contradicts their reported
  sex" (off at first) acts as this plot's cutoff. Unusual karyotypes (such as XXY) are orange only. Reported sex is
  shown by marker shape, since color shows exclusion status.
- Locus metrics include every sample in the data file. Excluding a sample in the dashboard can't update them, because
  that would need per-sample data at every locus (O(samples x loci)). To recompute them, rerun
  `generate_multisample_qc_stats.py --samples-to-exclude <exported samples TSV>` and open the new data file.
- The largest-expansion and largest-contraction counts are computed by the dashboard when it loads the data file,
  from each repeat's largest and smallest allele and the number of samples that have it. That is the only
  cross-sample sample metric.

## QC stats file: `<prefix>.qc_stats.tsv.gz`

A gzipped text file with three parts:

```
##ExpansionHunterMultisampleQcStats	version=1
##SampleIds	<id>	<id>	...          every sample in the file (checked for duplicates before merging)
#Loci	LocusId	VariantId	ReferenceRegion	Motif	SampleCount	GenotypedSampleCount	CallRateSampleCount	CallRateGenotypedSampleCount	AlleleSizeHistogram	LargestAlleleSize	NumSamplesWithLargestAllele	OnlySampleWithLargestAllele	SmallestAlleleSize	NumSamplesWithSmallestAllele	OnlySampleWithSmallestAllele	DiploidGenotypedSampleCount	HeterozygousSampleCount
L	...                                 one row per repeat, in genomic order
#Samples	SampleId	Sex	Path	RepeatRecords	GenotypedRepeats	CallRate	MostCommonReadLength	MedianLocusCoverage	MedianFragmentLength	ChrXCoverageRatio	ChrYCoverageRatio	MeanDifferenceFromReference	AutosomalDiploidGenotypes	HeterozygosityRate	FractionOfReadsDisagreeingWithHomozygousCalls	MeanLongerAlleleReadFractionAtHeterozygousCalls
S	...                                 one row per sample
```

- The locus columns are counts and histograms that add up across inputs, plus the largest and smallest allele with
  the number of samples that have it (already in the current script). Merging two files merges the locus rows by
  genomic key, the same way as now.
- A sample row depends only on its own JSON. It is complete only once the JSON has been streamed to the end, so sample
  rows come after the loci. Merging files just copies their sample rows.
- Memory: one locus row per input, plus one sample's running totals per JSON input of a merge (at most 256 inputs per
  merge). It does not grow with the total number of samples.

## generate_multisample_qc_stats.py

```
generate_multisample_qc_stats.py [-o PREFIX] [-t THREADS] [--input-paths-file FILE]
                                [--samples-to-exclude FILE] [--show-progress-bar] INPUTS...
```

- Inputs: ExpansionHunter JSONs from any mode and/or `.qc_stats.tsv.gz` files from earlier runs, local or gs://. A JSON
  from seeking or streaming mode (loci sorted by LocusId) is first sorted into a temporary single-sample data file.
- With `--threads N`, inputs are split into shards by file size. Worker processes merge each shard into a temporary
  data file next to the output, and those are merged in rounds below the open-file limit. This reuses the helpers in
  `expansion_hunter_json_streaming_utils.py`.
- Errors:
  - a SampleId in more than one input
  - a JSON written with options that leave repeat records out
  - inputs with different motifs or regions for the same repeat
  - `--samples-to-exclude` listing a sample that is inside a data file input (only JSON inputs can be left out)
- The per-JSON sample totals and the locus merging are taken from `generate_multisample_qc_report.py`, minus pOk.
- `read_ids_to_exclude` and `leave_out_samples` move from `generate_multisample_tsv.py` into the shared utils module.

## start_multisample_qc_dashboard.py

```
start_multisample_qc_dashboard.py DATA_FILE [-o OUTPUT_PREFIX] [--port 8765] [--iqr-multiplier 3]
                                  [--min-two-allele-calls-for-observed-vs-expected-heterozygosity 10]
```

- At startup it reads the data file and computes:
  - sample metrics, including the expansion and contraction counts and the karyotype by coverage
  - locus call rate and observed vs. expected heterozygosity
  - suggested cutoffs
  - violin outlines and axis ticks (code reused from the current report)
- The server uses Python's standard library (no new dependency). It listens on 127.0.0.1 only and prints
  `http://127.0.0.1:<port>/?token=<random>`.
- Every request must carry the token, and the Host header must be 127.0.0.1 or localhost. This keeps other web pages
  in the browser from reading or changing the dashboard.
- Endpoints:
  - `GET /`: the page, `multisample_qc_dashboard.html`
  - `GET /plotly.js`: from the plotly package
  - `GET /data`: the plot data as JSON
  - `GET /state` and `POST /state`: the saved state
  - `POST /export`: writes a TSV and returns its path
- Files, with OUTPUT_PREFIX defaulting to DATA_FILE without `.qc_stats.tsv.gz`:
  - `<prefix>.samples_to_exclude.tsv` and `<prefix>.loci_to_exclude.tsv`, written by the export buttons
  - `<prefix>.qc_dashboard_state.json`, saved about a second after every change and when the page closes, and loaded
    at startup. It records the data file's path and the sample and repeat counts. If the data file has changed, IDs
    that are no longer present are dropped and a warning is printed.
- Page, laid out like the current report:
  - top bar with export buttons and save status
  - live summary (excluded samples and loci, and by which plot)
  - tables of excluded samples and loci (searchable, paginated, reasons editable with a pencil icon)
  - the list of selected points
  - sample sections, locus section, methods
- Each violin plot:
  - a half violin and a box (fixed)
  - all points, jittered the same way every time
  - faint suggested cutoff lines
  - a lower and an upper red cutoff line that can be dragged (Plotly editable shapes); a line dragged past the
    outermost point turns off
  - "Use suggested thresholds" and "Reset thresholds" buttons
- Plots are drawn when scrolled into view. Plots with more than 3,000 points use WebGL, so the 227k loci stay
  responsive.
- Exclusion status, reasons and colors are computed in the page's JavaScript. On export, the page sends the rows and
  the server writes them.

## Removed

`generate_multisample_qc_report.py`, `generate_multisample_qc_report_tests.py` and `multisample_qc_report_template.html`
are moved to a backup folder rather than deleted, since they were never committed.
`generate_multisample_tsv.py`'s help and the utils module's docstring are updated to name the new scripts.

## Tests

- `generate_multisample_qc_stats_tests.py`:
  - sample and locus rows from small JSONs
  - tree combine gives the same file as one merge
  - threads and merge rounds give the same file
  - duplicate samples, `--samples-to-exclude`, and rejected JSONs
- `start_multisample_qc_dashboard_tests.py`:
  - metrics: expansion credit, ties, too few genotyped samples, karyotypes, observed vs. expected heterozygosity
  - suggested cutoffs
  - token and Host checks
  - `/data`, `/state` round trip and restore, `/export` files
- In a browser (headless Playwright) on the 100 pilot genomes: no JavaScript errors, every plot drawn, then drag a
  cutoff, select, toggle with the right-click menu, edit a reason, export, restart and check the state comes back.
- Then `/code-review-until-done` on the new and changed files.
