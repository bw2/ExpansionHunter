# Utilities

This folder contains two tools that can be useful for reviewing ExpansionHunter's outputs:

- **QC dashboard**: `start_multisample_qc_dashboard.py` launches a local dashboard that displays the quality control (QC) metrics from one or more samples in a web browser. It also allows users to select and export a list of samples and/or loci to exclude from downstream analyses. Run with `--help` to see command-line options.
- **Read visualizations**: `compressed_read_viz_viewer.html` and `compressed_read_viz.js` render REViewer-style read visualizations from the `CompressedReadViz` string(s) within ExpansionHunter output JSONs.

See [Merging and QC utils](../docs/08_MergingAndQcUtils.md) for documentation on other utilities. 

Run `pip3 install -r requirements.txt` to install required dependencies.

---

## `start_multisample_qc_dashboard.py`

A QC dashboard that allows you to interactively review sample and locus QC plots, and optionally select samples and loci for exclusion from downstream analyses.

```
python3 start_multisample_qc_dashboard.py cohort.qc_stats.tsv.gz
```

This script reads the QC stats file written by `generate_multisample_qc_stats` (see step 1 in [Merging and QC utils](../docs/08_MergingAndQcUtils.md)) and starts a local web server (no data is shared with any remote or third-party servers). It prints a URL to open in your browser.

- **What it shows**: one plot per QC metric, for samples and for loci. 
- **Thresholds**: you can drag the red threshold lines within these plots to exclude points beyond them, or click "Use suggested thresholds". A sample or locus is marked as excluded if it exceeds one of these thresholds. "Reset thresholds" turns a plot's thresholds off, and "Reset all sample thresholds" and "Reset all locus thresholds", under the excluded samples and loci tables, turn off all of them. "Reset manually excluded samples" (or loci) undoes every manual selection of individual points on these plots.
- **Overriding the thresholds**: shift-click on a point, or shift-drag to select multiple points, then right-click and choose "Toggle whether these samples are on the Excluded list". This includes or excludes those points regardless of the thresholds.
- **Reasons**: each excluded point gets a note with the reason, such as "Call rate 0.62 < 0.9". You can edit these notes in the exclusion tables (pencil icon) before exporting.
- **Exports**: the "Export excluded samples" and "Export excluded loci" buttons write:
  - `<prefix>.samples_to_exclude.tsv`, with columns `SampleId`, `ReasonsForExclusion`
  - `<prefix>.loci_to_exclude.tsv`, with columns `LocusId`, `ReasonsForExclusion`
- **Saved state**: thresholds, toggles, edited reasons and selections are saved to `<prefix>.qc_dashboard_state.json` after every change. Starting the dashboard again with the same output prefix restores them.
- **Default prefix**: the QC stats file's path without `.qc_stats.tsv.gz`. Use `-o` to change it.

Things to know:

- **Loci with more than one repeat are left out of the dashboard.** These are compound locus definitions, such as HTT's CAG and CCG repeats.
  
- **The locus metrics include every sample in the QC stats file**, including samples you excluded via the dashboard. To recompute locus metrics without the excluded samples:
  
  1. Rerun `generate_multisample_qc_stats` with `--samples-to-exclude cohort.samples_to_exclude.tsv` and a new `-o`.
  2. Open that file in the dashboard and choose the loci there.
  3. Use the samples TSV from the first dashboard and the loci TSV from the second in `generate_multisample_tsv`.
  
- **The server listens on 127.0.0.1 only** and answers only requests that carry the token in the printed URL. To use the dashboard on a remote machine, forward the port over SSH (`ssh -L <port>:127.0.0.1:<port> <host>`).
  
  

---

## `compressed_read_viz_viewer.html` and `compressed_read_viz.js`

Render `CompressedReadViz` read visualizations. 

- **`compressed_read_viz.js`**: Zero-dependency browser and Node.js decoder and SVG renderer for the `CompressedReadViz` field in ExpansionHunter output JSONs (`decodeCompressedReadViz`, `hydrateToLanePlots`, `renderSvg`). Supports classic REViewer colors, strand arrows, IGV-style strand coloring, softclip dimming, and an optional 2-panel split for collapsed homozygous loci.
- **`compressed_read_viz_viewer.html`**: Standalone browser viewer (open directly or serve alongside `compressed_read_viz.js`). Supports loading/dragging ExpansionHunter `.json` or `.json.gz` files (where a locus's `CompressedReadVizWithOfftargetReads` is listed as `<LocusId>.with_offtarget_reads`), pasting a single `CompressedReadViz` string, sharing via URL hash (`#<string>`), zooming, toggling strand views, and downloading SVGs.

The unit and end-to-end tests of `compressed_read_viz.js` are in `tests/e2e` (from the top folder of the repository, run `node tests/e2e/compressed_read_viz_tests.js`).

