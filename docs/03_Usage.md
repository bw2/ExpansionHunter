# Usage

ExpansionHunter requires the following inputs:
1. A BAM or a CRAM file containing aligned reads, ideally from a PCR-free WGS sample. It must be sorted and indexed.
2. A FASTA file with a reference genome assembly (which must be the same as the one used to align the reads).
3. A [catalog file](04_VariantCatalogFiles.md).

The reads and the reference can be local files or [URLs](#url-support). Here is a template with the names of the required parameters.

```bash
ExpansionHunter --reads <aligned reads BAM/CRAM file/URL> \
                --reference <reference genome FASTA file/URL> \
                --catalog <JSON file specifying variants to genotype> \
                --output-prefix <Prefix for the output files>
```

ExpansionHunter writes these files:

* `<output-prefix>.json` has the genotypes and all other results, such as quality metrics, consensus sequences and read visualization data (see [Output JSON files](05_OutputJsonFiles.md)).
* `<output-prefix>.vcf` has the genotypes, but not most of the other results (see [Output VCF files](06_OutputVcfFiles.md)).
* `<output-prefix>.<LocusId>.svg` is a read visualization image. It is written only for loci where read visualization output is enabled in the input catalog or through `--plot-all`. If a locus has a different genotype with off-target reads, there will also be an image named `<output-prefix>.<LocusId>.with_offtarget_reads.svg`.
* `<output-prefix>_realigned.bam` has the reads that overlap or are close to each variant, realigned. It is written only with `--enable-bamlet-output`.

## Optional arguments

`ExpansionHunter --help` prints the full list of options with brief explanations, and `ExpansionHunter --version` prints the version.

### Choosing loci

* `-l`, `--locus <arg>` Genotypes only the locus with this `LocusId`, or several loci given as a comma-separated list (e.g. `--locus HTT,FMR1`).
* `-L`, `--region <arg>` Genotypes only the loci that overlap this genomic region, which can be an interval (e.g. `chr1:1000-2000`) or a whole chromosome (e.g. `chr1`).
* `-b`, `--sort-catalog-by <position|id|none>` Sorts the catalog by genomic position (the default) or by `LocusId`, or keeps the order of the catalog file. `optimized-streaming` mode only works with `position`.
* `-s`, `--start-with <int>` Skips this many loci at the start of the sorted catalog. Set to 0 by default. This is applied after `--locus` and `--region`.
* `-n`, `--n-loci <int>` Genotypes only this many loci, counted after `--start-with`. Set to 0 by default, which means all of them. Together with `--start-with`, this can be used to split a catalog across several runs.

### Sample

* `--sample-id <arg>` Specifies the sample id written to the output VCF sample column and the JSON `SampleParameters.SampleId` field. Defaults to the `--reads` filename prefix (e.g. `NA12878` for `/data/NA12878.cram`).
* `--sex <arg>` Specifies the sex of the sample as either `female` (default) or `male`. This parameter only affects repeats on sex chromosomes. Loci with `"IsInsidePseudoautosomalRegion": true` specified in their catalog definition will be genotyped as diploid in both male and female samples. See [Catalog files](04_VariantCatalogFiles.md).
* `--reads-index <BAM/CRAM index file/URL>` Specifies the BAM/CRAM index file path or URL explicitly, instead of auto-detecting it from the `--reads` path. This is useful when the index file is in a different location than the reads file, or when using cloud URLs where auto-detection may not work.

### Genotyping

* `--analysis-mode <mode>` Specifies the analysis mode: `seeking` (default), `streaming` or `optimized-streaming` (recommended for catalogs > ~2,000 loci).
* `--genotyping-approach <auto|only-quick|only-full>` Selects the genotyping algorithm `optimized-streaming` mode runs on each locus. `auto` (the default) uses the quick spanning-read heuristics wherever it thinks it can accurately genotype a locus using only spanning reads, and falls back on the original full ExpansionHunter genotyping algorithm where the read data indicates that spanning reads won't be enough. `only-full` runs the full genotyping algorithm on every locus. `only-quick` never falls back on the full ExpansionHunter genotyping algorithm, resulting in no-calls for large expansions, loci with no spanning reads, and loci with several repeats (e.g. HTT). It is provided mainly for benchmarking or debugging purposes. Under every approach, `RareRepeat` loci that list `OfftargetRegions` are genotyped by the full genotyper. See [Optimized-streaming mode](#optimized-streaming-mode) below.
* `--min-locus-coverage <float>` Specifies the minimum read coverage depth at loci on diploid chromosomes required to attempt genotyping. Automatically reduced to half for loci on haploid chromosomes. The locus will be skipped if the coverage falls below this value. Set to 4 by default. In `optimized-streaming` mode, it applies only to the loci genotyped by the full genotyper: the quick genotyper calls a locus from its spanning reads at any depth.
* `--region-extension-length <int>` Specifies how far from the locus to search for informative reads, and how long the reference flanks of the locus are. It does not extend the catalog's `OfftargetRegions`. Must be between 500 and 1500. Set to 1000 by default.
* `--max-locus-width-in-read-lengths <float>` Skips loci whose reference region is wider than this many times the read length. For example, `1.5` skips loci wider than 225 bp when the reads are 150 bp long. Set to 2 by default; set to 0 to genotype loci of any width. Alleles longer than a read are sized from read counts, so their sizes are approximate, and alleles longer than the DNA fragments (often ~450 bp) usually come out too short. This means that at a very wide locus, even a reference-size allele can look like a contraction. Skipped loci are listed in the JSON output with a `LocusSkippedReason` of `reference_region_is_too_wide` (see [Skipped locus records](05_OutputJsonFiles.md#skipped-locus-records)). This option doesn't affect loci whose motif is longer than half the read length, which are always skipped.
* `--max-depth <int>` Caps the average read depth processed at each locus in `optimized-streaming` mode using reservoir sampling. This keeps extremely high-coverage loci (e.g. centromeric/satellite repeats), where millions of reads can pile up, from slowing down processing and using a lot of memory. `RareRepeat` loci that list `OfftargetRegions` are not capped. Set to 150 by default; set to 0 to disable the cap.
* `--discover-offtarget-regions` Enables off-target region discovery for all loci that consist of a single repeat, except those that specify `OfftargetRegions` in the catalog. This feature is based on the [STRipy](https://onlinelibrary.wiley.com/doi/10.1002/humu.24382) approach to dynamically identifying off-target regions by finding where the in-repeat mates of reads near the locus aligned. Enabling this option adds a second genotype to the output, `GenotypeWithOfftargetReads`, that takes into account in-repeat read pairs found at these off-target regions. When `GenotypeWithOfftargetReads` differs from `Genotype` and read visualization output is enabled, separate read visualizations are produced: `CompressedReadVizWithOfftargetReads`, and an image `<output-prefix>.<LocusId>.with_offtarget_reads.svg` when plotting is enabled. `Genotype` and the rest of the output stay the same.

  Discovery can also be enabled for specific loci by adding `"DiscoverOfftargetRegions": true` to their catalog record. This is the only way to enable it for loci with several variants, such as adjacent repeats (e.g. `(A)*(GAA)*`), where the value should be specified as a list (`"DiscoverOfftargetRegions": [false, true]`).

  Discovery is supported in all analysis modes. In `optimized-streaming` mode, it runs only at loci that are genotyped by the full genotyper and don't hit the `--max-depth` cap. See [Catalog files](04_VariantCatalogFiles.md) and [Off-target region discovery](05_OutputJsonFiles.md#off-target-region-discovery).
* `--disable-offtarget-discovery` Turns off off-target region discovery at every locus, overriding `"DiscoverOfftargetRegions": true` settings in the catalog. It can't be combined with `--discover-offtarget-regions`.
* `--genotype-quality-model <file>` Uses a different model file (`.json` or `.json.gz`) instead of the built-in one to compute the `pOk`, `pTooShort`, `pTooLong` and `PredictedLengthCorrectionFactor` fields (see [Genotype-quality model predictions](07_AlleleQualityMetrics.md#genotype-quality-model-predictions)).
* `--aligner <arg>` Kept so that existing commands with `--aligner dag-aligner` (the default) still work. The `path-aligner` option of earlier versions was removed, and any other value is an error.

### Output

* `-z`, `--compress-output-files` Compresses the VCF and JSON output files, and adds `.gz` to the filenames.
* `--skip-hom-ref` Leaves loci with a homozygous reference genotype out of the VCF and JSON output files, reducing their size. A locus with several repeats (e.g. the CAG and CCG repeats at HTT) is left out only if all of them are homozygous reference.
* `--skip-missing-genotypes` Leaves loci without a genotype (e.g. due to low coverage) out of the VCF and JSON output files. A locus with several repeats (e.g. the CAG and CCG repeats at HTT) is left out only if all of them are missing genotypes.
* `--copy-catalog-fields` Copies any extra annotation fields (e.g. `Gene`, `Inheritance` and `Diseases` in the catalogs in this repository) from the input catalog to the output JSON, so that you don't have to join them to the results yourself. By default, ExpansionHunter just ignores unexpected fields in the input catalog.
* `--plot-all` Generates an SVG read visualization image for every locus, instead of only for those selected by `PlotReadVisualization` in the catalog (see [Read visualization conditions](04_VariantCatalogFiles.md#read-visualization-conditions)).
* `--disable-all-plots` Doesn't generate any read visualization images, overriding `PlotReadVisualization` in the catalog. It can't be combined with `--plot-all`.
* `--output-motif-composition <all-loci|loci-with-non-ref-motifs|loci-with-known-motifs|never>` Adds the `MotifsInAllReads` and `MotifPairsInAllReads` fields to the JSON output, which record how many times different motifs (including the catalog motif), and pairs of adjacent motifs, were observed in the reads aligned to each locus. When reads can be unambiguously assigned to one or the other allele, per-allele counts are also reported. This is possible where the two allele sizes in a genotype differ by 2 or more repeats, or by 1 if at least 3 spanning reads support each size, and in the full genotyper also where they are the same but the consensus sequences of the two alleles differ (see [Motif composition](05_OutputJsonFiles.md#motif-composition)).

  `all-loci` adds it to every genotype whose motif size is 2 bp or longer and at most a third of the read length; `loci-with-non-ref-motifs` adds it only where the reads show a motif not present in the reference repeat sequence; `loci-with-known-motifs` adds it only to loci whose input catalog record has a non-empty `KnownMotifs` list, a new optional field that guides motif discovery (see [Catalog Field Definitions](04_VariantCatalogFiles.md#catalog-field-definitions)); `never` doesn't add it to any locus.

  Motif composition can also be enabled for specific loci by adding `"OutputMotifComposition": true` to their catalog record. This only takes effect when `--output-motif-composition` isn't specified, since the command line overrides the catalog.

  Compound locus definitions, such as the default HTT definition (`(CAG)*CAACAG(CCG)*`), are not supported.
* `--output-flanking-variants` Adds a `FlankingVariants` field to each haplotype in the JSON output, reporting the SNVs and indels in the flanks of each locus, along with the number of read pairs that support each variant allele. The variants are phased with the repeat alleles by assigning each read pair to a haplotype, based on the repeat allele it aligns to best, or on the alleles that it shares, at nearby variants, with read pairs that were assigned that way. Read pairs that can't be assigned are not counted. Only loci genotyped by the full genotyping algorithm get this field, so in `optimized-streaming` mode, add `--genotyping-approach only-full` to get it for every locus that contains only repeats (see [Flanking variants](05_OutputJsonFiles.md#flanking-variants)).
* `--disable-quality-metrics` Disables the computation of per-allele quality metrics if they are not needed. These include QD (quality by depth), strand bias, flank depth, insertion/deletion rates, and more (see [Allele quality metrics](07_AlleleQualityMetrics.md)). This leaves the metrics and `ReferenceRepeatPurity` out of the JSON output.
* `--disable-consensus-sequences` Leaves the consensus allele sequences (`ConsensusSequence` and `ConsensusSequenceReadSupport`) out of the output JSON. Everything else stays the same, except that `Haplotypes` entries with nothing left but the `AlleleSize` are left out too (see [Consensus sequences](05_OutputJsonFiles.md#consensus-sequences)).
* `--disable-compressed-readviz-output` Leaves the `CompressedReadViz` field out of the JSON output. By default, every full-genotyped repeat locus has this field, which is a lossless compressed representation of the data needed to generate the read visualization for its genotype. It can later be used to generate the actual image with `utils/compressed_read_viz.js` (see [Compressed read visualization](05_OutputJsonFiles.md#compressed-read-visualization)).
* `--enable-bamlet-output` Writes a "bamlet" BAM file, `<output-prefix>_realigned.bam`, containing the realigned reads that overlap or are close to each variant.

### Speed

* `--threads <int>` Specifies how many threads can be used to accelerate analysis of large catalogs. Set to 1 by default. Typically seeking mode can benefit from relatively high thread counts. `optimized-streaming` mode analyzes each chromosome on a single thread, so there is limited benefit beyond about 16 threads.
* `--resume` Makes an interrupted run restartable. Works with the `optimized-streaming` analysis mode. See [Resuming an interrupted run](#resuming-an-interrupted-run) below. This is particularly useful when running in cloud environments on cheaper preemptible machines.
* `--cache-mates` Enables a cross-locus read cache in `seeking` mode to make it run faster on catalogs where many loci have the same motif (e.g. if your catalog contains mostly `CGG` and `CCG` repeats). Since in-repeat reads from all these loci will typically mismap to the same few places in the genome, caching the reads in memory reduces disk access latency. For large catalogs (> ~2k loci), it is still better to use `optimized-streaming` mode.

### Logging

* `--log-level <trace|debug|info|warn|error>` Specifies how much detail to print while running. Set to `info` by default.
* `--output-genotype-timing` Adds a `GenotypingTimeMillis` field to the JSON output, with the CPU time that was spent on genotyping each locus. Works only in `optimized-streaming` mode.

## URL support

`--reads`, `--reads-index` and `--reference` can be URLs. The catalog must be a local file. Supported protocols include ftp, https, s3, and gs (Google Cloud Storage). Access to S3 and Google Cloud buckets is configured using the URL syntax and environment variables supported by samtools/htslib. For private and requester-pays Google Cloud buckets, these are:

```bash
export GCS_OAUTH_TOKEN=$(gcloud auth application-default print-access-token)
export GCS_REQUESTER_PAYS_PROJECT=<your gcloud project>
```

## Analysis modes

Use `seeking` mode (the default) for small catalogs, such as the catalog of known disease-associated loci, and `optimized-streaming` mode for larger catalogs (> ~2,000 loci).

### Seeking mode

In seeking mode, alignment file indexing is used to seek specific read sets for the analysis of each variant. Seeking mode is recommended for analysis of small catalogs. This mode requires that the input BAM or CRAM file is already sorted and indexed.

### Optimized-streaming mode

`optimized-streaming` mode is like the original ExpansionHunter `streaming` mode, but uses much less memory (< 10 GB on 30x coverage BAMs) and speeds up analysis of large catalogs (> ~2k loci). It is based on two key ideas:

1. To keep memory usage low and independent of catalog size, it reads the BAM/CRAM file twice. The first pass caches all mate pairs that aligned far away (> 1 kb) from each other, which are a small subset of the reads kept in memory by the original single-pass `streaming` mode. The second pass then relies on this cache as it streams through the reads, genotyping all loci on the fly without needing to keep additional reads in memory. Since reading through a file sequentially is relatively fast (taking minutes rather than hours), this isn't much slower than a single pass.
2. To increase speed on large catalogs, it uses the observation that the typical individual only has non-reference TR genotypes at ~150k to 200k loci genome-wide (excluding homopolymers; computed using a catalog-free analysis of T2T assemblies), and fewer than ~10k of those genotypes have an allele that is different enough from the reference allele size that the genotype cannot be accurately computed using spanning reads alone (see [[Weisburd 2023](https://pubmed.ncbi.nlm.nih.gov/37214979/)]). Therefore, this optimization applies simple heuristics to detect which loci can be confidently genotyped using spanning reads. For those loci, it quickly computes their genotypes without running the full, computationally expensive ExpansionHunter genotyping algorithm. This takes care of 90+% of loci in large genome-wide catalogs, while maintaining overall accuracy within ~2% of the original algorithm (see [tool benchmark](https://broadinstitute.github.io/str-truth-set-v2/tool_comparison_viewer.html#?s=HG002&st=illumina&t=EHv5-bw2-optimized&c=31x&m=all&g=all&seqs=HG002&seqst=illumina&seqt=EHv5-bw2-optimized&seqc=31x&seqmet=edit_distance_bp&seqm=all&seqg=all)). To turn off the heuristic genotyping and run the full genotyping algorithm on every locus, add `--genotyping-approach only-full`.

This mode requires that the input BAM or CRAM file is sorted and indexed.

`RareRepeat` loci that list `OfftargetRegions` in the input catalog (none do in the catalogs in this repository) always go to the full genotyper with all of their reads, so that their off-target regions are always used. This applies under every `--genotyping-approach`, including `only-quick`, and these loci are not subject to the `--max-depth` cap.

### Streaming mode

The original single-pass streaming mode was removed in version 7. To keep existing commands working, `--analysis-mode streaming` is still accepted, and runs the closest equivalent:

```bash
--analysis-mode optimized-streaming --genotyping-approach only-full --max-depth 0
```

Like the original mode, this runs the full genotyper on every locus and doesn't cap the read depth. The differences are:

* The input BAM or CRAM file must be sorted and indexed, which the original mode didn't require.
* It uses much less memory, and the amount doesn't depend on the size of the catalog.
* It needs more disk space, since results are written to uncompressed temp files before being combined into the final output.
* In rare cases, the estimated size of a long allele differs slightly, since the two modes collect in-repeat reads a little differently.

`--genotyping-approach` and `--resume` can't be combined with `--analysis-mode streaming`. To use them, specify `--analysis-mode optimized-streaming` instead.

## Resuming an interrupted run

A run that is killed partway through (e.g. due to a preempted machine, Ctrl-C, an out-of-memory error or some other crash) normally has to be started over from the beginning. Adding `--resume` to `--analysis-mode optimized-streaming` makes it restart from where it left off.

```bash
ExpansionHunter --reads sample.cram --reference reference.fa --catalog catalog.json \
  --output-prefix sample --analysis-mode optimized-streaming --threads 8 --resume
```

Resuming requires the following intermediate files to be kept until ExpansionHunter is run again (for example, copied back if the rerun happens on a different cloud machine):

```
<output-prefix>.processed_loci.txt
<output-prefix>.contig<N>.json
<output-prefix>.contig<N>.vcf
```

* `<output-prefix>.processed_loci.txt` lists the loci that have finished processing.
* `<output-prefix>.contig<N>.json` and `<output-prefix>.contig<N>.vcf` hold the results of the finished loci on one chromosome.

If `<output-prefix>.processed_loci.txt` is missing, the run starts over from the first locus. If a chromosome's temp files are missing, that chromosome's loci are genotyped again; other chromosomes are unaffected.

The temp files and the list are deleted once the final `.json` and `.vcf` files have been written, so a completed run leaves nothing extra behind. The final output is identical to what an uninterrupted run would have produced.

Things worth knowing:

* `--resume` does not work with `--analysis-mode seeking` or `--analysis-mode streaming`. 
* The resumed run must use the same catalog, reads, reference, sample, ExpansionHunter build and output-affecting options as the interrupted one. Otherwise, ExpansionHunter stops with an error. Delete `<output-prefix>.processed_loci.txt` (or use a different `--output-prefix`) to start over.
* Resuming skips the genotyping work, not the read scanning: the BAM/CRAM is still read from the beginning. On large catalogs genotyping dominates, so this is still a large saving.
* The temp files take up roughly as much disk space as the uncompressed output, even with `-z`, and are deleted only after the final output has been written. A run therefore needs space for both. This is the same with or without `--resume`.
* `--resume` cannot be combined with `--enable-bamlet-output`. 
