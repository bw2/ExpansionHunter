[![CI](https://github.com/bw2/ExpansionHunter/actions/workflows/ci.yml/badge.svg)](https://github.com/bw2/ExpansionHunter/actions/workflows/ci.yml)
[![Docker Build](https://github.com/bw2/ExpansionHunter/actions/workflows/docker.yml/badge.svg)](https://github.com/bw2/ExpansionHunter/actions/workflows/docker.yml)

Latest Docker image:

```
weisburd/expansion-hunter@sha256:13c3e4c85329d64d692933577ae23764f2ed1b3274f88eb988f19b835ecbb765
```

# ExpansionHunter v7

A tool for genotyping tandem repeats (TRs) both at known disease-associated loci and across large genome-wide catalogs. 
It is currently the most accurate and fastest tool that can genotype alleles both shorter and longer than 150bp (see [benchmark](https://broadinstitute.github.io/str-truth-set-v2/tool_comparison_viewer.html)). 

This repo began as a fork of Illumina's last open-source release of [ExpansionHunter v5](https://github.com/Illumina/ExpansionHunter), and then added many new features (described below). It also introduced major optimizations (including conversion of the entire codebase to Rust), reducing the cost of processing large genome-wide catalogs like the [TRExplorer](https://trexplorer.broadinstitute.org) catalog (see `optimized-streaming` mode). 

| Catalogs | | | |
|---|---|---|---|
| Known disease-associated loci (last updated: 12/27/2026) | [hg38](catalogs/known_disease_loci.hg38.json) | [hg19](catalogs/known_disease_loci.hg19.json) | [CHM13](catalogs/known_disease_loci.chm13.json) |
| TRExplorer v2.1 genome-wide catalog | [hg38](https://github.com/broadinstitute/trexplorer-catalog/releases/tag/v2.1) | [hg19](https://github.com/broadinstitute/trexplorer-catalog/releases/tag/v2.1) | [CHM13](https://github.com/broadinstitute/trexplorer-catalog/releases/tag/v2.1) |

#### New Features:

- **New analysis mode**:
  
  - `--analysis-mode optimized-streaming` is like the original ExpansionHunter `streaming` mode, but uses much less memory (< 10GB on 30x coverage BAMs) and speeds up analysis of large catalogs (> ~2k loci) by introducing 2 key modifications:
    1.   It uses simple heuristics to detect which loci can be confidently genotyped using spanning reads alone. For these loci, it quickly computes their genotypes without running the full, computationally expensive ExpansionHunter genotyping algorithm. Since any given individual has fewer than ~5k to 10k large expansions in their genome (see [[Weisburd 2023](https://pubmed.ncbi.nlm.nih.gov/37214979/)]), this fast heuristic-based genotyping can take care of 90+% of loci in large genome-wide catalogs, while maintaining overall accuracy within ~2% of the original algorithm (see <a href="https://broadinstitute.github.io/str-truth-set-v2/tool_comparison_viewer.html#?s=HG002&st=illumina&t=EHv5-bw2-optimized&c=31x&m=all&g=all&seqs=HG002&seqst=illumina&seqt=EHv5-bw2-optimized&seqc=31x&seqmet=edit_distance_bp&seqm=all&seqg=all">tool benchmark</a>). If you'd like to use `optimized-streaming` mode without the heuristic genotyping, adding `--genotyping-approach only-full` turns it off and runs the full genotyping algorithm on every locus (this was previously provided as a separate `low-mem-streaming` analysis mode).
    2.   To keep memory usage low and independent of catalog size, this mode reads the BAM/CRAM file twice. The first pass caches all mate pairs that aligned far away (> 1 kb) from each other - a small subset of the reads kept in memory by the original single-pass `streaming` mode. The second pass then relies on this cache as it streams through the reads, genotyping all loci on the fly without needing to keep additional reads in memory. Since reading through a file sequentially is relatively fast (taking minutes rather than hours), this two-pass approach isn't much slower than the single-pass approach used by the original `streaming` mode. 
  
    **NOTE:**  `optimized-streaming` mode requires more disk space, since the output files are written to uncompressed temp files first, before being combined into the final output files.
  
- **Integrated read visualizations**: REViewer functionality is now built into ExpansionHunter, with options to directly output read pileup images (see [catalog docs](docs/04_VariantCatalogFiles.md)).
  - `--plot-all` generates read visualizations for every locus
  - `--disable-all-plots` disables all image generation (overrides catalog settings)
  - The input catalog now supports a per-locus `PlotReadVisualization` field which enables conditional image generation based on genotype thresholds (e.g. only generate an image when the long allele is ≥ 40 repeats at this locus)
  - A new `CompressedReadViz` field in the output JSON provides a lossless compressed representation of the data needed to generate the read visualization for a particular genotype. This string can later be used to generate the actual image (see `utils/compressed_read_viz.js`). This new output can be disabled with `--disable-compressed-readviz-output`
  
- **Per-allele quality metrics**: The new `Haplotypes` list in the JSON output provides detailed quality information for each allele (see [allele quality metrics docs](docs/07_AlleleQualityMetrics.md)).
  - Metrics include QD (quality by depth), strand bias, flank depth, insertion/deletion rates, and more
  - These metrics were used to train an **Allele Quality Score** model on a genome-wide tandem repeat truth set derived from the HG002 and CHM1_CHM13 T2T assemblies plus the assemblies of 50 1kGP/HPRC samples (see [Weisburd 2023](https://pubmed.ncbi.nlm.nih.gov/37214979/)). This model adds 3 probabilities to the JSON output: `pOk`, `pTooShort`, and `pTooLong`. These predict whether the called allele size is close to, shorter than, or longer than the true allele size. It also outputs the `PredictedLengthCorrectionFactor`. Dividing ExpansionHunter's allele size by this factor should bring it closer to the true allele size. The factor is only estimated where `pOk` < 0.5 and is 1 elsewhere (see [allele quality metrics docs](docs/07_AlleleQualityMetrics.md#genotype-quality-model-predictions)).
  - `--disable-quality-metrics` disables quality metrics computation if not needed
  
- **Consensus allele sequences**: Consensus nucleotide sequences are now reported for each allele. This is a simplistic first implementation that just collapses confidently placed (i.e. darker-colored) reads within the REViewer visualization and takes the most common base at each position. Insertions and deletions within the reads are not incorporated into the consensus sequence, except at loci with `QuickGenotype`, where it is built from the reads' original alignments instead. Also, any positions not covered by confidently placed reads are reported as Ns (see [Consensus Sequences docs](docs/05_OutputJsonFiles.md#consensus-sequences)). These outputs are primarily useful for assessing interruptions near the flanks and within alleles covered by spanning reads. At loci with more than one repeat (e.g. HTT), each haplotype gets one sequence that covers all of the repeats and the bases between them.
  - `--disable-consensus-sequences` leaves the consensus sequences out of the output JSON
  
- **Repeat allele phasing**: For loci with more than one repeat (e.g. the CAG and CCG repeats at HTT), the `Haplotypes` list in the JSON output shows which allele of each repeat is on the same haplotype, and a new `RepeatAllelePhasing` record reports how many read pairs support that pairing over the next-best one (see [Repeat allele phasing docs](docs/05_OutputJsonFiles.md#repeat-allele-phasing)).

- **Motif composition**: `--output-motif-composition all-loci` (or `loci-with-non-ref-motifs`, or `loci-with-known-motifs`) outputs how many times different motifs (including the catalog motif) were observed in the reads aligned to each locus. These counts are written to the new `MotifsInAllReads` and `MotifPairsInAllReads` fields of each locus in the output JSON. When reads can be unambiguously assigned to one or the other allele, per-allele counts are also reported. This is possible where the two allele sizes in a genotype differ by 2 or more repeats, or by 1 if at least 3 spanning reads support each size, and in the full genotyper also where they are the same but the consensus sequences of the two alleles differ. To enable it for specific loci only, add `"OutputMotifComposition": true` to their input catalog record instead. `--output-motif-composition` overrides this setting, and `--output-motif-composition never` turns the feature off everywhere. Optionally, a "KnownMotifs" list can be added to the locus definition in the input catalog to guide motif discovery (see [Motif composition docs](docs/05_OutputJsonFiles.md#motif-composition)).

- **Off-target region discovery**: based on the [STRipy](https://onlinelibrary.wiley.com/doi/10.1002/humu.24382) approach to dynamically identifying off-target regions by finding where the in-repeat mates of reads near the locus aligned. This feature can be enabled for specific loci by adding `"DiscoverOfftargetRegions": true` to their input catalog record. For locus definitions that specify adjacent repeats (e.g. `(A)*(GAA)*`), the value should be a list (`"DiscoverOfftargetRegions": [false, true]`). Alternatively, `--discover-offtarget-regions` enables it for all loci that consist of a single repeat (except those that explicitly specify `OfftargetRegions` in the input catalog). Enabling this feature adds a second genotype to the output, `GenotypeWithOfftargetReads`, that takes into account in-repeat read pairs found at these off-target regions. When `GenotypeWithOfftargetReads` differs from `Genotype` and read visualization output is enabled, separate read visualizations will be produced: both `CompressedReadVizWithOfftargetReads` and an image `<output-prefix>.<LocusId>.with_offtarget_reads.svg` when plotting is enabled. `Genotype` and the rest of the output stay the same regardless of whether this feature is enabled or not. In `optimized-streaming` mode, discovery runs only at loci that are genotyped by the full genotyper and don't hit the `--max-depth` cap. Specify `--disable-offtarget-discovery` to override `"DiscoverOfftargetRegions": true` settings via the command line (see [Off-target region discovery docs](docs/05_OutputJsonFiles.md#off-target-region-discovery)). `RareRepeat` loci that list `OfftargetRegions` in the catalog get the same separate outputs: unlike in the original ExpansionHunter, reads from the listed regions count only toward `GenotypeWithOfftargetReads`, not `Genotype` (see [docs](docs/05_OutputJsonFiles.md#loci-that-list-off-target-regions)).

- **Flanking variants**: `--output-flanking-variants` reports the SNVs and indels in the flanks of each locus, along with the number of read pairs that support each variant allele, in a new `FlankingVariants` field of each haplotype in the output JSON. The variants are phased with the repeat alleles by assigning each read pair to a haplotype, based on the repeat allele it aligns to best, or on the alleles that it shares, at nearby variants, with read pairs that were assigned that way. Read pairs that can't be assigned are not counted. Only loci genotyped by the full genotyping algorithm get this field, so in `optimized-streaming` mode, add `--genotyping-approach only-full` to get it for every locus that contains only repeats (see [Flanking variants docs](docs/05_OutputJsonFiles.md#flanking-variants)).

- **RFC1 motif analysis enabled by default**: The RFC1 motif analysis classifies each sample as `normal`, `potential carrier`, `carrier` or `affected` for the biallelic RFC1 repeat expansions that cause CANVAS, from the motifs in the reads at RFC1. It counts `AAGGG` and `ACAGG` as pathogenic, and is described and validated against repeat-primed PCR and Southern blot in [[Sullivan et al. 2024](https://doi.org/10.1101/2024.02.28.24303510)]. In the original ExpansionHunter, it runs only when a catalog record sets `"RFC1MotifAnalysis": true`, which Illumina's own catalogs don't do. Here it is enabled by default for the RFC1 locus, which is recognized by its definition in Illumina's catalog: `(AARRG)*` at `chr4:39348424-39348479` in hg38, or at its liftover to hg19 or CHM13 v2.0. Its result is written to a new `RFC1MotifAnalysis` record in the output JSON. Setting `"RFC1MotifAnalysis": false` in the catalog turns it off (see [catalog docs](docs/04_VariantCatalogFiles.md)).

- **Merging and QC utils**: This repo provides several general-purpose utilities for post-processing ExpansionHunter results:
  - `generate_multisample_tsv` combines the output JSONs of many samples into one table with allele size histograms for each repeat. 
  - `generate_multisample_qc_stats` computes quality control (QC) metrics, while `utils/start_multisample_qc_dashboard.py` shows them in an interactive dashboard. 
  - `check_for_pathogenic_RFC1_expansions` lists the samples with likely pathogenic RFC1 expansions (see [Merging and QC utils docs](docs/08_MergingAndQcUtils.md)).
  
- **Other new features and options**:
  - supports gzip-compressed input catalogs, and provides a `-z` option to compress the output files
  - `--start-with`, `--n-loci`, and `--sort-catalog-by` options allow processing a fixed number of loci from the input catalog
  - `--locus` for filtering the input catalog to specific LocusId(s)
  - `--reads-index` explicitly specifies the BAM/CRAM index file path or URL, for when the index is in a different location than the reads file or when auto-detection of the index file path doesn't work with cloud URLs
  - `--region` for filtering the input catalog to a specific genomic interval
  - `--skip-hom-ref` doesn't output results for loci where the genotype is homozygous reference, reducing output file size
  - `--skip-missing-genotypes` doesn't output results for loci with a missing genotype (e.g. due to low coverage)
  - `--copy-catalog-fields` copies extra annotation fields (e.g. Gene, Diseases) from the input catalog to the output JSON. By default, ExpansionHunter just ignores unexpected fields in the input catalog. 
  - `--enable-bamlet-output` writes a "bamlet" BAM file containing the realigned reads for each locus
  - `--genotyping-approach <auto|only-quick|only-full>` selects which genotyper(s) `optimized-streaming` mode runs on each locus. `auto` (the default) uses the quick spanning-read heuristic where it can confidently genotype a locus, while using the full genotyping algorithm elsewhere. `only-quick` skips full genotyping (except at `RareRepeat` loci that list `OfftargetRegions`, which always go to the full genotyper) and is provided mainly for benchmarking or debugging purposes. `only-full` runs the full genotyping algorithm on every locus (previously `only-full` was implemented as a separate `--analysis-mode` called `low-mem-streaming`).
  - `--cache-mates` enables a cross-locus read cache in `seeking` analysis mode to make it run faster on catalogs where many loci have the same motif (e.g. if your catalog contains mostly `CGG` and `CCG` repeats). Since in-repeat reads from all these loci will typically mismap to the same few places in the genome, caching the reads in memory can substantially reduce disk access latency. For large catalogs (> ~2k loci), it is still better to use `optimized-streaming`. In `optimized-streaming` mode, the cache is used only for reading off-target regions. 
  - `--max-locus-width-in-read-lengths` (default `2`) skips loci whose reference region is wider than this many times the read length. Set to `0` to genotype loci of any width.
  - `--max-depth` (default `150`) caps the average read depth processed at each locus in `optimized-streaming` mode using reservoir sampling. This bounds memory and runtime at extremely high-coverage loci (e.g. centromeric/satellite repeats) where millions of reads can pile up and slow down processing. At a locus that reaches the limit, read pairs flagged as duplicates or as failing quality checks are kept only where there aren't enough read pairs without either flag. `RareRepeat` loci that list `OfftargetRegions` are not capped. Set to `0` to disable the cap.
  - Converts the original `Flanks can contain at most 5 characters N but found x Ns` error to a warning. ExpansionHunter now just skips the offending locus after printing the warning instead of exiting, making it easier to generate and process large catalogs.
  
- **Input BAM or FASTA can be read directly from cloud buckets**: allows direct access to remote BAM/CRAM or reference FASTA files in Google Cloud Storage or S3 via functionality provided by htslib 
  - for access to private buckets, set this environment variable:  
    `export GCS_OAUTH_TOKEN=$(gcloud auth application-default print-access-token)`
  - for access to requester-pays buckets, also set this environment variable:  
    `export GCS_REQUESTER_PAYS_PROJECT=<your gcloud project>`

#### New JSON output fields:

These fields can be present in ExpansionHunter v7 [output JSON files](docs/05_OutputJsonFiles.md) and are new since Illumina's ExpansionHunter v5. 

| Field | Record | When it's written | Description |
| --- | --- | --- | --- |
| `Haplotypes` | locus | by default | [Everything that describes one allele](docs/05_OutputJsonFiles.md#haplotypes) (or one haplotype, at loci with more than one repeat). The next 5 rows list its fields |
| `Depth`, `QD`, `pOk`, `pTooShort`, `pTooLong`, etc. | haplotype | by default | [Quality metrics](docs/07_AlleleQualityMetrics.md) of the allele, including the predictions of the genotype-quality model. Disable with `--disable-quality-metrics` |
| `ConsensusSequence`, `ConsensusSequenceReadSupport` | haplotype | by default | [Consensus sequence](docs/05_OutputJsonFiles.md#consensus-sequences) of the allele (or haplotype), and the number of reads that support each base. Disable with `--disable-consensus-sequences` |
| `Motifs`, `MotifPairs` | haplotype | with `--output-motif-composition`, or `"OutputMotifComposition": true` in the catalog | [How many times each motif](docs/05_OutputJsonFiles.md#motif-composition) was seen in the reads of the allele |
| `LPS`, `LPSRange` | haplotype | same as `Motifs` | [Longest uninterrupted run](docs/05_OutputJsonFiles.md#longest-pure-segments) of each motif in the allele |
| `FlankingVariants`, `FlankingVariantsRegion` | haplotype | with `--output-flanking-variants` | [SNVs and indels in the flanks](docs/05_OutputJsonFiles.md#flanking-variants), and the number of the haplotype's read pairs that support each allele |
| `MotifsInAllReads`, `MotifPairsInAllReads` | locus | same as `Motifs` | How many times each motif was seen in all reads, including those that couldn't be assigned to an allele |
| `RepeatAllelePhasing` | locus | by&nbsp;default,&nbsp;at&nbsp;loci&nbsp;with more than one heterozygous repeat | [How strongly the reads support](docs/05_OutputJsonFiles.md#repeat-allele-phasing) the way the alleles are paired in `Haplotypes` |
| `CompressedReadViz` | locus | by default, except at loci with `QuickGenotype` | Compact string from which the [read visualization](docs/05_OutputJsonFiles.md#compressed-read-visualization) can be drawn. Disable with `--disable-compressed-readviz-output` |
| `MissingGenotypeReason` | repeat, small variant | if the `Genotype` field is missing | Why the `Genotype` field is absent: `low_coverage`, or `no_supporting_reads` (small variants only) |
| `LocusSkippedReason` | locus | if the locus was skipped | [Why the locus was skipped](docs/05_OutputJsonFiles.md#skipped-locus-records), including `only_quick` (when `--genotyping-approach only-quick` was used), `locus_definition_invalid_locus_structure`, etc. |
| `ReferenceRepeatPurity` | repeat | by default | Fraction of bases in the reference repeat that match a pure repeat of the motif. Disable with `--disable-quality-metrics` |
| `QuickGenotype` | repeat | `optimized-streaming` mode | `true` if the locus was genotyped by the quick heuristic instead of the full algorithm |
| `ReservoirSampling` | repeat | `optimized-streaming` mode | `true` if the locus reached the `--max-depth` limit, so only a random subset of its reads was used |
| `GenotypeWithOfftargetReads`, `GenotypeConfidenceInterval`<br>`WithOfftargetReads`, `CountOfOfftargetReadPairs` | repeat | with [off-target region discovery](docs/05_OutputJsonFiles.md#off-target-region-discovery) or [listed off-target regions](docs/05_OutputJsonFiles.md#loci-that-list-off-target-regions) | Second genotype that also counts in-repeat read pairs that didn't align to the locus, its confidence interval, and the number of those read pairs |
| `CompressedReadViz`<br>`WithOfftargetReads` | locus | if `GenotypeWithOfftargetReads` differs from `Genotype` | Same as `CompressedReadViz`, for the second genotype |
| `GenotypingTimeMillis` | repeat | with `--output-genotype-timing`, in `optimized-streaming` mode | CPU time spent on the locus, in milliseconds |
| `RunInfo` | top-level | always | ExpansionHunter version, analysis mode, number of threads, read length and command line |
| `RunStats` | top-level | always | Start and end time, runtime and peak memory use |

#### New catalog input fields:

These optional fields can be added to a locus in the [input catalog](docs/04_VariantCatalogFiles.md#catalog-field-definitions).

| Field | Value | Description |
| --- | --- | --- |
| `PlotReadVisualization` | list of conditions, e.g. `[{"If":"LongAllele", "Is": ">=", "Threshold": 40}]` | Generates a read visualization image if the genotype meets [any of the conditions](docs/04_VariantCatalogFiles.md#read-visualization-conditions). At loci that define multiple adjacent repeats, each condition also needs an `ApplyTo` list that selects which repeats are checked against that condition, e.g. `[true, false]` |
| `DiscoverOfftargetRegions` | `true` or `false`, or a list with one value per repeat, e.g. `[false, true]` | Turns on [off-target region discovery](docs/05_OutputJsonFiles.md#off-target-region-discovery) for the locus |
| `OutputMotifComposition` | `true` or `false` | Turns on [motif composition](docs/05_OutputJsonFiles.md#motif-composition) for the locus, unless `--output-motif-composition` is specified |
| `KnownMotifs` | list of motifs, e.g. `["CAA", "CCG"]` at a CAG locus | Motifs to expect at the locus when motif composition is enabled. With `--output-motif-composition loci-with-known-motifs`, only loci that have this list will get motif counts in the output. |
| `IsInsidePseudoautosomalRegion` | `true` or `false` | Set to `true` for chrX loci in a pseudoautosomal region, so that they are genotyped as diploid in male samples |

## Benchmarking

#### Cost of new features

This table shows how much each feature adds to the compressed output JSON file size, to CPU time and memory usage, relative to a run with that feature disabled. Off-target region discovery adds three fields to the output VCF file, and the other features don't change it.

| Feature | On by default | Output JSON size (gzipped) | CPU time | Memory |
| --- | --- | --- | --- | --- |
| Allele quality metrics | yes | +35% | +10% | +30 MB |
| Consensus sequences | yes | +9% | +1% | <3 MB |
| `CompressedReadViz` | yes | +16% | +1% | <3 MB |
| All three of the above | yes | +98% | +14% | +30 MB |
| `--output-motif-composition all-loci` | no | +22% | +7% | <3 MB |
| `--output-flanking-variants` | no | +2% | +3% | <3 MB |
| `--discover-offtarget-regions` | no | +1% to +21% | varies: +40% to over +1,000% | up to +135&nbsp;MB |

These numbers are from v7.0.0 in `optimized-streaming` mode on a 31x Illumina genome (HG002). They were measured using 108,153 loci on chr20 from the TRExplorer v1 catalog, including homopolymers. 

#### Runtime and memory by catalog size

These plots compare ExpansionHunter v7 in `optimized-streaming` mode with Illumina's ExpansionHunter v5 in `streaming` mode, HipSTR and GangSTR, on a 31x Illumina genome (HG002). Each catalog contains the most polymorphic loci from TRExplorer. CPU-hours are the run time multiplied by the number of threads (16 for v5, 1 for the other tools). Each line ends at the largest catalog size with results for that tool.

<img src="docs/images/runtime_by_catalog_size.png" width="800" alt="Line plot of runtime in CPU-hours by catalog size for ExpansionHunter v5 and v7, HipSTR and GangSTR. At 100,000 loci, v5 took 43.7 CPU-hours, and v7 and HipSTR each took 1.1.">

<img src="docs/images/memory_by_catalog_size.png" width="800" alt="Line plot of memory in GB by catalog size for ExpansionHunter v5 and v7, HipSTR and GangSTR. At 100,000 loci, v5 used 15.0 GB, v7 used 0.7 GB and HipSTR used 0.5 GB.">

NOTE: Memory is measured as the maximum resident set size (RSS).

## Citation

If you use this version of ExpansionHunter, please cite both the original ExpansionHunter paper:

- Dolzhenko E, Deshpande V, Schlesinger F, Krusche P, Petrovski R, Chen S, Emig-Agius D, Gross A, Narzisi G, Bowman B, Scheffler K, van Vugt JJFA, French C, Sanchis-Juan A, Ibáñez K, Tucci A, Lajoie BR, Veldink JH, Raymond FL, Taft RJ, Bentley DR, Eberle MA. 
  [ExpansionHunter: a sequence-graph-based tool to analyze variation in short tandem repeat regions](https://academic.oup.com/bioinformatics/article/doi/10.1093/bioinformatics/btz431/5499079).
  Bioinformatics. 2019 Nov 1;35(22):4754-4756. doi: 10.1093/bioinformatics/btz431. PMID: 31134279; PMCID: PMC6853681.

and:

* Weisburd B, Tiao G, Rehm HL. 
  [Insights from a genome-wide truth set of tandem repeat variation](https://doi.org/10.1101/2023.05.05.539588). 
  bioRxiv. 2023 May 8:2023.05.05.539588. doi: 10.1101/2023.05.05.539588. PMID: 37214979; PMCID: PMC10197592.



## License

[Apache License 2.0](LICENSE.txt)



## Documentation

Installation instructions, a usage guide, and descriptions of the file formats are contained in the [docs folder](docs/01_Introduction.md).
