[![Build](https://github.com/bw2/ExpansionHunter/actions/workflows/build.yml/badge.svg)](https://github.com/bw2/ExpansionHunter/actions/workflows/build.yml)
[![Docker Build](https://github.com/bw2/ExpansionHunter/actions/workflows/docker.yml/badge.svg)](https://github.com/bw2/ExpansionHunter/actions/workflows/docker.yml)

Latest docker image:

```
weisburd/expansion-hunter@sha256:316ade8889389331b88cd6b026a4857bb332e295990812415130aef0808b425d
```

### ExpansionHunter fork - under active development

Current version: ExpansionHunter-bw2 v6.0.0

This modified version of ExpansionHunter introduces the following new features:
- **New analysis mode**:
  - `--analysis-mode optimized-streaming` is like the original `streaming` mode, but uses much less memory (< 10GB on 30x coverage BAMs) and significantly speeds up analysis of large catalogs (> ~10k loci) by introducing 2 key modifications:
    1.   It uses simple heuristics to detect which loci can be confidently genotyped using spanning reads alone. For these loci, it quickly computes their genotypes without running the full computationally-expensive ExpansionHunter genotyping algorithm. Since any given individual has fewer than ~5k to 10k large expansions in their genome (see [[Weisburd 2023](https://pubmed.ncbi.nlm.nih.gov/37214979/)]), this heuristic-based genotyping handles 90+% of loci in genome-wide catalogs, while maintaining overall accuracy within ~2% of the original algorithm (see <a href="https://broadinstitute.github.io/str-truth-set-v2/tool_comparison_viewer.html#?s=HG002&st=illumina&t=EHv5-bw2-optimized&c=31x&m=2to6bp&g=all&seqs=HG002&seqst=illumina&seqt=EHv5-bw2-optimized&seqc=31x&seqmet=edit_distance_bp&seqm=2to6bp&seqg=all">tool benchmark</a>). If you'd like to use `optimized-streaming` mode without this heuristic shortcut, adding `--genotyping-approach only-full` turns it off and runs the full genotyping algorithm on every locus (this was previously provided as a separate `low-mem-streaming` analysis mode).
    2.    To keep memory usage low and independent of catalog size, this mode reads the BAM/CRAM file twice. The first pass caches all mate pairs that aligned far away (> 1 kb) from each other - a small subset of the reads kept in memory by the original single-pass `streaming` mode. The second pass then relies on this cache as it streams through the reads near the loci in the catalog (using the index to skip long stretches without loci), genotyping all loci on the fly without needing to keep additional reads in memory beyond the ones that aligned near the locus it's currently processing. Since reading through a file sequentially is relatively fast (taking minutes rather than hours), this two-pass approach isn't much slower than the single-pass approach used by the original `streaming` mode. 
  - `June 21, 2026`: reservoir sampling now further reduces processing time by downsampling reads at loci with extremely high read depth (see `--max-depth`).
- **Integrated read visualizations**: REViewer functionality is now built directly into ExpansionHunter, outputting SVG read pileup images without needing a separate post-processing step (see [VariantCatalog docs](docs/04_VariantCatalogFiles.md)).
  - `--plot-all` generates read visualizations for every locus
  - `--disable-all-plots` disables all image generation (overrides catalog settings)
  - `PlotReadVisualization` field in the variant catalog enables conditional image generation based on genotype thresholds (e.g. only visualize when long allele >= 400 repeats)
- **Per-allele quality metrics**: New `AlleleQualityMetrics` in JSON output provides detailed quality information for each allele (see [AlleleQualityMetrics docs](docs/07_AlleleQualityMetrics.md)).
  - Metrics include QD (quality by depth), strand bias, flank depth, insertion/deletion rates, and more
  - These metrics were used to train an **Allele Quality Score** model on a genome-wide tandem repeat truth set derived from the HG002 and CHM1_CHM13 T2T assemblies plus the assemblies of 50 1kGP/HPRC samples. This model adds 3 probabilities to the output - `pOk`, `pTooShort`, and `pTooLong` - predicting whether the called allele size is close to, shorter than, or longer than the true allele size. It also outputs the `PredictedLengthCorrectionFactor` - dividing ExpansionHunter's allele size by this factor should bring it closer to the true allele size, especially for the larger alleles that have 0 spanning reads. The factor is only written where `pOk` < 0.5 and is 1 elsewhere, because correcting calls the model is confident in mostly moves correct calls away from the truth. These 4 fields are not generated for `RareRepeat` variants at loci that specify `OfftargetRegions` (see [AlleleQualityMetrics docs](docs/07_AlleleQualityMetrics.md#genotype-quality-model-predictions)).
  - `--dont-output-quality-metrics` disables quality metrics computation if not needed
- **Consensus allele sequences**: Consensus nucleotide sequences are now reported for each allele. This is a simplistic first implementation that just collapses confidently-placed (i.e. darker-colored) reads within the REViewer visualization and takes the most common base at each position. Insertions and deletions within the reads are not incorporated into the consensus sequence. Also, any positions not covered by confidently-placed reads are reported as Ns (see [Consensus Sequences docs](docs/05_OutputJsonFiles.md#consensus-sequences)).
  - `--dont-output-consensus-sequences` disables consensus sequence computation if not needed
- **Repeat allele phasing**: For loci with more than one repeat (e.g. the CAG and CCG repeats at HTT), a new `RepeatAllelePhasing` record in the JSON output reports which allele of each repeat is on the same haplotype, along with how many read pairs support that pairing over the next-best one and whether the choice was a tie (see [Repeat allele phasing docs](docs/05_OutputJsonFiles.md#repeat-allele-phasing)).
- **Motif composition**: `--output-motif-composition all-loci` (or `loci-with-non-ref-motifs`, or `loci-with-known-motifs`) outputs how many times different motifs (including the catalog motif) were observed in the reads aligned to each locus. These counts are written to a new "MotifComposition" section in the output JSON and are reported per locus. When the two allele sizes in a genotype differ by 2 or more repeats and reads can be unambiguously assigned to one or the other allele based on repeat length, per-allele counts are also reported. Optionally, a "KnownMotifs" list can be added to the locus definition in the input catalog to guide motif discovery (see [Motif composition docs](docs/05_OutputJsonFiles.md#motif-composition)). Enabling motif composition output increases runtime by ~2% and doesn't affect memory usage. The output JSON file size increases by 5% to 10%.
- **Off-target region discovery**: `"DiscoverOfftargetRegions": true` in a locus's catalog record (at a locus with several variants, a list such as `[false, true]` that picks one of its repeats; or `--discover-offtarget-regions` for every locus whose only variant is a `Repeat` and that has no `OfftargetRegions`) finds, in each sample, the regions where in-repeat reads of a long expansion aligned elsewhere in the genome, and adds a second genotype, `GenotypeWithOfftargetReads`, that also counts the in-repeat read pairs found there (and those at the locus that `Genotype` drops because they have no flanking sequence). Where it differs from `Genotype`, it gets read visualizations of its own that show those read pairs (`CompressedReadVizWithOfftargetReads`, and an image `<output-prefix>.<LocusId>.with_offtarget_reads.svg` when plotting). `Genotype` and the rest of the output stay the same. In `optimized-streaming` mode, discovery runs only at loci genotyped by the full genotyper whose reads were not reservoir-sampled. `--disable-offtarget-discovery` turns it off everywhere (see [Off-target region discovery docs](docs/05_OutputJsonFiles.md#off-target-region-discovery)).
- **Flanking variants**: `--output-flanking-variants` reports the SNVs and indels in the flanks of each locus, along with the number of read pairs that support each variant allele, in a new "FlankingVariants" section of the output JSON. Read pairs are assigned to an allele by the REViewer algorithm and used to phase variant alleles with repeat alleles. For heterozygous repeat genotypes, only read pairs that can be unambiguously assigned to one or the other repeat allele are counted in the output (see [Flanking variants docs](docs/05_OutputJsonFiles.md#flanking-variants)).
- **RFC1 motif analysis enabled by default**: The RFC1 motif analysis classifies each sample as `normal`, `potential carrier`, `carrier` or `affected` for the biallelic RFC1 repeat expansions that cause CANVAS, from the motifs in the reads at RFC1. It counts `AAGGG` and `ACAGG` as pathogenic, and is described and validated against repeat-primed PCR and Southern blot in [[Sullivan et al. 2024](https://doi.org/10.1101/2024.02.28.24303510)]. In the original ExpansionHunter, it runs only when a catalog record sets `"RFC1MotifAnalysis": true`, which Illumina's own catalogs don't do. Here it is enabled by default for the RFC1 locus, which is recognized by its definition in Illumina's catalog: `(AARRG)*` at `chr4:39348424-39348479` in hg38, or at its liftover to hg19 or CHM13 v2.0, with or without the `chr` prefix. Its result is written to a new `RFC1MotifAnalysis` record in the output JSON. Setting `"RFC1MotifAnalysis": false` in the catalog turns it off; other values of that field are ignored (see [VariantCatalog docs](docs/04_VariantCatalogFiles.md)).
- **Misc. new convenience features and options**:
  - supports gzip-compressed input catalogs, and provides a `-z` option to compress the output files
  - **Converts N chars error to a warning**: changes `Flanks can contain at most 5 characters N but found x Ns` from an error to a warning. ExpansionHunter now just prints this warning and skips the offending locus instead of exiting.
  - `--start-with`, `--n-loci`, and `--sort-catalog-by` options allow processing a fixed number of loci from the input catalog
  - `--locus` for filtering the input catalog to specific LocusId(s)
  - `--reads-index` explicitly specifies the BAM/CRAM index file path or URL, useful when the index is in a different location than the reads file or when auto-detection doesn't work with cloud URLs
  - `--region` for filtering the input catalog to a specific genomic interval
  - `--skip-hom-ref` doesn't output results for loci where the genotype is homozygous reference, reducing output file size
  - `--skip-missing-genotypes` doesn't output results for loci with a missing genotype (e.g. due to low coverage)
  - `--copy-catalog-fields` copies extra annotation fields (e.g. Gene, Diseases) from the input catalog to the output JSON. By default, ExpansionHunter simply ignores custom fields in the input catalog. 
  - `--enable-bamlet-output` writes a "bamlet" BAM file containing the realigned reads for each locus
  - `--genotyping-approach <auto|only-quick|only-full>` selects which genotyper(s) `optimized-streaming` mode runs on each locus. `auto` (the default) uses the quick spanning-read heuristic where it can confidently genotype a locus, while using the full genotyping algorithm elsewhere. `only-quick` skips full genotyping (except at `RareRepeat` loci that list `OfftargetRegions`, which are always genotyped as in `seeking` mode) and is provided mainly for benchmarking or debugging purposes. `only-full` runs the full genotyping algorithm on every locus (previously `only-full` was implemented as a separate `--analysis-mode` called `low-mem-streaming`).
  - `--cache-mates` enables a cross-locus read cache in `seeking` analysis mode to make it run faster on catalogs where many loci have the same motif (e.g. if your catalog contains mostly `CGG` and `CCG` repeats). Since in-repeat reads from all these loci will typically mismap to the same few places in the genome, caching the reads in-memory can substantially reduce disk access latency. For large catalogs (> ~5k loci), it is still better to use `optimized-streaming`. In `optimized-streaming` mode, the cache is used only for `RareRepeat` loci that list `OfftargetRegions`, since they are genotyped as in `seeking` mode, and for off-target region discovery. 
  - `--max-depth` (default `150`) caps the average read depth processed at each locus in `optimized-streaming` mode using reservoir sampling, so the number of reads kept grows with the width of the locus window (reference regions plus flanks) rather than being a fixed count. This bounds memory and runtime at extremely high-coverage loci (e.g. centromeric/satellite repeats) where millions of reads can pile up and slow down processing. At a locus that reaches the limit, read pairs flagged as duplicates or as failing quality checks are kept only where there aren't enough read pairs without either flag. `RareRepeat` loci that list `OfftargetRegions` are not capped, since they are genotyped as in `seeking` mode. Set to `0` to disable the cap.
- **Input BAM or FASTA can be read directly from cloud buckets**: allows direct access to remote BAM/CRAM or reference FASTA files in Google Cloud Storage or S3 via functionality provided by htslib 
  - for access to private buckets, set environment variable:  
    `export GCS_OAUTH_TOKEN=$(gcloud auth application-default print-access-token)`
  - for access to requester-pays buckets, also set environment variable:  
    `export GCS_REQUESTER_PAYS_PROJECT=<your gcloud project>`


Thank you to [@maarten-k](https://github.com/maarten-k) for testing out early versions and introducing substantial optimizations to the build process.

### Citation
If you use this modified version of ExpansionHunter, in addition to citing the original ExpansionHunter paper [[1](https://academic.oup.com/bioinformatics/article/35/22/4754/5499079)], please cite:
```
Insights from a genome-wide truth set of tandem repeat variation
Ben Weisburd, Grace Tiao, Heidi L. Rehm
bioRxiv 2023.05.05.539588; doi: https://doi.org/10.1101/2023.05.05.539588
```

---


# Expansion Hunter: a tool for estimating repeat sizes

There are a number of regions in the human genome consisting of repetitions of
short unit sequence (commonly a trimer). Such repeat regions can expand to a
size much larger than the read length and thereby cause a disease.
[Fragile X Syndrome](https://en.wikipedia.org/wiki/Fragile_X_syndrome),
[ALS](https://en.wikipedia.org/wiki/Amyotrophic_lateral_sclerosis), and
[Huntington's Disease](https://en.wikipedia.org/wiki/Huntington%27s_disease)
are well known examples.

Expansion Hunter aims to estimate sizes of such repeats by performing a targeted
search through a BAM/CRAM file for reads that span, flank, and are fully
contained in each repeat.

Linux and macOS operating systems are currently supported.

## License

Expansion Hunter is provided under the terms and conditions of the
[Apache License Version 2.0](LICENSE.txt). It relies on several third party
packages provided under other open source licenses, please see
[COPYRIGHT.txt](COPYRIGHT.txt) for additional details.

## Documentation

Installation instructions, usage guide, and description of file formats are
contained in the [docs folder](docs/01_Introduction.md).

## Companion tools and resources

- [A genome-wide STR catalog](https://github.com/Illumina/RepeatCatalogs)
  containing polymorphic repeats with similar properties to known pathogenic and
  functional STRs
- [REViewer](https://github.com/Illumina/REViewer), a tool for visualizing
  alignments of reads in regions containing tandem repeats

## Method

The method is described in the following papers:

- Egor Dolzhenko, Joke van Vugt, Richard Shaw, Mitch Bekritsky, and others,
  [Detection of long repeat expansions from PCR-free whole-genome sequence data](http://genome.cshlp.org/content/27/11/1895),
  Genome Research 2017

- Egor Dolzhenko, Viraj Deshpande, Felix Schlesinger, Peter Krusche, Roman Petrovski, and others,
[ExpansionHunter: A sequence-graph based tool to analyze variation in short tandem repeat regions](https://academic.oup.com/bioinformatics/article/doi/10.1093/bioinformatics/btz431/5499079),
Bioinformatics 2019
