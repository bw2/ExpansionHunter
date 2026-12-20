# Usage

Expansion Hunter requires the following inputs:
1. A BAM or a CRAM file containing aligned reads from a PCR-free WGS sample.
    1. The BAM or CRAM file must be sorted, and must be indexed for every [analysis mode](#analysis-modes) except plain `streaming`.
    2. The BAM or CRAM file may be a local filesystem path or [URL](#url-support).
2. A FASTA file with a reference genome assembly (which must be the same as the one used to align the reads)
3. A [variant catalog file](04_VariantCatalogFiles.md).

Expansion Hunter outputs a VCF file and a JSON file with variant genotypes and
other useful information. It can also optionally output a BAMlet containing
alignments of reads that overlap or are located in close proximity to each
variant, but only if the `--enable-bamlet-output` flag is specified (see
[Optional arguments](#optional-arguments) below). The VCF and JSON files
are largely equivalent, but the JSON file may be easier to parse
programmatically. Here is a template with the names of the required parameters.

```bash
ExpansionHunter --reads <aligned reads BAM/CRAM file/URL> \
                --reference <reference genome FASTA file> \
                --catalog <JSON file specifying variants to genotype> \
                --output-prefix <Prefix for the output files>
```

## Optional arguments

In addition to the required program options listed above, there are a number of
optional arguments.

* `--sample-id <arg>` Specifies the sample id written to the output VCF sample
  column and the JSON `SampleParameters.SampleId` field. Defaults to the
  `--reads` filename prefix (e.g. `NA12878` for `/data/NA12878.cram`).
* `--sex <arg>` Specifies sex of the sample; can be either `male` or `female`
  (default). This parameter only affects repeats on sex chromosomes. Loci with
  `"IsInsidePseudoautosomalRegion": true` specified in their catalog definition will be
  genotyped as diploid in both male and female samples. See
  [Variant catalog files](04_VariantCatalogFiles.md).
* `--threads <int>` Specifies how many threads can be used to accelerate analysis
   of large variant catalogs. Set to 1 by default. Typically seeking mode can
   benefit from relatively high thread counts, while for streaming mode
   there is limited benefit beyond about 16 threads.
* `--min-locus-coverage <float>` Specifies minimum read coverage depth at loci
   on diploid chromosomes required to attempt genotyping. Automatically reduced
   to half for loci on haploid chromosomes. The locus will be skipped if the
   coverage falls below this value. Set to 10 by default.
* `--region-extension-length <int>` Specifies how far from on/off-target regions
   to search for informative reads. Set to 1000 by default.
* `--discover-offtarget-regions` Turns on off-target region discovery, which adds `GenotypeWithOfftargetReads` (and,
   where it differs from `Genotype`, read visualizations of it) to the output, at every locus whose only variant is a `Repeat` and that has no `OfftargetRegions`, as if its catalog record had
   `"DiscoverOfftargetRegions": true`. A locus with several variants gets discovery only from a
   `DiscoverOfftargetRegions` list in its catalog record. `--disable-offtarget-discovery` turns it off at every locus, overriding the
   catalog. The two options are mutually exclusive. Discovery is not supported in `streaming` mode, and in
   `optimized-streaming` mode it runs only at loci genotyped by the full genotyper (every locus under
   `--genotyping-approach only-full`) whose reads were not reservoir-sampled (`--max-depth`). See
   [Variant catalog files](04_VariantCatalogFiles.md) and
   [Off-target region discovery](05_OutputJsonFiles.md#off-target-region-discovery).
* `--max-depth <int>` In `optimized-streaming` mode,
   this caps the average read depth processed at each locus using reservoir sampling.
   The cap is turned into a per-locus limit of `max-depth × (W + L) / L` reads (kept as half as many read
   pairs), where `W` is the width of the locus window (its reference regions plus `--region-extension-length`
   bases on each side) and `L` is the sample's typical read length, so wider loci keep more reads. For example,
   with the defaults and 150 bp reads, a 50 bp repeat keeps at most 1,100 read pairs.
   The intention is to bound the memory usage and runtime at extremely high-coverage loci
   (e.g. centromeric/satellite repeats) where millions of reads can pile up and slow down processing.
   At a locus that reaches the limit, read pairs flagged as duplicates (SAM flag 0x400) or as failing quality
   checks (0x200) are kept only where there aren't enough read pairs without either flag.
   `RareRepeat` loci that list `OfftargetRegions` are not capped, since they are genotyped as in `seeking` mode.
   Set to 150 by default; set to 0 to disable the cap.
* `--reads-index <BAM/CRAM index file/URL>` Specifies the BAM/CRAM index file
  path or URL explicitly, instead of auto-detecting it from the `--reads` path.
  This is useful when the index file is in a different location than the reads
  file, or when using cloud URLs where auto-detection may not work.
* `--analysis-mode <mode>` Specify analysis mode, which can be `seeking`,
  `streaming`, or `optimized-streaming`. The default mode
  is `seeking`. See further description of analysis modes below.
* `--genotyping-approach <auto|only-quick|only-full>` In `optimized-streaming` mode, this selects which
  genotyper(s) run on each locus. `auto` (the default) evaluates the read data at a locus and automatically
  decides whether to use the fast spanning-read heuristics to genotype the locus, or, if there's evidence of a
  larger expansion, whether to fall back on the original computationally-heavy ExpansionHunter genotyper which
  realigns reads to a graph. `only-quick` tries to use fast heuristics for all loci, skipping those that cannot be
  genotyped using spanning reads. It is provided mainly for benchmarking and
  debugging. `only-full` disables the fast heuristic genotyper and uses the original ExpansionHunter genotyper on all
  loci (this mode was previously available as a separate `--analysis-mode` called `low-mem-streaming`). Under every approach, `RareRepeat` loci that list `OfftargetRegions` are genotyped using the same
  steps as in `seeking` mode. See [Optimized-streaming mode](#optimized-streaming-mode) below.
* `--dont-output-quality-metrics` Disable per-allele quality metrics computation. By
  default, ExpansionHunter computes quality metrics (QD, strand bias, flank depth,
  etc.) for each allele and outputs them in the JSON file. Use this flag to skip
  this computation if the metrics are not needed.
* `--disable-compressed-readviz-output` Disable the compact `CompressedReadViz`
  read-visualization string in the JSON output. By default, ExpansionHunter emits
  `CompressedReadViz` for every full-genotyped repeat locus (see
  [Compressed read visualization](05_OutputJsonFiles.md#compressed-read-visualization)).
* `--enable-bamlet-output` Output a BAM file containing realigned reads
  that overlap or are located in close proximity to each variant. The file is
  written to `<output-prefix>_realigned.bam`.
* `--copy-catalog-fields` Copy extra annotation fields from the input variant
  catalog to the output JSON. This allows custom fields like `Gene`, `Diseases`,
  `PathogenicMin`, etc. to be preserved in the output, making it easier to
  annotate results without a separate join step.
* `--output-motif-composition <all-loci|loci-with-non-ref-motifs|loci-with-known-motifs>` Add a `MotifComposition` record to
  the JSON output: counts of each motif and of each pair of adjacent motifs, for the locus and, when the two alleles differ by at least 2 repeat units, for each allele
  (see [Motif composition](05_OutputJsonFiles.md#motif-composition)). `all-loci` adds it to every
  genotype whose motif size is 2 bp or longer and at most a third of the read length; `loci-with-non-ref-motifs`
  adds it only where the reads show a motif not present in the reference repeat sequence; `loci-with-known-motifs` adds it only to loci whose
  input catalog record has a non-empty `KnownMotifs` list (see
  [Structure of a locus-specification record](04_VariantCatalogFiles.md#structure-of-a-locus-specification-record)).
  Compound locus definitions, such as the default HTT definition (`(CAG)*CAACAG(CCG)*`), are not supported. This option works with the
  `seeking` and `optimized-streaming` analysis modes (not `streaming`).
  Enabling motif composition output increases runtime by ~2% and doesn't affect memory usage. The output JSON
  file size increases by 5% to 10%.
* `--output-flanking-variants` Add a `FlankingVariants` section to the JSON output, reporting any SNVs and
  indels detected in the flanks of each locus with a single repeat, along with the number of read pairs that support
  each variant allele, phased with the repeat alleles (see [Flanking variants](05_OutputJsonFiles.md#flanking-variants)).
  In `optimized-streaming` mode, this output is only computed for loci that use the full genotyper; add
  `--genotyping-approach only-full` to genotype every locus that way.
* `--resume` Make an interrupted run restartable. Works with the `optimized-streaming`
  analysis mode. See [Resuming an interrupted run](#resuming-an-interrupted-run)
  below.


Note that the full list of program options with brief explanations can be
obtained by running `ExpansionHunter --help`.

### URL support

The aligned reads input BAM or CRAM file may be a local filesystem path or URL.
Supported protocols for URL input include ftp, https, s3, and gs (Google Cloud
Storage). S3 and GCS bucket access can be configured using the URL syntax and
environment variables supported by samtools/htslib.

### Analysis modes

#### Seeking mode

In seeking mode, alignment file indexing is used to seek specific read sets for the
analysis of each variant. Seeking mode is recommended for analysis of small catalogs.
This mode requires that the input BAM or CRAM file is already sorted and indexed.

#### Streaming mode

In streaming mode, the alignment file is read in a single pass and all variants are
analyzed during this reading operation. Streaming mode is recommended for the analysis
of large catalogs, but does require more memory as a function of catalog size. This mode
does not require that the BAM or CRAM file is sorted or indexed.

#### Optimized-streaming mode

`optimized-streaming` mode changes how data is read from the input BAM or CRAM file in order to keep memory usage
low (typically < 10 GB) and independent of catalog size. It also uses a fast heuristic genotyper to identify loci
that can be quickly genotyped using spanning reads, and then runs the full graph-based genotyper only on the subset
of loci that appear to have larger expansions. This significantly speeds up analysis of large catalogs
(> ~10k loci) since the majority of loci can be genotyped using only spanning reads. `--genotyping-approach`
selects which of the two genotypers are used for a given locus: `auto` (the default) chooses automatically as
described above, `only-quick` uses only the heuristic approach and skips loci where it can't be confidently applied.
Conversely, `only-full` always runs the full genotyper on every locus (this was previously called the
`low-mem-streaming` analysis mode). `optimized-streaming` mode (unlike regular `streaming` mode)
requires that the input BAM or CRAM file is sorted and indexed.

`RareRepeat` loci that list `OfftargetRegions` in the variant catalog, such as **C9orf72** and **FMR1**, are
handled differently: their reads are collected the way `seeking` mode collects them (using the index to read the locus and
each of its off-target regions, then the mates of read pairs whose mates map far apart), and they are genotyped
exactly as in `seeking` mode, so their records match `seeking` mode's. This applies under every
`--genotyping-approach`, including `only-quick`, and these loci are not subject to the `--max-depth` cap.

### Resuming an interrupted run

A run that is killed part way through (an out-of-memory kill, a preempted machine, Ctrl-C, a crash)
normally has to be started over from the first locus. Adding `--resume` makes it restartable.
`--resume` works with `--analysis-mode optimized-streaming`:

```bash
ExpansionHunter --reads sample.cram --reference reference.fa --catalog catalog.json \
  --output-prefix sample --analysis-mode optimized-streaming --threads 8 --resume
```

Resuming requires the following intermediate files to be kept until ExpansionHunter is run again
(for example, copied back if the rerun happens on a different machine):

```
<output-prefix>.processed_loci.txt
<output-prefix>.contig<N>.json
<output-prefix>.contig<N>.vcf
```

* `<output-prefix>.processed_loci.txt` lists the loci that are finished.
* `<output-prefix>.contig<N>.json` and `<output-prefix>.contig<N>.vcf` hold the results of the
  finished loci on one chromosome.

If `<output-prefix>.processed_loci.txt` is missing, the run starts over from the first locus. If a
chromosome's temp files are missing, that chromosome's loci are genotyped again; other chromosomes
are unaffected.

The temp files and the list are deleted once the final `.json` and `.vcf` files have been written, so
a completed run leaves nothing extra behind. The final output is identical to what an uninterrupted
run would have produced.

Things worth knowing:

* `--resume` does not work with `seeking` or `streaming` mode. Those modes write everything only
  after the last locus, so there is nothing to resume from; passing `--resume` with them is an
  error, and the run stops before doing anything.
* The resumed run must use the same catalog, reads, reference, sample, ExpansionHunter build and
  output-affecting options as the interrupted one. Otherwise, ExpansionHunter stops with an error.
  Delete `<output-prefix>.processed_loci.txt` (or use a different `--output-prefix`) to start over.
* Resuming skips the genotyping work, not the read scanning: the BAM/CRAM is still read from the
  beginning. On large catalogs genotyping dominates, so this is still a large saving.
* While the run is in progress, the temp files take roughly one uncompressed copy of the output on
  disk (they are never compressed, even with `-z`). At `--threads > 1` this is no different from a
  run without `--resume`. At `--threads 1` it is extra, because without `--resume` that mode writes
  the final files directly and skips the merge.
* Every `LocusId` among the loci a run genotypes must be unique, since resume tells loci apart by their id.
  Duplicate ids are rejected when the catalog is loaded, with or without `--resume`. Loci that
  are filtered out by `--locus`, `--region`, `--start-with` or `--n-loci` will not be checked.
* `--resume` cannot be combined with `--enable-bamlet-output`. The bamlet is rewritten from scratch
  on every run and carries no record of which loci it covers, so a resumed run would replace it with
  one holding only the loci that run genotyped.

#### Known limitations of `optimized-streaming`

Its VCF output is not always sorted by position within a chromosome. This mode sorts the catalog by
genomic position and writes the loci in that order, with all the records of a locus together, so where
loci overlap the VCF can step back to an earlier
position. `bcftools index` and `tabix` require sorted input, so sort the VCF before indexing it:

```bash
bcftools sort -Oz -o sample.sorted.vcf.gz sample.vcf
bcftools index -t sample.sorted.vcf.gz
```

The same commands work on the `-z` output (`sample.vcf.gz`).
