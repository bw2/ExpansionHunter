# ExpansionHunter Guide

ExpansionHunter genotypes tandem repeats in short-read sequencing data. 

To run it, you need:
1. ExpansionHunter itself, either as a Docker image or built from source (see [Installation](02_Installation.md))
2. a BAM or CRAM file with aligned reads, ideally from a PCR-free WGS sample
3. a FASTA file with the reference genome that the reads were aligned to
4. a [catalog](04_VariantCatalogFiles.md) that lists the repeats to genotype. This repo has catalogs of known disease-associated loci for [hg38](../catalogs/known_disease_loci.hg38.json), [hg19](../catalogs/known_disease_loci.hg19.json) and [CHM13](../catalogs/known_disease_loci.chm13.json). For genome-wide analysis, see the [TRExplorer catalog](https://github.com/broadinstitute/trexplorer-catalog).

The following sections can help you to get started:

* [Installation](02_Installation.md)
* [Usage](03_Usage.md)
* [Input catalogs](04_VariantCatalogFiles.md)
* [Output JSON files](05_OutputJsonFiles.md)
* [Output VCF files](06_OutputVcfFiles.md)
* [Allele quality metrics](07_AlleleQualityMetrics.md)
* [Merging and QC utils](08_MergingAndQcUtils.md)
