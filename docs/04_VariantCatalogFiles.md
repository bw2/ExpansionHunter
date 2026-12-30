# Catalogs

## Overview

The input catalog is a JSON file that specifies the reference coordinates and motifs of each locus that ExpansionHunter needs to analyze. It can also optionally include metadata or modify genotyping settings for specific loci. 

This document describes the input catalog format.

Existing catalogs:

* Known disease-associated loci for: [hg38](../catalogs/known_disease_loci.hg38.json), [hg19](../catalogs/known_disease_loci.hg19.json) and [CHM13](../catalogs/known_disease_loci.chm13.json)
* A genome-wide catalog with over 5 million TR loci can be downloaded from the [TRExplorer catalog](https://github.com/broadinstitute/trexplorer-catalog) repo or the [TRExplorer](https://trexplorer.broadinstitute.org) portal.


## Catalog files

A catalog file contains a JSON array with entries describing individual loci that ExpansionHunter will analyze. It can be gzip-compressed. Below is an example catalog with three loci specified using hg38 coordinates:

```json
[
    {
        "LocusId": "DMPK",
        "LocusStructure": "(CAG)*",
        "ReferenceRegion": "chr19:45770204-45770264",
        "VariantType": "Repeat",
        "DiscoverOfftargetRegions": true
    },
    {
        "LocusId": "FMR1",
        "LocusStructure": "(CGG)*",
        "ReferenceRegion": "chrX:147912050-147912110",
        "VariantType": "RareRepeat",
        "OfftargetRegions": [
            "chr16:24729510-24729868",
            "chr1:21176412-21176763",
            "chr2:224585004-224585351",
            "chr2:86914126-86914735",
            "chr5:443060-443432",
            "chr6:117907024-117907372",
            "chr6:45422595-45422950",
            "chr7:100694148-100694545",
            "chr7:105013999-105014347",
            "chrX:150983240-150983612",
            "chrX:19990766-19991128"
        ]
    },
    {
        "LocusId": "HTT",
        "LocusStructure": "(CAG)*CAACAG(CCG)*",
        "ReferenceRegion": ["chr4:3074876-3074933", "chr4:3074939-3074966"],
        "VariantType": ["Repeat", "Repeat"]
    }
]
```

The first entry is the `DMPK` locus (field `LocusId`). The regular expression `(CAG)*` means that it has zero or more repeats of the CAG motif (field `LocusStructure`). The reference coordinates of this repeat are `chr19:45770204-45770264` (field `ReferenceRegion`). The `VariantType` field specifies that it is an ordinary short tandem repeat (STR), meaning that the genome contains multiple polymorphic repeats with the same motif. Ordinary repeats are genotyped up to the fragment length of the sample's sequencing library, so if ExpansionHunter reports a size estimate that is close to the fragment length, it should be treated as a lower bound for the true size. With `"DiscoverOfftargetRegions": true`, the program also outputs a second genotype, which can be longer than the fragment length. To compute it, the program finds where the reads of a long expansion aligned elsewhere in the genome in this particular sample and retrieves additional repetitive reads from those regions that may have come from this locus. This option is a new alternative to the original Illumina/ExpansionHunter `OfftargetRegions` list (shown in the example locus definition for the `FMR1` locus). It provides a way to identify large expansions without the need to precompute a list of OfftargetRegions. 

The final entry defines the `HTT` locus. The regular expression `(CAG)*CAACAG(CCG)*` specifies that this region consists of two polymorphic tandem repeats with motifs `CAG` and `CCG` separated by the sequence `CAACAG`. Fields `ReferenceRegion` and `VariantType` list the reference region and variant type of each constituent repeat. 


## Catalog Field Definitions

* `LocusId` Unique identifier for the locus. It should be unique within the catalog.

* `LocusStructure` Regular expression defining the repeat structure of the locus. When the locus contains multiple adjacent repeats, `ReferenceRegion` and `VariantType` should be arrays with one entry for each repeat in the same order.

* `ReferenceRegion` 0-based half-open reference coordinates of the repeat, formatted as `chrom:start-end`. The chromosome can be specified with or without the `chr` prefix.

* `VariantType` Can be `Repeat`, `RareRepeat`, or `SmallVariant`, with the last one corresponding to insertions, deletions, or sequence swaps. There is also `SMN`, a special kind of swap designed to check samples for spinal muscular atrophy (SMA), where the question is whether the sample has lost the reference allele at a specific position in the *SMN1* gene. The answer is in two extra VCF fields: `DST` is `+` if the reference allele is missing, `-` if it's there and `?` if it's unclear, while `RPL` shows how strongly the reads support it being there (a log-likelihood ratio). 

* `VariantId` Optional array of unique repeat ids. If missing, repeat ids are synthesized according to this rule: if there is only one repeat in a locus, it gets the same id as the locus itself. If a locus specifies multiple adjacent repeats, each one of them gets an id of the form `<LocusId>_<ReferenceRegionOfTheRepeat>`.

* `OfftargetRegions` Array of regions where in-repeat reads from a long expansion at this locus may misalign; only used for repeats of type `RareRepeat` (and a `RareRepeat` without this list is treated like a `Repeat`). The in-repeat read pairs found in these regions are counted in a second genotype, `GenotypeWithOfftargetReads`, and not in `Genotype` (see [Loci that list off-target regions](05_OutputJsonFiles.md#loci-that-list-off-target-regions)). Regions on contigs that are missing from the BAM/CRAM header (e.g. decoy contigs) are ignored with a warning, and the remaining regions are used.

* `PlotReadVisualization` Optional array of conditions that determine when to generate SVG read visualizations for a locus. Each condition specifies a threshold comparison on an allele size. When any condition is met, an SVG file showing read alignments is generated. See [Read Visualization Conditions](#read-visualization-conditions) below.

* `OutputMotifComposition` Optional, `true` or `false` (default). If set to `true` for a locus, its JSON record gets motif counts and longest pure segments, as with `--output-motif-composition all-loci` (see [Motif composition](05_OutputJsonFiles.md#motif-composition)). This field only takes effect when `--output-motif-composition` isn't specified on the command line. When it is specified, its value applies to every locus, so `all-loci` includes loci where this field is `false`, and `never` turns motif composition off everywhere. Setting this field to `true` is an error at a locus that has more than one repeat or a 1 bp motif. If the motif is longer than a third of the read length, the locus is genotyped without them and a warning is printed. (Any locus whose motif is longer than half the read length is skipped.)

* `KnownMotifs` Optional array of motifs that are treated as expected at this locus when motif composition is enabled (for example `"KnownMotifs": ["CAA", "CCG"]` at a CAG locus). The `LocusStructure` motif is always expected, so it doesn't have to be listed. The order of the entries does not matter, and each can be written in any rotation (`CAG`, `AGC` and `GCA` all represent the same motif). Entries must have the same length as the `LocusStructure` motif, and must consist of A, C, G or T bases only (other IUPAC letters are not supported). Specifying this list doesn't prevent other motifs from being discovered from the reads at runtime. With `--output-motif-composition loci-with-known-motifs`, only loci whose record has a non-empty `KnownMotifs` list will get motif counts in the output. See [Motif composition](05_OutputJsonFiles.md#motif-composition).

* `RFC1MotifAnalysis` Optional. The RFC1 motif analysis runs by default on the RFC1 locus when its definition is present in the input catalog: a single `Repeat` with `"LocusStructure": "(AARRG)*"` at `chr4:39348424-39348479` (hg38), `chr4:39350044-39350099` (hg19, its liftover) or `chr4:39318077-39318132` (CHM13 v2.0, its liftover). Set this field to `false` to turn off `RFC1` analysis. The analysis classifies a sample as `normal`, `potential carrier`, `carrier` or `affected` based on motifs it finds in the reads at this locus. The method and its validation against repeat-primed PCR and Southern blot in the 100,000 Genomes Project are described in [Sullivan et al. 2024](https://doi.org/10.1101/2024.02.28.24303510).

* `IsInsidePseudoautosomalRegion` Optional, `true` or `false` (the default). Set it to `true` for chrX loci that sit inside the pseudoautosomal region (PAR) in order to genotype them as diploid in both male and female samples. Setting this field on any other chromosome, chrY included, is an error.

  The field assumes that reads inside the PAR regions align to chrX rather than chrY. In other words, it assumes that the reads were aligned to a reference FASTA in which the PARs on chrY are masked with Ns. The chrY PARs are masked in the Broad `Homo_sapiens_assembly38.fasta` reference, in the GRCh37 references `b37`, `human_g1k_v37` and `hs37d5`, and in the T2T `chm13v2.0_maskedY.fa` and `chm13v2.0_maskedY_rCRS.fa`; CHM13 v1.1 and `chm13v2.0_noY.fa` have no chrY at all. They are not masked in the UCSC `hg19.fa` and `hg38.fa` or the standard `chm13v2.0.fa` (UCSC `hs1`), so genotypes at PAR loci will be less accurate in samples aligned to these references.

* `DiscoverOfftargetRegions` Optional, `true` or `false` (default). If set to `true` for a locus, ExpansionHunter will look for in-repeat reads (reads that consist entirely of the repeat) that came from this locus but were aligned elsewhere in the genome, which can happen when an expansion is longer than the read length. To find them, it takes the read pairs where one read aligned near the locus and its mate is an in-repeat read that aligned far away, and checks the regions around those mates for more in-repeat reads (based on the approach used by [STRipy](https://onlinelibrary.wiley.com/doi/10.1002/humu.24382)). It will then output a second genotype that counts any in-repeat read pairs it identifies (`GenotypeWithOfftargetReads`, see [Off-target region discovery](05_OutputJsonFiles.md#off-target-region-discovery)). It also outputs a separate read visualization image when read visualization is enabled and `GenotypeWithOfftargetReads` differs from `Genotype`. Everything else in the output, including `Genotype`, does not change when this option is enabled. At a locus with several repeats, the value of this option should be a list in the same order as `VariantType` (for example, `[false, true]` for a locus defined as `(A)*(GAA)*` in order to enable off-target region discovery for the `GAA` repeat).  

  `--discover-offtarget-regions` enables discovery at all loci that consist of a single repeat and have no `OfftargetRegions`, while `--disable-offtarget-discovery` turns it off everywhere. In `optimized-streaming` mode, discovery only runs at loci that are genotyped by the full genotyper and don't trigger reservoir sampling by exceeding the `--max-depth` threshold.

* `MinimalLocusCoverage` Optional number that overrides `--min-locus-coverage` at this locus.

* `TargetRegion` Optional region, or array of regions, from which to collect the reads for this locus. They are extended by `--region-extension-length` on each side. By default, this is the region from the start of the first repeat to the end of the last one.

Any other fields, such as `Gene` or `Diseases`, are ignored by ExpansionHunter unless `--copy-catalog-fields` is specified, in which case they are copied to the output JSON.


## Using regular expressions to define locus structure

ExpansionHunter supports the following regular expressions for defining the repeat structure of a locus.


| Variant                                            | Regular expression |
| -------------------------------------------------- | ------------------ |
| Short tandem repeat that can occur 0 or more times | (CCG)*             |
| Short tandem repeat that can occur 1 or more times | (CCG)+             |
| Single nucleotide variant                          | (C\|T)             |
| Sequence swap                                      | (CAGT\|CGTTG)      |
| Deletion or insertion                              | (CTGGC)\?          |


For example, a CAG repeat flanked by a CAG/CAT swap can be defined using the expression `(CAG)+CTGT(CAG|CAT)`.

Besides A, C, G and T, sequences can contain the other upper-case IUPAC letters, such as `N` for any base, or `R` for A or G. For example, `(GCN)*` can be used to represent a repeat where the third base can be any nucleotide.


## Read visualization conditions

ExpansionHunter can now generate SVG read visualization images (like those generated by the REViewer tool). The `PlotReadVisualization` field in the catalog allows you to specify conditions for when images should be generated for each locus.

### Command-line options

* `--plot-all` Generate read visualizations for all loci (overrides conditions specified in the catalog)
* `--disable-all-plots` Disable all image generation (overrides conditions specified in the catalog)

### PlotReadVisualization field format

The `PlotReadVisualization` field is an array of condition entries. Each condition has these fields:

| Field       | Description                                                  | Allowed values                                               |
| ----------- | ------------------------------------------------------------ | ------------------------------------------------------------ |
| `If`        | Which allele to compare                                      | `ShortAllele` or `LongAllele`                                |
| `Is`        | Comparison operator                                          | `<`, `<=`, `=`, `==`, `!=`, `<>`, `>=`, `>`                  |
| `Threshold` | Value to compare against (in repeat units)                   | Any integer                                                  |
| `ApplyTo`   | Which repeats to check. Required at loci with several repeats, optional at others | List of `true` or `false` for each <br />repeat, e.g. `[true, false]` |

If **any** condition in the array evaluates to true for the genotyped allele sizes, an SVG image will be generated with the naming pattern `<output-prefix>.<LocusId>.svg`.

At a locus whose `GenotypeWithOfftargetReads` differs from `Genotype` (see `DiscoverOfftargetRegions` and `OfftargetRegions` above), a second image, `<output-prefix>.<LocusId>.with_offtarget_reads.svg`, will also be generated, showing the genotype with off-target reads. If only `GenotypeWithOfftargetReads` meets the conditions, this second image is the only one generated.

At a locus with several repeats, each condition must have an `ApplyTo` list in the same order as `VariantType`. For example, at a locus defined as `(A)*(GAA)*`, `"ApplyTo": [false, true]` checks the condition against the `GAA` repeat. If the list has more than one `true`, the condition is met when any of those repeats satisfies it. Different conditions can apply to different repeats.

#### Interaction with `optimized-streaming` (quick path)

In `--analysis-mode optimized-streaming`, eligible loci are genotyped by a fast heuristic that performs no read-to-graph realignment and so cannot produce read visualizations. When command-line options or catalog fields enable image generation, loci are routed to the full genotyper:

* `--plot-all` forces **every** locus to use full genotyping and the quick path is skipped entirely (except with `--genotyping-approach only-quick`, which keeps the quick path and so produces no images for the loci it genotypes).
* With catalog `PlotReadVisualization` conditions, the quick path still genotypes the locus first, then evaluates the conditions against that genotype; if any condition is satisfied, it re-runs the locus through the full genotyper so the image (and the full-genotyper quality metrics) can be produced. 
* `--disable-all-plots` suppresses all image generation, so the quick path is used wherever it applies.

### Examples

Visualize the `HTT` locus when a genotype is in the pathogenic range:

```json
{
    "LocusId": "HTT",
    "LocusStructure": "(CAG)*CAACAG(CCG)*",
    "ReferenceRegion": ["chr4:3074876-3074933", "chr4:3074939-3074966"],
    "VariantType": ["Repeat", "Repeat"],
    "PlotReadVisualization": [
        { "If": "LongAllele", "Is": ">=", "Threshold": 36, "ApplyTo": [true, false] }
    ]
}
```

Visualize the `FXN` locus when its genotype is in the pathogenic range:

```json
{
    "LocusId": "FXN",
    "LocusStructure": "(GAA)*",
    "ReferenceRegion": "chr9:69037286-69037304",
    "VariantType": "Repeat",
    "PlotReadVisualization": [
        { "If": "ShortAllele", "Is": ">=", "Threshold": 66 }
    ]
}
```

Multiple conditions with OR logic (image generated if either condition is true):

```json
{
    "PlotReadVisualization": [
        { "If": "LongAllele", "Is": ">=", "Threshold": 55 },
        { "If": "ShortAllele", "Is": ">", "Threshold": 40 }
    ]
}
```


## Creating custom catalogs

* Use 0-based half-open coordinates for the reference intervals. 
* Write the motif in the same rotation as at the start of the reference region. For example, if the region's sequence is `CAGCAGCAG`, use `(CAG)*` rather than `(AGC)*`.
* Make the reference region a whole number of copies of the motif. For example, if the repeat's sequence is `CAGCAGCAGCA`, end the region before the last `CA`. If a locus doesn't follow this rule, allele sizes can be too long by one repeat, and a homozygous genotype can be reported as heterozygous. 
* If you have a BED file with the motif specified in the 4th column, you can use the `convert_bed_to_expansion_hunter_catalog` script from [str-analysis](https://github.com/broadinstitute/str-analysis).
* If there is another polymorphic repeat nearby, include it in the `LocusStructure`, as in the HTT example above. See this [blog post](https://bw2.github.io/2023-07-31-adjacent-repeats-in-expansion-hunter-catalogs.html) for more details.

