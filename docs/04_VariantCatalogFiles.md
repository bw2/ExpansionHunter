# Variant catalogs

## Overview

A variant catalog is an essential component of Expansion Hunter's input. It
specifies reference coordinates and structure of each locus that the program
will analyze. Although the loci usually correspond to repeats, they could also
contain other classes of variants such as insertions, deletions, and sequence
swaps.

This document describes the format of files that store repeat catalogs. Users
that are considering creating new or modifying existing catalog files should
read this document carefully. Even a minor mistake in locus definition could
lead to a significant drop in genotyping accuracy.


## Variant catalog files

A variant catalog file is a JSON array whose entries specify individual loci
that the program will analyze. Here is an example of a catalog consisting of
three loci containing repeats.

```json
[
{
    "LocusId": "DMPK",
    "LocusStructure": "(CAG)*",
    "ReferenceRegion": "19:46273462-46273522",
    "VariantType": "Repeat"
},
{
    "LocusId": "FMR1",
    "LocusStructure": "(CGG)*",
    "ReferenceRegion": "X:146993568-146993628",
    "VariantType": "RareRepeat",
    "OfftargetRegions": [
        "12:7781290-7781350",
        "12:125052154-125052156",
        "16:25703613-25703635",
        "16:28074516-28074518",
        "17:30814024-30814026",
        "17:64298467-64298469",
        "19:2015524-2015526",
        "2:87141540-87141618",
        "2:92230909-92230911",
        "2:211036020-211036032",
        "2:225449878-225449880",
        "20:30865500-30865516",
        "5:443334-443364",
        "7:20824939-20824941",
        "7:100271437-100271439",
        "7:104654597-104654599",
        "7:143059853-143059855",
        "9:100616695-100616697",
        "X:20009036-20009046"
    ]
},
{
    "LocusId": "HTT",
    "LocusStructure": "(CAG)*CAACAG(CCG)*",
    "ReferenceRegion": ["4:3076604-3076660", "4:3076666-3076693"],
    "VariantType": ["Repeat", "Repeat"]
}
]
```

The first entry in this catalog specifies a locus containing a single short
tandem repeat. The identifier of this locus is DMPK (field `LocusId`). The
regular expression `(CAG)*` means that it is comprised of zero or more
repetitions of the CAG repeat unit (field `LocusStructure`). The reference
coordinates of this repeat are 19:46273462-46273522 (field `ReferenceRegion`).
The `VariantType` field specifies that it is an ordinary STR meaning that we
expect the genome to contain multiple long repeats (whose size is close to
fragment length and longer) with this repeat unit. For ordinary `Repeat`s
Expansion Hunter limits the types of reads that are used to infer the size
of the repeat. As a result, regular repeats are genotyped up to the fragment
length and if a repeat is reported to have a size estimate close to the fragment
length then this number should be treated as a lower bound for its true size.

The second entry is similar to the first. The only difference is that the
variant type of the second repeat is set to `RareRepeat`. This means that the
user is *confident* that there are no other long (fragment length or longer)
repeats with the same repeat unit elsewhere in the genome. This information
permits the program to use additional read-level evidence to potentially
estimate the length of the repeat past the fragment length. For "rare" repeats,
off-target regions (field `OfftargetRegions`) specify regions of the genome that
may contain misaligned reads.

The final entry describes a repeat region containing multiple short tandem
repeats in close proximity to each other. The regular expression
`(CAG)*CAACAG(CCG)*` specifies that this region consists of two short tandem
repeats with repeat units CAG and CCG separated by the sequence CAACAG.
Fields `ReferenceRegion` and `VariantType` contain the reference region and
variant type of each constituent repeat. By default, the program assigns an identifier to
each variant consisting of the locus id and reference region. So the two repeats
receive ids HTT_4:3076604-3076660 and HTT_4:3076666-3076693 respectively. An
optional field `VariantId` allows assigning custom variant ids to each
variant.

The following section describes locus-specification records that the catalogs are
comprised of.


## Structure of a locus-specification record

When a locus contains a single variant, there is no difference between the
variant and the locus containing it. So field names refer to the variant
itself.

* `LocusId` Unique identifier of the entire locus

* `LocusStructure` Regular expression defining the structure of the locus. When
  the locus contains multiple variants, ReferenceRegion and VariantType are
  arrays with associated information for each variant in the same order.

* `ReferenceRegion` 0-based half-open reference coordinates of the variant
  formatted as `chrom:start-end`.

* `VariantType` Can be either `Repeat`, `RareRepeat`, or `SmallVariant`
  with the latter corresponding to insertions, deletions, or sequence swaps.

* `VariantId` Optional array of unique variant ids. If missing, variant ids
  are synthesized according to this rule: If there is only one variant in
  a locus then it gets the same id as the locus itself. If a locus contains
  multiple variants, each one of them gets an id of the form `<LocusId>_<ReferenceRegionOfTheVariant>`.

* `OfftargetRegions` Array of regions where informative reads may misalign;
   only used for variants of type `RareRepeat`. Regions on contigs that are missing from the BAM/CRAM header
   (e.g. decoy contigs) are ignored with a warning, and the locus is genotyped using the remaining regions.

* `PlotReadVisualization` Optional array of conditions that determine when to
  generate SVG read visualizations for a locus. Each condition specifies a
  threshold comparison on an allele size. When any condition is met, an SVG
  file showing read alignments is generated. See
  [Read Visualization Conditions](#read-visualization-conditions) below.

* `KnownMotifs` Optional array of motifs that `--output-motif-composition`
  treats as expected at this locus (for example
  `"KnownMotifs": ["CAG", "CAA", "CCG"]`). The order of the entries does not
  matter, and each can be written in any rotation. Entries must have the same
  length as the `LocusStructure` motif, and must consist of A, C, G or T bases
  only (other IUPAC letters are not supported). Additional motifs
  can still be discovered from the reads. With
  `--output-motif-composition loci-with-known-motifs`, only loci whose record
  has a non-empty `KnownMotifs` list get a `MotifComposition` record. See
  [Motif composition](05_OutputJsonFiles.md#motif-composition).

* `RFC1MotifAnalysis` Optional. The RFC1 motif analysis runs by default on the
  RFC1 locus, which is recognized by its definition in Illumina's catalog: a single
  `Repeat` variant with `"LocusStructure": "(AARRG)*"` at
  `chr4:39348424-39348479` (hg38), `chr4:39350044-39350099` (hg19, its
  liftover) or `chr4:39318077-39318132` (CHM13 v2.0, its liftover), with or
  without the `chr` prefix. Set this field to `false` to turn the analysis off
  at that locus. Other values are ignored, so unlike in the original
  ExpansionHunter, `true` doesn't turn the analysis on at other loci. The
  analysis classifies the sample as `normal`, `potential carrier`, `carrier` or
  `affected` from the motifs in the reads, counting `AAGGG` and `ACAGG` as
  pathogenic, and adds an `RFC1MotifAnalysis` record with `Call` and
  `Description` to the variant's JSON output. The method and its validation
  against repeat-primed PCR and Southern blot in the 100,000 Genomes Project are
  described in [Sullivan et al. 2024](https://doi.org/10.1101/2024.02.28.24303510)
  (medRxiv preprint). In `--analysis-mode optimized-streaming` this locus is
  always genotyped by the full genotyper, since the analysis needs the reads'
  alignments to the locus graph (except with `--genotyping-approach only-quick`,
  where it gets no `RFC1MotifAnalysis` record).

* `IsInsidePseudoautosomalRegion` Optional, `true` or `false` (the default). Set it
  to `true` for chrX loci that sit inside a pseudoautosomal region (PAR) in order to
  genotype them as diploid, like autosomal loci. Without this field, chrX loci are
  genotyped as having one allele in male samples. Setting the field to
  `true` for a locus on any other chromosome, chrY included, or to anything other than
  `true` or `false`, is an error.

  The field assumes that reads inside the PAR regions align to chrX rather than chrY.
  In other words, it assumes that the reads were aligned to a reference in which the
  PARs on chrY are masked with Ns. The chrY PARs are masked in the Broad
  `Homo_sapiens_assembly38.fasta` reference, in the GRCh37 references b37,
  `human_g1k_v37` and `hs37d5`, and in the T2T `chm13v2.0_maskedY.fa` and
  `chm13v2.0_maskedY_rCRS.fa`; CHM13 v1.1 and `chm13v2.0_noY.fa` have no chrY at all.
  They are not masked in the UCSC `hg19.fa` and `hg38.fa` or the standard
  `chm13v2.0.fa` (UCSC `hs1`), so genotypes at PAR loci will be less accurate in
  samples aligned to these references.

* `DiscoverOfftargetRegions` Optional, `true` or `false` (the default). Set it to `true`
  to find, in each sample, where the in-repeat reads of a long expansion at this locus
  aligned elsewhere in the genome, and to output a second genotype that also counts the
  in-repeat read pairs found there (`GenotypeWithOfftargetReads`, see
  [Off-target region discovery](05_OutputJsonFiles.md#off-target-region-discovery)), with
  read visualizations of its own where it differs from `Genotype`. Everything else in the
  output, `Genotype` included, stays the same. At a locus with several variants, list one
  `true` or `false` per variant, in the order of `VariantType`, with `true` for the one
  repeat to run discovery for (eg. `[false, true]` for the GAA repeat of FXN's
  `(A)*(GAA)*`). `true` is an error for a variant that is not a `Repeat`, at a locus with
  a `RareRepeat` or `OfftargetRegions`, and, without a list, at a locus with several
  variants. So is any value other than `true`, `false`, or a list of one of them per
  variant with at most one `true`.

  The regions are found from the read pairs that have one read near the locus and a mate
  far away (on another contig, or at least 1 kb away) that is an in-repeat read. Each such
  mate is padded by 300 bp on each side, overlapping ones are merged, and up to 25 regions,
  those with the most such mates, are read through the BAM/CRAM index. A region that holds
  more than 20 times as many reads as the locus's flank coverage predicts (eg. a satellite
  pileup) is skipped. Like fixed `OfftargetRegions`, the read pairs found there count only
  if both reads are in-repeat reads, and only if the locus has an in-repeat read nearly as
  long as a read. As at a `RareRepeat`, the second genotype also counts the in-repeat read
  pairs placed at the locus itself whose reads don't align to it (they have no flanking
  sequence), which `Genotype` ignores. Discovery doesn't help at loci whose reference repeat is about as long as
  a read (eg. FGF14), since the in-repeat reads of an expansion there align back to the
  locus.

  `--discover-offtarget-regions` turns discovery on at every locus that could have
  `"DiscoverOfftargetRegions": true` (its only variant is a `Repeat`, and it has no `OfftargetRegions`),
  and `--disable-offtarget-discovery` turns it off everywhere, overriding the catalog. A
  locus with several variants (several repeats, or a `Repeat` and a `SmallVariant`) gets
  discovery only from a list in its catalog record. Discovery runs in `seeking` mode, and in `optimized-streaming` mode at loci
  genotyped by the full genotyper whose reads were not reservoir-sampled (`--max-depth`).
  `streaming` mode doesn't support it.


## Using regular expressions to define locus structure

ExpansionHunter supports a very limited subset of regular expressions to
define the structure of each locus. These expressions can consist of
sub-expressions listed in the table below, possibly separated by
interrupting DNA sequences.


| Variant                                            | Regular expression |
|----------------------------------------------------|--------------------|
| Short tandem repeat that can occur 0 or more times | (CCG)*             |
| Short tandem repeat that can occur 1 or more times | (CCG)+             |
| Single nucleotide variant                          | (C\|T)             |
| Sequence swap                                      | (CAGT\|CGTTG)      |
| Deletion or insertion                              | (CTGGC)\?          |


For example, a CAG repeat flanked by a CAG/CAT swap is defined by expression
(CAG)+CTGT(CAG|CAT).


## Read visualization conditions

ExpansionHunter can generate SVG read visualization images (similar to the
standalone REViewer tool) directly during analysis. The `PlotReadVisualization`
field in the catalog allows you to specify conditions for when images should be
generated for each locus.

### Command-line options

* `--plot-all` Generate read visualizations for all loci (ignores catalog conditions)
* `--disable-all-plots` Disable all image generation (overrides catalog conditions)

### PlotReadVisualization format

The `PlotReadVisualization` field is an array of condition objects. Each condition
has three required fields:

| Field       | Description                                  | Allowed values                           |
|-------------|----------------------------------------------|------------------------------------------|
| `If`        | Which allele to compare                      | `ShortAllele` or `LongAllele`            |
| `Is`        | Comparison operator                          | `<`, `<=`, `=`, `==`, `!=`, `<>`, `>=`, `>` |
| `Threshold` | Value to compare against (in repeat units)   | Any integer                              |

If **any** condition in the array evaluates to true for the genotyped allele sizes,
an SVG file will be generated with the naming pattern `<output-prefix>.<LocusId>.svg`.

At a locus with `DiscoverOfftargetRegions` whose `GenotypeWithOfftargetReads` differs from
its `Genotype`, a second image, `<output-prefix>.<LocusId>.with_offtarget_reads.svg`, shows
the genotype with off-target reads. It is generated if any condition is true for either
genotype of the repeat that discovery runs for (its `Genotype` or its
`GenotypeWithOfftargetReads`), so an expansion that only the genotype with off-target
reads reaches still gets it, while the first image still follows `Genotype` alone. At a
locus with several repeats, the first image's conditions apply to its first repeat, which
may not be the one that discovery runs for (eg. FXN's poly-A rather than its GAA).

#### Interaction with `optimized-streaming` (quick path)

In `--analysis-mode optimized-streaming`, eligible loci are genotyped by a fast
heuristic (`processLocusFast`) that performs no read-to-graph realignment and so
cannot produce read visualizations. To keep images available, plot-eligible loci
are automatically routed to the full genotyper instead:

* `--plot-all` forces **every** locus through full genotyping (the quick path is
  skipped entirely), except under `--genotyping-approach only-quick`, which keeps
  the quick path and so produces no images for the loci it genotypes.
* With catalog `PlotReadVisualization` conditions, the quick path still genotypes
  the locus first, then evaluates the conditions against that genotype; if any
  condition fires it re-runs the locus through full genotyping so the image (and
  the full-genotyper quality metrics) can be produced. Loci whose conditions do
  not fire keep their quick-path genotype (`"QuickGenotype": true`).
* `--disable-all-plots` suppresses all image generation, so the quick path is used
  wherever it applies.

### Examples

Visualize Huntington's disease locus when in the pathogenic range:

```json
{
    "LocusId": "HTT",
    "LocusStructure": "(CAG)*CAACAG(CCG)*",
    "ReferenceRegion": ["4:3076604-3076660", "4:3076666-3076693"],
    "VariantType": ["Repeat", "Repeat"],
    "PlotReadVisualization": [
        { "If": "LongAllele", "Is": ">=", "Threshold": 36 }
    ]
}
```

Visualize Friedreich's ataxia locus when in the pathogenic range:

```json
{
    "LocusId": "FXN",
    "LocusStructure": "(GAA)*",
    "ReferenceRegion": "9:69037286-69037304",
    "VariantType": "RareRepeat",
    "PlotReadVisualization": [
        { "If": "ShortAllele", "Is": ">=", "Threshold": 66 }
    ]
}
```

Multiple conditions with OR logic (image generated if **either** condition is true):

```json
{
    "PlotReadVisualization": [
        { "If": "LongAllele", "Is": ">=", "Threshold": 55 },
        { "If": "ShortAllele", "Is": ">", "Threshold": 40 }
    ]
}
```


## A note on creating custom variant catalogs

Creating custom variant catalogs is relatively straightforward for "common"
variants. Defining "rare" variants is much harder because some data analysis is
required to prove that the variant is indeed rare. Users who are looking to
define custom catalogs are encouraged to contact the developers for assistance.
