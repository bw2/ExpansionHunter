# JSON files output by ExpansionHunter

ExpansionHunter writes its most detailed outputs to a JSON file called `<output-prefix>.json`. For example, the JSON below shows results for 2 loci, `HTT` and `C9ORF72`, genotyped with these non-default options: `--output-motif-composition all-loci` and `--output-flanking-variants`. Long values are shortened with `...`:

```
{
  "SampleParameters": { "SampleId": "HG02622_spiked", "Sex": "Female" },
  "RunInfo": {
    "AnalysisMode": "optimized-streaming",
    "CommandLine": "ExpansionHunter --reads HG02622_spiked.bam --reference hg38.fa --catalog catalog.json --output-prefix HG02622_spiked --analysis-mode optimized-streaming --output-motif-composition all-loci --output-flanking-variants",
    "Commit": "1d138f4",
    "GenotypeQualityModelVersion": "genotype_quality_model_from_HG002_and_CHM1_CHM13_plus50.20261221",
    "GenotypingApproach": "auto",
    "MotifCompositionEnabled": true,
    "ReadLength": 150,
    "Source": "github.com/bw2/ExpansionHunter",
    "Threads": 1,
    "Version": "7.0.0"
  },
  "LocusResults": {
    "HTT": {
      "AlleleCount": 2,
      "CompressedReadViz": "HAUAMmtSrQC2LGh94tWB1wcB...",
      "Coverage": 56.43,
      "FragmentLength": 460,
      "Haplotypes": [
        {
          "ConsensusSequence": "CAGCAGCAGCAGCAGCAGCAGCAG...",
          "ConsensusSequenceReadSupport": "999999999999999999999999...",
          "FlankingVariants": {
            "chr4:3074454-C-G": "0,15,0",
            "chr4:3074530-T-TGCGGGG": "23,0,0",
            ...
          },
          "FlankingVariantsRegion": "chr4:3074130-3075952",
          "Repeats": {
            "HTT": {
              "AlleleSize": 17,
              "Depth": 21.059,
              "HighQualityUnambiguousReads": 22,
              "LeftFlankNormalizedDepth": 1.211,
              "MeanDeletedBasesWithinRepeats": 0.0,
              "MeanInsertedBasesWithinRepeats": 0.0,
              "PredictedLengthCorrectionFactor": 1.0,
              "QD": 0.996,
              "ReadRepeatPurity": 1.0,
              "RightFlankNormalizedDepth": 1.066,
              "StrandBiasBinomialPhred": 0.0,
              "pOk": 0.996,
              "pTooLong": 0.001,
              "pTooShort": 0.004
            },
            "HTT_CCG": { "AlleleSize": 9, ... }
          }
        },
        {
          "ConsensusSequence": "CAGCAGCAGCAGCAGCAGCAGCAG...",
          "ConsensusSequenceReadSupport": "999999999999999999999999...",
          "FlankingVariants": {
            "chr4:3074454-C-G": "0,11,0",
            "chr4:3074530-T-TGCGGGG": "0,20,0",
            ...
          },
          "FlankingVariantsRegion": "chr4:3074175-3075945",
          "Repeats": {
            "HTT": { "AlleleSize": 19, ... },
            "HTT_CCG": { "AlleleSize": 12, ... }
          }
        }
      ],
      "LocusId": "HTT",
      "ReadLength": 150,
      "RepeatAllelePhasing": {
        "FragmentsSupportingChosenPairingOverNextBest": 31,
        "FragmentsSupportingNextBestPairingOverChosen": 0
      },
      "Variants": {
        "HTT": {
          "CountOfOfftargetReadPairs": 0,
          "CountsOfFlankingReads": "(1, 1), (2, 4), (3, 1), (4, 2), (5, 2), (6, 5), ...",
          "CountsOfInrepeatReads": "()",
          "CountsOfSpanningReads": "(17, 15), (18, 1), (19, 24)",
          "Genotype": "17/19",
          "GenotypeConfidenceInterval": "17-17/19-19",
          "GenotypeConfidenceIntervalWithOfftargetReads": "17-17/19-19",
          "GenotypeWithOfftargetReads": "17/19",
          "ReferenceRegion": "chr4:3074876-3074933",
          "ReferenceRepeatPurity": 1.0,
          "RepeatUnit": "CAG",
          "VariantId": "HTT",
          "VariantSubtype": "Repeat",
          "VariantType": "Repeat"
        },
        "HTT_CCG": {
          "CountsOfFlankingReads": "(1, 3), (3, 1), (4, 2), (5, 2), (6, 3), (7, 1), ...",
          "CountsOfInrepeatReads": "()",
          "CountsOfSpanningReads": "(9, 15), (12, 29)",
          "Genotype": "9/12",
          "GenotypeConfidenceInterval": "9-9/12-12",
          "ReferenceRegion": "chr4:3074939-3074966",
          "ReferenceRepeatPurity": 0.963,
          "RepeatUnit": "CCG",
          "VariantId": "HTT_CCG",
          "VariantSubtype": "Repeat",
          "VariantType": "Repeat"
        }
      }
    },
    "C9ORF72": {
      "AlleleCount": 2,
      "CompressedReadViz": "HAMAMpRhlVVqZVVqZZUUWQUB...",
      "CompressedReadVizWithOfftargetReads": "HAMAMpRhlVVqZVVqZZUUWQUB...",
      "Coverage": 39.97,
      "FragmentLength": 457,
      "Haplotypes": [
        {
          "AlleleSize": 4,
          "ConsensusSequence": "GGCCCCGGCCCCGGCCCCGGCCCC",
          "ConsensusSequenceReadSupport": "999999999999999999999999",
          "Depth": 16.917,
          "FlankingVariants": { "chr9:27573579-A-G": "0,8,0" },
          "FlankingVariantsRegion": "chr9:27572981-27573980",
          "HighQualityUnambiguousReads": 15,
          "LPS": { "GGCCCC": 4 },
          "LPSRange": { "GGCCCC": "4-4" },
          "LeftFlankNormalizedDepth": 0.833,
          "MeanDeletedBasesWithinRepeats": 0.0,
          "MeanInsertedBasesWithinRepeats": 3.6,
          "MotifPairs": { "[1][1]": { "count": 18, "reads": 9 } },
          "Motifs": { "1:GGCCCC": { "count": 27, "reads": 9 } },
          "PredictedLengthCorrectionFactor": 1.0,
          "QD": 0.945,
          "ReadRepeatPurity": 0.835,
          "RightFlankNormalizedDepth": 1.15,
          "StrandBiasBinomialPhred": 4.115,
          "pOk": 0.898,
          "pTooLong": 0.089,
          "pTooShort": 0.013
        },
        { "AlleleSize": 29, ... }
      ],
      "LocusId": "C9ORF72",
      "MotifPairsInAllReads": { "[1][1]": { "count": 109, "reads": 23 } },
      "MotifsInAllReads": { "1:GGCCCC": { "count": 144, "reads": 26 } },
      "ReadLength": 150,
      "Variants": {
        "C9ORF72": {
          "CountOfOfftargetReadPairs": 1,
          "CountsOfFlankingReads": "(1, 2), (2, 2), (3, 1), (4, 2), (5, 1), (11, 2), (14, 2), (17, 1)",
          "CountsOfInrepeatReads": "(25, 2)",
          "CountsOfSpanningReads": "(4, 8), (5, 2), (6, 5)",
          "Genotype": "4/29",
          "GenotypeConfidenceInterval": "4-4/26-65",
          "GenotypeConfidenceIntervalWithOfftargetReads": "4-4/30-73",
          "GenotypeWithOfftargetReads": "4/34",
          "ReferenceRegion": "chr9:27573528-27573546",
          "ReferenceRepeatPurity": 1.0,
          "RepeatUnit": "GGCCCC",
          "VariantId": "C9ORF72",
          "VariantSubtype": "Repeat",
          "VariantType": "Repeat"
        }
      }
    }
  },
  "RunStats": {
    "Completed": "2026-12-28T12:34:36",
    "PeakRssMemoryMb": 77.7,
    "Runtime": "0s",
    "Started": "2026-12-28T12:34:36"
  }
}
```

This page describes:

* [Top-level records and locus results](#top-level-records-and-locus-results)
* [Repeat records](#repeat-records), [small variant records](#small-variant-records) and [skipped locus records](#skipped-locus-records)
* [Haplotypes](#haplotypes), which list what is known about each allele or haplotype:
  * by default: [allele quality metrics](07_AlleleQualityMetrics.md) and [consensus sequences](#consensus-sequences)
  * if enabled on the command line or in the catalog: [motif composition](#motif-composition), [longest pure segments](#longest-pure-segments) and [flanking variants](#flanking-variants)
* Other fields of the locus record: [repeat allele phasing](#repeat-allele-phasing), [compressed read visualization](#compressed-read-visualization) and [copied catalog fields](#copied-catalog-fields)
* How reads from other parts of the genome are used: [off-target region discovery](#off-target-region-discovery) and [loci that list off-target regions](#loci-that-list-off-target-regions)

## Top-level records and locus results

The JSON file has these top-level records:

 * `SampleParameters` Contains `SampleId` and `Sex`
 * `RunInfo` Contains `Version` (e.g. `7.0.0`), `Commit` (the specific source code commit it was built from), `Source` (the repo that contains the source code for this version of ExpansionHunter), `AnalysisMode` (e.g. `seeking` or `optimized-streaming`), `GenotypingApproach` (`auto`, `only-quick`, or `only-full`; only added in optimized-streaming mode), `Threads` (the number of threads used), `ReadLength` (the length of the longest read among the first 1,000 reads; input catalog loci that are too wide given this read length are skipped, see [Skipped locus records](#skipped-locus-records)), `CommandLine` (the full command-line used to start ExpansionHunter), `MotifCompositionEnabled` (`true` if [motif composition](#motif-composition) was enabled for any locus, either by `--output-motif-composition` or by `"OutputMotifComposition": true` in the catalog, otherwise left out), and `GenotypeQualityModelVersion` (specifying which genotype quality model is being used). The output JSON file always contains the `RunInfo` section above the locus results section, so a reader can parse it without having to read the whole JSON file.
 * `LocusResults` Analysis results for each locus. In `seeking` mode, it is left out if there are none.
 * `RunStats` ExpansionHunter's start and end times as well as peak memory usage during the run: `Started`, `Completed`, `Runtime` and `PeakRssMemoryMb`.

The locus results entries contain these fields:

 * `AlleleCount` The expected number of alleles at the locus (`2` for diploid loci, `1` for haploid)
 * `CompressedReadViz` (optional) The locus's read visualization as a compact string, which a web page can later turn into an image (see [Compressed read visualization](#compressed-read-visualization)). Written by default for all loci that contain only repeats and were genotyped in `seeking` mode, or by the full genotyper in `optimized-streaming` mode. Disable with `--disable-compressed-readviz-output`.
 * `CompressedReadVizWithOfftargetReads` (optional) Same thing as `CompressedReadViz` but for `GenotypeWithOfftargetReads` whenever that's generated and differs from `Genotype` (see [Off-target region discovery](#off-target-region-discovery)).
 * `Coverage` Estimated average read depth in the two flanks of this locus.
 * `FragmentLength` The fragment size estimated from read pairs fully contained in either the left or right flank of the repeat region
 * `Haplotypes` (optional) List with everything that describes one allele (or one haplotype, at loci with more than one repeat): the allele quality metrics, consensus sequence, motif counts, longest pure segments and flanking variants (see [Haplotypes](#haplotypes)).
 * `LocusId` Unique locus identifier
 * `LocusSkippedReason` (optional) Only written if the locus was skipped and not analyzed, in which case its record will have no other fields besides this and `LocusId` (see [Skipped locus records](#skipped-locus-records)). 
 * `MotifsInAllReads` and `MotifPairsInAllReads` (optional) How many times each motif, and each pair of adjacent motifs, was observed in the reads that overlap the repeat. Only written when `--output-motif-composition` is specified, or at loci with `"OutputMotifComposition": true` in the catalog (see [Motif composition](#motif-composition)).
 * `ReadLength` Mean length of the reads counted for `Coverage`
 * `RepeatAllelePhasing` (optional) Written by default for loci with more than one repeat if there is more than one way to pair their alleles: it reports how strongly the reads support the pairing in `Haplotypes` (see [Repeat allele phasing](#repeat-allele-phasing))
 * `Variants` Genotypes and other information for each of the repeats (or other variant types) analyzed at this locus

The structure of records in the `Variants` field is different for repeats and small variants (insertions, deletions, and swaps).

## Repeat records

Repeat records contain the following fields.
* `VariantId` Unique variant identifier
* `RepeatUnit` Repeat motif in the reference orientation
* `ReferenceRepeatPurity` (optional) Fraction of the reference repeat-region bases that match a perfect repeat sequence (e.g. CAG.CAG.CAG.CAG) of the `RepeatUnit`, ranging from 0 to 1 (with `1.0` = a perfectly pure reference repeat sequence). Compare with the per-allele, read-derived [`ReadRepeatPurity`](07_AlleleQualityMetrics.md#readrepeatpurity) in `Haplotypes`. Written by default. Disable with `--disable-quality-metrics`.
* `VariantType` Always set to "Repeat"
* `VariantSubtype` Either "Repeat" or "RareRepeat", as specified by `VariantType` in the input catalog (see [Catalog files](04_VariantCatalogFiles.md))
* `Genotype` Repeat genotype specifying the estimated number of repeats in each allele (e.g. `12/32`)
* `MissingGenotypeReason` (optional) Written if the locus has no genotype (i.e. the `Genotype` field is absent from the JSON, while the VCF has `./.`, or `.` for haploid loci). Its value is always `"low_coverage"`, meaning the locus has no reads, or its `Coverage` is below `--min-locus-coverage`, or below the locus's `MinimalLocusCoverage` if the catalog has one (half of that for haploid loci). See also [Skipped locus records](#skipped-locus-records).
* `GenotypeConfidenceInterval` Genotype confidence interval for each repeat allele (eg. `12-12/30-42`)
* `GenotypeWithOfftargetReads`, `GenotypeConfidenceIntervalWithOfftargetReads` and `CountOfOfftargetReadPairs` (optional) When offtarget discovery is enabled for a locus, or the locus lists `OfftargetRegions` for a `RareRepeat`, these fields contain the genotype computed after including any in-repeat read pairs found within the discovered or listed off-target regions, the corresponding confidence interval, and the number of off-target read pairs (see [Off-target region discovery](#off-target-region-discovery) and [Loci that list off-target regions](#loci-that-list-off-target-regions)).
* `QuickGenotype` (optional) Boolean flag. When using `--analysis-mode optimized-streaming`, this flag marks genotypes produced by the fast heuristic path rather than the full genotyper. The field is absent for full-genotyper calls, so a consumer should treat "absent" as `false`. 
* `ReservoirSampling` (optional) Set to `true` when the locus exceeded the `--max-depth` cap, and so was genotyped from a random subset of its read pairs (see `--max-depth` in [Usage](03_Usage.md)). The field is absent otherwise. Reservoir sampling is only done in `--analysis-mode optimized-streaming`, and even there, `RareRepeat` loci with `OfftargetRegions` are never capped, so they never have this field.
* `GenotypingTimeMillis` (optional) How long it took to analyze the locus after its reads were collected, in milliseconds of thread CPU time. This mostly covers building the locus graph, processing the reads and genotyping. It includes the time spent reading off-target regions. Only written when `--output-genotype-timing` is used with `--analysis-mode optimized-streaming`, for both fast-path and fully genotyped loci.
* `CountsOfSpanningReads` Summary of identified spanning reads given as a JSON string containing comma-separated `(n, m)` entries where `n` is the number of repeat units spanned by the spanning read and `m` is the number of such reads (for example `"(15, 3), (16, 9)"`; an empty summary is the string `"()"`). Note this is a string, not a JSON array.
* `CountsOfFlankingReads` An analog of `CountsOfSpanningReads` for flanking reads
* `CountsOfInrepeatReads` An analog of `CountsOfSpanningReads` for in-repeat reads
* `ReferenceRegion` 0-based half-open reference coordinates of the repeat region (`chrom:start-end`). The chromosome name has a `chr` prefix only if it does in the header of the reads file (`--reads`), regardless of how it's written in the catalog or the reference FASTA.
* `RFC1MotifAnalysis` (optional) Only at the RFC1 locus (see `RFC1MotifAnalysis` in [Catalog files](04_VariantCatalogFiles.md#catalog-field-definitions)). An object with `Call` (`normal`, `potential carrier`, `carrier` or `affected`) and `Description` (the reason for the call, e.g. `2 expanded pathogenic alleles`). It is absent when the locus has no genotype (e.g. low coverage).

What is known about each allele, such as its quality metrics and consensus sequence, is in the [`Haplotypes`](#haplotypes) of the locus record.

## Small variant records

Records for small variants contain the following fields.
* `VariantId` Unique variant identifier
* `VariantType` Always set to "SmallVariant"
* `VariantSubtype` Either "Insertion", "Deletion", "Swap", or "SMN" (a swap whose `VariantType` in the catalog is `SMN`)
* `ReferenceRegion` Reference region of the variant
* `CountOfRefReads` Number of reads supporting the ref allele
* `CountOfAltReads` Number of reads supporting the alt allele
* `StatusOfRefAllele` Whether the reference allele is there: "Present", "Absent" or "Uncertain"
* `StatusOfAltAllele` The same for the alternate allele
* `LogLikelihoodRefAllelePresent` Log-likelihood ratio for the reference allele being present
* `LogLikelihoodAltAllelePresent` Log-likelihood ratio for the alternate allele being present
* `Genotype` (optional) Formed, as usual, from `0`s and `1`s corresponding to ref and alt alleles
* `MissingGenotypeReason` (optional) Written if the `Genotype` field is missing: `"low_coverage"` (the locus has no reads, or its `Coverage` is below `--min-locus-coverage`) or `"no_supporting_reads"` (no read supports either allele). See also [Skipped locus records](#skipped-locus-records).

## Skipped locus records

When a locus is skipped, a compact placeholder is written under `LocusResults`. It contains only 2 fields: `LocusId` and `LocusSkippedReason`

* `LocusId` Unique locus identifier
* `LocusSkippedReason` Why the locus was skipped. Possible values include:
  
  * `"contig_not_in_reads_file"` The contig of the `ReferenceRegion` or `TargetRegion` isn't in the header of the reads file.
  * `"too_close_to_contig_end"` The locus is less than `--region-extension-length` bases from the start or end of its contig.
  * `"reference_region_is_too_wide"` The reference region of the locus (from the start of its first `ReferenceRegion` to the end of its last) is wider than `--max-locus-width-in-read-lengths` (2 by default) times the `ReadLength` in `RunInfo`.
  * `"motif_is_too_long"` The longest motif of the locus is longer than half of the `ReadLength` in `RunInfo`.
  * `"only_quick"` (only in `optimized-streaming` mode) The fast heuristic genotyper couldn't confidently genotype the locus, and `--genotyping-approach only-quick` rules out the full genotyper.
  * `"locus_definition_invalid_locus_structure"` The `LocusStructure` can't be parsed (e.g. it has lowercase bases) or doesn't contain any variant.
  * `"locus_definition_lists_dont_match"` The `LocusStructure` doesn't have the same number of variants as `ReferenceRegion`, `VariantType` or `VariantId`.
  * `"locus_definition_invalid_variant_type"` The `VariantType` doesn't fit the locus: it's `SmallVariant` or `SMN` for a repeat, or more than one repeat is a `RareRepeat`.
  * `"locus_definition_reference_regions_too_far_apart"` The `ReferenceRegion`s of the locus are on different contigs or more than 500 bp apart.
  * `"locus_definition_ref_bases_mismatch_reference"` The reference sequence at the `ReferenceRegion` of a small variant isn't one of its alleles. For an `SMN` variant, it must be the first one.
  * `"locus_definition_invalid_genotyping_parameter"` The `ErrorRate` of a locus with a small variant isn't between 0 and 1, or its `LikelihoodRatioThreshold` is negative.
  * `"too_many_Ns_in_flanks"` The reference has more than 5 `N`s in the flanks of the locus (`--region-extension-length` bases on each side). Only the full genotyper needs the flanks, so in `optimized-streaming` mode, the fast heuristic genotyper can still genotype these loci.
  * `"contig_not_in_reference_fasta"` The contig is in the reads file but not in the reference FASTA. This is also written if the FASTA has a shorter version of the contig, which ends before the locus or its flanks do.
  * `"unexpected_error_during_genotyping"` An unexpected error while genotyping the locus.
  
  For all of these except `"only_quick"`, the log has the exact error message.

These records are left out with `--skip-missing-genotypes`, except the `"only_quick"` ones. The `"contig_not_in_reads_file"` and `"too_close_to_contig_end"` records are also left out with `--start-with` or `--n-loci`, since otherwise every part of a catalog that is split across several runs would have them. For the same reason, `--region` leaves out the `"contig_not_in_reads_file"` ones.

Example:
```json
"MY_LOCUS": {
    "LocusId": "MY_LOCUS",
    "LocusSkippedReason": "too_many_Ns_in_flanks"
}
```

## Haplotypes

The `Haplotypes` field of the locus record lists new output fields (added after ExpansionHunter v5) that relate to a single allele. At loci with one repeat, each entry is one allele, in the order of `Genotype` (the shorter allele first):

```
"Haplotypes": [
  { "AlleleSize": 4, "ConsensusSequence": "GGCCCCGGCCCC...", "Depth": 16.917, "pOk": 0.898, ... },
  { "AlleleSize": 29, "ConsensusSequence": "GGCCCCGGCCCC...", "Depth": 4.241, "pOk": 0.0, ... }
]
```

These entries have the following fields:

* `AlleleSize` The allele's size in repeat units, same as in `Genotype`.
* `Depth`, `QD`, `pOk` and the other [allele quality metrics](07_AlleleQualityMetrics.md), including the predictions of the genotype-quality model. Written by default, except at loci that contain a `SmallVariant`. Disable with `--disable-quality-metrics`.
* `ConsensusSequence` and `ConsensusSequenceReadSupport` (optional) The allele's sequence, and the number of reads that support each base call. Written by default. Disable with `--disable-consensus-sequences`. See [Consensus sequences](#consensus-sequences).
* `Motifs` and `MotifPairs` (optional) The motif counts of the reads that could be assigned to this allele. See [Motif composition](#motif-composition).
* `LPS` and `LPSRange` (optional) The longest pure segment of each motif. See [Longest pure segments](#longest-pure-segments).
* `FlankingVariants` and `FlankingVariantsRegion` (optional) The SNVs and indels in the flanks. Only written when `--output-flanking-variants` is specified. See [Flanking variants](#flanking-variants).

At loci with more than one repeat, each entry is a haplotype with one allele for each repeat region. The `AlleleSize` and quality metrics of these alleles are under the `Repeats` substructure, keyed by `VariantId`, while the consensus sequence and the flanking variants are those of the whole haplotype:

```
"Haplotypes": [
  {
    "ConsensusSequence": "CAGCAGCAGCAG...",
    "ConsensusSequenceReadSupport": "999999999999...",
    "Repeats": {
      "HTT": { "AlleleSize": 17, "Depth": 21.059, ... },
      "HTT_CCG": { "AlleleSize": 9, "Depth": 19.0, ... }
    }
  },
  ...
]
```

Here, the entries are sorted by the size of the first repeat, then the next one, and so on. See [Repeat allele phasing](#repeat-allele-phasing) for how the alleles are paired.

**Number of entries:** the Haplotypes array has a single entry if every repeat is homozygous or hemizygous, and otherwise there are two. The exception is a homozygous genotype whose two alleles have different [consensus sequences](#consensus-sequences), which also gets two entries.

**Quality metrics of a homozygous repeat:** these are computed from the reads of both alleles together. If there are two entries anyway, for one of the two reasons above, the metrics will only be added to the first entry. The second one still has the `AlleleSize` of the repeat, as well as the fields that are computed separately for each entry, such as the consensus sequence. If every repeat at the locus is homozygous, `FlankingVariants` and `FlankingVariantsRegion` are also only in the first entry. Otherwise, each entry has its own.

`Haplotypes` is left out if the locus has no genotype. At loci with one repeat, it is also left out if there is nothing to add to the genotype, for example because all of these outputs are disabled.

## Consensus sequences

Each allele gets a simple consensus sequence: the most common base at each position across the confidently placed reads (the darker-colored reads in the REViewer read visualizations). Insertions, deletions, and soft-clipped bases within reads are not incorporated into the consensus sequence. For a homozygous genotype, there is usually a single consensus sequence, built from the reads of both alleles together. The exception is a call whose spanning reads split cleanly into two groups that differ at high-quality bases, leading to one consensus sequence per group, each in its own `Haplotypes` entry. At loci with `QuickGenotype`, the consensus sequence comes from the reads' original alignment to the reference, so it does include insertions and deletions. At these loci, a homozygous genotype can also get two consensus sequences if its alleles differ in length by less than one repeat unit. For example, 15 bp and 17 bp of a CAG repeat both count as 5 repeat units. Consensus sequences are not supported for loci that contain a `SmallVariant` entry in `VariantType`. 

* `ConsensusSequence` The consensus sequence. Positions not overlapped by any confidently placed reads are reported as 'N'.
* `ConsensusSequenceReadSupport` A sequence of digits with the same length as the consensus sequence. Each digit (0-9) is the number of confidently placed reads that support the base at that position in the consensus sequence. A value of '9' indicates 9 or more reads.

Example:
```json
"ConsensusSequence": "CAGCAGCAGCAGCAGCAGCAGCAGCNNNGG",
"ConsensusSequenceReadSupport": "888877763333333333333333300022"
```

The `--disable-consensus-sequences` flag leaves these two fields out of the JSON output. 

At loci with more than one repeat, the consensus sequence of a haplotype covers all of its repeats, from the start of the first one to the end of the last one. For example, these are the consensus sequences of the `HTT` locus shown at the top of this page, whose structure is `(CAG)*CAACAG(CCG)*`:

```
"Haplotypes": [
  {
    "ConsensusSequence": "CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAACAGCCGCCGCCGCCGCCGCCGCCGCCGCCG",
    "Repeats": { "HTT": { "AlleleSize": 17, ... }, "HTT_CCG": { "AlleleSize": 9, ... } },
    ...
  },
  {
    "ConsensusSequence": "CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAACAGCCGCCACCGCCGCCGCCGCCGCCGCCGCCGCCGCCT",
    "Repeats": { "HTT": { "AlleleSize": 19, ... }, "HTT_CCG": { "AlleleSize": 12, ... } },
    ...
  }
]
```

The second sequence ends in `CCT` because this haplotype has three `CCT`s after its `CCG`s, while the reference has two. The extra one is counted as the last unit of the `HTT_CCG` repeat.

## Repeat allele phasing

At loci with more than one repeat (such as `HTT`, whose structure is `(CAG)*CAACAG(CCG)*`), the alleles in a [`Haplotypes`](#haplotypes) entry are on the same haplotype. Which alleles go together is decided by a phasing algorithm borrowed from REViewer. If at least two of the repeats are heterozygous, there is more than one way to pair their alleles. The `RepeatAllelePhasing` record describes how strongly the reads support the reported phasing compared to the next most likely one:

* `FragmentsSupportingChosenPairingOverNextBest` Number of read pairs whose best alignment scores higher on the haplotypes of the chosen pairing than on those of the next-best pairing. Only read pairs that cover more than one of the repeats can tell the pairings apart.
* `FragmentsSupportingNextBestPairingOverChosen` The same count for the second-best pairing. When both counts are 0, typically because no read pair covers more than one repeat, the reported pairing is arbitrary and should not be relied on. 

The phasing is most reliable when the first count is high and the second is close to 0. It is less certain if the second count is a large fraction of the first, or if both counts are low.

Example:
```json
"RepeatAllelePhasing": {
  "FragmentsSupportingChosenPairingOverNextBest": 11,
  "FragmentsSupportingNextBestPairingOverChosen": 0
}
```

If any of the repeats has no genotype, the locus will have neither `Haplotypes` nor `RepeatAllelePhasing` fields.

## Motif composition

When `--output-motif-composition` is specified, the output JSON file describes which motifs were observed within the read sequences that overlap each locus. To get this only at specific loci, add `"OutputMotifComposition": true` to their catalog records instead (see [Catalog files](04_VariantCatalogFiles.md#catalog-field-definitions)).

The counts of all reads are in the `MotifsInAllReads` and `MotifPairsInAllReads` fields of the locus record. The `Motifs` and `MotifPairs` in each [`Haplotypes`](#haplotypes) entry count only the reads that could be assigned to that allele. For example:

```
"MotifsInAllReads": {
    "1:CAG": { "count": 305, "reads": 20 },
    "2:CAA": { "count": 15,  "reads": 9 }
},
"MotifPairsInAllReads": {
    "[1][1]": { "count": 250, "reads": 20 },
    "[1][2]": { "count": 14,  "reads": 9 },
    "[2][1]": { "count": 13,  "reads": 9 }
},
"Haplotypes": [
    {
        "AlleleSize": 15,
        "Motifs": {
            "1:CAG": { "count": 130, "reads": 9 }
        },
        "MotifPairs": {
            "[1][1]": { "count": 118, "reads": 9 }
        },
        ...
    },
    {
        "AlleleSize": 18,
        "Motifs": {
            "1:CAG": { "count": 160, "reads": 10 },
            "2:CAA": { "count": 15,  "reads": 9 }
        },
        "MotifPairs": {
            "[1][1]": { "count": 120, "reads": 10 },
            "[1][2]": { "count": 14,  "reads": 9 },
            "[2][1]": { "count": 13,  "reads": 9 }
        },
        ...
    }
]
```

* `MotifsInAllReads` and `Motifs` Keys are `"<id>:<motif>"`. Motif IDs are numbered from 1, sorted by how frequently they were observed in all reads.

* `MotifPairsInAllReads` and `MotifPairs` Keys are `"[<id>][<id>]"`. They represent consecutive motif pairs observed within the read sequences. Pairs are counted only between neighboring repeat units with nothing in between them, so two repeat units separated by an indel are not counted as a pair (though they could be added to the individual observed motif counts). For example, if a read contains a `CAG.CAG.CAA.CAA.CAG.CAG.CAG` sequence at a `CAG` repeat locus where `CAA` is an accepted motif (see below), it would add the following counts to the output:

  ```json
  "MotifsInAllReads": {
      "1:CAG": { "count": 5, "reads": 1 },
      "2:CAA": { "count": 2, "reads": 1 }
  },
  "MotifPairsInAllReads": {
      "[1][1]": { "count": 3, "reads": 1 },
      "[1][2]": { "count": 1, "reads": 1 },
      "[2][1]": { "count": 1, "reads": 1 },
      "[2][2]": { "count": 1, "reads": 1 }
  }
  ```

* Each value is an object `{ "count": <occurrences>, "reads": <reads> }`: how many times the motif (or motif pair) was counted, and how many distinct reads contain at least one counted occurrence. Counts grow with depth; `Coverage` can be used to normalize them.

Additional details:

* A catalog can list the motifs expected at a locus in an optional `KnownMotifs` field (see [Catalog files](04_VariantCatalogFiles.md)).
* Reads are parsed using their original BAM/CRAM alignments rather than their alignments to the locus graph. A read made of a different motif than the catalog motif usually fails graph alignment, but it is kept here.
* The bases aligned between the two edges of the reference repeat sequence are extracted, along with soft-clipped bases that continue the repeat, and in-repeat reads. An in-repeat read placed away from the locus is used when its mate lies in a flank next to the locus. The read pairs found in off-target regions, whether [discovered](#off-target-region-discovery) or [listed in the catalog](#loci-that-list-off-target-regions), are not used, so these counts are the same with or without them.
* The repeat sequence is split into repeat units of the same size as the catalog motif. Where a repeat unit does not match an accepted motif, the splitter looks ahead up to one motif length so that an indel or a partial repeat unit does not disrupt every subsequent repeat unit. The accepted motifs are the catalog motif, the motifs from the reference repeat sequence, motifs from the locus's `KnownMotifs` list that are found in the reads, and the new motifs that pass the tests below. 
* A motif that is not in the reference repeat sequence (a new motif) is counted only if it is seen in at least 2 read pairs, in at least 0.5% of the read pairs, and in enough read pairs that it cannot be explained away as a sequencing error given a per-base error rate of 0.001. Motifs listed in `KnownMotifs` only need to pass the first two tests. 
* A homopolymer repeat unit (such as `GGG` at a CAG locus) is never counted as a new motif.
* A repeat unit that differs from a more common motif at a low-quality base is not counted.
* The motif counts for each allele are only written when at least one read could be unambiguously assigned to either allele, for heterozygous calls whose allele sizes differ by at least 2 repeat units, or by 1 when at least 3 spanning reads support each size. They are also included for full-genotyper calls whose two alleles have the same size but different [consensus sequences](#consensus-sequences), where each read is assigned to the allele whose consensus sequence it matches better. For heterozygous calls, reads are assigned based on the allele length they support. For example, a flanking read is assigned to the long allele if it is longer than the short allele by more than 1 repeat unit and by more than 10%. Reads that cannot be assigned count only toward `MotifsInAllReads` and `MotifPairsInAllReads`, so the counts of the two alleles can add up to less than these.

Limitations:

* Motif composition is not supported at loci with more than one repeat, such as `HTT` (`(CAG)*CAACAG(CCG)*`).
* The motif has to be at least 2 bp long, and at most a third of the read length.
* Repeat units whose length differs from the catalog motif (for example 29 or 31 bp repeat units in a VNTR with a 30 bp motif) are not counted. 

## Longest pure segments

A pure segment is a run of consecutive repeat units that all match the motif exactly (see [[Danzi 2025](https://doi.org/10.1101/2025.01.06.631535)]). Wherever a locus has [motif composition counts](#motif-composition) and [consensus sequences](#consensus-sequences) (even if `--disable-consensus-sequences` hides them from the output), each [`Haplotypes`](#haplotypes) entry will include the estimated length of the longest pure segment (LPS) for the repeat's motifs in that allele:

```
"Haplotypes": [
  { "AlleleSize": 14, "LPS": { "CAG": 14 }, "LPSRange": { "CAG": "14-14" }, ... },
  { "AlleleSize": 45, "LPS": { "CAG": 40 }, "LPSRange": { "CAG": "10-45" }, ... }
]
```

* `LPS` The estimated LPS of each motif, in repeat units. It is `null` if it can't be estimated: none of the bases in the allele's consensus sequence is supported by at least 2 reads and close enough to a flank that a read can cover both, the allele's motif counts are empty or contain more than one motif, and the reads don't show it directly either.
* `LPSRange` The range of LPS values that fit the consensus sequence, the motif counts and the reads. It is not a statistical confidence interval.

How the LPS is estimated:

* The consensus sequence shows where the interruptions are, but it is only reliable near the flanks. 
* The motif composition counts don't show where each motif is, but they cover the whole allele, including the middle of alleles longer than a read.
* If the allele's motif composition counts contain only one motif, the parts of that allele that its consensus sequence doesn't show reliably are assumed to consist of that one motif. This is how pure expansions longer than a read can have an LPS. Interruptions that the consensus sequence does show reliably still end a segment. 
* If the counts contain several motifs and the middle of the allele can't be seen reliably, the same is done for a motif that makes up at least half of the counts, as long as the reliable parts of the consensus sequence already show as many units of other motifs as the counts predict for the whole allele. This is how a long expansion with interruptions only near its ends can have a long `LPS`. It is not done at loci with `QuickGenotype`.

Which motifs are listed:

* The main motif of each allele. This is the most common one in the allele's motif composition counts or, if these are empty, in the reliable parts of its consensus sequence.
* Any other motif that is listed in the motif composition counts and has an LPS of at least 3.

Only motifs in `MotifsInAllReads` are considered. If none are listed, both `LPS` fields are left out.

Limitations:

* Two alleles with the same length but different interruptions can only be told apart if enough reads span the repeat and split cleanly into two groups (see [Consensus sequences](#consensus-sequences)). Otherwise, they share one consensus sequence, built from the reads of both.
* With `--output-motif-composition loci-with-non-ref-motifs`, loci whose reads show only reference motifs (such as pure alleles) have no motif counts, and so no `LPS`.
* Read pairs from off-target regions are not used for computing `LPS`. 

## Flanking variants

With `--output-flanking-variants`, each [`Haplotypes`](#haplotypes) entry gets a `FlankingVariants` field. It lists the SNVs and indels found in the reads that aligned to the flanks of the locus (up to `--region-extension-length` bases on each side), and how many of the haplotype's read pairs support each allele. A read pair is assigned to a haplotype if it clearly aligns to that haplotype's repeat allele and not to the other one. Other read pairs can be assigned by comparing their alleles with those of the assigned pairs, at variants that differ between the two haplotypes. This way, variants that are too far from the repeat to be on the same read pair can still be phased.

Example:

```
"Haplotypes": [
  {
    "AlleleSize": 12,
    "FlankingVariants": { "chr1:1000560-A-G": "7,0,0", "chr1:1001302-CT-C": "0,5,0" },
    "FlankingVariantsRegion": "chr1:1000412-1001398",
    ...
  },
  {
    "AlleleSize": 41,
    "FlankingVariants": { "chr1:1000560-A-G": "0,4,1", "chr1:1001302-CT-C": "0,0,0" },
    "FlankingVariantsRegion": "chr1:1000530-1001240",
    ...
  }
]
```

* `FlankingVariants` Enumerates every variant found in the flanks of this locus, regardless of which haplotype it is on. The keys are the variants in VCF form: `<chrom>:<1-based position>-<REF>-<ALT>`. The values are 3 comma-separated read counts: reads that support the REF allele, those that support ALT, and reads that support some third allele (neither REF nor ALT).
* `FlankingVariantsRegion` The 0-based half-open region (`chrom:start-end`) between the outermost positions in the left and right flanks that are covered by at least 2 of the haplotype's read pairs, including the repeat. If only one flank has a position like this, the region will end at the edge of the repeat on the other side. If neither flank does, the region will be `null`. 

A variant is listed if at least 2 of a haplotype's read pairs support its ALT allele, and they make up at least half of its read pairs at that variant. If every repeat at the locus is homozygous, the read pairs of both haplotypes are counted together, so a quarter is enough. 

If a site has several ALT alleles (i.e. a multiallelic variant), each non-REF allele gets its own key. The third number will indicate how many read pairs  support the other ALT allele. For example, if the reference has an `A` where one haplotype has an `AG` and the other an `AT`:

```
"FlankingVariants": { "chr9:27573484-A-AG": "0,8,0", "chr9:27573484-A-AT": "0,0,8" }   (first haplotype)
"FlankingVariants": { "chr9:27573484-A-AG": "0,0,5", "chr9:27573484-A-AT": "0,5,0" }   (second haplotype)
```

Some details about the counts:

* A read pair counts once, even if both of its reads cover the variant. If its two reads show different alleles, it is left out, both from these counts and when deciding if the variant is listed.
* SNVs at most 2 bases apart in a read are combined into one variant. 
* Reads with more than 3 variants in the flanks are often misaligned or come from another copy of the sequence, so they are not counted as supporting any allele. They do count among the read pairs at a variant when deciding if it is listed, though. This makes it harder for a few misaligned reads to produce false-positive variant calls where many reads have too many variants, as often happens next to a large indel. It can also hide real variants where the person's sequence differs a lot from the reference. 

Limitations:

* Loci that contain small variants aren't supported.
* At loci with more than one repeat, such as `HTT`, the sequence between the repeats isn't checked for variants. 
* In `--analysis-mode optimized-streaming`, loci genotyped by the fast path (`QuickGenotype`) aren't checked for `FlankingVariants`. Add `--genotyping-approach only-full` to use the full genotyper for every locus.
* An indel right next to the repeat isn't reported if it could just as well be placed inside the repeat.

## Compressed read visualization

By default, every locus in `LocusResults` that contains only repeats includes a `CompressedReadViz` string if it was genotyped by the full genotyper (not the quick heuristic-based genotyper in `optimized-streaming` mode). Pass `--disable-compressed-readviz-output` to omit this field (as well as `CompressedReadVizWithOfftargetReads`, see [Off-target region discovery](#off-target-region-discovery)).

This string contains all the information needed to draw the read visualization image for this genotype. To test it out, you can paste the string into [`utils/compressed_read_viz_viewer.html`](../utils/compressed_read_viz_viewer.html), or, to generate the images in your own web page, use the code in [`utils/compressed_read_viz.js`](../utils/compressed_read_viz.js).

## Off-target region discovery

Fragments that originate from deep inside a long expansion typically consist entirely of the repeat sequence, so the short-read aligner may place them in other parts of the genome that contain a similar repeat. During off-target region discovery, ExpansionHunter tracks down these regions in a sample-specific way, and uses the read pairs there to compute a second genotype that can more accurately estimate the size of a large expansion. To find these reads, it looks for read pairs where one read aligned near the locus and its mate is an in-repeat read that aligned far away. It then checks the regions around those mates for more in-repeat reads (similar to the approach used by [STRipy](https://onlinelibrary.wiley.com/doi/10.1002/humu.24382)).

There are two ways to turn this feature on:

* Specify `--discover-offtarget-regions` on the command line to enable it for all loci that consist of a single repeat and don't already define an `OfftargetRegions` list in the input catalog.
* To enable it for specific loci, set `"DiscoverOfftargetRegions": true` in their catalog records. At a locus with several repeats, set this to a list with `true` for one of the repeats (e.g. `"DiscoverOfftargetRegions": [false, true]`, see [Catalog files](04_VariantCatalogFiles.md)).

This feature adds three fields to the output record:

* `CountOfOfftargetReadPairs` The number of read pairs where both reads were in-repeat reads. Besides the pairs in the off-target regions, this includes pairs that were placed at the locus itself but that `Genotype` ignores, because reads without any flanking sequence can't be aligned to the locus.
* `GenotypeWithOfftargetReads` The genotype after adding these read pairs. They are only added if the locus already shows signs of an expansion, meaning that it has an in-repeat read where the repeat covers at least 90% of the read length. Otherwise, or if no such pairs were found, this will have the same value as `Genotype`. 
* `GenotypeConfidenceIntervalWithOfftargetReads` The confidence interval for `GenotypeWithOfftargetReads`.

In the VCF, the `RP_OT`, `REPCN_OT` and `REPCI_OT` fields provide the same information, respectively (see [VCF files](06_OutputVcfFiles.md)).

Everything else in the output is the same as without discovery. This includes `Genotype`, the read counts, the other VCF fields, the regular images and `CompressedReadViz`, the consensus sequences, flanking variants, motif composition, allele quality metrics and the genotype-quality model's predictions.

If `GenotypeWithOfftargetReads` differs from `Genotype`, you also get a second read visualization. It displays the allele sizes in `GenotypeWithOfftargetReads`, and includes the off-target read pairs in light teal. There's no way to tell where in the repeat these pairs came from, so each one is drawn at a random position inside it, with its two reads spaced to give roughly the expected fragment length. This second visualization is available as:

* `CompressedReadVizWithOfftargetReads` in the JSON file, unless you pass `--disable-compressed-readviz-output`.
* An image named `<output-prefix>.<LocusId>.with_offtarget_reads.svg`, if you pass `--plot-all`, or if either genotype meets one of the locus's `PlotReadVisualization` conditions.

If the locus has no genotype because of low coverage, only `CountOfOfftargetReadPairs` is written. All three fields can be missing in `optimized-streaming` mode when the locus was genotyped by the quick genotyper (`QuickGenotype`), or exceeded the max read depth and was downsampled (`ReservoirSampling`).

## Loci that list off-target regions

A catalog can define a locus as a `RareRepeat` with a list of `OfftargetRegions` that is typically generated by simulating reads from a large expansion and seeing where they align in the reference genome (see [Catalog files](04_VariantCatalogFiles.md)). The catalogs in this repository don't have such loci: they use [off-target region discovery](#off-target-region-discovery) instead. Unlike in ExpansionHunter v5, read pairs from the listed regions no longer count toward `Genotype`, `CountsOfInrepeatReads` or `GT` and `REPCN` in the VCF. Instead, they are used to generate a separate `GenotypeWithOfftargetReads`, `GenotypeConfidenceIntervalWithOfftargetReads` and `CountOfOfftargetReadPairs` (`REPCN_OT`, `REPCI_OT` and `RP_OT` in the VCF), and, if `GenotypeWithOfftargetReads` differs from `Genotype`, also `CompressedReadVizWithOfftargetReads`.

## Copied catalog fields

With `--copy-catalog-fields`, any extra fields defined for that locus in the input catalog are copied over to its output record in `LocusResults`. For the catalogs of known disease-associated loci in this repository, these are fields such as `Gene`, `Inheritance` and `Diseases` (which contains the normal and pathogenic size thresholds).
