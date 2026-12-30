# Allele Quality Metrics

ExpansionHunter computes per-allele quality metrics for repeat genotypes, enabling downstream filtering and quality assessment. Quality metrics are enabled by default. To disable them, specify `--disable-quality-metrics`.

## Output Structure

The metrics are written in the [`Haplotypes`](05_OutputJsonFiles.md#haplotypes) list of each locus, next to the `AlleleSize` of the allele they describe. Loci that contain a `SmallVariant` don't have any. Heterozygous calls have metrics for each of the two alleles, while homozygous and hemizygous calls have them once. At loci with one repeat, the shorter allele comes first, as in `Genotype`.

```
"Haplotypes": [
    {
        "AlleleSize": 19,
        "Depth": 15.0,
        "QD": 0.92,
        "MeanInsertedBasesWithinRepeats": 0.0,
        "MeanDeletedBasesWithinRepeats": 0.0,
        "ReadRepeatPurity": 1.0,
        "StrandBiasBinomialPhred": 0.0,
        "LeftFlankNormalizedDepth": 1.2,
        "RightFlankNormalizedDepth": 1.1,
        "HighQualityUnambiguousReads": 12,
        "PredictedLengthCorrectionFactor": 1.0,
        "pOk": 0.94,
        "pTooShort": 0.04,
        "pTooLong": 0.02,
        ...
    },
    {
        "AlleleSize": 45,
        "Depth": 12.0,
        "QD": 0.88,
        ...
    }
]
```

At loci with more than one repeat, the metrics of each repeat are one level deeper, under `Repeats`. There, each entry has the alleles that are on the same haplotype, so the longer allele of a repeat can come first. Use `AlleleSize` to tell which allele the metrics are for:

```
"Haplotypes": [
    {
        "Repeats": {
            "HTT": { "AlleleSize": 17, "Depth": 21.059, "QD": 0.996, ... },
            "HTT_CCG": { "AlleleSize": 9, "Depth": 19.0, "QD": 0.994, ... }
        },
        ...
    },
    ...
]
```

If one of these repeats is homozygous and another one isn't, the metrics of the homozygous one are only in the first entry, and cover both of its alleles.

## Summary

| Field | What it measures | Best value | On fast-path calls |
| --- | --- | --- | --- |
| [`Depth`](#depth) | Read depth of the allele's repeat sequence | | approximate |
| [`QD`](#qd-quality-by-depth) | How well the reads match the allele | 1 | not included |
| [`MeanInsertedBasesWithinRepeats`](#meaninsertedbaseswithinrepeats) | Inserted bases per read | 0 | approximate |
| [`MeanDeletedBasesWithinRepeats`](#meandeletedbaseswithinrepeats) | Deleted bases per read | 0 | approximate |
| [`ReadRepeatPurity`](#readrepeatpurity) | Purity of the repeat sequences within the reads | 1 | from spanning reads |
| [`StrandBiasBinomialPhred`](#strandbiasbinomialphred) | Imbalance between forward and reverse reads | 0 | approximate |
| [`LeftFlankNormalizedDepth`, `RightFlankNormalizedDepth`](#leftflanknormalizeddepth-and-rightflanknormalizeddepth) | Read depth next to the repeat, relative to `Depth` | 1 | not included |
| [`HighQualityUnambiguousReads`](#highqualityunambiguousreads) | High-quality reads that support only this allele | | number of spanning reads |
| [`pOk`, `pTooShort`, `pTooLong`](#pok-ptooshort-ptoolong) | Probability that the allele size is correct, too short or too long | 1 for `pOk` | included |
| [`PredictedLengthCorrectionFactor`](#predictedlengthcorrectionfactor) | Suggested correction of the size | 1 | included |

Fast-path calls are the ones marked `"QuickGenotype": true` in `optimized-streaming` mode (see [below](#quick-path-quickgenotype-true-rows)). 

## Metric Definitions

### AlleleSize

Size of the allele in repeat units, matching the value in `Genotype`.

### Depth

Allele-specific read depth at the repeat: the number of read bases matched to the repeat node divided by the allele's length in base pairs.

### QD (Quality by Depth)

The mean per-read alignment quality over the reads overlapping the repeat.

**Formula:** `QD = sum(readQuality) / numReadsOverlappingRepeat`

Here, the denominator is the number of reads overlapping the repeat node, and `readQuality` for each read is `matchedBases / totalBases`.

A value close to 1.0 indicates high-quality alignments with few mismatches, insertions, or deletions. Lower values may indicate mapping issues or sequence errors. `QD` is not emitted on quick-path (`QuickGenotype: true`) calls (see below).

### MeanInsertedBasesWithinRepeats

Average number of inserted bases within the repeat region per read.

**Formula:** `MeanInsertedBasesWithinRepeats = totalInsertedBasesInRepeat / numReadsOverlappingRepeat`

Elevated values may indicate:
- Somatic mosaicism
- PCR stutter artifacts
- Alignment errors

### MeanDeletedBasesWithinRepeats

Average number of deleted bases within the repeat node per read.

**Formula:** `MeanDeletedBasesWithinRepeats = totalDeletedBasesInRepeat / numReadsOverlappingRepeat`

Similar interpretation to `MeanInsertedBasesWithinRepeats`.

### ReadRepeatPurity

Fraction of the repeat-region read bases (the read bases falling within the repeat region, among the reads supporting this allele) that match a perfect repeat sequence (e.g. CAG.CAG.CAG.CAG) of the catalog motif. Ranges from 0 to 1 (`1.0` = perfectly pure).

**Formula:** `ReadRepeatPurity = matchedRepeatRegionReadBases / totalRepeatRegionReadBases`

Each read contributes only the portion that overlaps the repeat region. This is derived from the read-to-graph alignment (match vs mismatch/insertion against the repeat node), except in optimized-streaming mode when `QuickGenotype` is true, where it is computed from spanning reads only. Low values flag interrupted or compound repeats. The field is omitted when no repeat-region read bases were observed for the allele. See also the per-locus `ReferenceRepeatPurity` (the same measure applied to the reference repeat region), described in [Output JSON Files](05_OutputJsonFiles.md).

### StrandBiasBinomialPhred

Phred-scaled p-value from a binomial test for strand bias.

**Formula:** `StrandBiasBinomialPhred = -10 * log10(binomial_pvalue)`

Tests whether the numbers of forward and reverse reads differ more than expected from a 50/50 ratio. The full genotyper counts only the first read of each pair. Higher values are stronger evidence of a bias: 10 means a p-value of 0.1, 20 means 0.01 and 30 means 0.001. In a large catalog, many alleles reach such values by chance (up to 1 in 100 reach 20).

### LeftFlankNormalizedDepth and RightFlankNormalizedDepth

Coverage in the 20bp flanking regions normalized by allele depth.

**Formula:** `FlankNormalizedDepth = (flankCoveredBases / 20) / Depth`

Values close to 1.0 indicate consistent coverage across the locus. Very low values may indicate:
- Reads not extending into the flanks
- Alignment truncation
- Potential false positive expansions

Very high values usually mean that few reads cover the repeat itself, rather than that the flanks have extra reads. They may indicate:
- An incorrect allele size (too short or too long)
- Repetitive flanking sequence, where reads are harder to place correctly

### HighQualityUnambiguousReads

Count of reads that:
1. Have high alignment quality (match rate ≥ 0.9)
2. Unambiguously support only this allele (not consistent with other allele sizes)

For homozygous and hemizygous (e.g., male X chromosome) genotypes, all reads are considered unambiguous by definition since there is only one distinct allele they could support. The high-quality threshold still applies.

For heterozygous genotypes with different allele sizes, a read is unambiguous only if it can be assigned to exactly one of the two alleles based on its alignment.

Low counts relative to `Depth` may indicate ambiguous read assignments (for heterozygous calls) or lower-quality alignments.

## Genotype-quality model predictions

ExpansionHunter includes a small machine learning model (gradient-boosted trees) that takes an allele's quality metrics and read counts, and predicts whether the allele's size is correct. The model generates four fields for each allele:

| Field | Meaning |
|-------|---------|
| `pOk` | Probability that the called size is close to the true size |
| `pTooShort` | Probability that the called size is too short |
| `pTooLong` | Probability that the called size is too long |
| `PredictedLengthCorrectionFactor` | Estimated `called size / true size` where `pOk` is below 0.5, and 1 elsewhere |

`--genotype-quality-model` can be used to replace the built-in model with a custom one. 

### pOk, pTooShort, pTooLong

These three probabilities add up to 1 (up to rounding). `pOk` is the main one to use for filtering, and the other two say in which direction a call might be wrong. How close to the true allele size a call has to be to count as correct depends on the size of the true allele:

| True allele size | Largest allowed difference |
|------------------|----------------------------|
| below 50 bp | 0 (has to be exact) |
| 50 to 120 bp | 1 repeat unit |
| 121 to 269 bp | 2 repeat units |
| 270 to 599 bp | 4 repeat units |
| 600 bp or more | 8 repeat units |

### PredictedLengthCorrectionFactor

Dividing the called size by this factor produces a corrected size: `AlleleSize / PredictedLengthCorrectionFactor`. A factor below 1 means that the call is probably too short, and a factor above 1 that it's probably too long.

There's no need to check `pOk` before applying this correction factor. Where the model expects the call to be right (`pOk` of 0.5 or more), the factor is 1.

### Homozygous calls

A homozygous call has a single set of metrics and predictions for its two alleles. If the true genotype is heterozygous, the predictions are about the allele that the call misses, or, if it misses both, the one that is further off. For example, if a `10/10` call has a low `pOk` and a high `pTooShort`, the true genotype could be `10/50`. The correction factor then estimates the size of the longer allele only.

## Quick-path (`QuickGenotype: true`) rows

In `--analysis-mode optimized-streaming` some loci are genotyped using simple heuristics rather than the full ExpansionHunter genotyper. Those output records have `"QuickGenotype": true` (see [Output JSON files](05_OutputJsonFiles.md)). For these rows, the allele quality metrics differ from those computed using the full genotyper:

- **Omitted fields:** `QD`, `LeftFlankNormalizedDepth`, and `RightFlankNormalizedDepth` are not computed. A consumer that uses these should treat their absence as "not available" rather than as a zero value.
- **Approximated fields:** `Depth`, `HighQualityUnambiguousReads`, `StrandBiasBinomialPhred`, `MeanInsertedBasesWithinRepeats`, and `MeanDeletedBasesWithinRepeats` are derived from the high-quality spanning-read counts rather than from full graph realignment. In particular, `HighQualityUnambiguousReads` is just the per-allele spanning-read depth.
