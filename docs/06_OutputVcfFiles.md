# VCF files output by ExpansionHunter

ExpansionHunter generates a separate VCF record for each repeat and each [small variant](#small-variants) with information about its location and genotype. A repeat allele whose size differs from the reference is written as `<STRn>` in the `ALT` column, where `n` is the number of repeat units that it spans.

The header of the VCF file describes each field. It also has a `##contig` line, with the name and length from the BAM/CRAM header, for each chromosome that has at least one locus in the catalog.

## Example

The following VCF entry describes the state of the *C9orf72* repeat in a sample with id `HG02622_spiked`, on hg38. It comes from the same run as the example in [JSON files](05_OutputJsonFiles.md).

```
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  HG02622_spiked
chr9    27573528        .       C       <STR4>,<STR29>  .       PASS    SVTYPE=STR;END=27573546;REF=3;RL=18;RU=GGCCCC;VARID=C9ORF72;REPID=C9ORF72 GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC:REPCN_OT:REPCI_OT:RP_OT 1/2:SPANNING/INREPEAT:4/29:4-4/26-65:8/0:7/13:0/2:39.972973:4/34:4-4/30-73:1
```

This line tells us that the first allele spans 4 repeat units while the second allele spans 29 repeat units. The repeat unit is GGCCCC (`RU` INFO field), so the sequence of the first allele is GGCCCC x 4 and the sequence of the second allele is GGCCCC x 29. The repeat spans three repeat units in the reference (`REF` INFO field). The length of the short allele was estimated from spanning reads (`SPANNING`) while the length of the expanded allele was estimated from in-repeat reads (`INREPEAT`). The confidence interval for the size of the expanded allele is (26,65). There are 8 spanning and 7 flanking reads consistent with the repeat allele of size 4 (that is, 8 reads fully contain the repeat of size 4 and 7 flanking reads overlap at most 4 repeat units). Also, there are 13 flanking and 2 in-repeat reads consistent with the repeat allele of size 29. The estimated read depth of the locus's flanks is 40x (`LC` FORMAT field). The last three fields are there because this locus uses [off-target region discovery](05_OutputJsonFiles.md#off-target-region-discovery): one more in-repeat read pair was found elsewhere in the genome (`RP_OT`), and counting it gives a size of 34 for the expanded allele (`REPCN_OT`), with a confidence interval of (30,73).

## Fields

VCF row fields are defined below. Where a `FORMAT` field has one value per allele, the values are separated by `/`. An allele that's the same size as the reference comes first, then the others from shortest to longest.

| Field | Column | Description |
| --- | --- | --- |
| `SVTYPE` | `INFO` | Always `STR` |
| `END` | `INFO` | Position of the last base of the repeat in the reference |
| `REF` | `INFO` | Size of the repeat in the reference, in repeat units |
| `RL` | `INFO` | Size of the repeat in the reference, in base pairs |
| `RU` | `INFO` | Repeat unit |
| `VARID`, `REPID` | `INFO` | The repeat's `VariantId` from the catalog |
| `GT` | `FORMAT` | Genotype: `0` is the reference allele, `1` and `2` are the alleles in the `ALT` column |
| `SO` | `FORMAT` | Type of reads that support each allele: `SPANNING`, `FLANKING` or `INREPEAT` |
| `REPCN` | `FORMAT` | Size of each allele, in repeat units |
| `REPCI` | `FORMAT` | Confidence interval for the size of each allele |
| `ADSP` | `FORMAT` | Number of spanning reads consistent with each allele |
| `ADFL` | `FORMAT` | Number of flanking reads consistent with each allele |
| `ADIR` | `FORMAT` | Number of in-repeat reads consistent with each allele |
| `LC` | `FORMAT` | Estimated read depth of the two flanking regions (same as `Coverage` in the [JSON file](05_OutputJsonFiles.md)) |
| `REPCN_OT` | `FORMAT` | `REPCN` when in-repeat read pairs that didn't align to the locus are also counted, with the alleles in the same order as in `REPCN` (same as `GenotypeWithOfftargetReads` in the JSON file) |
| `REPCI_OT` | `FORMAT` | Confidence interval for the size of each allele in `REPCN_OT` |
| `RP_OT` | `FORMAT` | Number of these read pairs, which were found in off-target regions or placed at the locus without aligning to it (same as `CountOfOfftargetReadPairs` in the JSON file) |

Only repeats with [off-target region discovery](05_OutputJsonFiles.md#off-target-region-discovery) or [listed off-target regions](05_OutputJsonFiles.md#loci-that-list-off-target-regions) have the last three fields. The other fields don't take off-target reads into account.

### Small variants

Records of small variants (insertions, deletions and swaps) have only `VARID` in the `INFO` column, and have these `FORMAT` fields:

| Field | Description |
| --- | --- |
| `GT` | Genotype: `0` is the reference allele, `1` is the alternate allele |
| `AD` | Number of reads that support the reference and the alternate allele, separated by a comma |
| `DST` | Only for `SMN` variants: `+` if the reference allele is absent, `-` if it's present, `?` if this is uncertain |
| `RPL` | Only for `SMN` variants: log-likelihood ratio for the presence of the reference allele |
| `LC` | Same as for repeats |

### Filters

The `FILTER` column is either `PASS` or `LowDepth`. A record is marked `LowDepth` in two cases:

* The depth of the flanks (`LC`) is below `--min-locus-coverage` (half of that on haploid chromosomes). The genotype is then missing (`./.`, or `.` on haploid chromosomes). In `optimized-streaming` mode, this doesn't apply to loci genotyped by the quick genotyper.
* At least one edge of the repeat or small variant is spanned by fewer than 5 reads (2 on haploid chromosomes). This doesn't apply to `SMN` variants.

## Notes

* For repeat loci, `POS` represents the position of the base before the repeat, specified using 1-based coordinates, and the `REF` column is that base.
* Allele quality metrics, consensus sequences and other results are only written to the [JSON output file](05_OutputJsonFiles.md).
