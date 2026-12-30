//! Variants found in a locus's flanks, phased with its repeat alleles (port of `locus/FlankingVariants.hh`), for
//! `--output-flanking-variants`.

use crate::core::genomic_region::GenomicRegion;

/// A variant in VCF form: `position` is the 0-based position of the first REF base (`locus/FlankingVariants.hh:38-53`).
/// Ordered by position, then REF, then ALT.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FlankingVariant {
    pub position: i64,
    pub ref_allele: String,
    pub alt_allele: String,
}

/// How many read pairs of one haplotype show a variant's REF allele, its ALT allele or another one
/// (`locus/FlankingVariants.hh:55-60`, which doesn't have the last).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FlankingVariantReadCounts {
    pub variant: FlankingVariant,
    /// Read pairs of this haplotype that show the REF allele
    pub ref_reads: i32,
    /// Read pairs of this haplotype that show the ALT allele
    pub alt_reads: i32,
    /// Read pairs of this haplotype that show an allele other than REF and ALT
    pub other_reads: i32,
}

/// The flanking variants of one haplotype (`locus/FlankingVariants.hh:63-72`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct AlleleFlankingVariants {
    /// From the outermost left-flank position to the outermost right-flank position covered by enough of this
    /// haplotype's read pairs, including everything in between. When only one flank has such a position the region stops
    /// at the repeat edge on the other side. Unset when neither flank has one.
    pub haplotype_region: Option<GenomicRegion>,
    /// Every variant listed for the locus, in the same order under each haplotype
    pub variants: Vec<FlankingVariantReadCounts>,
}
