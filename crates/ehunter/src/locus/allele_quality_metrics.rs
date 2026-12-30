//! Per-allele quality metrics of a repeat genotype (port of `locus/AlleleQualityMetrics.hh`). Two producers fill them:
//! the REViewer step of the full genotyper, from the reads REViewer assigns to each allele, and the quick genotyper of
//! optimized-streaming mode (`modes::optimized_streaming::fast_path`), from the spanning reads nearer each allele (all
//! of them for a homozygous call). The quick genotyper counts each of those spanning reads as a high-quality
//! unambiguous read and leaves QD and the flank-normalized depths at 0, which the JSON then leaves out.

/// The quality metrics of one allele (`locus/AlleleQualityMetrics.hh:31-72`).
#[derive(Debug, Clone, PartialEq)]
pub struct AlleleMetrics {
    /// 1 for the short (or only) allele, 2 for the long allele of a heterozygous call
    pub allele_number: i32,
    pub allele_size: i32,
    /// Allele-specific depth: a base-level coverage estimate (matched repeat bases / allele length in bp), so usually
    /// fractional
    pub depth: f64,
    /// Read quality / depth: the average read quality of the reads supporting the allele
    pub qd: f64,
    /// Mean number of bases inserted in the repeat region per supporting read
    pub mean_inserted_bases_within_repeats: f64,
    /// Mean number of bases deleted from the repeat node per supporting read
    pub mean_deleted_bases_within_repeats: f64,
    /// Pooled fraction of the supporting reads' repeat-region bases that match the catalog motif; -1.0 when not
    /// computed (the field is then left out of the JSON)
    pub read_repeat_purity: f64,
    /// Phred-scaled binomial p-value of the strand balance of the supporting reads
    pub strand_bias_binomial_phred: f64,
    /// Depth of a 20 bp window of the left flank, divided by the allele depth
    pub left_flank_normalized_depth: f64,
    /// Depth of a 20 bp window of the right flank, divided by the allele depth
    pub right_flank_normalized_depth: f64,
    /// High-quality reads that support only this allele
    pub high_quality_unambiguous_reads: i32,
}

impl Default for AlleleMetrics {
    /// Every value 0, except the read repeat purity, which is -1.0 (not computed)
    fn default() -> Self {
        Self {
            allele_number: 0,
            allele_size: 0,
            depth: 0.0,
            qd: 0.0,
            mean_inserted_bases_within_repeats: 0.0,
            mean_deleted_bases_within_repeats: 0.0,
            read_repeat_purity: -1.0,
            strand_bias_binomial_phred: 0.0,
            left_flank_normalized_depth: 0.0,
            right_flank_normalized_depth: 0.0,
            high_quality_unambiguous_reads: 0,
        }
    }
}
