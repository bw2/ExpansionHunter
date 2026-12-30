//! What genotyping found for each variant of a locus (port of `locus/VariantFindings.{hh,cpp}`).
//!
//! The C++ class family (`VariantFindings` with a visitor over `RepeatFindings` and `SmallVariantFindings`) is the
//! enum [`VariantFindings`]. Not ported: the debugging `operator<<` of `RepeatFindings`.

use crate::core::common::AlleleCount;
use crate::core::count_table::CountTable;
use crate::genotyping::allele_checker::{AlleleCheckSummary, AlleleStatus};
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::genotyping::small_variant_genotype::SmallVariantGenotype;
use crate::locus::allele_quality_metrics::AlleleMetrics;
use crate::locus::longest_pure_segments::{
    MotifLongestPureSegments, PartsOfAlleleMissingFromConsensus,
};
use crate::locus::motif_composition::MotifComposition;
use crate::locus::rfc1_motif_analysis::Rfc1Status;

/// The filter of a variant's genotype (`GenotypeFilter`, `locus/VariantFindings.hh:44-50`): C++ keeps it as a bit
/// set, whose only bit is `kLowDepth`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum GenotypeFilter {
    /// No filter (C++ `GenotypeFilter()`, 0)
    #[default]
    Pass,
    /// The locus coverage is too low to genotype, or too few reads span a breakpoint of the variant
    LowDepth,
}

/// The findings of a repeat variant (`RepeatFindings`, `locus/VariantFindings.hh:69-231`).
#[derive(Debug, Clone, PartialEq)]
pub struct RepeatFindings {
    /// Spanning reads by the number of repeat units they span
    pub counts_of_spanning_reads: CountTable,
    /// Flanking reads by the number of repeat units they contain
    pub counts_of_flanking_reads: CountTable,
    /// In-repeat reads by the number of repeat units they contain
    pub counts_of_inrepeat_reads: CountTable,
    pub allele_count: AlleleCount,
    /// None when the variant could not be genotyped (e.g. at low depth)
    pub genotype: Option<RepeatGenotype>,
    pub genotype_filter: GenotypeFilter,
    /// One entry for a homozygous or hemizygous call, two for a heterozygous one, the short allele first. Set when
    /// allele quality metrics are enabled, by the REViewer step or the quick genotyper (see
    /// [`crate::locus::allele_quality_metrics`]).
    pub allele_quality_metrics: Option<Vec<AlleleMetrics>>,
    /// Set only where off-target regions, listed or discovered, were used: the in-repeat read pairs found in them plus
    /// those placed at the locus whose reads did not align to it (`CountOfOfftargetReadPairs`). None (no such regions
    /// were read) is distinct from 0.
    pub count_of_offtarget_read_pairs: Option<i32>,
    /// Set where that count is set and the variant has a genotype: the genotype with those pairs added
    /// (`GenotypeWithOfftargetReads`)
    pub genotype_with_offtarget_reads: Option<RepeatGenotype>,
    /// One consensus sequence per allele, shorter allele first
    pub consensus_sequences: Vec<String>,
    /// Per-position read support of each consensus sequence, as a string of digits
    pub consensus_read_support: Vec<String>,
    /// What each allele's consensus sequence leaves out, one entry per consensus sequence; set with the consensus
    /// sequences
    pub parts_of_alleles_missing_from_consensus: Vec<PartsOfAlleleMissingFromConsensus>,
    /// High-quality unambiguous reads by allele size in repeat units; only set by the full genotyper
    pub counts_of_high_quality_unambiguous_reads: CountTable,
    /// True for a genotype from the optimized-streaming quick genotyper rather than the full genotyper
    pub quick_genotype: bool,
    /// True when the locus's reads were reservoir-sampled down to the `--max-depth` cap (`ReservoirSampling`)
    pub reservoir_sampling: bool,
    /// Thread-CPU milliseconds spent genotyping the locus, under `--output-genotype-timing`
    pub genotyping_time_millis: Option<f64>,
    /// Set by the RFC1 motif analysis (`RFC1MotifAnalysis`)
    pub rfc1_status: Option<Rfc1Status>,
    /// Set under `--output-motif-composition`
    pub motif_composition: Option<MotifComposition>,
    /// Set where both the motif composition and the consensus sequences are computed; empty unless computed (`LPS`)
    pub longest_pure_segments: Vec<MotifLongestPureSegments>,
}

impl RepeatFindings {
    /// Findings with nothing set beyond the genotype (`locus/VariantFindings.hh:72-82`)
    pub fn new(
        counts_of_spanning_reads: CountTable,
        counts_of_flanking_reads: CountTable,
        counts_of_inrepeat_reads: CountTable,
        allele_count: AlleleCount,
        genotype: Option<RepeatGenotype>,
        genotype_filter: GenotypeFilter,
    ) -> Self {
        Self {
            counts_of_spanning_reads,
            counts_of_flanking_reads,
            counts_of_inrepeat_reads,
            allele_count,
            genotype,
            genotype_filter,
            allele_quality_metrics: None,
            count_of_offtarget_read_pairs: None,
            genotype_with_offtarget_reads: None,
            consensus_sequences: Vec::new(),
            consensus_read_support: Vec::new(),
            parts_of_alleles_missing_from_consensus: Vec::new(),
            counts_of_high_quality_unambiguous_reads: CountTable::new(),
            quick_genotype: false,
            reservoir_sampling: false,
            genotyping_time_millis: None,
            rfc1_status: None,
            motif_composition: None,
            longest_pure_segments: Vec::new(),
        }
    }

    /// The findings of a variant at a locus of low depth: no read counts, no genotype and the LowDepth filter
    pub fn low_depth(allele_count: AlleleCount) -> Self {
        Self::new(
            CountTable::new(),
            CountTable::new(),
            CountTable::new(),
            allele_count,
            None,
            GenotypeFilter::LowDepth,
        )
    }

    /// Whether the read counts and the genotype are equal, the comparison C++ defines as `operator==`
    /// (`locus/VariantFindings.hh:189-207`): the allele count, filter and every annotation (including the second
    /// genotype with off-target reads) are left out.
    #[cfg(test)]
    pub(crate) fn has_same_core_findings(&self, other: &Self) -> bool {
        self.counts_of_spanning_reads == other.counts_of_spanning_reads
            && self.counts_of_flanking_reads == other.counts_of_flanking_reads
            && self.counts_of_inrepeat_reads == other.counts_of_inrepeat_reads
            && self.genotype == other.genotype
    }
}

/// The findings of a small variant (`SmallVariantFindings`, `locus/VariantFindings.hh:233-269`).
#[derive(Debug, Clone, PartialEq)]
pub struct SmallVariantFindings {
    pub num_ref_reads: i32,
    pub num_alt_reads: i32,
    pub ref_allele_presence_status: AlleleCheckSummary,
    pub alt_allele_presence_status: AlleleCheckSummary,
    pub allele_count: AlleleCount,
    pub genotype: Option<SmallVariantGenotype>,
    pub genotype_filter: GenotypeFilter,
}

impl SmallVariantFindings {
    /// The findings of a variant at a locus of low depth: no read counts, uncertain allele statuses, no genotype and
    /// the LowDepth filter
    pub fn low_depth(allele_count: AlleleCount) -> Self {
        let uncertain = AlleleCheckSummary {
            status: AlleleStatus::Uncertain,
            log_likelihood_ratio: 0.0,
        };
        Self {
            num_ref_reads: 0,
            num_alt_reads: 0,
            ref_allele_presence_status: uncertain,
            alt_allele_presence_status: uncertain,
            allele_count,
            genotype: None,
            genotype_filter: GenotypeFilter::LowDepth,
        }
    }
}

/// The findings of one variant (`VariantFindings`, `locus/VariantFindings.hh:62-67`).
#[derive(Debug, Clone, PartialEq)]
pub enum VariantFindings {
    Repeat(Box<RepeatFindings>),
    Small(SmallVariantFindings),
}

impl VariantFindings {
    /// The repeat findings, or None for a small variant (C++ `dynamic_cast<RepeatFindings*>`)
    pub fn as_repeat(&self) -> Option<&RepeatFindings> {
        match self {
            VariantFindings::Repeat(findings) => Some(findings),
            VariantFindings::Small(_) => None,
        }
    }

    pub fn as_repeat_mut(&mut self) -> Option<&mut RepeatFindings> {
        match self {
            VariantFindings::Repeat(findings) => Some(findings),
            VariantFindings::Small(_) => None,
        }
    }
}
