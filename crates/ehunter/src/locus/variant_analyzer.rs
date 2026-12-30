//! The analyzers that genotype one variant of a locus from the locus's aligned read pairs (port of
//! `locus/VariantAnalyzer.{hh,cpp}`; the C++ class family is the enum [`VariantAnalyzer`]).

use graphtools::{Graph, GraphAlignment};

use crate::core::common::AlleleCount;
use crate::core::locus_stats::LocusStats;
use crate::locus::repeat_analyzer::RepeatAnalyzer;
use crate::locus::small_variant_analyzer::SmallVariantAnalyzer;
use crate::locus::variant_findings::VariantFindings;
use crate::Result;

/// True when the locus has no reads, or less coverage than genotyping needs: `min_locus_coverage` applies to loci
/// with two alleles, and the coverage of a locus with one allele is doubled before the comparison
/// (`isLocusLowDepth`, `locus/VariantAnalyzer.cpp:24-28`).
pub fn is_locus_low_depth(stats: &LocusStats, min_locus_coverage: f64) -> bool {
    let diploid_coverage = if stats.allele_count() == AlleleCount::Two {
        stats.depth()
    } else {
        2.0 * stats.depth()
    };
    stats.mean_read_length() == 0 || diploid_coverage < min_locus_coverage
}

/// True when fewer reads than required span either breakpoint of a variant: `min_breakpoint_spanning_reads` applies
/// to loci with two alleles and is halved (rounding down) for loci with one (`hasInsufficientBreakpointCoverage`,
/// `locus/VariantAnalyzer.cpp:30-36`).
pub fn has_insufficient_breakpoint_coverage(
    allele_count: AlleleCount,
    min_breakpoint_spanning_reads: i32,
    num_reads_spanning_left_breakpoint: i32,
    num_reads_spanning_right_breakpoint: i32,
) -> bool {
    let min_reads = if allele_count == AlleleCount::Two {
        min_breakpoint_spanning_reads
    } else {
        min_breakpoint_spanning_reads / 2
    };
    num_reads_spanning_left_breakpoint < min_reads
        || num_reads_spanning_right_breakpoint < min_reads
}

/// The analyzer of one variant (`VariantAnalyzer`, `locus/VariantAnalyzer.hh:50-81`).
#[derive(Debug, Clone)]
pub enum VariantAnalyzer {
    Repeat(RepeatAnalyzer),
    Small(SmallVariantAnalyzer),
}

impl VariantAnalyzer {
    pub fn variant_id(&self) -> &str {
        match self {
            VariantAnalyzer::Repeat(analyzer) => analyzer.variant_id(),
            VariantAnalyzer::Small(analyzer) => analyzer.variant_id(),
        }
    }

    /// Takes in a read pair whose reads both aligned to the locus (`processMates`, `locus/VariantAnalyzer.hh:64-67`).
    /// Fails if a repeat analyzer cannot summarize an alignment (a value out of the `StrAlign` field ranges).
    pub fn process_mates(
        &mut self,
        graph: &Graph,
        read_alignment: &GraphAlignment,
        mate_alignment: &GraphAlignment,
    ) -> Result<()> {
        match self {
            VariantAnalyzer::Repeat(analyzer) => {
                analyzer.process_mates(graph, read_alignment, mate_alignment)
            }
            VariantAnalyzer::Small(analyzer) => {
                analyzer.process_mates(read_alignment, mate_alignment);
                Ok(())
            }
        }
    }

    /// Genotypes the variant from the reads taken in (`analyze`, `locus/VariantAnalyzer.hh:70`).
    pub fn analyze(self, stats: &LocusStats) -> Result<VariantFindings> {
        match self {
            VariantAnalyzer::Repeat(analyzer) => {
                Ok(VariantFindings::Repeat(Box::new(analyzer.analyze(stats))))
            }
            VariantAnalyzer::Small(analyzer) => {
                Ok(VariantFindings::Small(analyzer.analyze(stats)?))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coverage_of_a_locus_with_one_allele_is_doubled() {
        let two_alleles = LocusStats::new(AlleleCount::Two, 150, 400, 6.0);
        let one_allele = LocusStats::new(AlleleCount::One, 150, 400, 6.0);
        assert!(is_locus_low_depth(&two_alleles, 10.0));
        assert!(!is_locus_low_depth(&one_allele, 10.0));
        assert!(is_locus_low_depth(&one_allele, 12.5));
        // No reads: low depth whatever the coverage
        assert!(is_locus_low_depth(
            &LocusStats::new(AlleleCount::Two, 0, 0, 30.0),
            0.0
        ));
        assert!(!is_locus_low_depth(
            &LocusStats::new(AlleleCount::Two, 150, 0, 0.0),
            0.0
        ));
    }

    #[test]
    fn breakpoint_minimum_is_halved_for_one_allele() {
        assert!(has_insufficient_breakpoint_coverage(
            AlleleCount::Two,
            5,
            4,
            10
        ));
        assert!(!has_insufficient_breakpoint_coverage(
            AlleleCount::Two,
            5,
            5,
            5
        ));
        assert!(!has_insufficient_breakpoint_coverage(
            AlleleCount::One,
            5,
            2,
            2
        ));
        assert!(has_insufficient_breakpoint_coverage(
            AlleleCount::One,
            5,
            2,
            1
        ));
    }
}
