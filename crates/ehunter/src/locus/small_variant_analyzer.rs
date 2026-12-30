//! Genotypes a small variant (an insertion, deletion, swap or SMN key-allele variant) from the locus's aligned read
//! pairs (port of `locus/SmallVariantAnalyzer.{hh,cpp}`).

use graphtools::{GraphAlignment, NodeId};

use crate::alignment::classifier_of_alignments_to_variant::{
    ClassifierOfAlignmentsToVariant, INVALID_NODE_ID,
};
use crate::alignment::graph_variant_alignment_stats::GraphVariantAlignmentStatsCalculator;
use crate::core::common::AlleleCount;
use crate::core::locus_stats::LocusStats;
use crate::core::params::GenotyperParameters;
use crate::genotyping::allele_checker::AlleleChecker;
use crate::genotyping::small_variant_genotyper::SmallVariantGenotyper;
use crate::locus::variant_analyzer::{has_insufficient_breakpoint_coverage, is_locus_low_depth};
use crate::locus::variant_findings::{GenotypeFilter, SmallVariantFindings};
use crate::locus::variant_specification::VariantSubtype;
use crate::{Error, Result};

/// The analyzer of a small variant (`SmallVariantAnalyzer`, `locus/SmallVariantAnalyzer.hh:38-73`).
#[derive(Debug, Clone)]
pub struct SmallVariantAnalyzer {
    variant_id: String,
    variant_subtype: VariantSubtype,
    node_ids: Vec<NodeId>,
    optional_ref_node: Option<NodeId>,
    genotyper_params: GenotyperParameters,
    alignment_classifier: ClassifierOfAlignmentsToVariant,
    alignment_stats_calculator: GraphVariantAlignmentStatsCalculator,
    allele_presence_checker: AlleleChecker,
}

impl SmallVariantAnalyzer {
    /// Fails, as the C++ constructor throws, unless the nodes are consecutive node ids, the locus's error rate is in
    /// (0, 1) and its likelihood-ratio threshold is not negative (`locus/SmallVariantAnalyzer.hh:41-54`).
    pub fn new(
        variant_id: String,
        variant_subtype: VariantSubtype,
        node_ids: Vec<NodeId>,
        optional_ref_node: Option<NodeId>,
        genotyper_params: GenotyperParameters,
    ) -> Result<Self> {
        let alignment_classifier = ClassifierOfAlignmentsToVariant::new(&node_ids)?;
        let alignment_stats_calculator = GraphVariantAlignmentStatsCalculator::new(&node_ids)?;
        let allele_presence_checker = AlleleChecker::new(
            genotyper_params.error_rate,
            genotyper_params.likelihood_ratio_threshold,
        )?;
        // At most two allele nodes: one for an insertion or deletion, two for a swap or SMN variant (a debug-build
        // assertion in C++)
        debug_assert!(node_ids.len() <= 2);
        Ok(Self {
            variant_id,
            variant_subtype,
            node_ids,
            optional_ref_node,
            genotyper_params,
            alignment_classifier,
            alignment_stats_calculator,
            allele_presence_checker,
        })
    }

    pub fn variant_id(&self) -> &str {
        &self.variant_id
    }

    /// Counts the read and the mate toward the breakpoints and classifies them against the variant nodes
    /// (`locus/SmallVariantAnalyzer.cpp:36-45`)
    pub fn process_mates(
        &mut self,
        read_alignment: &GraphAlignment,
        mate_alignment: &GraphAlignment,
    ) {
        self.alignment_stats_calculator.inspect(read_alignment);
        self.alignment_stats_calculator.inspect(mate_alignment);

        self.alignment_classifier.classify(read_alignment);
        self.alignment_classifier.classify(mate_alignment);
    }

    /// The reads supporting a node: the bypassing reads for [`INVALID_NODE_ID`] (the allele without a node of a
    /// deletion or insertion), otherwise half the reads that flank the node on either side or span it, each spanning
    /// read counted on both sides (`locus/SmallVariantAnalyzer.cpp:47-63`)
    fn count_reads_supporting_node(&self, node_id: NodeId) -> i32 {
        if node_id == INVALID_NODE_ID {
            return self.alignment_classifier.num_bypassing_reads();
        }

        // CountTable keys are int32_t
        let node = node_id as i32;
        let spanning_counts = self.alignment_classifier.counts_of_spanning_reads();
        let num_reads_supporting_upstream_flank = self
            .alignment_classifier
            .counts_of_reads_flanking_upstream()
            .count_of(node)
            + spanning_counts.count_of(node);
        let num_reads_supporting_downstream_flank = self
            .alignment_classifier
            .counts_of_reads_flanking_downstream()
            .count_of(node)
            + spanning_counts.count_of(node);

        (num_reads_supporting_upstream_flank + num_reads_supporting_downstream_flank) / 2
    }

    /// Genotypes the variant (`locus/SmallVariantAnalyzer.cpp:65-125`): at low depth no genotype, the LowDepth filter
    /// and uncertain allele statuses; otherwise the genotype and allele statuses from the reads supporting the
    /// reference and the alternate allele at the haplotype depth (half the locus depth for two alleles), and the
    /// LowDepth filter if too few reads span a breakpoint (except for an SMN variant). Fails, with the C++ messages,
    /// for an SMN variant whose reference node is not its first node, a subtype that is not a small variant, or a
    /// haplotype depth that is not positive (the allele checker rejects it).
    pub fn analyze(self, stats: &LocusStats) -> Result<SmallVariantFindings> {
        if is_locus_low_depth(stats, self.genotyper_params.min_locus_coverage) {
            return Ok(SmallVariantFindings::low_depth(stats.allele_count()));
        }

        let ref_node = self.optional_ref_node.unwrap_or(INVALID_NODE_ID);
        let first_node = *self
            .node_ids
            .first()
            .expect("variant specifications have nodes");
        let last_node = *self
            .node_ids
            .last()
            .expect("variant specifications have nodes");
        let alt_node = match self.variant_subtype {
            VariantSubtype::Insertion => first_node,
            VariantSubtype::Deletion => INVALID_NODE_ID,
            VariantSubtype::Swap => {
                if ref_node == first_node {
                    last_node
                } else {
                    first_node
                }
            }
            VariantSubtype::Smn => {
                if ref_node != first_node {
                    return Err(Error::unusable_locus(
                        "locus_definition_ref_bases_mismatch_reference",
                        "Invalid SMN specification",
                    ));
                }
                last_node
            }
            VariantSubtype::CommonRepeat | VariantSubtype::RareRepeat => {
                return Err(Error::msg(format!(
                    "Invalid small variant subtype: {}",
                    self.variant_subtype
                )));
            }
        };

        let ref_node_support = self.count_reads_supporting_node(ref_node);
        let alt_node_support = self.count_reads_supporting_node(alt_node);

        let haplotype_depth = if stats.allele_count() == AlleleCount::Two {
            stats.depth() / 2.0
        } else {
            stats.depth()
        };

        let genotype = SmallVariantGenotyper::new(haplotype_depth, stats.allele_count())
            .genotype(ref_node_support, alt_node_support)?;

        let ref_allele_status = self.allele_presence_checker.check(
            haplotype_depth,
            ref_node_support,
            alt_node_support,
        )?;
        let alt_allele_status = self.allele_presence_checker.check(
            haplotype_depth,
            alt_node_support,
            ref_node_support,
        )?;

        let alignment_stats = self.alignment_stats_calculator.stats();
        let insufficient_breakpoint_coverage = has_insufficient_breakpoint_coverage(
            stats.allele_count(),
            self.genotyper_params.min_breakpoint_spanning_reads,
            alignment_stats.num_reads_spanning_left_breakpoint,
            alignment_stats.num_reads_spanning_right_breakpoint,
        );
        let genotype_filter =
            if self.variant_subtype != VariantSubtype::Smn && insufficient_breakpoint_coverage {
                GenotypeFilter::LowDepth
            } else {
                GenotypeFilter::Pass
            };

        Ok(SmallVariantFindings {
            num_ref_reads: ref_node_support,
            num_alt_reads: alt_node_support,
            ref_allele_presence_status: ref_allele_status,
            alt_allele_presence_status: alt_allele_status,
            allele_count: stats.allele_count(),
            genotype,
            genotype_filter,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::genotyping::allele_checker::AlleleStatus;
    use crate::genotyping::small_variant_genotype::{AlleleType, SmallVariantGenotype};
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
    use graphtools::Graph;

    fn align(first_node_start: i32, graph_cigar: &str, graph: &Graph) -> GraphAlignment {
        decode_graph_alignment(first_node_start, graph_cigar, graph).unwrap()
    }

    /// The swap of ACGTACGTACGT(A|C)TTGGCCAATTGG: nodes 1 (A, the reference) and 2 (C); `num_ref` and `num_alt` pairs
    /// spanning each allele with 10 bases on each side
    fn analyze_swap(
        subtype: VariantSubtype,
        ref_node: NodeId,
        num_ref: usize,
        num_alt: usize,
        depth: f64,
    ) -> Result<SmallVariantFindings> {
        let graph = region_graph("ACGTACGTACGT(A|C)TTGGCCAATTGG");
        let mut analyzer = SmallVariantAnalyzer::new(
            "swap".to_string(),
            subtype,
            vec![1, 2],
            Some(ref_node),
            GenotyperParameters::new(10.0),
        )
        .unwrap();
        let ref_read = align(2, "0[10M]1[1M]3[10M]", &graph);
        let alt_read = align(2, "0[10M]2[1M]3[10M]", &graph);
        for _ in 0..num_ref {
            analyzer.process_mates(&ref_read, &ref_read);
        }
        for _ in 0..num_alt {
            analyzer.process_mates(&alt_read, &alt_read);
        }
        analyzer.analyze(&LocusStats::new(AlleleCount::Two, 21, 0, depth))
    }

    #[test]
    fn swap_supported_by_both_alleles_is_heterozygous() {
        let findings = analyze_swap(VariantSubtype::Swap, 1, 5, 6, 22.0).unwrap();
        assert_eq!(findings.num_ref_reads, 10);
        assert_eq!(findings.num_alt_reads, 12);
        assert_eq!(
            findings.genotype,
            Some(SmallVariantGenotype::Diploid(
                AlleleType::Ref,
                AlleleType::Alt
            ))
        );
        assert_eq!(findings.genotype_filter, GenotypeFilter::Pass);
        // The alternate allele is the other node of the swap whichever node is the reference
        let reversed = analyze_swap(VariantSubtype::Swap, 2, 5, 6, 22.0).unwrap();
        assert_eq!(reversed.num_ref_reads, 12);
        assert_eq!(reversed.num_alt_reads, 10);
    }

    #[test]
    fn low_depth_locus_gets_no_genotype() {
        let findings = analyze_swap(VariantSubtype::Swap, 1, 1, 0, 1.0).unwrap();
        assert_eq!(findings.genotype, None);
        assert_eq!(findings.num_ref_reads, 0);
        assert_eq!(findings.genotype_filter, GenotypeFilter::LowDepth);
        assert_eq!(
            findings.ref_allele_presence_status.status,
            AlleleStatus::Uncertain
        );
    }

    #[test]
    fn smn_variant_needs_its_reference_on_the_first_node_and_ignores_breakpoints() {
        assert_eq!(
            analyze_swap(VariantSubtype::Smn, 2, 5, 5, 20.0).unwrap_err(),
            Error::unusable_locus(
                "locus_definition_ref_bases_mismatch_reference",
                "Invalid SMN specification"
            )
        );
        // Two pairs span each breakpoint: too few for a swap, but SMN variants are exempt
        let swap = analyze_swap(VariantSubtype::Swap, 1, 1, 1, 20.0).unwrap();
        assert_eq!(swap.genotype_filter, GenotypeFilter::LowDepth);
        let smn = analyze_swap(VariantSubtype::Smn, 1, 1, 1, 20.0).unwrap();
        assert_eq!(smn.genotype_filter, GenotypeFilter::Pass);
    }

    #[test]
    fn deletion_allele_is_supported_by_bypassing_reads() {
        let graph = region_graph("ACGTACGTACGT(A)?TTGGCCAATTGG");
        let mut analyzer = SmallVariantAnalyzer::new(
            "deletion".to_string(),
            VariantSubtype::Deletion,
            vec![1],
            Some(1),
            GenotyperParameters::new(10.0),
        )
        .unwrap();
        let ref_read = align(2, "0[10M]1[1M]2[10M]", &graph);
        let deletion_read = align(2, "0[10M]2[10M]", &graph);
        for _ in 0..3 {
            analyzer.process_mates(&ref_read, &deletion_read);
        }
        let findings = analyzer
            .analyze(&LocusStats::new(AlleleCount::Two, 21, 0, 20.0))
            .unwrap();
        assert_eq!(findings.num_ref_reads, 3);
        assert_eq!(findings.num_alt_reads, 3);
    }

    #[test]
    fn invalid_genotyper_parameters_are_errors() {
        let mut params = GenotyperParameters::new(10.0);
        params.error_rate = 0.0;
        assert_eq!(
            SmallVariantAnalyzer::new(
                "v".to_string(),
                VariantSubtype::Swap,
                vec![1, 2],
                Some(1),
                params
            )
            .unwrap_err(),
            Error::unusable_locus(
                "locus_definition_invalid_genotyping_parameter",
                "Error rate must be positive and less than 1"
            )
        );
    }
}
