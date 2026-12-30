//! Genotypes a repeat variant from the locus's aligned read pairs, and once more with its off-target in-repeat read pairs
//! (port of `locus/RepeatAnalyzer.{hh,cpp}`).

use graphtools::{Graph, GraphAlignment, NodeId};

use crate::alignment::graph_variant_alignment_stats::GraphVariantAlignmentStatsCalculator;
use crate::core::locus_stats::LocusStats;
use crate::core::params::GenotyperParameters;
use crate::genotyping::align_matrix::{add_irr_pairs_if_possible_expansion, AlignMatrix};
use crate::genotyping::align_matrix_filtering::count_aligns;
use crate::genotyping::str_align::StrAlignType;
use crate::genotyping::str_genotyper::genotype;
use crate::locus::variant_analyzer::{has_insufficient_breakpoint_coverage, is_locus_low_depth};
use crate::locus::variant_findings::{GenotypeFilter, RepeatFindings};
use crate::Result;

/// The analyzer of a repeat variant (`RepeatAnalyzer`, `locus/RepeatAnalyzer.hh:43-85`).
#[derive(Debug, Clone)]
pub struct RepeatAnalyzer {
    variant_id: String,
    repeat_unit: String,
    genotyper_params: GenotyperParameters,
    alignment_stats_calculator: GraphVariantAlignmentStatsCalculator,
    count_of_offtarget_read_pairs: Option<i32>,
    count_of_unaligned_inrepeat_read_pairs: i32,
    align_matrix: AlignMatrix,
}

impl RepeatAnalyzer {
    /// `locus/RepeatAnalyzer.hh:46-55`
    pub fn new(
        variant_id: String,
        graph: &Graph,
        repeat_node_id: NodeId,
        genotyper_params: GenotyperParameters,
    ) -> Result<Self> {
        Ok(Self {
            variant_id,
            repeat_unit: graph.node_seq(repeat_node_id).to_owned(),
            genotyper_params,
            alignment_stats_calculator: GraphVariantAlignmentStatsCalculator::new(&[
                repeat_node_id,
            ])?,
            count_of_offtarget_read_pairs: None,
            count_of_unaligned_inrepeat_read_pairs: 0,
            align_matrix: AlignMatrix::new(repeat_node_id),
        })
    }

    pub fn variant_id(&self) -> &str {
        &self.variant_id
    }

    /// The number of in-repeat read pairs found in the locus's listed or discovered off-target regions. Once it is set,
    /// [`Self::analyze`] also computes the genotype with these pairs and the unaligned ones of
    /// [`Self::add_unaligned_inrepeat_read_pair`] (GenotypeWithOfftargetReads), leaving everything else it computes
    /// unchanged (`setCountOfDiscoveredOfftargetReadPairs`, `locus/RepeatAnalyzer.hh:61-64`).
    pub fn set_count_of_offtarget_read_pairs(&mut self, count: i32) {
        self.count_of_offtarget_read_pairs = Some(count);
    }

    /// Counts an in-repeat read pair placed at the locus whose reads did not align to it; it counts only toward the
    /// genotype with off-target reads (`addUnalignedInrepeatReadPair`, `locus/RepeatAnalyzer.hh:65-67`).
    pub fn add_unaligned_inrepeat_read_pair(&mut self) {
        self.count_of_unaligned_inrepeat_read_pairs += 1;
    }

    /// Adds a pair whose reads both aligned to the locus to the alignment matrix and the breakpoint counts
    /// (`locus/RepeatAnalyzer.cpp:51-58`). Fails if a read's summary is out of the `StrAlign` field ranges.
    pub fn process_mates(
        &mut self,
        graph: &Graph,
        read_alignment: &GraphAlignment,
        mate_alignment: &GraphAlignment,
    ) -> Result<()> {
        self.align_matrix
            .add(graph, read_alignment, mate_alignment)?;
        self.alignment_stats_calculator.inspect(read_alignment);
        self.alignment_stats_calculator.inspect(mate_alignment);
        Ok(())
    }

    /// Genotypes the repeat (`locus/RepeatAnalyzer.cpp:60-137`):
    /// - at low depth, no genotype and the LowDepth filter;
    /// - otherwise LowDepth if too few reads span a breakpoint, the read counts taken from the alignment matrix, and the
    ///   genotype;
    /// - where the off-target regions were read (a count was set), the count of in-repeat pairs found there plus the
    ///   unaligned ones, and the genotype with off-target reads: computed, without the optimized-streaming tract cap,
    ///   from a copy of the matrix taken before genotyping filters it, if the pairs could be added to it (it has a long
    ///   in-repeat read), else the regular genotype.
    pub fn analyze(mut self, stats: &LocusStats) -> RepeatFindings {
        let count_of_offtarget_read_pairs = self
            .count_of_offtarget_read_pairs
            .map(|count| count + self.count_of_unaligned_inrepeat_read_pairs);

        if is_locus_low_depth(stats, self.genotyper_params.min_locus_coverage) {
            let mut repeat_findings = RepeatFindings::low_depth(stats.allele_count());
            repeat_findings.count_of_offtarget_read_pairs = count_of_offtarget_read_pairs;
            return repeat_findings;
        }

        let alignment_stats = self.alignment_stats_calculator.stats();
        let genotype_filter = if has_insufficient_breakpoint_coverage(
            stats.allele_count(),
            self.genotyper_params.min_breakpoint_spanning_reads,
            alignment_stats.num_reads_spanning_left_breakpoint,
            alignment_stats.num_reads_spanning_right_breakpoint,
        ) {
            GenotypeFilter::LowDepth
        } else {
            GenotypeFilter::Pass
        };

        let motif_len = self.repeat_unit.len() as i32;
        let counts_of_spanning_reads = count_aligns(StrAlignType::Spanning, &self.align_matrix);
        let counts_of_flanking_reads = count_aligns(StrAlignType::Flanking, &self.align_matrix);
        let counts_of_inrepeat_reads = count_aligns(StrAlignType::InRepeat, &self.align_matrix);

        // Copied before `genotype` filters the matrix in place; kept only if the pairs can be added to it
        let align_matrix_with_offtarget_read_pairs = match count_of_offtarget_read_pairs {
            Some(count) if count > 0 => {
                let max_motifs_in_read =
                    (f64::from(stats.mean_read_length()) / f64::from(motif_len)).ceil() as i32;
                let mut align_matrix = self.align_matrix.clone();
                add_irr_pairs_if_possible_expansion(max_motifs_in_read, &mut align_matrix, count)
                    .then_some(align_matrix)
            }
            _ => None,
        };

        let regular_genotype = genotype(
            stats.allele_count(),
            motif_len,
            stats.mean_read_length(),
            stats.mean_frag_length(),
            &mut self.align_matrix,
            self.genotyper_params.is_optimized_streaming_mode,
        );

        let mut repeat_findings = RepeatFindings::new(
            counts_of_spanning_reads,
            counts_of_flanking_reads,
            counts_of_inrepeat_reads,
            stats.allele_count(),
            Some(regular_genotype.clone()),
            genotype_filter,
        );
        if count_of_offtarget_read_pairs.is_some() {
            // Never capped at one read length: the cap assumes that the in-repeat pairs from deep inside a long allele
            // are not counted, and this genotype counts them
            repeat_findings.count_of_offtarget_read_pairs = count_of_offtarget_read_pairs;
            repeat_findings.genotype_with_offtarget_reads =
                Some(match align_matrix_with_offtarget_read_pairs {
                    Some(mut align_matrix) => genotype(
                        stats.allele_count(),
                        motif_len,
                        stats.mean_read_length(),
                        stats.mean_frag_length(),
                        &mut align_matrix,
                        false,
                    ),
                    None => regular_genotype,
                });
        }
        repeat_findings
    }
}

#[cfg(test)]
mod tests {
    //! `locus/RepeatAnalyzerTest.cpp`

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::core::common::AlleleCount;
    use crate::genotyping::repeat_genotype::RepeatGenotype;
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;

    fn align(first_node_start: i32, graph_cigar: &str, graph: &Graph) -> GraphAlignment {
        decode_graph_alignment(first_node_start, graph_cigar, graph).unwrap()
    }

    /// Genotypes the repeat of ATTCGA(C)*ATGTCG from 10 bp reads: two pairs spanning it with 2 and 3 repeat units,
    /// and, if `add_long_inrepeat_read`, a pair with a read made of 10 repeat units. Sets the count of off-target read
    /// pairs if given, and adds `num_unaligned_pairs` in-repeat read pairs that didn't align to the locus.
    fn analyze_repeat(
        count_of_offtarget_pairs: Option<i32>,
        add_long_inrepeat_read: bool,
        num_unaligned_pairs: i32,
    ) -> RepeatFindings {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let mut repeat_analyzer = RepeatAnalyzer::new(
            "repeat".to_string(),
            &graph,
            1,
            GenotyperParameters::new(0.0),
        )
        .unwrap();

        let two_units = align(2, "0[4M]1[1M]1[1M]2[4M]", &graph);
        let three_units = align(3, "0[3M]1[1M]1[1M]1[1M]2[4M]", &graph);
        repeat_analyzer
            .process_mates(&graph, &two_units, &two_units)
            .unwrap();
        repeat_analyzer
            .process_mates(&graph, &three_units, &three_units)
            .unwrap();
        if add_long_inrepeat_read {
            let flanking = align(2, "0[4M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]", &graph);
            let inrepeat = align(
                0,
                "1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]",
                &graph,
            );
            repeat_analyzer
                .process_mates(&graph, &flanking, &inrepeat)
                .unwrap();
        }
        if let Some(count) = count_of_offtarget_pairs {
            repeat_analyzer.set_count_of_offtarget_read_pairs(count);
        }
        for _ in 0..num_unaligned_pairs {
            repeat_analyzer.add_unaligned_inrepeat_read_pair();
        }

        repeat_analyzer.analyze(&LocusStats::new(AlleleCount::Two, 10, 40, 30.0))
    }

    fn long_allele(genotype: &Option<RepeatGenotype>) -> i32 {
        genotype.as_ref().unwrap().long_allele_size_in_units()
    }

    #[test]
    fn regular_findings_do_not_depend_on_the_count() {
        for add_long_inrepeat_read in [false, true] {
            let without_count = analyze_repeat(None, add_long_inrepeat_read, 0);
            assert!(without_count.genotype.is_some());
            assert_eq!(without_count.count_of_offtarget_read_pairs, None);
            assert_eq!(without_count.genotype_with_offtarget_reads, None);
            for count in [0, 1, 20] {
                let with_count = analyze_repeat(Some(count), add_long_inrepeat_read, 0);
                assert!(with_count.has_same_core_findings(&without_count), "{count}");
                assert_eq!(with_count.count_of_offtarget_read_pairs, Some(count));
            }
        }
    }

    #[test]
    fn second_genotype_is_the_regular_one_when_no_pairs_are_added() {
        // No pairs were found
        let without_pairs = analyze_repeat(Some(0), true, 0);
        assert_eq!(
            without_pairs.genotype_with_offtarget_reads,
            without_pairs.genotype
        );
        // The locus has no long in-repeat read, so the pairs are not added
        let without_long_inrepeat_read = analyze_repeat(Some(20), false, 0);
        assert_eq!(
            without_long_inrepeat_read.genotype_with_offtarget_reads,
            without_long_inrepeat_read.genotype
        );
    }

    #[test]
    fn added_pairs_lengthen_the_second_genotype() {
        let findings = analyze_repeat(Some(20), true, 0);
        assert!(findings.genotype.is_some());
        assert!(findings.genotype_with_offtarget_reads.is_some());
        assert!(
            long_allele(&findings.genotype_with_offtarget_reads) > long_allele(&findings.genotype),
            "{findings:?}"
        );
    }

    #[test]
    fn count_is_kept_at_a_low_depth_locus() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let mut repeat_analyzer = RepeatAnalyzer::new(
            "repeat".to_string(),
            &graph,
            1,
            GenotyperParameters::new(10.0),
        )
        .unwrap();
        repeat_analyzer.set_count_of_offtarget_read_pairs(3);
        let findings = repeat_analyzer.analyze(&LocusStats::new(AlleleCount::Two, 10, 40, 1.0));
        assert_eq!(findings.genotype, None);
        assert_eq!(findings.count_of_offtarget_read_pairs, Some(3));
        assert_eq!(findings.genotype_with_offtarget_reads, None);
    }

    #[test]
    fn unaligned_inrepeat_read_pairs_count_toward_the_second_genotype_only() {
        let without_unaligned_pairs = analyze_repeat(Some(0), true, 0);
        let with_unaligned_pairs = analyze_repeat(Some(0), true, 20);
        assert!(with_unaligned_pairs.has_same_core_findings(&without_unaligned_pairs));
        assert_eq!(with_unaligned_pairs.count_of_offtarget_read_pairs, Some(20));
        // They are added together with the pairs found in the off-target regions
        assert_eq!(
            analyze_repeat(Some(5), true, 15).genotype_with_offtarget_reads,
            analyze_repeat(Some(20), true, 0).genotype_with_offtarget_reads
        );
        assert!(
            long_allele(&with_unaligned_pairs.genotype_with_offtarget_reads)
                > long_allele(&with_unaligned_pairs.genotype)
        );
    }

    #[test]
    fn unaligned_inrepeat_read_pairs_are_ignored_where_no_offtarget_regions_were_read() {
        let findings = analyze_repeat(None, true, 20);
        assert_eq!(findings.count_of_offtarget_read_pairs, None);
        assert_eq!(findings.genotype_with_offtarget_reads, None);
        assert!(findings.has_same_core_findings(&analyze_repeat(None, true, 0)));
    }

    // Rust-only tests

    #[test]
    fn too_few_reads_spanning_a_breakpoint_set_the_low_depth_filter_but_still_genotype() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let mut params = GenotyperParameters::new(0.0);
        params.min_breakpoint_spanning_reads = 0;
        let analyzer_with = |params: GenotyperParameters| {
            let mut repeat_analyzer =
                RepeatAnalyzer::new("repeat".to_string(), &graph, 1, params).unwrap();
            let two_units = align(2, "0[4M]1[1M]1[1M]2[4M]", &graph);
            repeat_analyzer
                .process_mates(&graph, &two_units, &two_units)
                .unwrap();
            repeat_analyzer.analyze(&LocusStats::new(AlleleCount::Two, 10, 40, 30.0))
        };
        let passing = analyzer_with(params);
        assert_eq!(passing.genotype_filter, GenotypeFilter::Pass);
        // The 10 bp reads cover fewer than 10 bases on each side of a breakpoint
        let filtered = analyzer_with(GenotyperParameters::new(0.0));
        assert_eq!(filtered.genotype_filter, GenotypeFilter::LowDepth);
        assert!(filtered.genotype.is_some());
    }
}
