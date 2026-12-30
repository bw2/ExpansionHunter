//! The read-visualization workflow (port of `reviewer/ReviewerWorkflow.{hh,cpp}`): from a locus's buffered fragments
//! and genotype to the haplotype paths and the placement of every fragment on them, and the decision whether a
//! locus's read visualization is drawn (which the optimized-streaming quick genotyper also uses).

use std::collections::{BTreeMap, BTreeSet};

use crate::catalog::locus_description::{
    PlotReadVisualization, PlotThresholdAppliedTo, PlotThresholdComparisonOp,
};
use crate::core::read::{MateNumber, Read, ReadId};
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::locus::alignment_buffer::AlignmentBuffer;
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::{LocusSpecification, PlotPolicy};
use crate::reviewer::aligns::{Frag, FragAssignment, FragById, FragPathAlignsById, ReadWithAlign};
use crate::reviewer::consensus::{build_consensus_from_anchors, ConsensusResult};
use crate::reviewer::frag_len_filter::{
    get_mean_frag_len, place_inrepeat_pairs_by_frag_len, resolve_by_frag_len,
};
use crate::reviewer::genotype_paths::{get_candidate_diplotypes, Diplotype};
use crate::reviewer::origin::get_best_frag_assignment;
use crate::reviewer::phasing::{
    compare_top_two_diplotypes, score_diplotypes, DiplotypeChoiceSupport, ScoredDiplotypes,
};
use crate::reviewer::projection::project;
use crate::reviewer::rng::Mt19937;
use crate::Result;

/// Whether one plot condition holds for a repeat's genotype (`reviewer/ReviewerWorkflow.cpp:98-115`).
fn condition_holds(condition: &PlotReadVisualization, genotype: &RepeatGenotype) -> bool {
    let allele_value = match condition.applied_to {
        PlotThresholdAppliedTo::ShortAllele => genotype.short_allele_size_in_units(),
        PlotThresholdAppliedTo::LongAllele => genotype.long_allele_size_in_units(),
    };
    let threshold = condition.threshold;
    match condition.op {
        PlotThresholdComparisonOp::LessThan => allele_value < threshold,
        PlotThresholdComparisonOp::LessThanOrEqual => allele_value <= threshold,
        PlotThresholdComparisonOp::Equal => allele_value == threshold,
        PlotThresholdComparisonOp::NotEqual => allele_value != threshold,
        PlotThresholdComparisonOp::GreaterThanOrEqual => allele_value >= threshold,
        PlotThresholdComparisonOp::GreaterThan => allele_value > threshold,
    }
}

/// Whether the locus's read visualization is drawn under its plot policy: never, always, or (the default) when any
/// of its PlotReadVisualization conditions holds for the genotype of a repeat it applies to
/// (`reviewer/ReviewerWorkflow.cpp:120-153`; C++ checks every condition against the first repeat that has a genotype).
/// A repeat without a genotype meets no condition: REViewer can't draw its locus.
///
/// `genotyped_repeats` holds the genotype of each repeat variant of the locus findings that has one, keyed by
/// VariantId; variants without a genotype and small variants are left out.
pub fn should_plot_read_visualization(
    locus_spec: &LocusSpecification,
    genotyped_repeats: &BTreeMap<&str, &RepeatGenotype>,
) -> bool {
    match locus_spec.plot_policy() {
        PlotPolicy::None => false,
        PlotPolicy::All => true,
        PlotPolicy::Conditional => locus_spec.plot_conditions().iter().any(|condition| {
            locus_spec
                .variant_specs()
                .iter()
                .zip(&condition.apply_to)
                .filter(|(_, &applies)| applies)
                .filter_map(|(variant_spec, _)| genotyped_repeats.get(variant_spec.id()))
                .any(|genotype| condition_holds(condition, genotype))
        }),
    }
}

/// What the REViewer workflow computes for a locus, which the read visualizations, the allele quality metrics, the
/// consensus sequences, the flanking variants and the phasing summary are drawn from (`ReviewerContext`,
/// `reviewer/ReviewerWorkflow.hh:41-73`).
#[derive(Debug, Clone)]
pub struct ReviewerContext {
    /// The best diplotype (the haplotype paths)
    pub paths: Diplotype,
    pub frag_by_id: FragById,
    pub frag_path_aligns_by_id: FragPathAlignsById,
    /// The haplotype each fragment is drawn on
    pub frag_assignment: FragAssignment,
    /// Consensus sequences built from the anchor reads; empty when not built
    pub consensus_result: ConsensusResult,
    /// How strongly the fragments favor `paths` over the next-best diplotype
    pub diplotype_choice_support: DiplotypeChoiceSupport,
    /// The fragments whose alignment score is best on one haplotype path alone; the fragment-length filter split the
    /// others between the paths they fit equally well
    pub frag_ids_placed_on_one_path_by_alignment_score: BTreeSet<String>,
}

/// The buffered fragments as REViewer fragments, read 1 in the read slot (`convertToFragById`,
/// `reviewer/ReviewerWorkflow.cpp:155-177`). Fails on an empty sequence, as the C++ `Read` constructor throws.
fn convert_to_frag_by_id(buffer: &AlignmentBuffer) -> Result<FragById> {
    let mut frag_by_id = FragById::new();
    for (frag_id, aligned_frag) in buffer.fragments() {
        let read = ReadWithAlign {
            read: Read::new(
                ReadId::new(frag_id.clone(), MateNumber::FirstMate)?,
                aligned_frag.read_bases.clone(),
                !aligned_frag.read_is_forward_strand,
            )?,
            align: aligned_frag.read_alignment.clone(),
        };
        let mate = ReadWithAlign {
            read: Read::new(
                ReadId::new(frag_id.clone(), MateNumber::SecondMate)?,
                aligned_frag.mate_bases.clone(),
                !aligned_frag.mate_is_forward_strand,
            )?,
            align: aligned_frag.mate_alignment.clone(),
        };
        frag_by_id.insert(
            frag_id.clone(),
            Frag {
                read,
                mate,
                is_offtarget_irr_pair: aligned_frag.is_offtarget_irr_pair,
            },
        );
    }
    Ok(frag_by_id)
}

/// Runs the REViewer steps on a locus's buffered fragments (`runReviewerWorkflow`,
/// `reviewer/ReviewerWorkflow.cpp:179-351`):
/// - the effective mean fragment length is `mean_frag_len` if positive, else the mean over the buffered fragments
///   ([`get_mean_frag_len`]), else 350;
/// - the candidate diplotypes come from the genotype of every repeat variant; with more than one, they are scored on
///   the fragments ([`score_diplotypes`]) and the top one is compared with the next best;
/// - the off-target in-repeat read pairs (laid on the repeat node) are set aside, the other fragments are projected
///   onto the top diplotype, filtered by fragment length and assigned to a haplotype (an `mt19937(14345)`); then the
///   in-repeat pairs are placed by fragment length with a generator of their own and appended to the assignment, each
///   at its first placement;
/// - the consensus sequences are built when `build_consensus` is set (in C++, only with at most one repeat variant).
///
/// Returns `Ok(None)`, with a warning, when the buffer is empty. Fails, where C++ throws, when a repeat has no genotype
/// or a step fails; the caller logs that and leaves the REViewer outputs unset.
pub fn run_reviewer_workflow(
    locus_spec: &LocusSpecification,
    alignment_buffer: &AlignmentBuffer,
    findings: &LocusFindings,
    mean_frag_len: i32,
    build_consensus: bool,
) -> Result<Option<ReviewerContext>> {
    let locus_id = locus_spec.locus_id();
    let graph = locus_spec.region_graph();
    log::debug!("REViewer workflow: Processing locus {locus_id}");

    // Seeded as standalone REViewer is
    let mut rng = Mt19937::new(14345);

    let frag_by_id = convert_to_frag_by_id(alignment_buffer)?;
    if frag_by_id.is_empty() {
        log::warn!("REViewer workflow: No fragments available for locus {locus_id}");
        return Ok(None);
    }
    log::debug!(
        "REViewer workflow: Converted {} fragments",
        frag_by_id.len()
    );

    let effective_mean_frag_len = if mean_frag_len > 0 {
        mean_frag_len
    } else {
        get_mean_frag_len(graph, &frag_by_id).unwrap_or(350)
    };
    log::debug!("REViewer workflow: Using mean fragment length {effective_mean_frag_len}");

    let candidate_diplotypes = get_candidate_diplotypes(locus_spec, findings)?;
    log::debug!(
        "REViewer workflow: Generated {} candidate diplotypes",
        candidate_diplotypes.len()
    );

    // The haplotype paths carry the genotyped repeat sizes, which at a locus with off-target regions can be thousands
    // of units, and projecting an off-target in-repeat pair enumerates every placement of both mates; these pairs
    // cannot tell the candidates apart anyway (their mates lie on one repeat node, whose alleles every candidate
    // shares), so they are set aside and placed by place_inrepeat_pairs_by_frag_len
    let (inrepeat_frag_by_id, mut frag_by_id): (FragById, FragById) = frag_by_id
        .into_iter()
        .partition(|(_, frag)| frag.is_offtarget_irr_pair);

    // A lone candidate, as at every single-repeat locus, gets an unused placeholder score
    let scored_diplotypes: ScoredDiplotypes = if candidate_diplotypes.len() == 1 {
        vec![(candidate_diplotypes[0].clone(), 0)]
    } else {
        score_diplotypes(graph, &frag_by_id, &candidate_diplotypes)?
    };
    let diplotype_choice_support =
        compare_top_two_diplotypes(graph, &frag_by_id, &scored_diplotypes)?;
    let top_diplotype = scored_diplotypes[0].0.clone();
    log::debug!(
        "REViewer workflow: Top diplotype has {} haplotype paths",
        top_diplotype.len()
    );

    let pair_path_align_by_id = project(graph, &top_diplotype, &frag_by_id)?;
    log::debug!(
        "REViewer workflow: Projected {} read pairs",
        pair_path_align_by_id.len()
    );

    // The fragments that score best on one path alone, before the fragment-length filter picks a path for the others
    let frag_ids_placed_on_one_path_by_alignment_score: BTreeSet<String> = pair_path_align_by_id
        .iter()
        .filter(
            |(_, pair_path_align)| match pair_path_align.read_aligns.first() {
                Some(first) => pair_path_align
                    .read_aligns
                    .iter()
                    .all(|read_align| read_align.path_index == first.path_index),
                None => false,
            },
        )
        .map(|(frag_id, _)| frag_id.clone())
        .collect();

    let mut frag_path_aligns_by_id =
        resolve_by_frag_len(effective_mean_frag_len, &pair_path_align_by_id);

    // Before the consensus, so that it uses the alignments the visualization draws
    let mut frag_assignment = get_best_frag_assignment(&frag_path_aligns_by_id, &mut rng)?;

    // The in-repeat pairs, placed after the other fragments with a generator of their own so that they do not change
    // the other fragments' haplotypes; each gets its first placement
    let mut inrepeat_rng = Mt19937::new(14345);
    let inrepeat_frag_path_aligns_by_id = place_inrepeat_pairs_by_frag_len(
        graph,
        effective_mean_frag_len,
        &top_diplotype,
        &inrepeat_frag_by_id,
        &mut inrepeat_rng,
    )?;
    for (frag_id, placements) in inrepeat_frag_path_aligns_by_id {
        frag_assignment.frag_ids.push(frag_id.clone());
        frag_assignment.align_index_by_frag.push(0);
        frag_path_aligns_by_id.entry(frag_id).or_insert(placements);
    }
    for (frag_id, frag) in inrepeat_frag_by_id {
        frag_by_id.entry(frag_id).or_insert(frag);
    }
    log::debug!(
        "REViewer workflow: Assigned {} fragments",
        frag_assignment.frag_ids.len()
    );

    let mut consensus_result = ConsensusResult::default();
    if build_consensus {
        consensus_result = build_consensus_from_anchors(
            graph,
            &top_diplotype,
            &frag_by_id,
            &frag_path_aligns_by_id,
            &frag_assignment,
        )?;
        log::debug!(
            "REViewer workflow: Built consensus from {} anchors ({} total fragments)",
            consensus_result.total_anchors,
            consensus_result.total_fragments
        );
        for (allele_index, allele) in consensus_result.allele_consensuses.iter().enumerate() {
            log::debug!(
                "REViewer workflow: Allele {allele_index} consensus: {} bp repeat, {} known positions, {} anchor reads",
                allele.repeat_length,
                allele.known_positions(),
                allele.anchor_read_count
            );
        }
    }

    Ok(Some(ReviewerContext {
        paths: top_diplotype,
        frag_by_id,
        frag_path_aligns_by_id,
        frag_assignment,
        consensus_result,
        diplotype_choice_support,
        frag_ids_placed_on_one_path_by_alignment_score,
    }))
}

#[cfg(test)]
mod tests {
    //! The ShouldPlotReadVisualization and ConditionEvaluation cases of `tests/ReviewerWorkflowTest.cpp`.

    use super::*;
    use crate::core::common::ChromType;
    use crate::core::genomic_region::GenomicRegion;
    use crate::core::params::GenotyperParameters;
    use crate::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};
    use graphtools::Graph;

    use PlotThresholdAppliedTo::{LongAllele, ShortAllele};
    use PlotThresholdComparisonOp::*;

    /// A locus with the repeat TEST_VARIANT
    fn create_test_locus_spec(
        policy: PlotPolicy,
        conditions: &[(PlotThresholdAppliedTo, PlotThresholdComparisonOp, i32)],
    ) -> LocusSpecification {
        create_locus_spec(policy, conditions, &["TEST_VARIANT"], &[true])
    }

    /// A locus with the given repeats, whose conditions all have the same ApplyTo
    fn create_locus_spec(
        policy: PlotPolicy,
        conditions: &[(PlotThresholdAppliedTo, PlotThresholdComparisonOp, i32)],
        repeat_ids: &[&str],
        apply_to: &[bool],
    ) -> LocusSpecification {
        let mut graph = Graph::new(1, "");
        graph.set_node_seq(0, "ACGT").unwrap();
        let mut spec = LocusSpecification::new(
            "TEST_LOCUS".to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, 100, 200)],
            graph,
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            conditions
                .iter()
                .map(|&(applied_to, op, threshold)| PlotReadVisualization {
                    applied_to,
                    op,
                    threshold,
                    apply_to: apply_to.to_vec(),
                })
                .collect(),
            None,
            Vec::new(),
        );
        for repeat_id in repeat_ids {
            spec.add_variant_specification(
                repeat_id.to_string(),
                VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
                GenomicRegion::new(0, 100, 200),
                vec![0],
                None,
                1.0,
            )
            .unwrap();
        }
        spec.set_plot_policy(policy);
        spec
    }

    /// The findings of the C++ tests: the variant TEST_VARIANT with a genotype of 3 bp units
    fn plot(spec: &LocusSpecification, genotype: Option<(i32, i32)>) -> bool {
        let genotype = genotype.map(|(short_allele, long_allele)| {
            RepeatGenotype::new(3, &[short_allele, long_allele]).unwrap()
        });
        let genotyped_repeats: BTreeMap<&str, &RepeatGenotype> = genotype
            .iter()
            .map(|genotype| ("TEST_VARIANT", genotype))
            .collect();
        should_plot_read_visualization(spec, &genotyped_repeats)
    }

    #[test]
    fn policy_none_always_returns_false() {
        let spec = create_test_locus_spec(PlotPolicy::None, &[]);
        assert!(!plot(&spec, Some((10, 20))));
    }

    #[test]
    fn policy_all_always_returns_true() {
        let spec = create_test_locus_spec(PlotPolicy::All, &[]);
        assert!(plot(&spec, Some((10, 20))));
    }

    #[test]
    fn policy_conditional_no_conditions_returns_false() {
        let spec = create_test_locus_spec(PlotPolicy::Conditional, &[]);
        assert!(!plot(&spec, Some((10, 20))));
    }

    #[test]
    fn policy_conditional_condition_met_returns_true() {
        let spec = create_test_locus_spec(
            PlotPolicy::Conditional,
            &[(LongAllele, GreaterThanOrEqual, 15)],
        );
        assert!(plot(&spec, Some((10, 20))));
    }

    #[test]
    fn policy_conditional_condition_not_met_returns_false() {
        let spec = create_test_locus_spec(
            PlotPolicy::Conditional,
            &[(LongAllele, GreaterThanOrEqual, 50)],
        );
        assert!(!plot(&spec, Some((10, 20))));
    }

    #[test]
    fn less_than_true() {
        let spec = create_test_locus_spec(PlotPolicy::Conditional, &[(ShortAllele, LessThan, 20)]);
        assert!(plot(&spec, Some((10, 30))));
    }

    #[test]
    fn less_than_false() {
        let spec = create_test_locus_spec(PlotPolicy::Conditional, &[(ShortAllele, LessThan, 20)]);
        assert!(!plot(&spec, Some((30, 40))));
    }

    #[test]
    fn less_than_or_equal_true() {
        let spec = create_test_locus_spec(
            PlotPolicy::Conditional,
            &[(LongAllele, LessThanOrEqual, 20)],
        );
        assert!(plot(&spec, Some((10, 20))));
    }

    #[test]
    fn equal_true() {
        let spec = create_test_locus_spec(PlotPolicy::Conditional, &[(ShortAllele, Equal, 20)]);
        assert!(plot(&spec, Some((20, 30))));
    }

    #[test]
    fn not_equal_true() {
        let spec = create_test_locus_spec(PlotPolicy::Conditional, &[(ShortAllele, NotEqual, 20)]);
        assert!(plot(&spec, Some((10, 30))));
    }

    #[test]
    fn greater_than_or_equal_true() {
        let spec = create_test_locus_spec(
            PlotPolicy::Conditional,
            &[(LongAllele, GreaterThanOrEqual, 400)],
        );
        assert!(plot(&spec, Some((100, 400))));
    }

    #[test]
    fn greater_than_true() {
        let spec =
            create_test_locus_spec(PlotPolicy::Conditional, &[(LongAllele, GreaterThan, 400)]);
        assert!(plot(&spec, Some((100, 500))));
    }

    #[test]
    fn applied_to_short_allele_uses_short_allele() {
        let spec = create_test_locus_spec(
            PlotPolicy::Conditional,
            &[(ShortAllele, GreaterThanOrEqual, 15)],
        );
        assert!(!plot(&spec, Some((10, 30))));
    }

    #[test]
    fn applied_to_long_allele_uses_long_allele() {
        let spec = create_test_locus_spec(
            PlotPolicy::Conditional,
            &[(LongAllele, GreaterThanOrEqual, 15)],
        );
        assert!(plot(&spec, Some((10, 30))));
    }

    #[test]
    fn multiple_conditions_one_met_returns_true() {
        let spec = create_test_locus_spec(
            PlotPolicy::Conditional,
            &[(ShortAllele, LessThan, 5), (LongAllele, GreaterThan, 25)],
        );
        assert!(plot(&spec, Some((10, 30))));
    }

    #[test]
    fn multiple_conditions_none_met_returns_false() {
        let spec = create_test_locus_spec(
            PlotPolicy::Conditional,
            &[(ShortAllele, LessThan, 5), (LongAllele, GreaterThan, 50)],
        );
        assert!(!plot(&spec, Some((10, 30))));
    }

    #[test]
    fn no_genotype_meets_no_condition() {
        let spec = create_test_locus_spec(PlotPolicy::Conditional, &[(LongAllele, LessThan, 10)]);
        assert!(!plot(&spec, None));
    }

    #[test]
    fn conditions_are_checked_against_the_repeats_they_apply_to() {
        let genotype = |sizes: [i32; 2]| RepeatGenotype::new(3, &sizes).unwrap();
        let (a, gaa) = (genotype([10, 20]), genotype([10, 80]));
        for (apply_to, a_genotype, gaa_genotype, expected) in [
            ([true, false], Some(&a), Some(&gaa), false),
            ([false, true], Some(&a), Some(&gaa), true),
            ([true, true], Some(&a), Some(&gaa), true),
            ([true, true], Some(&gaa), Some(&a), true),
            ([true, true], Some(&a), Some(&a), false),
            // The other repeat's genotype doesn't stand in for a missing one
            ([true, false], None, Some(&gaa), false),
        ] {
            let spec = create_locus_spec(
                PlotPolicy::Conditional,
                &[(LongAllele, GreaterThanOrEqual, 66)],
                &["A", "GAA"],
                &apply_to,
            );
            let genotyped_repeats: BTreeMap<&str, &RepeatGenotype> =
                [("A", a_genotype), ("GAA", gaa_genotype)]
                    .into_iter()
                    .filter_map(|(id, genotype)| Some((id, genotype?)))
                    .collect();
            assert_eq!(
                should_plot_read_visualization(&spec, &genotyped_repeats),
                expected,
                "{apply_to:?} {genotyped_repeats:?}"
            );
        }
    }
}
