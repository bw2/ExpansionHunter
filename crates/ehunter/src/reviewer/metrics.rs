//! Allele quality metrics from the reads REViewer places on each haplotype (port of `reviewer/Metrics.{hh,cpp}`). The
//! strand-bias test is also used by the optimized-streaming quick genotyper.

use std::collections::BTreeMap;

use graphtools::{GraphAlignment, NodeId, OperationType, Path};

use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::LocusSpecification;
use crate::reviewer::aligns::{
    aligns_to_single_path, FragAssignment, FragById, FragPathAlignsById,
};
use crate::reviewer::kfunc::kf_betai;
use crate::{Error, Result};

/// Phred-scaled two-tailed binomial test of whether the forward/reverse read counts deviate from 50/50: with
/// n = forward + reverse and k = min(forward, reverse), p = min(1, 2 P(X <= k)) for X ~ Binomial(n, 0.5), computed as
/// 2 kf_betai(n - k, k + 1, 0.5). Returns -10 log10(max(p, 1e-300)), or 0 when there are no reads or p >= 1 (so that
/// -0.0 is never written) (`reviewer/Metrics.cpp:255-293`).
///
/// The read total is computed in 64 bits (an `int` sum in C++, which could overflow).
pub fn compute_strand_bias_binomial_phred(forward_reads: i32, reverse_reads: i32) -> f64 {
    let n = i64::from(forward_reads) + i64::from(reverse_reads);
    if n == 0 {
        return 0.0;
    }
    let k = i64::from(forward_reads.min(reverse_reads));
    let cumulative_prob = kf_betai((n - k) as f64, (k + 1) as f64, 0.5);

    // std::min(1.0, 2.0 * cumulativeProb), which gives 1.0 for a NaN
    let p_value = if 2.0 * cumulative_prob < 1.0 {
        2.0 * cumulative_prob
    } else {
        1.0
    };
    if p_value >= 1.0 {
        return 0.0;
    }

    // std::max(pValue, 1e-300)
    const MIN_P: f64 = 1e-300;
    let p = if p_value < MIN_P { MIN_P } else { p_value };
    -10.0 * p.log10()
}

/// The fraction of the read's bases that the alignment matches: matched bases / query length, in [0, 1]; 0 for an
/// empty query (`computeReadQuality`, `reviewer/Metrics.cpp:79-101`).
pub fn compute_read_quality(graph_align: &GraphAlignment) -> f64 {
    let total_bases = graph_align.query_length();
    if total_bases == 0 {
        return 0.0;
    }
    f64::from(graph_align.num_matches()) / f64::from(total_bases)
}

/// The metrics of one variant, one value per haplotype path (`Metrics`, `reviewer/Metrics.hh:52-88`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Metrics {
    pub variant_id: String,
    /// The number of repeat units on each haplotype path
    pub genotype: Vec<i32>,
    /// Matched repeat bases / repeat length in bases
    pub allele_depth: Vec<f64>,
    /// Mean per-read alignment quality of the reads overlapping the repeat; 0 without such reads
    pub qd: Vec<f64>,
    /// Mean number of inserted bases in the repeat node per read overlapping it; 0 without such reads
    pub mean_inserted_bases_within_repeats: Vec<f64>,
    /// Mean number of deleted bases in the repeat node per read overlapping it; 0 without such reads
    pub mean_deleted_bases_within_repeats: Vec<f64>,
    /// Pooled fraction of the repeat-node read bases that match the motif; -1 without such bases
    pub read_repeat_purity: Vec<f64>,
    /// Phred-scaled binomial test of the read strands (read 1 only) of the reads overlapping the repeat
    pub strand_bias_binomial_phred: Vec<f64>,
    pub forward_strand_reads: Vec<i32>,
    pub reverse_strand_reads: Vec<i32>,
    /// Depth of the 20 bp of the left flank next to the repeat, divided by the allele depth
    pub left_flank_normalized_depth: Vec<f64>,
    /// Depth of the 20 bp of the right flank next to the repeat, divided by the allele depth
    pub right_flank_normalized_depth: Vec<f64>,
    /// Reads overlapping the repeat with a match rate of at least 0.9 whose fragment fits one haplotype path alone, or
    /// any such read when the variant's genotype is homozygous or hemizygous
    pub high_quality_unambiguous_reads: Vec<i32>,
}

/// The metrics of each variant, in specification order (`reviewer/Metrics.hh:90`).
pub type MetricsByVariant = Vec<Metrics>;

/// Per-haplotype accumulators (`HaplotypeAccumulators`, `reviewer/Metrics.cpp:44-53`)
#[derive(Default, Clone)]
struct HaplotypeAccumulators {
    left_flank_covered_bases: i32,
    right_flank_covered_bases: i32,
}

/// Per-variant, per-haplotype accumulators over the reads overlapping the repeat (`VariantHaplotypeAccumulators`,
/// `reviewer/Metrics.cpp:55-67`)
#[derive(Default, Clone)]
struct VariantHaplotypeAccumulators {
    num_reads_overlapping_repeat: i32,
    total_inserted_bases: i32,
    total_deleted_bases: i32,
    /// Read bases in the repeat node that match the motif
    repeat_node_matched_bases: i64,
    /// All read bases in the repeat node (matches, mismatches and insertions)
    repeat_node_total_bases: i64,
    high_qual_unambiguous_count: i32,
    quality_sum: f64,
    forward_strand_count: i32,
    reverse_strand_count: i32,
}

impl VariantHaplotypeAccumulators {
    /// Adds the bases of a read's alignment operations in the repeat node (`countRepeatNodeInsertions`,
    /// `countRepeatNodeDeletions` and `countRepeatNodeMatchAndBases`, `reviewer/Metrics.cpp:109-138, 182-252`)
    fn add_repeat_node_operations(&mut self, graph_align: &GraphAlignment, repeat_node: NodeId) {
        let operations = graph_align
            .path()
            .node_ids()
            .iter()
            .zip(graph_align.alignments())
            .filter(|(&node, _)| node == repeat_node)
            .flat_map(|(_, alignment)| alignment.operations());
        for operation in operations {
            let length = operation.length();
            match operation.op_type() {
                OperationType::Match => {
                    self.repeat_node_matched_bases += i64::from(length);
                    self.repeat_node_total_bases += i64::from(length);
                }
                OperationType::Mismatch => self.repeat_node_total_bases += i64::from(length),
                OperationType::InsertionToRef => {
                    self.total_inserted_bases += length as i32;
                    self.repeat_node_total_bases += i64::from(length);
                }
                OperationType::DeletionFromRef => self.total_deleted_bases += length as i32,
                OperationType::Softclip | OperationType::MissingBases => {}
            }
        }
    }
}

/// What the metrics of a VariantId are computed from. When several variants of the locus share a VariantId, all of them
/// get the metrics of the last one's repeat node, and each of them adds every read to the accumulators, as in C++.
struct VariantAccumulators {
    repeat_node: NodeId,
    /// Decided per variant, so that at a multi-repeat locus a homozygous repeat next to a heterozygous one still counts
    /// its reads as unambiguous even though the haplotype paths differ
    is_homozygous_or_hemizygous: bool,
    per_haplotype: Vec<VariantHaplotypeAccumulators>,
}

/// The reference bases of the flank windows next to the repeat that the read covers
/// (`accumulateFlankDepth`, `reviewer/Metrics.cpp:305-357`)
struct FlankWindows {
    left_flank_node: NodeId,
    right_flank_node: NodeId,
    left_window: (i32, i32),
    right_window: (i32, i32),
}

impl FlankWindows {
    fn accumulate(
        &self,
        graph_align: &GraphAlignment,
        left_covered_bases: &mut i32,
        right_covered_bases: &mut i32,
    ) {
        for (&node_id, node_align) in graph_align
            .path()
            .node_ids()
            .iter()
            .zip(graph_align.alignments())
        {
            let (window, covered_bases) = if node_id == self.left_flank_node {
                (self.left_window, &mut *left_covered_bases)
            } else if node_id == self.right_flank_node {
                (self.right_window, &mut *right_covered_bases)
            } else {
                continue;
            };
            let align_start = node_align.reference_start() as i32;
            let align_end = align_start + node_align.reference_length() as i32;
            let overlap_start = align_start.max(window.0);
            let overlap_end = align_end.min(window.1);
            if overlap_end > overlap_start {
                *covered_bases += overlap_end - overlap_start;
            }
        }
    }
}

/// Whether the variant's called genotype has one allele or two of the same size (`isHomozygousOrHemizygous`,
/// `reviewer/Metrics.cpp:392-401`). Fails, where C++ throws, when the findings lack the variant, it is not a repeat, or
/// it has no genotype.
fn is_homozygous_or_hemizygous(findings: &LocusFindings, variant_id: &str) -> Result<bool> {
    let genotype = findings
        .findings_for_each_variant
        .get(variant_id)
        .ok_or_else(|| Error::msg(format!("No findings for variant {variant_id}")))?
        .as_repeat()
        .ok_or_else(|| Error::msg(format!("Variant {variant_id} is not a repeat variant")))?
        .genotype
        .as_ref()
        .ok_or_else(|| Error::msg(format!("Variant {variant_id} has no genotype")))?;
    Ok(genotype.num_alleles() == 1 || genotype.is_homozygous())
}

/// The number of times the haplotype path visits a node
fn count_node(path: &Path, node_id: NodeId) -> i32 {
    path.node_ids()
        .iter()
        .filter(|&&node| node == node_id)
        .count() as i32
}

/// Everything the metrics are computed from, gathered in one pass over the assigned fragments
/// (`AllAccumulators`, `reviewer/Metrics.cpp:69-77`)
struct AllAccumulators<'a> {
    per_haplotype: Vec<HaplotypeAccumulators>,
    /// By VariantId
    per_variant: BTreeMap<&'a str, VariantAccumulators>,
}

/// One pass over the assigned fragments (`accumulateAllMetrics`, `reviewer/Metrics.cpp:462-596`).
fn accumulate_all_metrics<'a>(
    locus_spec: &'a LocusSpecification,
    findings: &LocusFindings,
    paths: &[Path],
    frag_by_id: &FragById,
    frag_assignment: &FragAssignment,
    frag_path_aligns_by_id: &FragPathAlignsById,
) -> Result<AllAccumulators<'a>> {
    const MATCH_RATE_THRESHOLD: f64 = 0.9;

    let graph = locus_spec.region_graph();
    let left_flank_node: NodeId = 0;
    let right_flank_node = graph.num_nodes() as NodeId - 1;
    let left_flank_len = graph.node_seq(left_flank_node).len() as i32;
    let right_flank_len = graph.node_seq(right_flank_node).len() as i32;
    // The 20 bp windows next to the repeat
    let flank_windows = FlankWindows {
        left_flank_node,
        right_flank_node,
        left_window: ((left_flank_len - 20).max(0), left_flank_len),
        right_window: (0, right_flank_len.min(20)),
    };

    let mut accum = AllAccumulators {
        per_haplotype: vec![HaplotypeAccumulators::default(); paths.len()],
        per_variant: BTreeMap::new(),
    };
    for variant_spec in locus_spec.variant_specs() {
        accum.per_variant.insert(
            variant_spec.id(),
            VariantAccumulators {
                repeat_node: variant_spec.nodes()[0],
                is_homozygous_or_hemizygous: is_homozygous_or_hemizygous(
                    findings,
                    variant_spec.id(),
                )?,
                per_haplotype: vec![VariantHaplotypeAccumulators::default(); paths.len()],
            },
        );
    }

    for (frag_index, frag_id) in frag_assignment.frag_ids.iter().enumerate() {
        let frag = frag_by_id
            .get(frag_id)
            .ok_or_else(|| Error::msg(format!("No fragment {frag_id} among the fragments")))?;
        let frag_path_aligns = frag_path_aligns_by_id
            .get(frag_id)
            .ok_or_else(|| Error::msg(format!("No alignments of fragment {frag_id}")))?;
        let frag_path_align = frag_assignment
            .align_index_by_frag
            .get(frag_index)
            .and_then(|&align_index| frag_path_aligns.get(align_index))
            .ok_or_else(|| Error::msg(format!("No assigned alignment of fragment {frag_id}")))?;
        let hap_index = frag_path_align.read_align.path_index;
        let hap_accum = accum
            .per_haplotype
            .get_mut(hap_index)
            .ok_or_else(|| Error::msg(format!("No haplotype path {hap_index}")))?;

        // A read of a homozygous or hemizygous variant counts as unambiguous for that variant either way
        let frag_is_unambiguous = aligns_to_single_path(frag_path_aligns);

        for align in [
            &frag_path_align.read_align.align,
            &frag_path_align.mate_align.align,
        ] {
            flank_windows.accumulate(
                align,
                &mut hap_accum.left_flank_covered_bases,
                &mut hap_accum.right_flank_covered_bases,
            );
            for variant_spec in locus_spec.variant_specs() {
                let variant_accum = accum.per_variant.get_mut(variant_spec.id()).unwrap();
                if !align.overlaps_node(variant_accum.repeat_node) {
                    continue;
                }
                let var_hap_accum = &mut variant_accum.per_haplotype[hap_index];
                var_hap_accum.num_reads_overlapping_repeat += 1;
                let quality = compute_read_quality(align);
                var_hap_accum.quality_sum += quality;
                var_hap_accum.add_repeat_node_operations(align, variant_accum.repeat_node);
                // The match rate is per read base, so that soft-clipped and inserted bases count against it
                if (frag_is_unambiguous || variant_accum.is_homozygous_or_hemizygous)
                    && quality >= MATCH_RATE_THRESHOLD
                {
                    var_hap_accum.high_qual_unambiguous_count += 1;
                }
            }
        }

        // Strand bias: the read slot only (counting the mate too would balance the strands), when it overlaps the
        // repeat
        let read_align = &frag_path_align.read_align.align;
        for variant_spec in locus_spec.variant_specs() {
            let variant_accum = accum.per_variant.get_mut(variant_spec.id()).unwrap();
            if read_align.overlaps_node(variant_accum.repeat_node) {
                let var_hap_accum = &mut variant_accum.per_haplotype[hap_index];
                if frag.read.read.is_reversed() {
                    var_hap_accum.reverse_strand_count += 1;
                } else {
                    var_hap_accum.forward_strand_count += 1;
                }
            }
        }
    }
    Ok(accum)
}

/// The metrics of each variant of the locus, in specification order, from the fragments assigned to the haplotype
/// paths (`getMetrics`, `reviewer/Metrics.cpp:598-733`). Fails, where C++ throws, when a variant lacks repeat findings
/// with a genotype, or the assignment names a fragment, alignment or path that does not exist.
pub fn get_metrics(
    locus_spec: &LocusSpecification,
    findings: &LocusFindings,
    paths: &[Path],
    frag_by_id: &FragById,
    frag_assignment: &FragAssignment,
    frag_path_aligns_by_id: &FragPathAlignsById,
) -> Result<MetricsByVariant> {
    let accum = accumulate_all_metrics(
        locus_spec,
        findings,
        paths,
        frag_by_id,
        frag_assignment,
        frag_path_aligns_by_id,
    )?;

    let graph = locus_spec.region_graph();
    let left_flank_len = graph.node_seq(0).len() as i32;
    let right_flank_len = graph.node_seq(graph.num_nodes() as NodeId - 1).len() as i32;
    let left_window_size = left_flank_len.min(20);
    let right_window_size = right_flank_len.min(20);

    let mut metrics_by_variant = MetricsByVariant::new();
    for variant_spec in locus_spec.variant_specs() {
        let variant_id = variant_spec.id();
        let variant_accum = &accum.per_variant[variant_id];
        let motif_length = graph.node_seq(variant_accum.repeat_node).len() as i32;
        let num_variants_with_id = locus_spec
            .variant_specs()
            .iter()
            .filter(|other_spec| other_spec.id() == variant_id)
            .count() as i64;
        let mut metrics = Metrics {
            variant_id: variant_id.to_owned(),
            ..Metrics::default()
        };
        for ((hap_path, hap_accum), var_hap_accum) in paths
            .iter()
            .zip(&accum.per_haplotype)
            .zip(&variant_accum.per_haplotype)
        {
            let repeat_units = count_node(hap_path, variant_accum.repeat_node);
            metrics.genotype.push(repeat_units);
            let repeat_length = repeat_units * motif_length;
            let allele_depth = if repeat_length > 0 {
                // Each read counts once here, however many variants share the VariantId
                (var_hap_accum.repeat_node_matched_bases / num_variants_with_id) as f64
                    / f64::from(repeat_length)
            } else {
                0.0
            };
            metrics.allele_depth.push(allele_depth);

            let num_reads = var_hap_accum.num_reads_overlapping_repeat;
            // QD is the mean per-read quality: a sum over reads divided by the read count, not by the base-level
            // allele depth
            let read_count = f64::from(num_reads);
            metrics.qd.push(if read_count > 0.0 {
                var_hap_accum.quality_sum / read_count
            } else {
                0.0
            });
            metrics
                .mean_inserted_bases_within_repeats
                .push(if num_reads > 0 {
                    f64::from(var_hap_accum.total_inserted_bases) / f64::from(num_reads)
                } else {
                    0.0
                });
            metrics
                .mean_deleted_bases_within_repeats
                .push(if num_reads > 0 {
                    f64::from(var_hap_accum.total_deleted_bases) / f64::from(num_reads)
                } else {
                    0.0
                });
            metrics
                .read_repeat_purity
                .push(if var_hap_accum.repeat_node_total_bases > 0 {
                    var_hap_accum.repeat_node_matched_bases as f64
                        / var_hap_accum.repeat_node_total_bases as f64
                } else {
                    -1.0
                });
            metrics
                .strand_bias_binomial_phred
                .push(compute_strand_bias_binomial_phred(
                    var_hap_accum.forward_strand_count,
                    var_hap_accum.reverse_strand_count,
                ));
            metrics
                .forward_strand_reads
                .push(var_hap_accum.forward_strand_count);
            metrics
                .reverse_strand_reads
                .push(var_hap_accum.reverse_strand_count);

            let left_flank_mean_depth = if left_window_size > 0 {
                f64::from(hap_accum.left_flank_covered_bases) / f64::from(left_window_size)
            } else {
                0.0
            };
            let right_flank_mean_depth = if right_window_size > 0 {
                f64::from(hap_accum.right_flank_covered_bases) / f64::from(right_window_size)
            } else {
                0.0
            };
            let (left, right) = if allele_depth > 0.0 {
                (
                    left_flank_mean_depth / allele_depth,
                    right_flank_mean_depth / allele_depth,
                )
            } else {
                (0.0, 0.0)
            };
            metrics.left_flank_normalized_depth.push(left);
            metrics.right_flank_normalized_depth.push(right);
            metrics
                .high_quality_unambiguous_reads
                .push(var_hap_accum.high_qual_unambiguous_count);
        }
        metrics_by_variant.push(metrics);
    }
    Ok(metrics_by_variant)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use crate::reviewer::aligns::test_support::{align, frag, locus_spec, make_findings};
    use crate::reviewer::aligns::{Frag, FragPathAlign, ReadPathAlign};
    use graphtools::Graph;

    // The ReviewerMetrics cases of `tests/ReviewerMetricsTest.cpp`

    /// The fragment's read and mate, projected onto both haplotype paths: it aligns equally well to either one
    /// (`alignToBothPaths`, `ReviewerMetricsTest.cpp:49-64`)
    fn align_to_both_paths(
        graph: &Graph,
        frag: &Frag,
        paths: &[Path],
        read_start_index_by_path: &[usize],
        mate_start_index_by_path: &[usize],
    ) -> Vec<FragPathAlign> {
        let read_align = Arc::new(frag.read.align.clone());
        let mate_align = Arc::new(frag.mate.align.clone());
        paths
            .iter()
            .enumerate()
            .map(|(path_index, path)| FragPathAlign {
                read_align: ReadPathAlign::new(
                    graph,
                    path,
                    path_index,
                    read_start_index_by_path[path_index],
                    read_align.clone(),
                ),
                mate_align: ReadPathAlign::new(
                    graph,
                    path,
                    path_index,
                    mate_start_index_by_path[path_index],
                    mate_align.clone(),
                ),
            })
            .collect()
    }

    fn metrics_of<'m>(metrics_by_variant: &'m MetricsByVariant, variant_id: &str) -> &'m Metrics {
        metrics_by_variant
            .iter()
            .find(|metrics| metrics.variant_id == variant_id)
            .unwrap_or_else(|| panic!("no metrics for {variant_id}"))
    }

    // ReviewerMetricsTest.cpp:135
    #[test]
    fn reads_of_a_homozygous_repeat_next_to_a_heterozygous_one_are_unambiguous() {
        let spec = locus_spec(
            "TWO_REPEAT_LOCUS",
            "ATTCGA(C)*TT(G)*ATGTCG",
            &[("C_REPEAT", 106, 1), ("G_REPEAT", 109, 3)],
        );
        let graph = spec.region_graph();
        let paths = vec![
            Path::new(graph, 0, &[0, 1, 1, 2, 3, 3, 4], 6),
            Path::new(graph, 0, &[0, 1, 1, 1, 2, 3, 3, 4], 6),
        ];

        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "g_frag".to_string(),
            frag(
                "g_frag",
                "TTGGATG",
                align(graph, 0, "2[2M]3[1M]3[1M]4[3M]"),
                "GGATGTCG",
                align(graph, 0, "3[1M]3[1M]4[6M]"),
            ),
        );
        frag_by_id.insert(
            "c_frag".to_string(),
            frag(
                "c_frag",
                "ATTCGACC",
                align(graph, 0, "0[6M]1[1M]1[1M]"),
                "ATTCGAC",
                align(graph, 0, "0[6M]1[1M]"),
            ),
        );

        // Path indexes where each read's first node sits: node 2 is at index 3 on the 2-C path and 4 on the 3-C path
        let mut frag_path_aligns_by_id = FragPathAlignsById::new();
        frag_path_aligns_by_id.insert(
            "g_frag".to_string(),
            align_to_both_paths(graph, &frag_by_id["g_frag"], &paths, &[3, 4], &[4, 5]),
        );
        frag_path_aligns_by_id.insert(
            "c_frag".to_string(),
            align_to_both_paths(graph, &frag_by_id["c_frag"], &paths, &[0, 0], &[0, 0]),
        );

        // Both fragments are assigned to the first haplotype
        let frag_assignment = FragAssignment {
            frag_ids: vec!["c_frag".to_string(), "g_frag".to_string()],
            align_index_by_frag: vec![0, 0],
        };

        let metrics_by_variant = get_metrics(
            &spec,
            &make_findings(&[("C_REPEAT", &[2, 3]), ("G_REPEAT", &[2, 2])]),
            &paths,
            &frag_by_id,
            &frag_assignment,
            &frag_path_aligns_by_id,
        )
        .unwrap();

        let g_metrics = metrics_of(&metrics_by_variant, "G_REPEAT");
        assert_eq!(vec![2, 2], g_metrics.genotype);
        assert_eq!(vec![2, 0], g_metrics.high_quality_unambiguous_reads);

        let c_metrics = metrics_of(&metrics_by_variant, "C_REPEAT");
        assert_eq!(vec![2, 3], c_metrics.genotype);
        assert_eq!(vec![0, 0], c_metrics.high_quality_unambiguous_reads);
    }

    // ReviewerMetricsTest.cpp:183
    #[test]
    fn soft_clipped_and_inserted_bases_count_against_the_match_rate() {
        // OneRepeatLocusWithIdenticalPaths (ReviewerMetricsTest.cpp:79-114): ATTCGA(C)*ATGTCG whose two haplotype paths
        // both hold 3 C's, with two fragments that align equally well to either path and are assigned to the first.
        // All 9 bases of each mate match, while each read has 9 matching bases and 5 more: soft-clipped in one
        // fragment, inserted in the other.
        let spec = locus_spec(
            "ONE_REPEAT_LOCUS",
            "ATTCGA(C)*ATGTCG",
            &[("C_REPEAT", 106, 1)],
        );
        let graph = spec.region_graph();
        let path = Path::new(graph, 0, &[0, 1, 1, 1, 2], 6);
        let paths = vec![path.clone(), path];
        let mut frag_by_id = FragById::new();
        let mut frag_path_aligns_by_id = FragPathAlignsById::new();
        for (frag_id, read_bases, read_align) in [
            ("clipped", "GGGGGATTCGACCC", "0[5S6M]1[1M]1[1M]1[1M]"),
            ("inserted", "ATTCGAGGGGGCCC", "0[6M5I]1[1M]1[1M]1[1M]"),
        ] {
            let fragment = frag(
                frag_id,
                read_bases,
                align(graph, 0, read_align),
                "CCCATGTCG",
                align(graph, 0, "1[1M]1[1M]1[1M]2[6M]"),
            );
            frag_path_aligns_by_id.insert(
                frag_id.to_string(),
                align_to_both_paths(graph, &fragment, &paths, &[0, 0], &[1, 1]),
            );
            frag_by_id.insert(frag_id.to_string(), fragment);
        }
        let frag_assignment = FragAssignment {
            frag_ids: vec!["clipped".to_string(), "inserted".to_string()],
            align_index_by_frag: vec![0, 0],
        };

        let metrics_by_variant = get_metrics(
            &spec,
            &make_findings(&[("C_REPEAT", &[400, 400])]),
            &paths,
            &frag_by_id,
            &frag_assignment,
            &frag_path_aligns_by_id,
        )
        .unwrap();
        assert_eq!(
            vec![2, 0],
            metrics_of(&metrics_by_variant, "C_REPEAT").high_quality_unambiguous_reads
        );
    }

    #[test]
    fn no_reads_or_balanced_reads_give_zero() {
        assert_eq!(
            0.0f64.to_bits(),
            compute_strand_bias_binomial_phred(0, 0).to_bits()
        );
        assert_eq!(
            0.0f64.to_bits(),
            compute_strand_bias_binomial_phred(5, 5).to_bits()
        );
        assert_eq!(
            0.0f64.to_bits(),
            compute_strand_bias_binomial_phred(1, 0).to_bits()
        );
    }

    #[test]
    fn values_match_the_cpp_implementation() {
        // Bit patterns printed by the C++ computeStrandBiasBinomialPhred with an unfused kf_betai
        for (forward, reverse, expected) in [
            (10, 0, 0x403b_17bb_2960_438fu64),
            (0, 10, 0x403b_17bb_2960_438f),
            (7, 3, 0x4012_8cdf_eb28_6f95),
            (100, 60, 0x403b_1763_4c4b_2172),
            (1000, 1100, 0x402e_405a_2741_ac4b),
            (2000, 0, 0x40a7_7000_0000_0000),
        ] {
            assert_eq!(
                expected,
                compute_strand_bias_binomial_phred(forward, reverse).to_bits(),
                "({forward}, {reverse})"
            );
        }
    }

    #[test]
    fn tiny_p_values_are_capped_at_phred_3000() {
        assert_eq!(3000.0, compute_strand_bias_binomial_phred(0, 2000));
    }
}
