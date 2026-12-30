//! Scores and canonical forms of graph alignments (port of the live part of `alignment/OperationsOnAlignments.{hh,cpp}`;
//! `extendWithSoftclip`, `getNumNonrepeatMatchesUp/Downstream` and `countFullOverlaps` are unused and not ported).

use graphtools::graphalign::linear_alignment_operations::score_alignment;
use graphtools::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
use graphtools::{Graph, GraphAlignment};

use crate::alignment::greedy_alignment_intersector::intersect_alignments;
use crate::Result;

/// Linear-gap score of the alignment to the nodes without a self-loop, with the default scores (match 5, mismatch
/// -4, -8 per inserted or deleted base) (`OperationsOnAlignments.cpp:114-129`; every C++ caller uses the default
/// parameters).
pub fn score_alignment_to_nonloop_nodes(graph: &Graph, alignment: &GraphAlignment) -> i32 {
    let parameters = LinearAlignmentParameters::default();
    alignment
        .path()
        .node_ids()
        .iter()
        .zip(alignment.alignments())
        .filter(|&(&node_id, _)| !graph.has_edge(node_id, node_id))
        .map(|(_, node_alignment)| {
            score_alignment(
                node_alignment,
                parameters.match_score,
                parameters.mismatch_score,
                parameters.gap_open_score,
            )
        })
        .fold(0i32, i32::wrapping_add)
}

/// The intersection of all alignments of a read, folded from the first one, which is intersected with itself first;
/// the first alignment if any intersection is empty (`OperationsOnAlignments.cpp:150-173`). Fails where C++ throws:
/// when shrinking an alignment fails.
///
/// # Panics
///
/// If `alignments` is empty (C++ asserts, and reads past the end of the list in a release build).
pub fn compute_canonical_alignment(
    graph: &Graph,
    alignments: &[GraphAlignment],
) -> Result<GraphAlignment> {
    let first_alignment = alignments.first().expect("no alignments to choose from");
    if alignments.len() == 1 {
        return Ok(first_alignment.clone());
    }

    let mut canonical_alignment = first_alignment.clone();
    for alignment in alignments {
        match intersect_alignments(graph, &canonical_alignment, alignment)? {
            Some(intersection) => canonical_alignment = intersection,
            None => return Ok(first_alignment.clone()),
        }
    }
    Ok(canonical_alignment)
}

#[cfg(test)]
mod tests {
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;

    #[test]
    fn score_counts_only_nodes_without_a_self_loop() {
        let graph = region_graph("TAAT(CAG)*CAACAG(CCG)*CCTT");
        // 2 matches on node 0, the repeat node 1 is skipped, 1 match and 1 mismatch and 1 inserted base on node 2
        let alignment = decode_graph_alignment(2, "0[2M]1[3M]1[3M]2[1M1X1I]", &graph).unwrap();
        assert_eq!(
            5 * 2 + 5 - 4 - 8,
            score_alignment_to_nonloop_nodes(&graph, &alignment)
        );
    }

    #[test]
    fn canonical_alignment_is_the_intersection_of_all_alignments() {
        let graph = region_graph("TAAT(CAG)*CAACAG(CCG)*CCTT");
        let decode = |start, cigar| decode_graph_alignment(start, cigar, &graph).unwrap();

        let alignments = [
            decode(1, "0[3M]1[3M]1[3M]1[3M]1[3M]"),
            decode(2, "0[2M]1[3M]1[3M]1[2M]"),
        ];
        assert_eq!(
            decode(2, "0[1S2M]1[3M]1[3M]1[2M4S]"),
            compute_canonical_alignment(&graph, &alignments).unwrap()
        );
    }

    #[test]
    fn canonical_alignment_falls_back_to_the_first_alignment() {
        let graph = region_graph("TAAT(CAG)*CAACAG(CCG)*CCTT");
        let decode = |start, cigar| decode_graph_alignment(start, cigar, &graph).unwrap();

        // Disjoint paths
        let alignments = [decode(1, "0[3M]1[3M]"), decode(0, "3[3M]4[2M]")];
        assert_eq!(
            alignments[0],
            compute_canonical_alignment(&graph, &alignments).unwrap()
        );

        // The first alignment is not a local alignment, so even its intersection with itself is empty
        let alignments = [decode(1, "0[3M]1[2M1I]"), decode(1, "0[3M]1[3M]")];
        assert_eq!(
            alignments[0],
            compute_canonical_alignment(&graph, &alignments).unwrap()
        );
    }
}
