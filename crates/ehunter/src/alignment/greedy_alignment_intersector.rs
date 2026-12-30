//! Intersection of two alignments of the same read (port of `alignment/GreedyAlignmentIntersector.{hh,cpp}`).

use graphtools::graphalign::graph_alignment_operations::is_local_alignment;
use graphtools::{Graph, GraphAlignment, NodeId};

use crate::Result;

/// The indexes, in two ascending node lists, of the first node they share at or after the given indexes
/// (`tryAdvancingIndexesToCommonNode`, `GreedyAlignmentIntersector.cpp:73-97`; `checkCommonElement`,
/// `reviewer/Projection.cpp:76-97`).
pub(crate) fn find_common_node(
    nodes_a: &[NodeId],
    mut index_a: usize,
    nodes_b: &[NodeId],
    mut index_b: usize,
) -> Option<(usize, usize)> {
    while index_a < nodes_a.len() && index_b < nodes_b.len() {
        if nodes_a[index_a] < nodes_b[index_b] {
            index_a += 1;
        } else if nodes_b[index_b] < nodes_a[index_a] {
            index_b += 1;
        } else {
            return Some((index_a, index_b));
        }
    }
    None
}

/// The indexes at which two ascending node lists line up: their first common node, where the list with more copies of
/// that node (iterations of a loop node) skips its extra ones. `None` if they share no node
/// (`checkIfCommonNodeIsLoop` and `advanceIndexesToMatchRemainingIterations`, `GreedyAlignmentIntersector.cpp:99-123`;
/// the start of `projectAlign`, `reviewer/Projection.cpp:149-191`).
pub(crate) fn line_up_at_first_common_node(
    nodes_a: &[NodeId],
    nodes_b: &[NodeId],
) -> Option<(usize, usize)> {
    let (index_a, index_b) = find_common_node(nodes_a, 0, nodes_b, 0)?;
    let count_copies =
        |nodes: &[NodeId]| nodes.iter().take_while(|&&node| node == nodes[0]).count();
    let num_copies_a = count_copies(&nodes_a[index_a..]);
    let num_copies_b = count_copies(&nodes_b[index_b..]);
    Some((
        index_a + num_copies_a.saturating_sub(num_copies_b),
        index_b + num_copies_b.saturating_sub(num_copies_a),
    ))
}

/// Soft-clips `first` to the part of the graph it shares with `second` (`GreedyAlignmentIntersector.cpp:37-60`).
///
/// Both paths are scanned from the start to their first common node; on a loop node, the path with more iterations
/// skips its extra ones. The intersection extends over the following nodes the paths share, and is cut to the later
/// start and earlier end of the two paths on its end nodes. Returns `None` if the paths share no node, if the
/// intersection is empty on a single node, or if the soft-clipped alignment does not start and end with a match.
/// Fails where C++ throws: when shrinking the alignment fails.
pub fn intersect_alignments(
    graph: &Graph,
    first: &GraphAlignment,
    second: &GraphAlignment,
) -> Result<Option<GraphAlignment>> {
    let (first_path, second_path) = (first.path(), second.path());
    let alignment_end_reached = |first_index: usize, second_index: usize| {
        first_index == first.alignments().len() || second_index == second.alignments().len()
    };

    let Some((first_start_index, second_start_index)) =
        line_up_at_first_common_node(first_path.node_ids(), second_path.node_ids())
    else {
        return Ok(None);
    };

    // advanceIndexesToLastCommonNode (:125-146)
    let mut first_end_index = first_start_index;
    let mut second_end_index = second_start_index;
    while !alignment_end_reached(first_end_index + 1, second_end_index + 1)
        && first_path.get_node_id_by_index(first_end_index + 1)
            == second_path.get_node_id_by_index(second_end_index + 1)
    {
        first_end_index += 1;
        second_end_index += 1;
    }

    // computeIntersectionEnds (:148-161)
    let intersection_start = first_path
        .get_start_position_on_node_by_index(first_start_index)
        .max(second_path.get_start_position_on_node_by_index(second_start_index));
    let intersection_end = first_path
        .get_end_position_on_node_by_index(graph, first_end_index)
        .min(second_path.get_end_position_on_node_by_index(graph, second_end_index));

    // checkIfIntersectionIsConsistent (:202-209)
    if first_start_index == first_end_index && intersection_start >= intersection_end {
        return Ok(None);
    }

    softclip_first_alignment_to_intersection(
        graph,
        first,
        (first_start_index, intersection_start),
        (first_end_index, intersection_end),
    )
}

/// Shrinks the alignment to the intersection, given as (node index, position on that node) of its start and end on
/// the alignment's path; `None` unless the result starts and ends with a match
/// (`GreedyAlignmentIntersector.cpp:163-200`).
fn softclip_first_alignment_to_intersection(
    graph: &Graph,
    alignment: &GraphAlignment,
    (start_index, intersection_start): (usize, i32),
    (end_index, intersection_end): (usize, i32),
) -> Result<Option<GraphAlignment>> {
    let path = alignment.path();
    // The C++ sums the overlaps as int
    let overlap_length =
        |node_index: usize| path.get_node_overlap_length_by_index(graph, node_index) as i32;
    let mut shrank_alignment = alignment.clone();

    let leftover_prefix_reference_length = (0..start_index)
        .map(overlap_length)
        .fold(0i32, i32::wrapping_add)
        .wrapping_add(intersection_start - path.get_start_position_on_node_by_index(start_index));
    if leftover_prefix_reference_length != 0 {
        shrank_alignment.shrink_start(graph, leftover_prefix_reference_length)?;
    }

    let leftover_suffix_reference_length = (end_index + 1..path.num_nodes())
        .map(overlap_length)
        .fold(0i32, i32::wrapping_add)
        .wrapping_add(path.get_end_position_on_node_by_index(graph, end_index) - intersection_end);
    if leftover_suffix_reference_length != 0 {
        shrank_alignment.shrink_end(graph, leftover_suffix_reference_length)?;
    }

    Ok(is_local_alignment(&shrank_alignment).then_some(shrank_alignment))
}

#[cfg(test)]
mod tests {
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;

    fn intersect(
        graph: &Graph,
        first: &GraphAlignment,
        second: &GraphAlignment,
    ) -> Option<GraphAlignment> {
        intersect_alignments(graph, first, second).unwrap()
    }

    #[test]
    fn node_lists_line_up_at_the_copies_of_the_first_common_node_that_both_have() {
        assert_eq!(
            Some((1, 3)),
            line_up_at_first_common_node(&[0, 1, 1, 2], &[1, 1, 1, 1, 1, 2])
        );
        assert_eq!(
            Some((3, 1)),
            line_up_at_first_common_node(&[1, 1, 1, 1, 1, 2], &[0, 1, 1, 2])
        );
        assert_eq!(Some((1, 0)), line_up_at_first_common_node(&[0, 2], &[2, 3]));
        assert_eq!(None, line_up_at_first_common_node(&[0, 1, 1], &[2, 3]));
    }

    // GreedyAlignmentIntersectorTest.cpp

    #[test]
    fn intersection_starts_at_loop_node_paths_intersected() {
        let graph = region_graph("TAAT(CAG)*CAACAG(CCG)*CCTT");
        let decode = |start, cigar| decode_graph_alignment(start, cigar, &graph).unwrap();

        {
            let first_alignment = decode(2, "0[2M]1[3M]1[3M]2[2M]");
            let second_alignment = decode(1, "1[2M]1[3M]2[1M]");
            let expected_alignment = decode(1, "1[3S2M]1[3M]2[1M1S]");
            assert_eq!(
                Some(expected_alignment),
                intersect(&graph, &first_alignment, &second_alignment)
            );
        }

        {
            let first_alignment = decode(1, "1[2M]1[3M]2[1M]");
            let second_alignment = decode(2, "0[2M]1[3M]1[3M]2[3M]");
            let expected_alignment = decode(1, "1[2M]1[3M]2[1M]");
            assert_eq!(
                Some(expected_alignment),
                intersect(&graph, &first_alignment, &second_alignment)
            );
        }

        {
            let first_alignment = decode(2, "0[2M]1[1M]");
            let second_alignment = decode(2, "1[1M]1[3M]2[2M]");
            let expected_alignment = decode(0, "1[2S1M]");
            assert_eq!(
                Some(expected_alignment),
                intersect(&graph, &first_alignment, &second_alignment)
            );
        }
    }

    #[test]
    fn intersection_starts_at_regular_node_paths_intersected() {
        let graph = region_graph("TAAT(CAG)*CAACAG(CCG)*CCTT");
        let decode = |start, cigar| decode_graph_alignment(start, cigar, &graph).unwrap();

        let first_alignment = decode(1, "0[3M]1[3M]1[3M]1[3M]1[3M]");
        let second_alignment = decode(2, "0[2M]1[3M]1[3M]1[2M]");
        let expected_alignment = decode(2, "0[1S2M]1[3M]1[3M]1[2M4S]");
        assert_eq!(
            Some(expected_alignment),
            intersect(&graph, &first_alignment, &second_alignment)
        );
    }

    #[test]
    fn nonintersecting_paths_handleled_properly() {
        let graph = region_graph("TAAT(CAG)*CAACAG(CCG)*CCTT");
        let decode = |start, cigar| decode_graph_alignment(start, cigar, &graph).unwrap();

        {
            let first_alignment = decode(1, "0[3M]1[3M]");
            let second_alignment = decode(0, "3[3M]4[2M]");
            assert_eq!(None, intersect(&graph, &first_alignment, &second_alignment));
        }

        {
            let first_alignment = decode(1, "0[3M]1[3M]2[2M]");
            let second_alignment = decode(2, "2[4M]3[3M]4[2M]");
            assert_eq!(None, intersect(&graph, &first_alignment, &second_alignment));
        }
    }

    #[test]
    fn intersection_that_is_not_a_local_alignment_is_dropped() {
        let graph = region_graph("TAAT(CAG)*CAACAG(CCG)*CCTT");
        let decode = |start, cigar| decode_graph_alignment(start, cigar, &graph).unwrap();

        // Cut to the second node, the first alignment starts with a mismatch
        let first_alignment = decode(2, "0[2M]1[1X2M]1[3M]");
        let second_alignment = decode(0, "1[3M]1[3M]2[2M]");
        assert_eq!(None, intersect(&graph, &first_alignment, &second_alignment));
    }
}
