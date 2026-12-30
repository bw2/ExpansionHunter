//! The filter for read pairs that come from elsewhere in the genome (port of `alignment/AlignmentFilters.{hh,cpp}`).

use graphtools::{Graph, GraphAlignment};

use crate::alignment::operations_on_alignments::score_alignment_to_nonloop_nodes;

/// Whether the pair's combined alignment score to the nodes without a self-loop reaches `min_non_repeat_alignment_score`;
/// a missing alignment scores 0 (`AlignmentFilters.cpp:45-62`).
pub fn check_if_locally_placed_read_pair(
    graph: &Graph,
    read_alignment: Option<&GraphAlignment>,
    mate_alignment: Option<&GraphAlignment>,
    min_non_repeat_alignment_score: i32,
) -> bool {
    let non_repeat_alignment_score = [read_alignment, mate_alignment]
        .into_iter()
        .flatten()
        .map(|alignment| score_alignment_to_nonloop_nodes(graph, alignment))
        .fold(0i32, i32::wrapping_add);
    non_repeat_alignment_score >= min_non_repeat_alignment_score
}
