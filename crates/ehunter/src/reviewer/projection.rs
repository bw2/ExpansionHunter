//! Placing read alignments on haplotype paths (port of `reviewer/Projection.{hh,cpp}`).

use std::collections::BTreeMap;
use std::sync::Arc;

use graphtools::graphalign::linear_alignment_operations::score_alignment;
use graphtools::{Alignment, Graph, GraphAlignment, NodeId, Operation, OperationType, Path};

use crate::alignment::greedy_alignment_intersector::{
    find_common_node, line_up_at_first_common_node,
};
use crate::reviewer::aligns::{FragById, GraphAlignPtr, ReadPathAlign};
use crate::Result;

/// A read pair's best placements on the haplotype paths: every placement of each read on the paths where the pair
/// scores best (`reviewer/Projection.hh:44-55`).
#[derive(Debug, Clone, Default)]
pub struct PairPathAlign {
    pub read_aligns: Vec<ReadPathAlign>,
    pub mate_aligns: Vec<ReadPathAlign>,
}

/// Each projected read pair's placements, by fragment id (`reviewer/Projection.hh:61`).
pub type PairPathAlignById = BTreeMap<String, PairPathAlign>;

/// The alignment's score with REViewer's default scores: match 5, mismatch -4, gap -8 (`score`,
/// `reviewer/Projection.hh:58`).
pub fn score(alignment: &GraphAlignment) -> i32 {
    score_with(alignment, 5, -4, -8)
}

/// The alignment's score: `match_score` per matched base, `mismatch_score` per mismatched base and `gap_score` per
/// inserted or deleted base (`score`, `reviewer/Projection.cpp:46-74`).
pub fn score_with(
    alignment: &GraphAlignment,
    match_score: i32,
    mismatch_score: i32,
    gap_score: i32,
) -> i32 {
    alignment
        .alignments()
        .iter()
        .map(|node_align| score_alignment(node_align, match_score, mismatch_score, gap_score))
        .fold(0i32, i32::wrapping_add)
}

/// The path node indexes an alignment can start at: for an alignment that lies on a repeat node alone, every start
/// that keeps it inside the path's copies of that node; otherwise just `initial_start_index` (`getStartIndexes`,
/// `reviewer/Projection.cpp:99-133`).
fn get_start_indexes(
    graph: &Graph,
    proj_path: &Path,
    initial_start_index: usize,
    align: &GraphAlignment,
) -> Vec<usize> {
    let align_nodes = align.path().node_ids();
    let repeat_node = align_nodes[0];
    if align_nodes.iter().any(|&node| node != repeat_node)
        || !graph.has_edge(repeat_node, repeat_node)
    {
        return vec![initial_start_index];
    }

    let num_motifs_in_path = proj_path
        .node_ids()
        .iter()
        .filter(|&&node| node == repeat_node)
        .count();
    let num_motifs_in_align = align_nodes.len();
    if num_motifs_in_path <= num_motifs_in_align {
        return vec![initial_start_index];
    }

    let repeat_start_index = proj_path
        .node_ids()
        .iter()
        .position(|&node| node == repeat_node)
        .expect("the path has the repeat node");
    (0..num_motifs_in_path - num_motifs_in_align + 1)
        .map(|index| repeat_start_index + index)
        .collect()
}

/// An alignment projected onto a path, with the path node indexes it can start at (`AlignProj`,
/// `reviewer/Projection.cpp:135-145`).
struct AlignProj {
    start_indexes: Vec<usize>,
    align: GraphAlignPtr,
}

/// The alignment rewritten onto the path's nodes: from their first common node, the alignment's nodes that the path
/// lacks become insertions, the path's nodes that the alignment lacks become deletions, and the alignment's nodes
/// before and after the projected stretch become soft clips. `None` if they share no node (`projectAlign`,
/// `reviewer/Projection.cpp:147-298`).
fn project_align(
    graph: &Graph,
    align: &GraphAlignment,
    proj_path: &Path,
) -> Result<Option<AlignProj>> {
    let align_nodes = align.path().node_ids();
    let proj_path_nodes = proj_path.node_ids();

    let Some((mut align_node_index, mut proj_node_index)) =
        line_up_at_first_common_node(align_nodes, proj_path_nodes)
    else {
        return Ok(None);
    };

    // Project starting from the common node
    let mut proj_nodes: Vec<NodeId> = Vec::new();
    let mut proj_aligns: Vec<Alignment> = Vec::new();
    let proj_start_node_index = proj_node_index;
    let starting_align_index = align_node_index;

    while find_common_node(
        align_nodes,
        align_node_index,
        proj_path_nodes,
        proj_node_index,
    )
    .is_some()
    {
        let align_node = align_nodes[align_node_index];
        let target_node = proj_path_nodes[proj_node_index];
        if align_node == target_node {
            proj_aligns.push(align.alignments()[align_node_index].clone());
            proj_nodes.push(target_node);
            align_node_index += 1;
            proj_node_index += 1;
        } else if align_node < target_node {
            // Add an insertion
            let query_len = align.alignments()[align_node_index].query_length();
            let last_align = proj_aligns
                .last_mut()
                .expect("the first common node is projected first");
            let mut operations = last_align.operations().to_vec();
            operations.push(Operation::new(OperationType::InsertionToRef, query_len));
            *last_align = Alignment::new(last_align.reference_start(), operations);
            align_node_index += 1;
        } else {
            // Add a deletion
            let ref_len = graph.node_seq(target_node).len() as u32;
            proj_aligns.push(Alignment::new(
                0,
                vec![Operation::new(OperationType::DeletionFromRef, ref_len)],
            ));
            proj_nodes.push(target_node);
            proj_node_index += 1;
        }
    }

    // Add left soft clip if needed
    let left_softclip_len = align.alignments()[..starting_align_index]
        .iter()
        .fold(0u32, |length, node_align| {
            length.wrapping_add(node_align.query_length())
        });
    if left_softclip_len != 0 {
        let first_align = &mut proj_aligns[0];
        let mut operations = vec![Operation::new(OperationType::Softclip, left_softclip_len)];
        operations.extend_from_slice(first_align.operations());
        *first_align = Alignment::new(first_align.reference_start(), operations);
    }

    // Add right soft clip if needed
    let right_softclip_len = align.alignments()[align_node_index..]
        .iter()
        .fold(0u32, |length, node_align| {
            length.wrapping_add(node_align.query_length())
        });
    if right_softclip_len != 0 {
        let last_align = proj_aligns
            .last_mut()
            .expect("at least one node is projected");
        let mut operations = last_align.operations().to_vec();
        operations.push(Operation::new(OperationType::Softclip, right_softclip_len));
        *last_align = Alignment::new(last_align.reference_start(), operations);
    }

    // Initialize projected alignment
    let first_align = &proj_aligns[0];
    let last_align = &proj_aligns[proj_aligns.len() - 1];
    let proj_path_start = first_align.reference_start() as i32;
    let proj_path_end = last_align
        .reference_start()
        .wrapping_add(last_align.reference_length()) as i32;
    // Unchecked like the haplotype path it is projected onto (see get_candidate_diplotypes)
    let proj_align_path = Path::new_unchecked(proj_path_start, &proj_nodes, proj_path_end);
    let proj_align = GraphAlignment::new(graph, proj_align_path, proj_aligns)?;

    let start_indexes = get_start_indexes(graph, proj_path, proj_start_node_index, &proj_align);
    Ok(Some(AlignProj {
        start_indexes,
        align: Arc::new(proj_align),
    }))
}

/// Every placement of a read's alignment on the path (`projectRead`, `reviewer/Projection.cpp:300-313`).
fn project_read(
    graph: &Graph,
    align: &GraphAlignment,
    path_index: usize,
    path: &Path,
) -> Result<Vec<ReadPathAlign>> {
    let Some(align_proj) = project_align(graph, align, path)? else {
        return Ok(Vec::new());
    };
    Ok(align_proj
        .start_indexes
        .iter()
        .map(|&start_index| {
            ReadPathAlign::new(
                graph,
                path,
                path_index,
                start_index,
                align_proj.align.clone(),
            )
        })
        .collect())
}

/// Projects both reads of each pair onto each path, and keeps the placements on the paths where the pair scores best.
/// A pair is left out if no path takes both of its reads (`project`, `reviewer/Projection.cpp:315-356`).
pub fn project(
    graph: &Graph,
    genotype_paths: &[Path],
    frag_by_id: &FragById,
) -> Result<PairPathAlignById> {
    let mut pair_path_align_by_id = PairPathAlignById::new();
    for (frag_id, frag) in frag_by_id {
        let mut path_align = PairPathAlign::default();
        let mut best_pair_score = i32::MIN;
        for (path_index, path) in genotype_paths.iter().enumerate() {
            let read_path_aligns = project_read(graph, &frag.read.align, path_index, path)?;
            let mate_path_aligns = project_read(graph, &frag.mate.align, path_index, path)?;
            if read_path_aligns.is_empty() || mate_path_aligns.is_empty() {
                continue;
            }

            let pair_score =
                score(&read_path_aligns[0].align).wrapping_add(score(&mate_path_aligns[0].align));
            if pair_score > best_pair_score {
                best_pair_score = pair_score;
                path_align.read_aligns.clear();
                path_align.mate_aligns.clear();
            }
            if pair_score == best_pair_score {
                path_align.read_aligns.extend(read_path_aligns);
                path_align.mate_aligns.extend(mate_path_aligns);
            }
        }

        if !path_align.read_aligns.is_empty() && !path_align.mate_aligns.is_empty() {
            pair_path_align_by_id.insert(frag_id.clone(), path_align);
        }
    }
    Ok(pair_path_align_by_id)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::reviewer::aligns::test_support::{align, frag};

    // Port of ehunter/tests/ReviewerProjectionTest.cpp

    #[test]
    fn score_perfect_match_alignment_returns_positive_score() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        assert_eq!(30, score(&align(&graph, 1, "0[3M]1[3M]")));
    }

    #[test]
    fn score_alignment_with_mismatches_returns_lower_score() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        assert_eq!(21, score(&align(&graph, 1, "0[2M1X]1[3M]")));
    }

    #[test]
    fn score_alignment_with_insertion_returns_lower_score() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        assert_eq!(17, score(&align(&graph, 1, "0[3M]1[2M1I]")));
    }

    #[test]
    fn score_alignment_with_deletion_returns_lower_score() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        assert_eq!(17, score(&align(&graph, 1, "0[3M]1[2M1D]")));
    }

    #[test]
    fn score_alignment_with_custom_scoring_uses_provided_scores() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        assert_eq!(
            45,
            score_with(&align(&graph, 1, "0[2M1X]1[3M]"), 10, -5, -10)
        );
    }

    #[test]
    fn score_longer_alignment_score_accumulates_correctly() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        assert_eq!(70, score(&align(&graph, 0, "0[4M]1[3M]1[3M]2[4M]")));
    }

    #[test]
    fn score_alignment_with_multiple_operations_scores_correctly() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        assert_eq!(8, score(&align(&graph, 1, "0[2M1X]1[1M1I1M]")));
    }

    /// A pair whose reads have the given alignments and bases of A's of their query lengths
    fn create_frag_by_id(
        frag_id: &str,
        read_align: GraphAlignment,
        mate_align: GraphAlignment,
    ) -> FragById {
        let read_bases = "A".repeat(read_align.query_length() as usize);
        let mate_bases = "A".repeat(mate_align.query_length() as usize);
        FragById::from([(
            frag_id.to_owned(),
            frag(frag_id, &read_bases, read_align, &mate_bases, mate_align),
        )])
    }

    /// The path index of each placement of the read, and of the mate
    fn path_indexes(pair_path_align: &PairPathAlign) -> (Vec<usize>, Vec<usize>) {
        let indexes =
            |aligns: &[ReadPathAlign]| aligns.iter().map(|align| align.path_index).collect();
        (
            indexes(&pair_path_align.read_aligns),
            indexes(&pair_path_align.mate_aligns),
        )
    }

    #[test]
    fn project_single_fragment_onto_single_path_projects_correctly() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        let frag_by_id = create_frag_by_id(
            "frag1",
            align(&graph, 0, "0[4M]1[3M]"),
            align(&graph, 0, "1[3M]2[4M]"),
        );
        let paths = [Path::new(&graph, 0, &[0, 1, 1, 2], 4)];

        let result = project(&graph, &paths, &frag_by_id).unwrap();
        assert_eq!(1, result.len());
        let pair_align = &result["frag1"];
        assert!(!pair_align.read_aligns.is_empty());
        assert!(!pair_align.mate_aligns.is_empty());
    }

    #[test]
    fn project_multiple_fragments_all_projected() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        let mut frag_by_id = create_frag_by_id(
            "frag1",
            align(&graph, 0, "0[4M]1[3M]"),
            align(&graph, 0, "1[3M]2[4M]"),
        );
        frag_by_id.extend(create_frag_by_id(
            "frag2",
            align(&graph, 1, "0[3M]1[3M]"),
            align(&graph, 0, "1[3M]1[3M]2[2M]"),
        ));
        let paths = [Path::new(&graph, 0, &[0, 1, 1, 2], 4)];

        let result = project(&graph, &paths, &frag_by_id).unwrap();
        assert_eq!(2, result.len());
        assert!(result.contains_key("frag1"));
        assert!(result.contains_key("frag2"));
    }

    #[test]
    fn project_two_haplotype_paths_fragments_align_to_best() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        // The read spans 3 units, so it has insertions on the path with 1 unit
        let frag_by_id = create_frag_by_id(
            "frag1",
            align(&graph, 0, "0[4M]1[3M]1[3M]1[3M]2[4M]"),
            align(&graph, 0, "2[4M]"),
        );
        let short_path = Path::new(&graph, 0, &[0, 1, 2], 4);
        let long_path = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 4);
        for (paths, best_path_index) in [
            ([short_path.clone(), long_path.clone()], 1),
            ([long_path, short_path], 0),
        ] {
            let result = project(&graph, &paths, &frag_by_id).unwrap();
            assert_eq!(1, result.len());
            assert_eq!(
                (vec![best_path_index], vec![best_path_index]),
                path_indexes(&result["frag1"])
            );
        }
    }

    #[test]
    fn project_empty_fragment_map_returns_empty_result() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        let paths = [Path::new(&graph, 0, &[0, 1, 1, 2], 4)];
        assert!(project(&graph, &paths, &FragById::new())
            .unwrap()
            .is_empty());
    }

    #[test]
    fn project_fragment_not_alignable_to_path_not_included_in_result() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        let frag_by_id = create_frag_by_id(
            "frag1",
            align(&graph, 0, "0[4M]"),
            align(&graph, 0, "2[4M]"),
        );
        let paths = [Path::new(&graph, 0, &[1, 1], 3)];
        assert!(project(&graph, &paths, &frag_by_id).unwrap().is_empty());
    }

    #[test]
    fn project_path_index_recorded_correctly() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        let frag_by_id = create_frag_by_id(
            "frag1",
            align(&graph, 0, "0[4M]1[3M]"),
            align(&graph, 0, "1[3M]2[4M]"),
        );
        let paths = [
            Path::new(&graph, 0, &[0, 1, 2], 4),
            Path::new(&graph, 0, &[0, 1, 1, 2], 4),
        ];

        // Both paths take every base of both reads
        let result = project(&graph, &paths, &frag_by_id).unwrap();
        assert_eq!(1, result.len());
        assert_eq!((vec![0, 1], vec![0, 1]), path_indexes(&result["frag1"]));
    }

    #[test]
    fn project_places_an_in_repeat_read_at_every_start_on_a_longer_repeat() {
        let graph = region_graph("TAAT(CCG)*CCTT");
        let frag_by_id = create_frag_by_id(
            "frag1",
            align(&graph, 0, "1[3M]1[3M]"),
            align(&graph, 0, "1[3M]"),
        );
        let paths = [Path::new(&graph, 0, &[0, 1, 1, 1, 1, 2], 4)];

        let result = project(&graph, &paths, &frag_by_id).unwrap();
        let starts = |aligns: &[ReadPathAlign]| {
            aligns
                .iter()
                .map(|align| align.start_index_on_path)
                .collect::<Vec<_>>()
        };
        assert_eq!(vec![1, 2, 3], starts(&result["frag1"].read_aligns));
        assert_eq!(vec![1, 2, 3, 4], starts(&result["frag1"].mate_aligns));
    }
}
