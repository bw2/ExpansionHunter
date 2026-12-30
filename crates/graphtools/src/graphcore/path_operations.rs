//! The path operations ExpansionHunter uses (port of the live subset of graph-tools `PathOperations.cpp`). Path
//! merging, intersection and adjacency, `splitSequenceByPath`, `extendPath` and `extendPathStart` are not ported, nor
//! is `generateSubpathForEachNode`, whose one caller is a loop in `GraphReferenceMapping::map`.

use std::collections::BTreeSet;

use crate::error::{Error, Result};
use crate::graphcore::graph::{Graph, NodeId};
use crate::graphcore::path::Path;
use crate::graphutils::base_matching::check_if_reference_base_matches_query_base;

/// Computes every extension of the path end by `extension_len`, following successors in id order (port of
/// graph-tools `PathOperations.cpp:71-101`)
pub fn extend_path_end(graph: &Graph, path: &Path, extension_len: i32) -> Vec<Path> {
    let end_node_id = path.last_node_id();
    let end_node_length = graph.node_seq(end_node_id).len() as i32;
    let max_extension_at_end_node = end_node_length - path.end_position();

    if extension_len <= max_extension_at_end_node {
        let mut extended_path = path.clone();
        extended_path.shift_end_along_node(graph, extension_len);
        return vec![extended_path];
    }

    let leftover_length = extension_len - max_extension_at_end_node;
    let mut extended_paths = Vec::new();
    for &successor_node_id in graph.successors(end_node_id) {
        let mut path_with_this_node = path.clone();
        path_with_this_node.extend_end_to_node(graph, successor_node_id);
        extended_paths.extend(extend_path_end(
            graph,
            &path_with_this_node,
            leftover_length,
        ));
    }
    extended_paths
}

/// The neighbor whose sequence matches the query the furthest and the length of that match, unless the match is empty
/// or tied. `compute_match_length` gets a neighbor's sequence and the length to compare, that of the shortest neighbor
/// (port of the parts of graph-tools `PathOperations.cpp:115-267` that are the same in both directions).
fn find_neighbor_with_longest_match(
    graph: &Graph,
    neighbors: &BTreeSet<NodeId>,
    compute_match_length: impl Fn(&[u8], usize) -> usize,
) -> Option<(NodeId, usize)> {
    let max_length = neighbors
        .iter()
        .map(|&neighbor| graph.node_seq(neighbor).len())
        .min()?;

    let mut longest_match = 0;
    let mut best_neighbor = None;
    for &neighbor in neighbors {
        let match_length = compute_match_length(graph.node_seq(neighbor).as_bytes(), max_length);
        if match_length > longest_match {
            longest_match = match_length;
            best_neighbor = Some(neighbor);
        } else if match_length == longest_match {
            best_neighbor = None;
        }
    }
    best_neighbor.map(|neighbor| (neighbor, longest_match))
}

/// Extends the path end while the query matches. Within a node every matching base is taken; at a node end the
/// path moves to the successor with the longest match (compared up to the length of the shortest successor), and
/// stops if that match is empty or tied. `qpos` is the position of the path start in the query (port of graph-tools
/// `PathOperations.cpp:115-188`).
pub fn extend_path_end_matching(graph: &Graph, path: Path, query: &str, qpos: usize) -> Path {
    let query = query.as_bytes();
    let mut pos_in_query = qpos + path.length(graph);
    let mut node_in_graph = path.last_node_id();
    let mut pos_in_node = path.end_position() as usize;

    let mut nodes: Vec<NodeId> = path.node_ids().to_vec();
    let mut moved = true;

    while moved {
        moved = false;
        let node_sequence = graph.node_seq(node_in_graph).as_bytes();

        while pos_in_query < query.len()
            && pos_in_node < node_sequence.len()
            && check_if_reference_base_matches_query_base(
                node_sequence[pos_in_node],
                query[pos_in_query],
            )
        {
            moved = true;
            pos_in_node += 1;
            pos_in_query += 1;
        }

        if pos_in_node >= node_sequence.len() {
            let Some((successor, match_length)) = find_neighbor_with_longest_match(
                graph,
                graph.successors(node_in_graph),
                |sequence, max_length| {
                    (0..max_length)
                        .take_while(|&offset| {
                            pos_in_query + offset < query.len()
                                && check_if_reference_base_matches_query_base(
                                    sequence[offset],
                                    query[pos_in_query + offset],
                                )
                        })
                        .count()
                },
            ) else {
                break;
            };

            nodes.push(successor);
            pos_in_query += match_length;
            pos_in_node = match_length;
            node_in_graph = successor;
            moved = true;
        }
    }
    Path::new(graph, path.start_position(), &nodes, pos_in_node as i32)
}

/// Extends the path start while the query matches, by the rules of [`extend_path_end_matching`] mirrored.
/// `pos_in_query` is the position of the path start in the query and moves back as the start is extended (port of
/// graph-tools `PathOperations.cpp:190-267`).
pub fn extend_path_start_matching(
    graph: &Graph,
    path: Path,
    query: &str,
    pos_in_query: &mut usize,
) -> Path {
    let query = query.as_bytes();
    let mut node_in_graph = path.first_node_id();
    let mut pos_in_node = path.start_position() as usize;

    let mut nodes: Vec<NodeId> = path.node_ids().to_vec();
    let mut moved = true;

    while moved {
        moved = false;
        let node_sequence = graph.node_seq(node_in_graph).as_bytes();

        while *pos_in_query > 0
            && pos_in_node > 0
            && check_if_reference_base_matches_query_base(
                node_sequence[pos_in_node - 1],
                query[*pos_in_query - 1],
            )
        {
            moved = true;
            pos_in_node -= 1;
            *pos_in_query -= 1;
        }

        if pos_in_node == 0 {
            let Some((predecessor, match_length)) = find_neighbor_with_longest_match(
                graph,
                graph.predecessors(node_in_graph),
                |sequence, max_length| {
                    (1..=max_length)
                        .take_while(|&offset| {
                            offset <= *pos_in_query
                                && check_if_reference_base_matches_query_base(
                                    sequence[sequence.len() - offset],
                                    query[*pos_in_query - offset],
                                )
                        })
                        .count()
                },
            ) else {
                break;
            };

            nodes.insert(0, predecessor);
            *pos_in_query -= match_length;
            node_in_graph = predecessor;
            pos_in_node = graph.node_seq(node_in_graph).len() - match_length;
            moved = true;
        }
    }
    Path::new(graph, pos_in_node as i32, &nodes, path.end_position())
}

/// Extends the path end, then its start, while the query matches; `pos_in_query` is the position of the path start in
/// the query and moves back as the start is extended (port of graph-tools `PathOperations.cpp:269-272`)
pub fn extend_path_matching(
    graph: &Graph,
    path: Path,
    query: &str,
    pos_in_query: &mut usize,
) -> Path {
    let end_extended_path = extend_path_end_matching(graph, path, query, *pos_in_query);
    extend_path_start_matching(graph, end_extended_path, query, pos_in_query)
}

/// Checks if the end of the first path is adjacent to the start of the second, either on the same node or across an
/// edge (port of graph-tools `PathOperations.cpp:738-763`)
pub fn check_if_bookended(graph: &Graph, first_path: &Path, second_path: &Path) -> bool {
    let first_path_end_node = first_path.get_node_id_by_index(first_path.num_nodes() - 1);
    let second_path_start_node = second_path.get_node_id_by_index(0);
    let are_ends_on_same_node = first_path_end_node == second_path_start_node;
    let are_positions_adjacent = first_path.end_position() == second_path.start_position();

    if are_ends_on_same_node && are_positions_adjacent {
        return true;
    }

    let are_ends_on_neighboring_nodes = graph
        .successors(first_path_end_node)
        .contains(&second_path_start_node);
    let first_paths_last_node_length = graph.node_seq(first_path_end_node).len() as i32;
    let is_first_path_ends_at_node_end = first_path.end_position() == first_paths_last_node_length;
    let is_second_path_starts_at_node_start = second_path.start_position() == 0;

    are_ends_on_neighboring_nodes
        && is_first_path_ends_at_node_end
        && is_second_path_starts_at_node_start
}

/// Concatenates two bookended paths (port of graph-tools `PathOperations.cpp:765-793`)
pub fn concatenate_paths(graph: &Graph, first_path: &Path, second_path: &Path) -> Result<Path> {
    if !check_if_bookended(graph, first_path, second_path) {
        return Err(Error::new(format!(
            "Paths {first_path} and {second_path} are not bookended"
        )));
    }

    let first_path_end_node = first_path.get_node_id_by_index(first_path.num_nodes() - 1);
    let second_path_start_node = second_path.get_node_id_by_index(0);
    let are_ends_on_same_node = first_path_end_node == second_path_start_node;
    let are_positions_adjacent = first_path.end_position() == second_path.start_position();

    let mut merged_node_ids = Vec::with_capacity(first_path.num_nodes() + second_path.num_nodes());
    merged_node_ids.extend_from_slice(first_path.node_ids());
    if are_ends_on_same_node && are_positions_adjacent {
        merged_node_ids.extend_from_slice(&second_path.node_ids()[1..]);
    } else {
        merged_node_ids.extend_from_slice(second_path.node_ids());
    }

    Ok(Path::new(
        graph,
        first_path.start_position(),
        &merged_node_ids,
        second_path.end_position(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{make_deletion_graph, make_str_graph, make_swap_graph};

    // Port of graph-tools tests/PathOperationsTest.cpp: the 13 cases for the ported functions. Left out, since their
    // functions are not ported: ExtendingPathStarts (extendPathStart), the two ExtendingPathsByGivenLength cases
    // (extendPath), the three SplittingSequenceByPath cases, the seven GraphPathOperations cases (adjacency,
    // prefix/suffix overlap, merging, intersection) and GeneratingSubpathForEachNode (generateSubpathForEachNode).

    #[test]
    fn extending_path_ends_typical_path_end_extended() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");

        let path = Path::new(&graph, 0, &[0], 1);
        let path_extensions = extend_path_end(&graph, &path, 6);

        let expected_path_extensions = vec![
            Path::new(&graph, 0, &[0, 1, 1], 2),
            Path::new(&graph, 0, &[0, 1, 2], 2),
            Path::new(&graph, 0, &[0, 2], 4),
        ];
        assert_eq!(expected_path_extensions, path_extensions);
    }

    #[test]
    fn extending_paths_matching_typical_path_extended_within_node() {
        let graph = make_deletion_graph("AAACC", "TTGGG", "TTAAA");

        let path = Path::new(&graph, 2, &[1], 2);
        let query = "TTGGG";

        {
            let mut qpos = 2;
            let extended_path = extend_path_start_matching(&graph, path.clone(), query, &mut qpos);
            assert_eq!(Path::new(&graph, 0, &[1], 2), extended_path);
            assert_eq!(0, qpos);
        }

        {
            let qpos = 2;
            let extended_path = extend_path_end_matching(&graph, path.clone(), query, qpos);
            assert_eq!(Path::new(&graph, 2, &[1], 5), extended_path);
            assert_eq!(2, qpos);
        }

        {
            let mut qpos = 2;
            let extended_path = extend_path_matching(&graph, path.clone(), query, &mut qpos);
            assert_eq!(Path::new(&graph, 0, &[1], 5), extended_path);
            assert_eq!(0, qpos);
        }
    }

    #[test]
    fn extending_paths_matching_typical_path_extended_across_nodes() {
        let graph = make_deletion_graph("AAACC", "TTGGG", "TTAAA");

        let path = Path::new(&graph, 2, &[1], 2);
        let query = "CTTGGGT";

        {
            let mut qpos = 3;
            let extended_path = extend_path_start_matching(&graph, path.clone(), query, &mut qpos);
            assert_eq!(Path::new(&graph, 4, &[0, 1], 2), extended_path);
            assert_eq!(0, qpos);
        }

        {
            let qpos = 3;
            let extended_path = extend_path_end_matching(&graph, path.clone(), query, qpos);
            assert_eq!(Path::new(&graph, 2, &[1, 2], 1), extended_path);
            assert_eq!(3, qpos);
        }

        {
            let mut qpos = 3;
            let extended_path = extend_path_matching(&graph, path.clone(), query, &mut qpos);
            assert_eq!(Path::new(&graph, 4, &[0, 1, 2], 1), extended_path);
            assert_eq!(0, qpos);
        }
    }

    #[test]
    fn extending_paths_matching_typical_path_extended_when_uniq_match() {
        {
            let graph = make_deletion_graph("AAACC", "TTGGG", "TTAAA");
            let path = Path::new(&graph, 4, &[0], 4);

            {
                let mut qpos = 0;
                let extended_path = extend_path_matching(&graph, path.clone(), "CTTGG", &mut qpos);
                assert_eq!(Path::new(&graph, 4, &[0, 1], 4), extended_path);
                assert_eq!(0, qpos);
            }

            {
                let mut qpos = 0;
                let extended_path = extend_path_matching(&graph, path.clone(), "CTTAA", &mut qpos);
                assert_eq!(Path::new(&graph, 4, &[0, 2], 4), extended_path);
                assert_eq!(qpos, 0);
            }
        }

        {
            let graph = make_deletion_graph("AAACC", "ATGCC", "TTAAA");
            let path = Path::new(&graph, 0, &[2], 0);

            {
                let mut qpos = 4;
                let extended_path = extend_path_matching(&graph, path.clone(), "TGCCT", &mut qpos);
                assert_eq!(Path::new(&graph, 1, &[1, 2], 1), extended_path);
                assert_eq!(0, qpos);
            }

            {
                let mut qpos = 4;
                let extended_path = extend_path_matching(&graph, path.clone(), "AACCT", &mut qpos);
                assert_eq!(Path::new(&graph, 1, &[0, 2], 1), extended_path);
                assert_eq!(0, qpos);
            }
        }
    }

    #[test]
    fn extending_paths_matching_typical_path_not_extended_when_non_uniq_match() {
        {
            let graph = make_deletion_graph("AAACC", "TTGGG", "TTAAA");
            let path = Path::new(&graph, 4, &[0], 4);
            let mut qpos = 0;
            let extended_path = extend_path_matching(&graph, path, "CTT", &mut qpos);
            assert_eq!(Path::new(&graph, 4, &[0], 5), extended_path);
            assert_eq!(0, qpos);
        }

        {
            let graph = make_deletion_graph("AAACC", "ATGCC", "TTAAA");
            let path = Path::new(&graph, 0, &[2], 0);
            let mut qpos = 2;
            let extended_path = extend_path_matching(&graph, path, "CCT", &mut qpos);
            assert_eq!(Path::new(&graph, 0, &[2], 1), extended_path);
            assert_eq!(2, qpos);
        }

        {
            let graph = make_swap_graph("AAAG", "AGCC", "A", "GTTT");
            let path = Path::new(&graph, 0, &[0], 2);
            let qpos = 0;
            let extended_path = extend_path_end_matching(&graph, path, "AAAGAG", qpos);
            assert_eq!(Path::new(&graph, 0, &[0], 4), extended_path);
            assert_eq!(0, qpos); // extending to right doesn't move qpos
        }
    }

    #[test]
    fn checking_if_paths_are_bookended_adjacent_paths_with_ends_on_same_node_check_passed() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let first_path = Path::new(&graph, 0, &[0, 1], 1);
        let second_path = Path::new(&graph, 1, &[1, 2], 1);

        assert!(check_if_bookended(&graph, &first_path, &second_path));
    }

    #[test]
    fn checking_if_paths_are_bookended_adjacent_paths_that_end_on_different_nodes_check_passed() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let first_path = Path::new(&graph, 0, &[0], 3);
        let second_path = Path::new(&graph, 0, &[1, 2], 1);

        assert!(check_if_bookended(&graph, &first_path, &second_path));
    }

    #[test]
    fn checking_if_paths_are_bookended_nonadjacent_paths_with_ends_on_same_node_check_failed() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let first_path = Path::new(&graph, 0, &[0, 1], 0);
        let second_path = Path::new(&graph, 1, &[1, 2], 1);

        assert!(!check_if_bookended(&graph, &first_path, &second_path));
    }

    #[test]
    fn checking_if_paths_are_bookended_nonadjacent_paths_that_end_on_neighboring_nodes_check_failed(
    ) {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let first_path = Path::new(&graph, 0, &[0], 2);
        let second_path = Path::new(&graph, 0, &[1, 2], 1);

        assert!(!check_if_bookended(&graph, &first_path, &second_path));
    }

    #[test]
    fn checking_if_paths_are_bookended_nonadjacent_paths_that_end_on_nonneighboring_nodes_check_failed(
    ) {
        let graph = make_swap_graph("TTT", "AT", "CAT", "CCCCC");
        let first_path = Path::new(&graph, 0, &[1], 2);
        let second_path = Path::new(&graph, 0, &[2], 3);

        assert!(!check_if_bookended(&graph, &first_path, &second_path));
    }

    #[test]
    fn merging_bookended_paths_paths_that_are_not_bookended_exception_thrown() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let first_path = Path::new(&graph, 0, &[0], 2);
        let second_path = Path::new(&graph, 0, &[1, 2], 1);

        assert_eq!(
            "Paths (0@0)-(0@2) and (1@0)-(2@1) are not bookended",
            concatenate_paths(&graph, &first_path, &second_path)
                .unwrap_err()
                .message()
        );
    }

    #[test]
    fn merging_bookended_paths_adjacent_paths_with_ends_on_same_node_merged() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let first_path = Path::new(&graph, 0, &[0, 1], 1);
        let second_path = Path::new(&graph, 1, &[1, 2], 1);

        let merged_path = concatenate_paths(&graph, &first_path, &second_path).unwrap();

        assert_eq!(Path::new(&graph, 0, &[0, 1, 2], 1), merged_path);
    }

    #[test]
    fn merging_bookended_paths_adjacent_paths_that_end_on_different_nodes_merged() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let first_path = Path::new(&graph, 0, &[0], 3);
        let second_path = Path::new(&graph, 0, &[1, 2], 1);

        let merged_path = concatenate_paths(&graph, &first_path, &second_path).unwrap();

        assert_eq!(Path::new(&graph, 0, &[0, 1, 2], 1), merged_path);
    }
}
