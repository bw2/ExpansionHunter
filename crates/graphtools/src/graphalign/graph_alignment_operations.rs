//! Operations on graph alignments, including the graph-CIGAR text codec (port of graph-tools
//! `GraphAlignmentOperations.hh/.cpp`).

use crate::cxx::substr;
use crate::error::{Error, Result};
use crate::graphalign::graph_alignment::GraphAlignment;
use crate::graphalign::linear_alignment::Alignment;
use crate::graphalign::linear_alignment_operations;
use crate::graphalign::operation::OperationType;
use crate::graphcore::graph::{Graph, NodeId};
use crate::graphcore::path::Path;

/// Checks if the graph alignment is consistent with the query. On paths with more than one node, a node alignment
/// with no query or no reference bases also fails the check (port of graph-tools
/// `GraphAlignmentOperations.cpp:36-69`).
pub fn check_consistency(graph: &Graph, graph_alignment: &GraphAlignment, query: &str) -> bool {
    let mut query_pos = 0u32;
    for (node_index, linear_alignment) in graph_alignment.alignments().iter().enumerate() {
        let query_length = linear_alignment.query_length();
        if query.len() < query_pos.wrapping_add(query_length) as usize {
            return false;
        }
        let query_piece = substr(query, query_pos as usize, query_length as usize);
        query_pos = query_pos.wrapping_add(query_length);

        let node_seq = graph.node_seq(graph_alignment.get_node_id_by_index(node_index));
        if !linear_alignment_operations::check_consistency(linear_alignment, node_seq, query_piece)
        {
            return false;
        }

        let query_or_reference_length_is_zero =
            linear_alignment.reference_length() == 0 || query_length == 0;
        if graph_alignment.path().num_nodes() != 1 && query_or_reference_length_is_zero {
            return false;
        }
    }
    true
}

/// Port of graph-tools `GraphAlignmentOperations.cpp:71-82`
fn starts_with_match(alignment: &Alignment) -> bool {
    alignment
        .operations()
        .iter()
        .find(|operation| operation.op_type() != OperationType::Softclip)
        .is_some_and(|operation| operation.op_type() == OperationType::Match)
}

/// Port of graph-tools `GraphAlignmentOperations.cpp:84-95`
fn ends_with_match(alignment: &Alignment) -> bool {
    alignment
        .operations()
        .iter()
        .rev()
        .find(|operation| operation.op_type() != OperationType::Softclip)
        .is_some_and(|operation| operation.op_type() == OperationType::Match)
}

/// Checks if the alignment starts and ends with a match, disregarding soft clips (port of graph-tools
/// `GraphAlignmentOperations.cpp:97-100`)
pub fn is_local_alignment(graph_alignment: &GraphAlignment) -> bool {
    let alignments = graph_alignment.alignments();
    alignments.first().is_some_and(starts_with_match)
        && alignments.last().is_some_and(ends_with_match)
}

/// Splits a graph CIGAR into node CIGARs, each ending with `]`; trailing text without a `]` is dropped (port of
/// graph-tools `GraphAlignmentOperations.cpp:102-117`)
fn split_graph_cigar(graph_cigar: &str) -> impl Iterator<Item = &str> {
    graph_cigar
        .split_inclusive(']')
        .filter(|node_cigar| node_cigar.ends_with(']'))
}

/// Splits a node CIGAR `<node id>[<linear CIGAR>]` into the node id and the linear CIGAR (the text between `[` and the
/// last character). A string of digits without `[` gives node id `NodeId::MAX` and an empty CIGAR, as the C++
/// out-parameters do (port of graph-tools `GraphAlignmentOperations.cpp:143-162`).
pub fn split_node_cigar(node_cigar: &str) -> Result<(NodeId, &str)> {
    for (index, &symbol) in node_cigar.as_bytes().iter().enumerate() {
        if symbol == b'[' {
            // std::stoull on a string of digits, then a narrowing cast
            let node_id = node_cigar[..index]
                .parse::<u64>()
                .map_err(|_| Error::new("stoull"))? as NodeId;
            let cigar = &node_cigar[index + 1..];
            let cigar = cigar
                .char_indices()
                .next_back()
                .map_or(cigar, |(last, _)| &cigar[..last]);
            return Ok((node_id, cigar));
        }
        if !symbol.is_ascii_digit() {
            return Err(Error::new(format!(
                "{node_cigar} is a malformed node CIGAR"
            )));
        }
    }
    Ok((NodeId::MAX, ""))
}

/// Decodes a graph CIGAR such as `0[4M]1[2M3S]`, whose alignment starts at `first_node_start` on the first node.
/// Operation codes are M (exact match), X, I, D, S and N (port of graph-tools `GraphAlignmentOperations.cpp:119-141`).
///
/// Unlike a C++ release build, the decoded path is always checked to be well formed, and a CIGAR without any node
/// CIGAR is an error (undefined behavior in C++).
pub fn decode_graph_alignment(
    first_node_start: i32,
    graph_cigar: &str,
    graph: &Graph,
) -> Result<GraphAlignment> {
    let mut node_ids = Vec::new();
    let mut alignments: Vec<Alignment> = Vec::new();
    for node_cigar in split_graph_cigar(graph_cigar) {
        let ref_pos = if alignments.is_empty() {
            first_node_start
        } else {
            0
        };
        let (node_id, cigar) = split_node_cigar(node_cigar)?;
        node_ids.push(node_id);
        alignments.push(Alignment::from_cigar(ref_pos as u32, cigar)?);
    }

    let Some(last_alignment) = alignments.last() else {
        return Err(Error::new(format!(
            "{graph_cigar} is a malformed graph CIGAR"
        )));
    };
    let last_node_end = last_alignment
        .reference_start()
        .wrapping_add(last_alignment.reference_length()) as i32;
    let path = Path::try_new(graph, first_node_start, &node_ids, last_node_end)?;
    GraphAlignment::new(graph, path, alignments)
}

/// Converts a linear alignment against the sequence of `path` into a graph alignment: the path is trimmed to the
/// aligned reference bases and the alignment is split at node boundaries (port of graph-tools
/// `GraphAlignmentOperations.cpp:165-199`). As in C++, the end trim is computed with 32-bit wraparound, so an
/// alignment that runs past the path end extends the path.
pub fn project_alignment_onto_graph(
    graph: &Graph,
    mut linear_alignment: Alignment,
    mut path: Path,
) -> Result<GraphAlignment> {
    let end_shrink_length = (path.length(graph) as u32)
        .wrapping_sub(linear_alignment.reference_start())
        .wrapping_sub(linear_alignment.reference_length()) as i32;
    path.shrink_by(
        graph,
        linear_alignment.reference_start() as i32,
        end_shrink_length,
    );
    linear_alignment.set_reference_start(0);

    let mut alignments = Vec::with_capacity(path.num_nodes());
    for node_index in 0..path.num_nodes() {
        let last_position_of_path_on_this_node =
            path.get_node_overlap_length_by_index(graph, node_index);
        let linear_alignment_last_position = linear_alignment
            .reference_start()
            .wrapping_add(linear_alignment.reference_length())
            as usize;

        if linear_alignment_last_position <= last_position_of_path_on_this_node {
            alignments.push(linear_alignment);
            break;
        }
        let mut suffix =
            linear_alignment.split_at_reference_position(last_position_of_path_on_this_node)?;
        alignments.push(linear_alignment);
        suffix.set_reference_start(0);
        linear_alignment = suffix;
    }

    if let Some(first_alignment) = alignments.first_mut() {
        first_alignment.set_reference_start(path.start_position() as u32);
    }
    GraphAlignment::new(graph, path, alignments)
}

/// Splits the query into the pieces aligned to each node (port of graph-tools
/// `GraphAlignmentOperations.cpp:201-214`)
///
/// # Panics
///
/// If a node alignment starts past the end of the query (C++ throws `std::out_of_range`).
pub fn get_query_sequences_for_each_node<'a>(
    graph_alignment: &GraphAlignment,
    query: &'a str,
) -> Vec<&'a str> {
    let mut query_pos = 0u32;
    graph_alignment
        .alignments()
        .iter()
        .map(|linear_alignment| {
            let query_piece = substr(
                query,
                query_pos as usize,
                linear_alignment.query_length() as usize,
            );
            query_pos = query_pos.wrapping_add(linear_alignment.query_length());
            query_piece
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{make_deletion_graph, make_str_graph};

    // Port of graph-tools tests/GraphAlignmentOperationsTest.cpp

    fn aln(reference_start: u32, cigar: &str) -> Alignment {
        Alignment::from_cigar(reference_start, cigar).unwrap()
    }

    fn decode(first_node_start: i32, graph_cigar: &str, graph: &Graph) -> GraphAlignment {
        decode_graph_alignment(first_node_start, graph_cigar, graph).unwrap()
    }

    #[test]
    fn spliting_node_cigar_encoding_typical_cigar_encoding_cigar_and_node_id_extracted() {
        let (node_id, cigar) = split_node_cigar("1[4M5S]").unwrap();
        assert_eq!(1, node_id);
        assert_eq!("4M5S", cigar);
    }

    #[test]
    fn decoding_graph_alignment_singlenode_graph_alignment_decoded() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");
        let alignment = decode(1, "1[2M]", &graph);

        let expected_alignment =
            GraphAlignment::new(&graph, Path::new(&graph, 1, &[1], 3), vec![aln(1, "2M")]).unwrap();
        assert_eq!(expected_alignment, alignment);
    }

    #[test]
    fn decoding_graph_alignment_multinode_graph_alignment_decoded() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");
        let alignment = decode(0, "0[4M]1[2M3S]", &graph);

        let expected_alignment = GraphAlignment::new(
            &graph,
            Path::new(&graph, 0, &[0, 1], 2),
            vec![aln(0, "4M"), aln(0, "2M3S")],
        )
        .unwrap();
        assert_eq!(expected_alignment, alignment);
    }

    #[test]
    fn checking_consistency_of_alignments_consistent_alignment_check_passed() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");
        let alignment = decode(0, "0[4M]1[2M3S]", &graph);

        assert!(check_consistency(&graph, &alignment, "AAAATTCCC"));
    }

    #[test]
    fn checking_consistency_of_alignments_query_is_shorter_than_alignment_check_failed() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");
        let alignment = decode(0, "0[4M]1[2M3S]", &graph);

        assert!(!check_consistency(&graph, &alignment, "AAAATT"));
    }

    #[test]
    fn checking_consistency_of_alignments_graph_alignment_with_inconsistent_linear_alignment_check_failed(
    ) {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");
        let alignment = decode(0, "0[4M]1[2M3S]", &graph);

        assert!(!check_consistency(&graph, &alignment, "AAAAGGCCC"));
    }

    #[test]
    fn checking_consistency_of_alignments_underlying_path_can_be_shortened_check_failed() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");

        let alignment = GraphAlignment::new(
            &graph,
            Path::new(&graph, 4, &[0, 1], 2),
            vec![aln(4, "3S"), aln(0, "2M")],
        )
        .unwrap();
        assert!(!check_consistency(&graph, &alignment, "GGGTT"));
    }

    #[test]
    fn checking_if_alignment_is_local_alignments_that_start_and_end_with_match_check_passed() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");

        assert!(is_local_alignment(&decode(0, "0[4M]1[2M]", &graph)));
        assert!(is_local_alignment(&decode(0, "0[4M]1[2M3S]", &graph)));
        assert!(is_local_alignment(&decode(0, "0[3S4M]1[2M]", &graph)));
    }

    #[test]
    fn checking_if_alignment_is_local_alignments_without_terminal_match_check_failed() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");

        assert!(!is_local_alignment(&decode(0, "0[1D3M]1[2M3S]", &graph)));
        assert!(!is_local_alignment(&decode(1, "0[3M]1[2M1X3S]", &graph)));
        assert!(!is_local_alignment(&decode(0, "0[1X3M]1[2M1I3S]", &graph)));
    }

    #[test]
    fn getting_query_sequences_for_each_node_typical_alignment_sequence_pairs() {
        //  AAA:CGG:CGG:TG
        //    |:   :|||:||
        // TTTA:C--:CGG:TGGTTT

        let graph = make_str_graph("AAA", "CGG", "TG");
        let alignment = decode(2, "0[3S1M]1[1M2D]1[3M]2[2M4S]", &graph);

        let query = "TTTACCGGTGGTTT";
        let query_pieces = get_query_sequences_for_each_node(&alignment, query);

        assert_eq!(vec!["TTTA", "C", "CGG", "TGGTTT"], query_pieces);
    }

    #[test]
    fn projecting_linear_alignment_onto_path_typical_linear_alignment_graph_alignment() {
        //  CATAC
        //   || |
        // GGAT-CGAA
        //  00122
        let linear_alignment = aln(1, "2S2M1D1M3S");

        let graph = make_str_graph("AACA", "W", "ACTTT");
        let path = Path::new(&graph, 2, &[0, 1, 2], 1);

        let graph_alignment = project_alignment_onto_graph(&graph, linear_alignment, path).unwrap();

        let expected_graph_alignment = decode(3, "0[2S1M]1[1M]2[1D1M3S]", &graph);

        assert_eq!(expected_graph_alignment, graph_alignment);
    }

    // Not in the C++ suite: graph-CIGAR codec round trips and decoding errors

    #[test]
    fn graph_cigar_round_trips_with_every_operation_code() {
        let graph = make_str_graph("AAAA", "CGG", "TTTTT");
        for cigar in [
            "0[1S2M1X]1[1I1M2D]1[3N]2[2M1S]",
            "1[3M]",
            "0[2S3M]1[3M]1[3M]2[5M]",
        ] {
            let start = if cigar.starts_with('0') { 1 } else { 0 };
            assert_eq!(cigar, decode(start, cigar, &graph).generate_cigar());
        }
    }

    #[test]
    fn decoding_follows_cpp_parsing_rules() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");
        // Text after the last ']' is ignored
        assert_eq!(
            decode(0, "0[4M]1[2M]", &graph),
            decode(0, "0[4M]1[2M]2[", &graph)
        );
        assert_eq!(
            "x1[2M] is a malformed node CIGAR",
            decode_graph_alignment(0, "0[4M]x1[2M]", &graph)
                .unwrap_err()
                .message()
        );
        assert_eq!(
            "stoull",
            decode_graph_alignment(0, "[4M]", &graph)
                .unwrap_err()
                .message()
        );
        assert_eq!(
            "2] is a malformed node CIGAR",
            split_node_cigar("2]").unwrap_err().message()
        );
        assert_eq!((NodeId::MAX, ""), split_node_cigar("12").unwrap());
        assert_eq!(
            " is a malformed graph CIGAR",
            decode_graph_alignment(0, "", &graph).unwrap_err().message()
        );
        assert_eq!(
            "4M[ is malformed CIGAR string",
            decode_graph_alignment(0, "0[4M[]", &graph)
                .unwrap_err()
                .message()
        );
        // A path that does not exist in the graph
        assert!(decode_graph_alignment(0, "0[4M]5[2M]", &graph).is_err());
        assert!(decode_graph_alignment(5, "0[4M]", &graph).is_err());
        // Node alignments that do not fit their nodes
        assert!(decode_graph_alignment(1, "0[4M]1[2M]", &graph).is_err());
    }
}
