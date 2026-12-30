//! Graph builders (port of graph-tools `GraphBuilders.hh/.cpp`), and the random number generator and number formats for
//! tests and the parity examples. Compiled only for this crate's tests and with the `test-support` feature; not part of
//! the production API.
//! `makeLooplessStrGraph` is not ported (used only by the C++ GraphBuilders tests).

use crate::graphcore::graph::{Graph, NodeId};

mod rng;

pub use rng::{case_seed, from_hex_bits, hex_bits, power_of_ten, Rng};

/// The graph with the given node sequences, in node id order, and (source, sink) edges
pub fn make_graph(sequences: &[&str], edges: &[(NodeId, NodeId)]) -> Graph {
    let mut graph = Graph::new(sequences.len(), "");
    for (node_id, sequence) in (0..).zip(sequences) {
        graph
            .set_node_seq(node_id, sequence)
            .expect("valid node sequence");
    }
    for &(source_id, sink_id) in edges {
        graph.add_edge(source_id, sink_id).expect("valid edge");
    }
    graph
}

/// Deletion of a sequence from the reference: nodes 0 (left flank), 1 (deletion), 2 (right flank) (port of
/// graph-tools `GraphBuilders.cpp:32-44`)
pub fn make_deletion_graph(left_flank: &str, deletion: &str, right_flank: &str) -> Graph {
    make_graph(
        &[left_flank, deletion, right_flank],
        &[(0, 1), (0, 2), (1, 2)],
    )
}

/// Replacement of a piece of the reference: nodes 0 (left flank), 1 (deletion), 2 (insertion), 3 (right flank) (port
/// of graph-tools `GraphBuilders.cpp:46-61`)
pub fn make_swap_graph(
    left_flank: &str,
    deletion: &str,
    insertion: &str,
    right_flank: &str,
) -> Graph {
    make_graph(
        &[left_flank, deletion, insertion, right_flank],
        &[(0, 1), (0, 2), (1, 3), (2, 3)],
    )
}

/// Two swaps separated by a middle sequence; node ids follow the argument order (port of graph-tools
/// `GraphBuilders.cpp:63-86`)
pub fn make_double_swap_graph(
    left_flank: &str,
    deletion1: &str,
    insertion1: &str,
    middle: &str,
    deletion2: &str,
    insertion2: &str,
    right_flank: &str,
) -> Graph {
    make_graph(
        &[
            left_flank,
            deletion1,
            insertion1,
            middle,
            deletion2,
            insertion2,
            right_flank,
        ],
        &[
            (0, 1),
            (0, 2),
            (1, 3),
            (2, 3),
            (3, 4),
            (3, 5),
            (4, 6),
            (5, 6),
        ],
    )
}

/// STR: nodes 0 (left flank), 1 (repeat unit, with a self-loop), 2 (right flank) (port of graph-tools
/// `GraphBuilders.cpp:112-125`)
pub fn make_str_graph(left_flank: &str, repeat_unit: &str, right_flank: &str) -> Graph {
    make_graph(
        &[left_flank, repeat_unit, right_flank],
        &[(0, 1), (0, 2), (1, 1), (1, 2)],
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    #[test]
    fn builders_create_the_cpp_topologies() {
        let graph = make_double_swap_graph("A", "C", "G", "T", "AA", "CC", "GG");
        assert_eq!(7, graph.num_nodes());
        assert_eq!(8, graph.num_edges());
        assert_eq!("CC", graph.node_seq(5));
        assert_eq!(&BTreeSet::from([4, 5]), graph.successors(3));
        assert_eq!(&BTreeSet::from([4, 5]), graph.predecessors(6));

        let graph = make_str_graph("A", "C", "G");
        assert_eq!(&BTreeSet::from([1, 2]), graph.successors(1));
        assert_eq!(&BTreeSet::from([0, 1]), graph.predecessors(1));
    }
}
