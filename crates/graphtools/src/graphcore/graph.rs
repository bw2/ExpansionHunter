//! Sequence graph and its reverse view (port of graph-tools `Graph.hh/.cpp`). Node names (never set by
//! ExpansionHunter), edge labels and `Node::sequence_expansion` (never read by ExpansionHunter) are not ported.

use std::collections::BTreeSet;

use crate::error::{Error, Result};
use crate::graphutils::sequence_operations::{check_reference_sequence_expandable, reverse_string};

pub type NodeId = u32;

#[derive(Debug, Clone, Default)]
struct Node {
    sequence: String,
}

/// Sequence graph that can hold degenerate nucleotide sequences. Edges go from lower to higher (or equal) node ids,
/// so node ids are in topological order and self-loops are the only cycles. Successor and predecessor sets are
/// ordered, and that order drives path enumeration (port of graph-tools `Graph.hh:57-128`).
#[derive(Debug, Clone, Default)]
pub struct Graph {
    graph_id: String,
    nodes: Vec<Node>,
    successors: Vec<BTreeSet<NodeId>>,
    predecessors: Vec<BTreeSet<NodeId>>,
    num_edges: usize,
}

impl Graph {
    /// Creates a graph with `num_nodes` nodes that have empty sequences and no edges (port of graph-tools
    /// `Graph.hh:60-64`, `Graph.cpp:37-42`)
    pub fn new(num_nodes: usize, graph_id: impl Into<String>) -> Self {
        Self {
            graph_id: graph_id.into(),
            nodes: vec![Node::default(); num_nodes],
            successors: vec![BTreeSet::new(); num_nodes],
            predecessors: vec![BTreeSet::new(); num_nodes],
            num_edges: 0,
        }
    }

    /// Port of graph-tools `Graph.hh:91 (the public `graphId` member)`
    pub fn graph_id(&self) -> &str {
        &self.graph_id
    }

    /// Port of graph-tools `Graph.hh:68`
    pub fn num_nodes(&self) -> usize {
        self.nodes.len()
    }

    /// Port of graph-tools `Graph.hh:69`
    pub fn num_edges(&self) -> usize {
        self.num_edges
    }

    /// The C++ check is compiled out under `NDEBUG`; here it runs with `debug_assertions` (port of graph-tools
    /// `Graph.hh:99-109`)
    fn debug_assert_node_exists(&self, node_id: NodeId) {
        if cfg!(debug_assertions) && node_id as usize >= self.nodes.len() {
            panic!("Node with id {node_id} does not exist");
        }
    }

    fn check_node_exists(&self, node_id: NodeId) -> Result<()> {
        if node_id as usize >= self.nodes.len() {
            return Err(Error::new(format!("Node with id {node_id} does not exist")));
        }
        Ok(())
    }

    /// Port of graph-tools `Graph.cpp:65-69`
    pub fn node_seq(&self, node_id: NodeId) -> &str {
        self.debug_assert_node_exists(node_id);
        &self.nodes[node_id as usize].sequence
    }

    /// Sets the node sequence, which must not be empty (port of graph-tools `Graph.cpp:46-52, 77-83`). The C++ then
    /// expands its degenerate symbols into `Node::sequence_expansion` (not ported, never read); that expansion fails
    /// when a degenerate symbol shares the sequence with a symbol that is not a reference symbol, such as a lowercase
    /// base. This fails the same way, after setting the sequence as the C++ does.
    pub fn set_node_seq(&mut self, node_id: NodeId, sequence: &str) -> Result<()> {
        self.check_node_exists(node_id)?;
        if sequence.is_empty() {
            return Err(Error::new(format!("Invalid node sequence {sequence}")));
        }
        self.nodes[node_id as usize].sequence = sequence.to_string();
        check_reference_sequence_expandable(sequence)
    }

    /// Adds an edge; fails if either node does not exist, the edge exists already, or the source id is greater than
    /// the sink id (port of graph-tools `Graph.cpp:85-106`)
    pub fn add_edge(&mut self, source_id: NodeId, sink_id: NodeId) -> Result<()> {
        self.check_node_exists(source_id)?;
        self.check_node_exists(sink_id)?;

        let edge_encoding = format!("({source_id} ,{sink_id})");
        if self.has_edge(source_id, sink_id) {
            return Err(Error::new(format!(
                "Graph already contains edge {edge_encoding}"
            )));
        }
        if source_id > sink_id {
            return Err(Error::new(format!(
                "Edge {edge_encoding} breaks topological order"
            )));
        }

        self.successors[source_id as usize].insert(sink_id);
        self.predecessors[sink_id as usize].insert(source_id);
        self.num_edges += 1;
        Ok(())
    }

    /// Port of graph-tools `Graph.cpp:108-114`
    pub fn has_edge(&self, source_id: NodeId, sink_id: NodeId) -> bool {
        self.debug_assert_node_exists(source_id);
        self.debug_assert_node_exists(sink_id);
        self.successors[source_id as usize].contains(&sink_id)
    }

    /// Port of graph-tools `Graph.cpp:160-164`
    pub fn successors(&self, node_id: NodeId) -> &BTreeSet<NodeId> {
        self.debug_assert_node_exists(node_id);
        &self.successors[node_id as usize]
    }

    /// Port of graph-tools `Graph.cpp:166-170`
    pub fn predecessors(&self, node_id: NodeId) -> &BTreeSet<NodeId> {
        self.debug_assert_node_exists(node_id);
        &self.predecessors[node_id as usize]
    }
}

/// What the DAG aligner reads from a graph, so that it runs unchanged over a [`Graph`] and its [`ReverseGraph`] (the
/// C++ makes `PinnedDagAligner`'s graph functions templates over the two classes, `PinnedDagAligner.hh:338-806`)
pub trait GraphView {
    fn num_nodes(&self) -> usize;
    fn node_seq(&self, node_id: NodeId) -> &str;
    fn successors(&self, node_id: NodeId) -> &BTreeSet<NodeId>;
    fn predecessors(&self, node_id: NodeId) -> &BTreeSet<NodeId>;
}

impl GraphView for Graph {
    fn num_nodes(&self) -> usize {
        Graph::num_nodes(self)
    }

    fn node_seq(&self, node_id: NodeId) -> &str {
        Graph::node_seq(self, node_id)
    }

    fn successors(&self, node_id: NodeId) -> &BTreeSet<NodeId> {
        Graph::successors(self, node_id)
    }

    fn predecessors(&self, node_id: NodeId) -> &BTreeSet<NodeId> {
        Graph::predecessors(self, node_id)
    }
}

impl GraphView for ReverseGraph<'_> {
    fn num_nodes(&self) -> usize {
        ReverseGraph::num_nodes(self)
    }

    fn node_seq(&self, node_id: NodeId) -> &str {
        ReverseGraph::node_seq(self, node_id)
    }

    fn successors(&self, node_id: NodeId) -> &BTreeSet<NodeId> {
        ReverseGraph::successors(self, node_id)
    }

    fn predecessors(&self, node_id: NodeId) -> &BTreeSet<NodeId> {
        ReverseGraph::predecessors(self, node_id)
    }
}

/// The graph with every edge reversed: node sequences read backwards, and successors and predecessors swap. The
/// reversed sequences are computed once, so `node_seq` returns a slice instead of a copy (port of graph-tools
/// `Graph.hh:130-163`).
#[derive(Debug, Clone)]
pub struct ReverseGraph<'a> {
    graph: &'a Graph,
    reversed_sequences: Vec<String>,
}

impl<'a> ReverseGraph<'a> {
    /// Port of graph-tools `Graph.hh:135-138`
    pub fn new(graph: &'a Graph) -> Self {
        let reversed_sequences = graph
            .nodes
            .iter()
            .map(|node| reverse_string(&node.sequence))
            .collect();
        Self {
            graph,
            reversed_sequences,
        }
    }

    /// The forward graph (the C++ paths reach it through their graph pointer)
    pub fn graph(&self) -> &'a Graph {
        self.graph
    }

    /// Port of graph-tools `Graph.hh:140`
    pub fn num_nodes(&self) -> usize {
        self.graph.num_nodes()
    }

    /// Port of graph-tools `Graph.hh:143-148`
    pub fn node_seq(&self, node_id: NodeId) -> &str {
        self.graph.debug_assert_node_exists(node_id);
        &self.reversed_sequences[node_id as usize]
    }

    /// Port of graph-tools `Graph.hh:160`
    pub fn successors(&self, node_id: NodeId) -> &BTreeSet<NodeId> {
        self.graph.predecessors(node_id)
    }

    /// Port of graph-tools `Graph.hh:161`
    pub fn predecessors(&self, node_id: NodeId) -> &BTreeSet<NodeId> {
        self.graph.successors(node_id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::make_str_graph;
    use crate::test_util::assert_panics;

    // Port of graph-tools tests/GraphTest.cpp. Not ported (dropped features): the two NodeNameManipulation cases
    // (GraphTest.cpp:37-53), DegenerateSequence_SequenceExpansionObtained (GraphTest.cpp:62-68) and the two
    // EdgeLabelManipulation cases (GraphTest.cpp:122-139).

    #[test]
    fn graph_construction_typical_node_count_graph_constructed() {
        let graph = Graph::new(3, "");
        assert_eq!(3, graph.num_nodes());
    }

    #[test]
    fn node_sequence_manipulation_typical_sequence_sequence_set() {
        let mut graph = Graph::new(3, "");
        graph.set_node_seq(1, "ATT").unwrap();
        assert_eq!("ATT", graph.node_seq(1));
    }

    #[test]
    fn node_sequence_manipulation_nonexisting_node_exception_raised() {
        // C++ release builds (NDEBUG) do not check, and crash on this test
        let mut graph = Graph::new(3, "");
        assert!(graph.set_node_seq(4, "ATT").is_err());
        assert_panics(|| graph.node_seq(4).to_string());
    }

    #[test]
    fn node_sequence_with_degenerate_and_lowercase_bases_is_set_and_reported() {
        // Not in the C++ suite: Graph::setNodeSeq stores the sequence, then its IUPAC expansion throws
        let mut graph = Graph::new(1, "");
        let error = graph.set_node_seq(0, "ACNgT").unwrap_err();
        assert_eq!("Symbol g is not a valid reference symbol", error.message());
        assert_eq!("ACNgT", graph.node_seq(0));
        graph.set_node_seq(0, "acgt").unwrap();
        graph.set_node_seq(0, "ACNRTX").unwrap();
    }

    #[test]
    fn node_sequence_manipulation_empty_sequence_exception_raised() {
        let mut graph = Graph::new(3, "");
        assert!(graph.set_node_seq(1, "").is_err());
    }

    #[test]
    fn adding_edges_typical_edge_edge_added() {
        let mut graph = Graph::new(3, "");
        graph.add_edge(0, 1).unwrap();
        graph.add_edge(0, 0).unwrap();
        assert!(graph.has_edge(0, 1));
        assert!(graph.has_edge(0, 0));
    }

    #[test]
    fn adding_edges_edge_breaking_topological_order_exception_raised() {
        let mut graph = Graph::new(3, "");
        assert!(graph.add_edge(2, 1).is_err());
    }

    #[test]
    fn adding_edges_edges_between_nonexisting_nodes_exception_raised() {
        let mut graph = Graph::new(4, "");
        assert!(graph.add_edge(NodeId::MAX, 2).is_err()); // C++ passes -1
        assert!(graph.add_edge(1, 4).is_err());
        assert!(graph.add_edge(4, 5).is_err());
    }

    #[test]
    fn adding_edges_edges_that_already_exist_exception_raised() {
        let mut graph = Graph::new(4, "");
        graph.add_edge(1, 2).unwrap();
        assert!(graph.add_edge(1, 2).is_err());
    }

    #[test]
    fn checking_if_edges_exist_edges_between_nonexisting_nodes_exception_raised() {
        let graph = Graph::new(4, "");
        assert_panics(|| graph.has_edge(NodeId::MAX, 2)); // C++ passes -1
        if cfg!(debug_assertions) {
            // A missing sink node is only detected by the debug check, as in C++
            assert_panics(|| graph.has_edge(1, 4));
        }
        assert_panics(|| graph.has_edge(4, 5));
    }

    #[test]
    fn getting_node_neighbors_typical_node_successors_found() {
        let mut graph = Graph::new(4, "");
        graph.add_edge(0, 1).unwrap();
        graph.add_edge(0, 2).unwrap();
        graph.add_edge(0, 3).unwrap();
        graph.add_edge(2, 3).unwrap();

        let expected_successors = BTreeSet::from([1, 2, 3]);
        assert_eq!(&expected_successors, graph.successors(0));
        assert!(graph.successors(1).is_empty());
    }

    #[test]
    fn getting_node_neighbors_loop_at_node_successors_found() {
        let mut graph = Graph::new(4, "");
        graph.add_edge(0, 0).unwrap();
        graph.add_edge(0, 1).unwrap();

        let expected_predecessors = BTreeSet::from([0, 1]);
        assert_eq!(&expected_predecessors, graph.successors(0));
    }

    #[test]
    fn getting_node_neighbors_typical_node_predecessors_found() {
        let mut graph = Graph::new(4, "");
        graph.add_edge(0, 1).unwrap();
        graph.add_edge(0, 2).unwrap();
        graph.add_edge(0, 3).unwrap();
        graph.add_edge(2, 3).unwrap();

        let expected_predecessors = BTreeSet::from([0, 2]);
        assert_eq!(&expected_predecessors, graph.predecessors(3));
    }

    #[test]
    fn getting_node_neighbors_neighbors_of_nonexisting_node_exception_raised() {
        let graph = Graph::new(4, "");
        assert_panics(|| graph.successors(4).len());
        assert_panics(|| graph.predecessors(NodeId::MAX).len()); // C++ passes -1
    }

    // Not in the C++ suite: edge count and the reverse view

    #[test]
    fn edges_are_counted() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        assert_eq!(4, graph.num_edges());
    }

    #[test]
    fn reverse_graph_reverses_sequences_and_edges() {
        let graph = make_str_graph("TTG", "AT", "CCCA");
        let reverse_graph = ReverseGraph::new(&graph);
        assert_eq!(3, reverse_graph.num_nodes());
        assert_eq!("GTT", reverse_graph.node_seq(0));
        assert_eq!("TA", reverse_graph.node_seq(1));
        assert_eq!("ACCC", reverse_graph.node_seq(2));
        assert_eq!(&BTreeSet::from([0, 1]), reverse_graph.successors(2));
        assert_eq!(&BTreeSet::from([1, 2]), reverse_graph.predecessors(0));
    }
}
