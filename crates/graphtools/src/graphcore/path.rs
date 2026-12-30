//! Paths through a sequence graph (port of graph-tools `Path.hh/.cpp`).

use std::cmp::Ordering;
use std::fmt;
use std::fmt::Write as _;

use smallvec::SmallVec;

use crate::cxx::substr;
use crate::error::{Error, Result};
use crate::graphcore::graph::{Graph, NodeId};

/// A path in a sequence graph: a sequence of nodes plus 0-based start and end positions on the first and last node,
/// forming a half-open interval (port of graph-tools `Path.hh:37-124`).
///
/// The path holds no graph pointer; methods that need the graph take it. Mutating methods re-check validity like
/// C++ does, but only with `debug_assertions` (the C++ compiles the checks out under `NDEBUG`), and panic with the
/// C++ message if the path became malformed.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Path {
    start_position: i32,
    end_position: i32,
    nodes: SmallVec<[NodeId; 8]>,
}

impl Path {
    /// Creates a path; validity is checked only with `debug_assertions` (port of graph-tools `Path.cpp:145-159`).
    ///
    /// # Panics
    ///
    /// With `debug_assertions`, if the path is malformed.
    pub fn new(graph: &Graph, start_position: i32, nodes: &[NodeId], end_position: i32) -> Self {
        let path = Self {
            start_position,
            end_position,
            nodes: SmallVec::from_slice(nodes),
        };
        path.debug_assert_validity(graph, || format!("Unable to create path {}", path.encode()));
        path
    }

    /// Creates a path, always checking that it is well formed, with the C++ constructor's error message (port of
    /// graph-tools `Path.cpp:145-159` with the checks of a non-`NDEBUG` build)
    pub fn try_new(
        graph: &Graph,
        start_position: i32,
        nodes: &[NodeId],
        end_position: i32,
    ) -> Result<Self> {
        let path = Self {
            start_position,
            end_position,
            nodes: SmallVec::from_slice(nodes),
        };
        path.validate(graph).map_err(|error| {
            Error::new(format!("Unable to create path {}: {error}", path.encode()))
        })?;
        Ok(path)
    }

    /// Creates a path without checking it, even with `debug_assertions`: the C++ constructor in a release (`NDEBUG`)
    /// build, whose checks are compiled out (port of graph-tools `Path.cpp:145-159` and `Path.cpp:36-47`).
    ///
    /// For REViewer only (`reviewer/GenotypePaths.cpp:189-197`, `reviewer/Projection.cpp:291-293`): it builds the
    /// haplotype paths of a genotype, and a 0-unit allele of an unskippable repeat gives a path that skips the repeat
    /// node without an edge. The release-built C++ draws such a path; [`Path::new`] would panic on it with
    /// `debug_assertions`. Every other caller uses the checked constructors.
    pub fn new_unchecked(start_position: i32, nodes: &[NodeId], end_position: i32) -> Self {
        Self {
            start_position,
            end_position,
            nodes: SmallVec::from_slice(nodes),
        }
    }

    /// Port of graph-tools `Path.cpp:36-105` (`assertValidity` and the checks it calls). Unlike C++, a node id that is
    /// not in the graph is reported as an error rather than being caught by a debug-only assertion.
    fn validate(&self, graph: &Graph) -> Result<()> {
        let node_length = |node_id: NodeId| -> Result<usize> {
            if node_id as usize >= graph.num_nodes() {
                return Err(Error::new(format!("Node with id {node_id} does not exist")));
            }
            Ok(graph.node_seq(node_id).len())
        };
        let is_node_position_valid = |node_id: NodeId, position: i32| -> Result<bool> {
            Ok(position >= 0 && position as usize <= node_length(node_id)?)
        };

        let (Some(&first_node_id), Some(&last_node_id)) = (self.nodes.first(), self.nodes.last())
        else {
            return Err(Error::new("Path is empty"));
        };
        if !is_node_position_valid(first_node_id, self.start_position)? {
            return Err(Error::new("Position of first node is invalid"));
        }
        if !is_node_position_valid(last_node_id, self.end_position)? {
            return Err(Error::new("Position of last node is invalid"));
        }
        if self.nodes.len() == 1 && self.start_position > self.end_position {
            return Err(Error::new("Positions are not ordered"));
        }
        for pair in self.nodes.windows(2) {
            node_length(pair[0])?;
            node_length(pair[1])?;
            if !graph.has_edge(pair[0], pair[1]) {
                return Err(Error::new("Path is not connected"));
            }
        }
        Ok(())
    }

    fn debug_assert_validity(&self, graph: &Graph, context: impl FnOnce() -> String) {
        if cfg!(debug_assertions) {
            if let Err(error) = self.validate(graph) {
                panic!("{}: {error}", context());
            }
        }
    }

    /// Port of graph-tools `Path.cpp:107-114`; unlike most index checks this one is not compiled out in C++
    fn assert_that_index_is_valid(&self, node_index: usize) {
        if node_index >= self.nodes.len() {
            panic!(
                "Node index {node_index}is out of bounds for path {}",
                self.encode()
            );
        }
    }

    /// Ids of nodes overlapped by the path
    ///
    /// Port of graph-tools `Path.hh:53`
    pub fn node_ids(&self) -> &[NodeId] {
        &self.nodes
    }

    /// Port of graph-tools `Path.hh:54`
    pub fn num_nodes(&self) -> usize {
        self.nodes.len()
    }

    /// Port of graph-tools `Path.hh:63`
    pub fn start_position(&self) -> i32 {
        self.start_position
    }

    /// Port of graph-tools `Path.hh:64`
    pub fn end_position(&self) -> i32 {
        self.end_position
    }

    /// Port of graph-tools `Path.hh:107`
    pub fn first_node_id(&self) -> NodeId {
        self.nodes[0]
    }

    /// Port of graph-tools `Path.hh:108`
    pub fn last_node_id(&self) -> NodeId {
        self.nodes[self.nodes.len() - 1]
    }

    /// Port of graph-tools `Path.hh:66`
    pub fn get_node_id_by_index(&self, node_index: usize) -> NodeId {
        self.nodes[node_index]
    }

    /// Encodes the path as `(first@start)-(middle)-...-(last@end)` (port of graph-tools `Path.cpp:116-143`)
    pub fn encode(&self) -> String {
        let mut path_encoding = String::new();
        let last_index = self.nodes.len().wrapping_sub(1);
        for (node_index, node_id) in self.nodes.iter().enumerate() {
            if node_index == 0 {
                let _ = write!(path_encoding, "({node_id}@{})", self.start_position);
            }
            if node_index == last_index {
                let _ = write!(path_encoding, "-({node_id}@{})", self.end_position);
            }
            if node_index != 0 && node_index != last_index {
                let _ = write!(path_encoding, "-({node_id})");
            }
        }
        path_encoding
    }

    /// Port of graph-tools `Path.cpp:161-164`
    pub fn check_overlap_with_node(&self, node_id: NodeId) -> bool {
        self.nodes.contains(&node_id)
    }

    /// Start of the path on the node with the given index (port of graph-tools `Path.cpp:166-176`)
    ///
    /// # Panics
    ///
    /// If the index is out of bounds.
    pub fn get_start_position_on_node_by_index(&self, node_index: usize) -> i32 {
        self.assert_that_index_is_valid(node_index);
        if node_index == 0 {
            self.start_position
        } else {
            0
        }
    }

    /// End of the path on the node with the given index (port of graph-tools `Path.cpp:178-188`)
    ///
    /// # Panics
    ///
    /// If the index is out of bounds.
    pub fn get_end_position_on_node_by_index(&self, graph: &Graph, node_index: usize) -> i32 {
        self.assert_that_index_is_valid(node_index);
        if node_index == self.nodes.len() - 1 {
            self.end_position
        } else {
            graph.node_seq(self.nodes[node_index]).len() as i32
        }
    }

    /// Length of the piece of the node that the path overlaps (port of graph-tools `Path.cpp:190-213`)
    ///
    /// # Panics
    ///
    /// If the index is out of bounds.
    pub fn get_node_overlap_length_by_index(&self, graph: &Graph, node_index: usize) -> usize {
        // The arithmetic wraps like the C++ int32/size_t conversions; it only matters for malformed paths
        self.get_end_position_on_node_by_index(graph, node_index)
            .wrapping_sub(self.get_start_position_on_node_by_index(node_index)) as usize
    }

    /// Distance from the path start to the given position. Each node's end is taken as its last base (or, on the last
    /// node, the path end position) and is included in the search (port of graph-tools `Path.cpp:215-241`).
    pub fn get_distance_from_path_start(
        &self,
        graph: &Graph,
        node: NodeId,
        offset: i32,
    ) -> Result<i32> {
        let mut distance: i32 = 0;
        let node_count = self.nodes.len();
        for (node_index, &node_id) in self.nodes.iter().enumerate() {
            let node_start = if node_index == 0 {
                self.start_position
            } else {
                0
            };
            let node_end = if node_index + 1 == node_count {
                self.end_position
            } else {
                graph.node_seq(node_id).len() as i32 - 1
            };

            if node_id == node && offset >= node_start && offset <= node_end {
                return Ok(distance + offset - node_start);
            }
            distance += node_end - node_start + 1;
        }
        Err(Error::new(format!(
            "{node}@{offset} is not on path {}",
            self.encode()
        )))
    }

    /// Total length of the path (port of graph-tools `Path.cpp:243-253`)
    pub fn length(&self, graph: &Graph) -> usize {
        (0..self.nodes.len()).fold(0usize, |path_length, node_index| {
            path_length.wrapping_add(self.get_node_overlap_length_by_index(graph, node_index))
        })
    }

    /// Piece of the node sequence that the path overlaps (port of graph-tools `Path.cpp:255-273`)
    pub fn get_node_seq<'g>(&self, graph: &'g Graph, node_index: usize) -> &'g str {
        let sequence = graph.node_seq(self.nodes[node_index]);
        if node_index == 0 {
            let node_overlap_length = self.get_node_overlap_length_by_index(graph, node_index);
            substr(sequence, self.start_position as usize, node_overlap_length)
        } else if node_index + 1 == self.nodes.len() {
            let node_overlap_length = self.get_node_overlap_length_by_index(graph, node_index);
            substr(sequence, 0, node_overlap_length)
        } else {
            sequence
        }
    }

    /// Sequence of the entire path (port of graph-tools `Path.cpp:275-294`)
    pub fn seq(&self, graph: &Graph) -> String {
        (0..self.nodes.len())
            .map(|node_index| self.get_node_seq(graph, node_index))
            .collect()
    }

    /// Moves the start position by `shift_len`; the path gets longer if it is positive (port of graph-tools
    /// `Path.cpp:298-310`)
    pub fn shift_start_along_node(&mut self, graph: &Graph, shift_len: i32) {
        self.start_position = self.start_position.wrapping_sub(shift_len);
        self.debug_assert_validity(graph, || {
            format!("Unable to shift start of {} by {shift_len}", self.encode())
        });
    }

    /// Moves the end position by `shift_len`; the path gets longer if it is positive (port of graph-tools
    /// `Path.cpp:312-324`)
    pub fn shift_end_along_node(&mut self, graph: &Graph, shift_len: i32) {
        self.end_position = self.end_position.wrapping_add(shift_len);
        self.debug_assert_validity(graph, || {
            format!("Unable to shift end of {} by {shift_len}", self.encode())
        });
    }

    /// Moves the path start to the end of `node_id`, which must precede the current start node (port of graph-tools
    /// `Path.cpp:326-340`)
    pub fn extend_start_to_node(&mut self, graph: &Graph, node_id: NodeId) {
        self.nodes.insert(0, node_id);
        self.start_position = graph.node_seq(node_id).len() as i32;
        self.debug_assert_validity(graph, || {
            format!("Unable to extend {} to node {node_id}", self.encode())
        });
    }

    /// Moves the path end to the start of `node_id`, which must succeed the current end node (port of graph-tools
    /// `Path.cpp:389-402`)
    pub fn extend_end_to_node(&mut self, graph: &Graph, node_id: NodeId) {
        self.nodes.push(node_id);
        self.end_position = 0;
        self.debug_assert_validity(graph, || {
            format!("Unable to extend {} right to node {node_id}", self.encode())
        });
    }

    /// Moves the path end to the end of the previous node (`removeEndNode`, `Path.cpp:420-435`), checking the path
    /// (with `debug_assertions`) when `check` is set
    ///
    /// # Panics
    ///
    /// If the path has a single node (undefined behavior in C++).
    fn remove_end_node_impl(&mut self, graph: &Graph, check: bool) {
        self.nodes.pop();
        let new_last_node_id = *self
            .nodes
            .last()
            .expect("cannot remove the only node of a path");
        self.end_position = graph.node_seq(new_last_node_id).len() as i32;
        if check {
            self.debug_assert_validity(graph, || {
                format!("Unable to remove end node of {}", self.encode())
            });
        }
    }

    /// Shortens the start of the path by `shrink_len`, dropping nodes as needed (port of graph-tools
    /// `Path.cpp:437-453`)
    pub fn shrink_start_by(&mut self, graph: &Graph, shrink_len: i32) {
        self.shrink_start_by_impl(graph, shrink_len, true);
    }

    /// [`Path::shrink_start_by`] without checking the path, even with `debug_assertions`, as in a C++ release build;
    /// for the paths of [`Path::new_unchecked`]
    pub fn shrink_start_by_unchecked(&mut self, graph: &Graph, shrink_len: i32) {
        self.shrink_start_by_impl(graph, shrink_len, false);
    }

    /// `Path.cpp:437-453` with the steps of `shiftStartAlongNode`, `removeZeroLengthStart` and `removeStartNode`, each
    /// checking the path (with `debug_assertions`) when `check` is set
    fn shrink_start_by_impl(&mut self, graph: &Graph, shrink_len: i32, check: bool) {
        let mut shrink_len = shrink_len;
        loop {
            let node_len_left = self.get_node_overlap_length_by_index(graph, 0) as i32;
            if shrink_len <= node_len_left {
                self.start_position = self.start_position.wrapping_add(shrink_len);
                if check {
                    self.debug_assert_validity(graph, || {
                        format!(
                            "Unable to shift start of {} by {}",
                            self.encode(),
                            shrink_len.wrapping_neg()
                        )
                    });
                }
                if self.nodes.len() > 1 && self.get_node_overlap_length_by_index(graph, 0) == 0 {
                    self.remove_start_node_impl(graph, check);
                }
                return;
            }
            self.remove_start_node_impl(graph, check);
            shrink_len = shrink_len.wrapping_sub(node_len_left);
        }
    }

    fn remove_start_node_impl(&mut self, graph: &Graph, check: bool) {
        self.nodes.remove(0);
        self.start_position = 0;
        if check {
            self.debug_assert_validity(graph, || {
                format!("Unable to remove start node of {}", self.encode())
            });
        }
    }

    /// Shortens the end of the path by `shrink_len`, dropping nodes as needed (port of graph-tools
    /// `Path.cpp:455-471`)
    pub fn shrink_end_by(&mut self, graph: &Graph, shrink_len: i32) {
        self.shrink_end_by_impl(graph, shrink_len, true);
    }

    /// [`Path::shrink_end_by`] without checking the path, even with `debug_assertions`, as in a C++ release build; for
    /// the paths of [`Path::new_unchecked`]
    pub fn shrink_end_by_unchecked(&mut self, graph: &Graph, shrink_len: i32) {
        self.shrink_end_by_impl(graph, shrink_len, false);
    }

    /// `Path.cpp:455-471` with the steps of `shiftEndAlongNode`, `removeZeroLengthEnd` and `removeEndNode`, each
    /// checking the path (with `debug_assertions`) when `check` is set
    fn shrink_end_by_impl(&mut self, graph: &Graph, shrink_len: i32, check: bool) {
        let mut shrink_len = shrink_len;
        loop {
            let node_len_left = self.end_position;
            if shrink_len <= node_len_left {
                self.end_position = self.end_position.wrapping_sub(shrink_len);
                if check {
                    self.debug_assert_validity(graph, || {
                        format!(
                            "Unable to shift end of {} by {}",
                            self.encode(),
                            shrink_len.wrapping_neg()
                        )
                    });
                }
                if self.nodes.len() > 1
                    && self.get_node_overlap_length_by_index(graph, self.nodes.len() - 1) == 0
                {
                    self.remove_end_node_impl(graph, check);
                }
                return;
            }
            self.remove_end_node_impl(graph, check);
            shrink_len = shrink_len.wrapping_sub(node_len_left);
        }
    }

    /// Shortens the path by the given lengths from each end (port of graph-tools `Path.cpp:473-477`)
    pub fn shrink_by(&mut self, graph: &Graph, start_shrink_len: i32, end_shrink_len: i32) {
        self.shrink_start_by(graph, start_shrink_len);
        self.shrink_end_by(graph, end_shrink_len);
    }
}

/// The path read backwards, as a path in the [`ReverseGraph`](crate::ReverseGraph): its last node is the path's first
/// node, and moving its end moves the path's start (port of the parts of graph-tools `Path.hh:128-166` that
/// `PinnedDagAligner` uses)
pub struct ReversePath<'p> {
    path: &'p mut Path,
}

impl<'p> ReversePath<'p> {
    /// Port of graph-tools `Path.hh:133-136`
    pub fn new(path: &'p mut Path) -> Self {
        Self { path }
    }

    /// Port of graph-tools `Path.hh:141`
    pub fn last_node_id(&self) -> NodeId {
        self.path.first_node_id()
    }

    /// Port of graph-tools `Path.hh:148-151`
    pub fn end_position(&self, graph: &Graph) -> i32 {
        ConstReversePath::new(self.path).end_position(graph)
    }

    /// Port of graph-tools `Path.hh:160`
    pub fn shift_end_along_node(&mut self, graph: &Graph, shift_len: i32) {
        self.path.shift_start_along_node(graph, shift_len);
    }

    /// Port of graph-tools `Path.hh:161`
    pub fn extend_end_to_node(&mut self, graph: &Graph, node_id: NodeId) {
        self.path.extend_start_to_node(graph, node_id);
    }
}

/// Read-only [`ReversePath`] (port of the parts of graph-tools `Path.hh:166-192` that `PinnedDagAligner` uses)
pub struct ConstReversePath<'p> {
    path: &'p Path,
}

impl<'p> ConstReversePath<'p> {
    /// Port of graph-tools `Path.hh:171-174`
    pub fn new(path: &'p Path) -> Self {
        Self { path }
    }

    /// Port of graph-tools `Path.hh:186-189`
    pub fn end_position(&self, graph: &Graph) -> i32 {
        (graph.node_seq(self.path.first_node_id()).len() as i32)
            .wrapping_sub(self.path.start_position())
    }
}

/// Orders by start position, then node ids (lexicographically), then end position (port of graph-tools
/// `Path.cpp:485-498`)
impl Ord for Path {
    fn cmp(&self, other: &Self) -> Ordering {
        self.start_position
            .cmp(&other.start_position)
            .then_with(|| self.nodes.as_slice().cmp(other.nodes.as_slice()))
            .then_with(|| self.end_position.cmp(&other.end_position))
    }
}

impl PartialOrd for Path {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Port of graph-tools `Path.cpp:296`
impl fmt::Display for Path {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.encode())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{make_deletion_graph, make_graph, make_str_graph, make_swap_graph};
    use crate::test_util::assert_panics;

    // Port of graph-tools tests/PathTest.cpp. The C++ file has 32 TEST macros; the five malformed-path cases sit inside
    // `#ifdef _DEBUG`, which the C++ build never defines, so they do not run there. They are ported here and run with
    // debug_assertions, where path validity is checked. Not ported: RemovingZeroLengthStarts and
    // RemovingZeroLengthEnds, whose functions are steps of `shrink_start_by` and `shrink_end_by` here.

    #[test]
    fn unchecked_path_skipping_a_node_can_be_created_and_shrunk() {
        // The path of a 0-unit allele of an unskippable repeat: no edge from the left flank to the right flank
        let graph = make_graph(&["TTT", "AT", "CCCCC"], &[(0, 1), (1, 1), (1, 2)]);
        let mut path = Path::new_unchecked(0, &[0, 2], 5);
        assert!(Path::try_new(&graph, 0, &[0, 2], 5).is_err());
        path.shrink_start_by_unchecked(&graph, 3);
        assert_eq!("(2@0)-(2@5)", path.encode());
        path.shrink_end_by_unchecked(&graph, 2);
        assert_eq!("(2@0)-(2@3)", path.encode());

        let mut path = Path::new_unchecked(1, &[0, 2], 5);
        path.shrink_end_by_unchecked(&graph, 5);
        assert_eq!("(0@1)-(0@3)", path.encode());
    }

    #[test]
    fn creating_path_well_formed_path_no_exception_thrown() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        Path::new(&graph, 1, &[0, 1, 1, 2], 0);
        assert!(Path::try_new(&graph, 1, &[0, 1, 1, 2], 0).is_ok());
    }

    #[test]
    fn creating_path_zero_length_path_spanning_an_edge_no_exception_thrown() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        Path::new(&graph, 3, &[0, 1, 1, 2], 0);
        assert!(Path::try_new(&graph, 3, &[0, 1, 1, 2], 0).is_ok());
    }

    #[test]
    fn creating_path_path_with_unordered_nodes_exception_thrown() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        assert!(Path::try_new(&graph, 1, &[2, 1], 1).is_err());
        if cfg!(debug_assertions) {
            assert_panics(|| Path::new(&graph, 1, &[2, 1], 1));
        }
    }

    #[test]
    fn creating_path_path_starting_outside_of_nodesequence_exception_thrown() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        assert!(Path::try_new(&graph, 4, &[0, 1, 2], 1).is_err());
        if cfg!(debug_assertions) {
            assert_panics(|| Path::new(&graph, 4, &[0, 1, 2], 1));
        }
    }

    #[test]
    fn creating_path_path_ending_outside_of_nodesequence_exception_thrown() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        assert!(Path::try_new(&graph, 3, &[0, 1, 2], 10).is_err());
        if cfg!(debug_assertions) {
            assert_panics(|| Path::new(&graph, 3, &[0, 1, 2], 10));
        }
    }

    #[test]
    fn creating_path_path_with_end_before_start_exception_thrown() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        assert!(Path::try_new(&graph, 3, &[0], 1).is_err());
        if cfg!(debug_assertions) {
            assert_panics(|| Path::new(&graph, 3, &[0], 1));
        }
    }

    #[test]
    fn creating_path_disconnected_path_exception_thrown() {
        let graph = make_swap_graph("TTT", "AT", "GG", "CCCCC");
        assert!(Path::try_new(&graph, 0, &[0, 3], 0).is_err());
        if cfg!(debug_assertions) {
            assert_panics(|| Path::new(&graph, 0, &[0, 3], 0));
        }
    }

    #[test]
    fn traversing_path_typical_path_node_ids_traversed() {
        let graph = make_deletion_graph("AAAACC", "TTTGG", "ATTT");
        let path = Path::new(&graph, 3, &[1, 2], 1);
        assert_eq!(path.node_ids(), &[1, 2]);
    }

    #[test]
    fn getting_pathsequence_typical_path_on_deletion_graph_sequence_returned() {
        let graph = make_deletion_graph("AAAACC", "TTTGG", "ATTT");

        assert_eq!("", Path::new(&graph, 3, &[0], 3).seq(&graph));
        assert_eq!("G", Path::new(&graph, 3, &[1], 4).seq(&graph));
        assert_eq!("ACCTTTGGA", Path::new(&graph, 3, &[0, 1, 2], 1).seq(&graph));
    }

    #[test]
    fn getting_pathsequence_typical_path_on_str_graph_sequence_returned() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let path = Path::new(&graph, 1, &[0, 1, 1, 2], 0);
        assert_eq!("TTATAT", path.seq(&graph));
    }

    #[test]
    fn checking_if_path_overlaps_node_typical_path_overlap_checked() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let path = Path::new(&graph, 1, &[1, 1, 2], 0);
        assert!(path.check_overlap_with_node(1));
        assert!(path.check_overlap_with_node(2));
        assert!(!path.check_overlap_with_node(0));
    }

    #[test]
    fn getting_path_bounds_on_node_by_index_typical_path_bounds_computed() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");

        {
            let path = Path::new(&graph, 1, &[0], 2);
            assert_eq!(1, path.get_start_position_on_node_by_index(0));
            assert_eq!(2, path.get_end_position_on_node_by_index(&graph, 0));
        }

        {
            let path = Path::new(&graph, 1, &[1, 1, 2], 3);
            assert_eq!(1, path.get_start_position_on_node_by_index(0));
            assert_eq!(2, path.get_end_position_on_node_by_index(&graph, 0));

            assert_eq!(0, path.get_start_position_on_node_by_index(1));
            assert_eq!(2, path.get_end_position_on_node_by_index(&graph, 1));

            assert_eq!(0, path.get_start_position_on_node_by_index(2));
            assert_eq!(3, path.get_end_position_on_node_by_index(&graph, 2));

            // C++ passes -1
            assert_panics(|| path.get_start_position_on_node_by_index(usize::MAX));
            assert_panics(|| path.get_end_position_on_node_by_index(&graph, usize::MAX));

            assert_panics(|| path.get_start_position_on_node_by_index(3));
            assert_panics(|| path.get_end_position_on_node_by_index(&graph, 3));
        }
    }

    #[test]
    fn getting_length_of_path_over_each_node_typical_path_on_str_graph_length_returned() {
        {
            let graph = make_str_graph("TTT", "AT", "CCCCC");
            let path = Path::new(&graph, 2, &[0, 1, 1], 0);

            assert_eq!(1, path.get_node_overlap_length_by_index(&graph, 0));
            assert_eq!(2, path.get_node_overlap_length_by_index(&graph, 1));
            assert_eq!(0, path.get_node_overlap_length_by_index(&graph, 2));
        }

        {
            let graph = make_str_graph("TTT", "AT", "CCCCC");
            let path = Path::new(&graph, 3, &[0, 1, 1, 2], 5);

            assert_eq!(0, path.get_node_overlap_length_by_index(&graph, 0));
            assert_eq!(2, path.get_node_overlap_length_by_index(&graph, 1));
            assert_eq!(2, path.get_node_overlap_length_by_index(&graph, 2));
            assert_eq!(5, path.get_node_overlap_length_by_index(&graph, 3));
        }
    }

    #[test]
    fn getting_length_of_path_over_each_node_index_out_of_bounds_exception_raised() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let path = Path::new(&graph, 2, &[0, 1, 1], 0);

        assert_panics(|| path.get_node_overlap_length_by_index(&graph, usize::MAX)); // C++ passes -1
        assert_panics(|| path.get_node_overlap_length_by_index(&graph, 3));
    }

    #[test]
    fn getting_path_length_typical_path_on_str_graph_length_returned() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");

        assert_eq!(0, Path::new(&graph, 2, &[0], 2).length(&graph));
        assert_eq!(1, Path::new(&graph, 0, &[1], 1).length(&graph));
        assert_eq!(3, Path::new(&graph, 2, &[0, 1, 1], 0).length(&graph));
        assert_eq!(2, Path::new(&graph, 3, &[0, 1, 1], 0).length(&graph));
    }

    #[test]
    fn getting_pathsequence_on_node_typical_path_on_str_graph_sequence_returned() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");

        {
            let path = Path::new(&graph, 1, &[0, 1, 1, 2], 0);
            assert_eq!("TT", path.get_node_seq(&graph, 0));
            assert_eq!("AT", path.get_node_seq(&graph, 1));
            assert_eq!("AT", path.get_node_seq(&graph, 2));
            assert_eq!("", path.get_node_seq(&graph, 3));
        }

        {
            let path = Path::new(&graph, 1, &[1, 1], 1);
            assert_eq!("T", path.get_node_seq(&graph, 0));
            assert_eq!("A", path.get_node_seq(&graph, 1));
        }
    }

    #[test]
    fn encoding_paths_typical_path_encoded_as_string() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");

        assert_eq!("(0@0)-(0@1)", Path::new(&graph, 0, &[0], 1).encode());
        assert_eq!(
            "(0@1)-(1)-(1)-(2@0)",
            Path::new(&graph, 1, &[0, 1, 1, 2], 0).encode()
        );
    }

    #[test]
    fn move_path_along_node_typical_path_start_position_moved() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let shorter_path = Path::new(&graph, 3, &[0, 1], 1);
        let longer_path = Path::new(&graph, 0, &[0, 1], 1);

        {
            let mut path = shorter_path.clone();
            path.shift_start_along_node(&graph, 3);
            assert_eq!(longer_path, path);
        }

        {
            let mut path = longer_path.clone();
            path.shift_start_along_node(&graph, -3);
            assert_eq!(shorter_path, path);
        }
    }

    #[test]
    fn move_path_along_node_typical_path_end_position_moved() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let shorter_path = Path::new(&graph, 1, &[0, 1, 1], 0);
        let longer_path = Path::new(&graph, 1, &[0, 1, 1], 1);

        {
            let mut path = shorter_path.clone();
            path.shift_end_along_node(&graph, 1);
            assert_eq!(longer_path, path);
        }

        {
            let mut path = longer_path.clone();
            path.shift_end_along_node(&graph, -1);
            assert_eq!(shorter_path, path);
        }
    }

    // Fails in C++ release builds (NDEBUG), where the validity checks are compiled out
    #[cfg(debug_assertions)]
    #[test]
    fn move_path_along_node_extension_past_node_boundaries_exception_raised() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        let path = Path::new(&graph, 2, &[0, 1], 1);

        assert_panics(|| path.clone().shift_start_along_node(&graph, 3));
        assert_panics(|| path.clone().shift_start_along_node(&graph, -2));
        assert_panics(|| path.clone().shift_end_along_node(&graph, 2));
        assert_panics(|| path.clone().shift_end_along_node(&graph, -2));
    }

    #[test]
    fn extending_path_to_node_typical_path_in_swap_graph_start_position_moved() {
        let graph = make_swap_graph("TTT", "AT", "GG", "CCCCC");
        let mut path = Path::new(&graph, 1, &[1, 3], 2);
        path.extend_start_to_node(&graph, 0);
        assert_eq!(Path::new(&graph, 3, &[0, 1, 3], 2), path);
    }

    #[test]
    fn extending_path_to_node_typical_path_in_swap_graph_end_position_moved() {
        let graph = make_swap_graph("TTT", "AT", "GG", "CCCCC");
        let mut path = Path::new(&graph, 1, &[0, 2], 1);
        path.extend_end_to_node(&graph, 3);
        assert_eq!(Path::new(&graph, 1, &[0, 2, 3], 0), path);
    }

    // Fails in C++ release builds (NDEBUG), where the validity checks are compiled out
    #[cfg(debug_assertions)]
    #[test]
    fn extending_path_to_node_extending_path_to_nonadjacent_node_exception_thrown() {
        let graph = make_swap_graph("TTT", "AT", "GG", "CCCCC");

        {
            let mut path = Path::new(&graph, 1, &[2, 3], 1);
            assert_panics(|| path.extend_start_to_node(&graph, 1));
        }

        {
            let mut path = Path::new(&graph, 1, &[0], 2);
            assert_panics(|| path.extend_end_to_node(&graph, 3));
        }
    }

    #[test]
    fn shrinking_start_of_path_typical_path_in_str_graph_start_shrank() {
        let graph = make_str_graph("ATAT", "C", "CCTT");

        {
            let mut path = Path::new(&graph, 2, &[0, 1, 2], 2);
            path.shrink_start_by(&graph, 2);
            assert_eq!(Path::new(&graph, 0, &[1, 2], 2), path);
        }

        {
            let mut path = Path::new(&graph, 2, &[0, 1], 1);
            path.shrink_start_by(&graph, 3);
            assert_eq!(Path::new(&graph, 1, &[1], 1), path);
        }

        {
            let mut path = Path::new(&graph, 4, &[0, 1], 1);
            path.shrink_start_by(&graph, 1);
            assert_eq!(Path::new(&graph, 1, &[1], 1), path);
        }

        {
            let mut path = Path::new(&graph, 4, &[0, 1], 1);
            path.shrink_start_by(&graph, 0);
            assert_eq!(Path::new(&graph, 0, &[1], 1), path);
        }
    }

    #[test]
    fn shrinking_end_of_path_typical_path_in_str_graph_end_shrank() {
        let graph = make_str_graph("ATAT", "C", "CCTT");

        {
            let mut path = Path::new(&graph, 2, &[0, 1, 2], 2);
            path.shrink_end_by(&graph, 3);
            assert_eq!(Path::new(&graph, 2, &[0], 4), path);
        }

        {
            let mut path = Path::new(&graph, 0, &[1, 2], 2);
            path.shrink_end_by(&graph, 3);
            assert_eq!(Path::new(&graph, 0, &[1], 0), path);
        }

        {
            let mut path = Path::new(&graph, 0, &[1, 2], 0);
            path.shrink_end_by(&graph, 1);
            assert_eq!(Path::new(&graph, 0, &[1], 0), path);
        }

        {
            let mut path = Path::new(&graph, 0, &[1, 2], 0);
            path.shrink_end_by(&graph, 0);
            assert_eq!(Path::new(&graph, 0, &[1], 1), path);
        }
    }

    #[test]
    fn shrinking_path_ends_path_with_loop_path_shrank() {
        let graph = make_str_graph("ATA", "CG", "TATTTTTTTTT");

        let mut path = Path::new(&graph, 1, &[0, 1, 1, 1, 2], 3);
        path.shrink_end_by(&graph, 5);

        assert_eq!(Path::new(&graph, 1, &[0, 1, 1], 2), path);
    }

    #[test]
    fn shrinking_paths_by_given_length_typical_path_in_str_graph_path_shrank() {
        let graph = make_str_graph("TTT", "AC", "CCC");

        let mut path = Path::new(&graph, 1, &[0, 1, 1, 2], 2);
        let start_shrink_len = 5;
        let end_shrink_len = 3;
        path.shrink_by(&graph, start_shrink_len, end_shrink_len);

        assert_eq!(Path::new(&graph, 1, &[1], 1), path);
    }

    #[test]
    fn computing_path_distance_distance_from_start_distance_returned() {
        let graph = make_deletion_graph("TTT", "AC", "CCC");

        let path = Path::new(&graph, 1, &[0, 1, 2], 2);
        assert_eq!(Ok(0), path.get_distance_from_path_start(&graph, 0, 1));
        assert_eq!(Ok(4), path.get_distance_from_path_start(&graph, 2, 0));
        assert_eq!(Ok(3), path.get_distance_from_path_start(&graph, 1, 1));
    }

    #[test]
    fn computing_path_distance_distance_from_start_exception_when_node_not_in_path() {
        let graph = make_deletion_graph("TTT", "AC", "CCCC");

        let path = Path::new(&graph, 1, &[0, 2], 2);

        assert!(path.get_distance_from_path_start(&graph, 0, 0).is_err());
        assert!(path.get_distance_from_path_start(&graph, 1, 0).is_err());
        assert!(path.get_distance_from_path_start(&graph, 2, 3).is_err());
    }

    #[test]
    fn comparing_paths_typical_paths_compared() {
        let graph = make_str_graph("TTT", "AC", "CCC");

        {
            let path_a = Path::new(&graph, 1, &[0, 1, 2], 1);
            let path_b = Path::new(&graph, 1, &[0, 1, 2], 2);
            assert!(path_a < path_b);
            assert!(path_b >= path_a);
            assert!(path_a != path_b);
        }

        {
            let path_a = Path::new(&graph, 0, &[0, 1, 1], 1);
            let path_b = Path::new(&graph, 0, &[0, 1, 2], 1);
            assert!(path_a < path_b);
            assert!(path_b >= path_a);
            assert!(path_a != path_b);
        }
    }

    // Not in the C++ suite: error messages and node-id checks of the always-on validation

    #[test]
    fn try_new_reports_the_cpp_error_message() {
        let graph = make_str_graph("TTT", "AT", "CCCCC");
        assert_eq!(
            "Unable to create path (0@4)-(1)-(2@1): Position of first node is invalid",
            Path::try_new(&graph, 4, &[0, 1, 2], 1)
                .unwrap_err()
                .message()
        );
        assert_eq!(
            "Unable to create path (0@0)-(7@0): Node with id 7 does not exist",
            Path::try_new(&graph, 0, &[0, 7], 0).unwrap_err().message()
        );
        assert_eq!(
            "Unable to create path (0@0)-(9)-(2@0): Node with id 9 does not exist",
            Path::try_new(&graph, 0, &[0, 9, 2], 0)
                .unwrap_err()
                .message()
        );
        assert_eq!(
            "Unable to create path : Path is empty",
            Path::try_new(&graph, 0, &[], 0).unwrap_err().message()
        );
        assert_eq!(
            "2@0 is not on path (0@1)-(1@1)",
            Path::new(&graph, 1, &[0, 1], 1)
                .get_distance_from_path_start(&graph, 2, 0)
                .unwrap_err()
                .message()
        );
    }
}
