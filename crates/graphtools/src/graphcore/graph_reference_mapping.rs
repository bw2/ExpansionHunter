//! Mapping of graph nodes to reference intervals (port of graph-tools `GraphReferenceMapping.hh/.cpp`).

use std::collections::BTreeMap;
use std::fmt;

use crate::error::{Error, Result};
use crate::graphcore::graph::{Graph, NodeId};
use crate::graphcore::path::Path;

/// A start or end coordinate: only digits, at most `i32::MAX`. `None` for anything else, such as a sign, spaces or commas,
/// which C++ (`std::stoi`) accepts or reads only the digits before.
pub fn parse_coordinate(text: &str) -> Option<i32> {
    // i32's own parsing accepts a leading '+'
    text.bytes()
        .all(|byte| byte.is_ascii_digit())
        .then(|| text.parse().ok())?
}

/// An interval on a reference sequence: 0-based, start included and end excluded. Ordered by contig name, then
/// start, then end (port of graph-tools `GraphReferenceMapping.hh:38-69`).
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ReferenceInterval {
    contig: String,
    start: i32,
    end: i32,
}

impl ReferenceInterval {
    /// Fails unless `0 <= start <= end` (port of graph-tools `GraphReferenceMapping.cpp:35-44`)
    pub fn new(contig: impl Into<String>, start: i32, end: i32) -> Result<Self> {
        if start < 0 || start > end {
            return Err(Error::new("Invalid Interval"));
        }
        Ok(Self {
            contig: contig.into(),
            start,
            end,
        })
    }

    /// A 0-length interval at `pos`, representing the position right before base `pos` (port of graph-tools
    /// `GraphReferenceMapping.cpp:45-48`)
    pub fn make_position(contig: impl Into<String>, pos: i32) -> Result<Self> {
        Self::new(contig, pos, pos)
    }

    /// Parses `<contig>:<start>-<end>` (0-based, half-open); commas in the coordinates are ignored (port of graph-tools
    /// `GraphReferenceMapping.cpp:50-68`, which also accepts what [`parse_coordinate`] rejects).
    pub fn parse_region(region_string: &str) -> Result<Self> {
        let invalid_region = || Error::new(format!("Invalid region string: {region_string}"));
        let (contig, range) = region_string.split_once(':').ok_or_else(invalid_region)?;
        let range = range.replace(',', "");
        let (start, end) = range.split_once('-').ok_or_else(invalid_region)?;
        let start = parse_coordinate(start).ok_or_else(invalid_region)?;
        let end = parse_coordinate(end).ok_or_else(invalid_region)?;
        Self::new(contig, start, end)
    }

    /// Reference sequence (chromosome) name
    ///
    /// Port of graph-tools `GraphReferenceMapping.hh:63-64`
    pub fn contig(&self) -> &str {
        &self.contig
    }

    /// Port of graph-tools `GraphReferenceMapping.hh:65-66`
    pub fn start(&self) -> i32 {
        self.start
    }

    /// Port of graph-tools `GraphReferenceMapping.hh:67-68`
    pub fn end(&self) -> i32 {
        self.end
    }

    /// Number of bases covered (port of graph-tools `GraphReferenceMapping.cpp:85`)
    pub fn length(&self) -> i32 {
        self.end - self.start
    }
}

/// Port of graph-tools `GraphReferenceMapping.cpp:79-83`
impl fmt::Display for ReferenceInterval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}-{}", self.contig, self.start, self.end)
    }
}

/// Maps a node to a reference interval of the same length (port of graph-tools `GraphReferenceMapping.hh:75-94`)
#[derive(Debug, Clone)]
struct NodeReferenceMapping {
    node_length: i32,
    reference: ReferenceInterval,
}

impl NodeReferenceMapping {
    /// Port of graph-tools `GraphReferenceMapping.cpp:87-95`
    fn new(graph: &Graph, node: NodeId, reference: ReferenceInterval) -> Result<Self> {
        let node_length = graph.node_seq(node).len() as i32;
        if node_length != reference.length() {
            // the C++ appends the node name, which ExpansionHunter never sets
            return Err(Error::new(
                "Length of node sequence does not match reference map length ",
            ));
        }
        Ok(Self {
            node_length,
            reference,
        })
    }

    /// Port of graph-tools `GraphReferenceMapping.cpp:97-104`
    fn map(&self, offset: i32) -> Result<ReferenceInterval> {
        if offset >= self.node_length {
            return Err(Error::new("Cannot map position outside node"));
        }
        ReferenceInterval::make_position(
            self.reference.contig.as_str(),
            self.reference.start.wrapping_add(offset),
        )
    }
}

/// Mapping of (a subset of) the nodes of a graph to the reference, at most one interval per node (port of graph-tools
/// `GraphReferenceMapping.hh:100-127`). Methods take the graph the mapping was built for.
#[derive(Debug, Clone, Default)]
pub struct GraphReferenceMapping {
    mappings: BTreeMap<NodeId, NodeReferenceMapping>,
}

impl GraphReferenceMapping {
    /// Port of graph-tools `GraphReferenceMapping.cpp:106-109`
    pub fn new() -> Self {
        Self::default()
    }

    /// Maps a node to a reference interval of the same length as the node sequence. As with
    /// `std::unordered_map::insert`, a second mapping for the same node is ignored (port of graph-tools
    /// `GraphReferenceMapping.cpp:111-115`).
    pub fn add_mapping(
        &mut self,
        graph: &Graph,
        node: NodeId,
        reference: ReferenceInterval,
    ) -> Result<()> {
        let node_mapping = NodeReferenceMapping::new(graph, node, reference)?;
        self.mappings.entry(node).or_insert(node_mapping);
        Ok(())
    }

    /// Maps a position within a node (which must be less than the node length) to a 0-length reference interval;
    /// `None` if the node is not mapped (port of graph-tools `GraphReferenceMapping.cpp:117-129`)
    pub fn map(
        &self,
        graph: &Graph,
        node: NodeId,
        offset: i32,
    ) -> Result<Option<ReferenceInterval>> {
        if node as usize >= graph.num_nodes() {
            return Err(Error::new(format!("Invalid node {node}")));
        }
        self.mappings
            .get(&node)
            .map(|mapping| mapping.map(offset))
            .transpose()
    }

    /// Maps the start of the path on its first mapped node. Fails if that start is at the end of the node, which
    /// happens when the path starts at the end of a mapped first node (port of graph-tools
    /// `GraphReferenceMapping.cpp:131-142`).
    pub fn map_path(&self, graph: &Graph, path: &Path) -> Result<Option<ReferenceInterval>> {
        for node_index in 0..path.num_nodes() {
            let mapped = self.map(
                graph,
                path.get_node_id_by_index(node_index),
                path.get_start_position_on_node_by_index(node_index),
            )?;
            if mapped.is_some() {
                return Ok(mapped);
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::make_swap_graph;

    // Port of graph-tools tests/GraphReferenceMappingTest.cpp (fixture GraphMapping)

    fn make_fixture() -> (Graph, GraphReferenceMapping) {
        let graph = make_swap_graph("AAAA", "C", "T", "GGGG");
        let mut mapping = GraphReferenceMapping::new();
        mapping
            .add_mapping(&graph, 0, ReferenceInterval::new("chr1", 10, 14).unwrap())
            .unwrap();
        mapping
            .add_mapping(&graph, 2, ReferenceInterval::new("chr1", 15, 16).unwrap())
            .unwrap();
        mapping
            .add_mapping(&graph, 3, ReferenceInterval::new("chr1", 16, 20).unwrap())
            .unwrap();
        (graph, mapping)
    }

    fn position(contig: &str, pos: i32) -> Option<ReferenceInterval> {
        Some(ReferenceInterval::make_position(contig, pos).unwrap())
    }

    #[test]
    fn graph_mapping_map_node_position_success() {
        let (graph, mapping) = make_fixture();
        assert_eq!(position("chr1", 10), mapping.map(&graph, 0, 0).unwrap());
        assert_eq!(position("chr1", 13), mapping.map(&graph, 0, 3).unwrap());
        assert_eq!(position("chr1", 15), mapping.map(&graph, 2, 0).unwrap());
    }

    #[test]
    fn graph_mapping_unmapped_node_return_empty() {
        let (graph, mapping) = make_fixture();
        assert_eq!(None, mapping.map(&graph, 1, 0).unwrap());
    }

    #[test]
    fn graph_mapping_map_invalid_pos_throws() {
        let (graph, mapping) = make_fixture();
        assert!(mapping.map(&graph, 2, 1).is_err()); // Outside Node
        assert!(mapping.map(&graph, 5, 0).is_err()); // Invalid node
    }

    #[test]
    fn graph_mapping_map_path_starting_node() {
        let (graph, mapping) = make_fixture();
        let map = mapping
            .map_path(&graph, &Path::new(&graph, 1, &[0, 1, 3], 4))
            .unwrap();
        assert_eq!(position("chr1", 11), map);
    }

    #[test]
    fn graph_mapping_map_path_extending_node() {
        let (graph, mapping) = make_fixture();
        let map = mapping
            .map_path(&graph, &Path::new(&graph, 0, &[1, 3], 4))
            .unwrap();
        assert_eq!(position("chr1", 16), map);
    }

    #[test]
    fn graph_mapping_unmapped_path_return_empty() {
        let (graph, mapping) = make_fixture();
        let map = mapping
            .map_path(&graph, &Path::new(&graph, 0, &[1], 1))
            .unwrap();
        assert_eq!(None, map);
    }

    // Not in the C++ suite: region parsing, interval checks, mapping errors and ordering

    #[test]
    fn parsing_regions() {
        let interval = ReferenceInterval::parse_region("chr1:1,000-2,000").unwrap();
        assert_eq!(
            ("chr1", 1000, 2000),
            (interval.contig(), interval.start(), interval.end())
        );
        assert_eq!("chr1:1000-2000", interval.to_string());
        assert_eq!(1000, interval.length());
        assert_eq!(
            "Invalid region string: chr1",
            ReferenceInterval::parse_region("chr1")
                .unwrap_err()
                .message()
        );
        assert!(ReferenceInterval::parse_region("chr1:2:3-4").is_err());
        assert!(ReferenceInterval::parse_region("chr1:-5-10").is_err());
        assert!(ReferenceInterval::parse_region("chr1:5").is_err());
        for invalid in [
            "chr1:a-10",
            "chr1:-10",
            "chr1:5x-10",
            "chr1: 5-10",
            "chr1:5-+10",
            "chr1:5-10 ",
            "chr1:5-2147483648",
            "chr1:0-4294967297",
        ] {
            assert_eq!(
                format!("Invalid region string: {invalid}"),
                ReferenceInterval::parse_region(invalid)
                    .unwrap_err()
                    .message()
            );
        }
        assert!(ReferenceInterval::parse_region("chr1:5-2147483647").is_ok());
        assert_eq!(
            "Invalid Interval",
            ReferenceInterval::parse_region("chr1:10-5")
                .unwrap_err()
                .message()
        );
    }

    #[test]
    fn invalid_intervals_and_mappings_are_rejected() {
        assert!(ReferenceInterval::new("chr1", -1, -1).is_err());
        assert!(ReferenceInterval::make_position("chr1", -1).is_err());
        let (graph, mut mapping) = make_fixture();
        assert!(mapping
            .add_mapping(&graph, 1, ReferenceInterval::new("chr1", 14, 16).unwrap())
            .is_err());
        // A second mapping for a node is ignored
        mapping
            .add_mapping(&graph, 0, ReferenceInterval::new("chr2", 0, 4).unwrap())
            .unwrap();
        assert_eq!(position("chr1", 10), mapping.map(&graph, 0, 0).unwrap());
        // A path that starts at the end of a mapped node cannot be mapped
        assert!(mapping
            .map_path(&graph, &Path::new(&graph, 4, &[0, 1, 3], 4))
            .is_err());
    }

    #[test]
    fn intervals_are_ordered_by_contig_start_and_end() {
        let interval = |contig, start, end| ReferenceInterval::new(contig, start, end).unwrap();
        assert!(interval("chr1", 5, 6) < interval("chr2", 0, 1));
        assert!(interval("chr1", 4, 9) < interval("chr1", 5, 6));
        assert!(interval("chr1", 5, 6) < interval("chr1", 5, 7));
    }
}
