//! Alignments of sequences to graphs (port of graph-tools `GraphAlignment.hh/.cpp`).

use std::fmt;
use std::ops::Index;

use crate::error::{Error, Result};
use crate::graphalign::linear_alignment::Alignment;
use crate::graphalign::linear_alignment_operations::merge_alignments;
use crate::graphalign::operation::{Operation, OperationType};
use crate::graphcore::graph::{Graph, NodeId};
use crate::graphcore::path::Path;

/// An alignment of a sequence to a graph: a path plus one linear alignment per node of the path (port of graph-tools
/// `GraphAlignment.hh:43-92`). Construction and shrinking always check that the alignments match the path, as the
/// C++ does unconditionally.
///
/// Ordered by path, then the node alignments lexicographically (port of graph-tools `GraphAlignment.cpp:121-129`):
/// the derived ordering compares the fields in declaration order.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct GraphAlignment {
    path: Path,
    alignments: Vec<Alignment>,
}

impl GraphAlignment {
    /// Fails unless each node alignment starts and ends where the path does on that node (port of graph-tools
    /// `GraphAlignment.hh:49-54`)
    pub fn new(graph: &Graph, path: Path, alignments: Vec<Alignment>) -> Result<Self> {
        let graph_alignment = Self { path, alignments };
        graph_alignment.check_validity(graph)?;
        Ok(graph_alignment)
    }

    /// Port of graph-tools `GraphAlignment.cpp:36-56`. The C++ reads past the end of the alignments when there are
    /// fewer of them than path nodes, and later operations do so when there are more; here any count mismatch is an
    /// error.
    fn check_validity(&self, graph: &Graph) -> Result<()> {
        let is_node_alignment_wrong = |node_index: usize| {
            let Some(node_alignment) = self.alignments.get(node_index) else {
                return true;
            };
            let is_start_wrong = self.path.get_start_position_on_node_by_index(node_index)
                != node_alignment.reference_start() as i32;
            let node_alignment_end = node_alignment
                .reference_length()
                .wrapping_add(node_alignment.reference_start())
                as i32;
            let is_end_wrong = self
                .path
                .get_end_position_on_node_by_index(graph, node_index)
                != node_alignment_end;
            is_start_wrong || is_end_wrong
        };

        if self.alignments.len() != self.path.num_nodes()
            || (0..self.path.num_nodes()).any(is_node_alignment_wrong)
        {
            return Err(Error::new(format!(
                "Path {} is not compatible with graph alignment {self}",
                self.path.encode()
            )));
        }
        Ok(())
    }

    /// Port of graph-tools `GraphAlignment.hh:59`
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Port of graph-tools `GraphAlignment.hh:78`
    pub fn alignments(&self) -> &[Alignment] {
        &self.alignments
    }

    /// Port of graph-tools `GraphAlignment.cpp:58-66`
    pub fn query_length(&self) -> u32 {
        self.alignments.iter().fold(0u32, |query_span, alignment| {
            query_span.wrapping_add(alignment.query_length())
        })
    }

    /// Port of graph-tools `GraphAlignment.cpp:68-76`
    pub fn reference_length(&self) -> u32 {
        self.alignments
            .iter()
            .fold(0u32, |reference_span, alignment| {
                reference_span.wrapping_add(alignment.reference_length())
            })
    }

    /// Port of graph-tools `GraphAlignment.cpp:78-86`
    pub fn num_matches(&self) -> u32 {
        self.alignments.iter().fold(0u32, |num_matches, alignment| {
            num_matches.wrapping_add(alignment.num_matched() as u32)
        })
    }

    /// Port of graph-tools `GraphAlignment.cpp:88-91`
    pub fn overlaps_node(&self, node_id: NodeId) -> bool {
        self.path.check_overlap_with_node(node_id)
    }

    /// Port of graph-tools `GraphAlignment.hh:61`
    pub fn get_node_id_by_index(&self, node_index: usize) -> NodeId {
        self.path.get_node_id_by_index(node_index)
    }

    /// Encodes the alignment as a graph CIGAR, `<node id>[<linear CIGAR>]` for each node (port of graph-tools
    /// `GraphAlignment.cpp:108-119`)
    pub fn generate_cigar(&self) -> String {
        self.path
            .node_ids()
            .iter()
            .zip(&self.alignments)
            .map(|(node_id, alignment)| format!("{node_id}[{}]", alignment.generate_cigar()))
            .collect()
    }

    /// Removes `reference_length` reference bases from the start of the alignment, soft-clipping the query bases
    /// they covered (port of graph-tools `GraphAlignment.cpp:131-168`). Fails if `reference_length` is not less than
    /// the alignment's reference length.
    pub fn shrink_start(&mut self, graph: &Graph, reference_length: i32) -> Result<()> {
        self.shrink_start_impl(graph, reference_length, true)
    }

    /// [`GraphAlignment::shrink_start`] that shrinks the path with [`Path::shrink_start_by_unchecked`], as in a C++
    /// release build, for an alignment to a path of [`Path::new_unchecked`]; the alignment is still checked against
    /// its path, as C++ does in every build
    pub fn shrink_start_unchecked(&mut self, graph: &Graph, reference_length: i32) -> Result<()> {
        self.shrink_start_impl(graph, reference_length, false)
    }

    fn shrink_start_impl(
        &mut self,
        graph: &Graph,
        reference_length: i32,
        check_path: bool,
    ) -> Result<()> {
        if reference_length >= self.reference_length() as i32 {
            return Err(Error::new(format!(
                "Cannot shrink start of {self} by {reference_length}"
            )));
        }

        if check_path {
            self.path.shrink_start_by(graph, reference_length);
        } else {
            self.path.shrink_start_by_unchecked(graph, reference_length);
        }

        let mut prefix_query_length = 0u32;
        let mut leftover_reference_length = reference_length as usize;
        let mut first_suffix_index = 0;
        while leftover_reference_length
            >= self.alignments[first_suffix_index].reference_length() as usize
        {
            leftover_reference_length -=
                self.alignments[first_suffix_index].reference_length() as usize;
            prefix_query_length = prefix_query_length
                .wrapping_add(self.alignments[first_suffix_index].query_length());
            first_suffix_index += 1;
        }

        let first_suffix_alignment = &mut self.alignments[first_suffix_index];
        if leftover_reference_length != 0 {
            let split_position =
                first_suffix_alignment.reference_start() as usize + leftover_reference_length;
            let suffix = first_suffix_alignment.split_at_reference_position(split_position)?;
            prefix_query_length =
                prefix_query_length.wrapping_add(first_suffix_alignment.query_length());
            *first_suffix_alignment = suffix;
        }

        // C++ builds this soft clip by decoding the CIGAR string `<prefix_query_length>S`
        let softclip_alignment = Alignment::new(
            first_suffix_alignment.reference_start(),
            vec![Operation::new(OperationType::Softclip, prefix_query_length)],
        );
        *first_suffix_alignment = merge_alignments(&softclip_alignment, first_suffix_alignment)?;

        self.alignments.drain(..first_suffix_index);

        self.check_validity(graph)
    }

    /// Removes `reference_length` reference bases from the end of the alignment, soft-clipping the query bases they
    /// covered (port of graph-tools `GraphAlignment.cpp:170-209`). Fails if `reference_length` is not less than the
    /// alignment's reference length; the message says "start", as in C++.
    pub fn shrink_end(&mut self, graph: &Graph, reference_length: i32) -> Result<()> {
        self.shrink_end_impl(graph, reference_length, true)
    }

    /// [`GraphAlignment::shrink_end`] that shrinks the path with [`Path::shrink_end_by_unchecked`], as in a C++ release
    /// build, for an alignment to a path of [`Path::new_unchecked`]; the alignment is still checked against its path,
    /// as C++ does in every build
    pub fn shrink_end_unchecked(&mut self, graph: &Graph, reference_length: i32) -> Result<()> {
        self.shrink_end_impl(graph, reference_length, false)
    }

    fn shrink_end_impl(
        &mut self,
        graph: &Graph,
        reference_length: i32,
        check_path: bool,
    ) -> Result<()> {
        if reference_length >= self.reference_length() as i32 {
            return Err(Error::new(format!(
                "Cannot shrink start of {self} by {reference_length}"
            )));
        }

        if check_path {
            self.path.shrink_end_by(graph, reference_length);
        } else {
            self.path.shrink_end_by_unchecked(graph, reference_length);
        }

        let mut suffix_query_length = 0u32;
        let mut leftover_reference_length = reference_length as usize;
        let mut last_prefix_index = self.alignments.len() - 1;
        while leftover_reference_length
            >= self.alignments[last_prefix_index].reference_length() as usize
        {
            leftover_reference_length -=
                self.alignments[last_prefix_index].reference_length() as usize;
            suffix_query_length =
                suffix_query_length.wrapping_add(self.alignments[last_prefix_index].query_length());
            last_prefix_index -= 1;
        }

        let last_prefix_alignment = &mut self.alignments[last_prefix_index];
        if leftover_reference_length != 0 {
            let split_position = last_prefix_alignment
                .reference_start()
                .wrapping_add(last_prefix_alignment.reference_length())
                as usize
                - leftover_reference_length;
            let suffix = last_prefix_alignment.split_at_reference_position(split_position)?;
            suffix_query_length = suffix_query_length.wrapping_add(suffix.query_length());
        }

        // C++ builds this soft clip by decoding the CIGAR string `<suffix_query_length>S`
        let last_prefix_alignment_reference_end = last_prefix_alignment
            .reference_start()
            .wrapping_add(last_prefix_alignment.reference_length());
        let softclip_alignment = Alignment::new(
            last_prefix_alignment_reference_end,
            vec![Operation::new(OperationType::Softclip, suffix_query_length)],
        );
        *last_prefix_alignment = merge_alignments(last_prefix_alignment, &softclip_alignment)?;

        self.alignments.truncate(last_prefix_index + 1);

        self.check_validity(graph)
    }
}

impl Index<usize> for GraphAlignment {
    type Output = Alignment;

    fn index(&self, node_index: usize) -> &Alignment {
        &self.alignments[node_index]
    }
}

/// `<node id>[<linear alignment>]` for each node (port of graph-tools `GraphAlignment.cpp:211-219`)
impl fmt::Display for GraphAlignment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (node_id, alignment) in self.path.node_ids().iter().zip(&self.alignments) {
            write!(f, "{node_id}[{alignment}]")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graphalign::graph_alignment_operations::decode_graph_alignment;
    use crate::test_support::{make_deletion_graph, make_str_graph};

    // Port of graph-tools tests/GraphAlignmentTest.cpp

    fn aln(reference_start: u32, cigar: &str) -> Alignment {
        Alignment::from_cigar(reference_start, cigar).unwrap()
    }

    fn decode(first_node_start: i32, graph_cigar: &str, graph: &Graph) -> GraphAlignment {
        decode_graph_alignment(first_node_start, graph_cigar, graph).unwrap()
    }

    #[test]
    fn initializing_graph_alignment_compatible_path_graph_alignment_created() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");

        {
            let path = Path::new(&graph, 3, &[0, 1, 2], 3);
            let alignments = vec![aln(3, "1M"), aln(0, "4M"), aln(0, "3M")];
            assert!(GraphAlignment::new(&graph, path, alignments).is_ok());
        }

        {
            let path = Path::new(&graph, 2, &[1], 3);
            let alignments = vec![aln(2, "1M")];
            assert!(GraphAlignment::new(&graph, path, alignments).is_ok());
        }
    }

    #[test]
    fn initializing_graph_alignment_incompatible_path_exception_thrown() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");
        let path = Path::new(&graph, 2, &[0, 1, 2], 3);

        let alignment_sets = [
            vec![aln(3, "1M"), aln(0, "4M"), aln(0, "3M")],
            vec![aln(2, "2M"), aln(0, "4M"), aln(0, "4M")],
            vec![aln(2, "2M"), aln(0, "3M"), aln(0, "3M")],
            vec![aln(2, "2M"), aln(1, "4M"), aln(0, "3M")],
        ];
        for alignments in alignment_sets {
            assert!(GraphAlignment::new(&graph, path.clone(), alignments).is_err());
        }
    }

    #[test]
    fn getting_num_matches_in_graph_alignment_typical_graph_alignment_got_num_matches() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");
        let graph_alignment = decode(0, "0[4M]1[2M3S]", &graph);
        assert_eq!(6, graph_alignment.num_matches());
    }

    #[test]
    fn getting_graph_alignment_spans_typical_graph_alignment_got_query_and_reference_spans() {
        let graph = make_deletion_graph("AAAA", "TTGG", "TTTT");
        let graph_alignment = decode(0, "0[4M]1[2M3S]", &graph);
        assert_eq!(9, graph_alignment.query_length());
        assert_eq!(6, graph_alignment.reference_length());
    }

    #[test]
    fn accessing_node_alignments_by_index_typical_graph_alignment_node_alignments_accessed() {
        let graph = make_deletion_graph("AAAA", "TTGC", "TTTT");
        let graph_alignment = decode(0, "0[4M]1[2M3S]", &graph);
        assert_eq!(aln(0, "4M"), graph_alignment[0]);
        assert_eq!(aln(0, "2M3S"), graph_alignment[1]);
    }

    #[test]
    fn checking_if_alignment_overlaps_node_typical_alignment_checks_performed() {
        let graph = make_str_graph("AAAACC", "CCG", "ATTT");
        let alignment = decode(3, "0[3M]1[3M]", &graph);
        assert!(alignment.overlaps_node(0));
        assert!(alignment.overlaps_node(1));
        assert!(!alignment.overlaps_node(2));
        assert!(!alignment.overlaps_node(3));
    }

    #[test]
    fn encoding_graph_alignment_typical_graph_alignment_cigar_string_obtained() {
        let graph = make_str_graph("AAAACC", "CCG", "ATTT");
        let cigar_string = "0[2M]1[3M]1[3M]2[2M]";
        let alignment = decode(4, cigar_string, &graph);

        assert_eq!(cigar_string, alignment.generate_cigar());
    }

    #[test]
    fn comparing_graph_alignments_typical_graph_alignments_compared() {
        let graph = make_str_graph("ATT", "CCG", "CTTT");

        let alignment_a = decode(1, "0[2M]1[3M]1[1M]", &graph);
        let alignment_b = decode(1, "0[2M]1[3M]2[1M]", &graph);

        assert!(alignment_a < alignment_b);
        assert!(alignment_b >= alignment_a);
        assert!(alignment_a != alignment_b);
    }

    #[test]
    fn shrinking_graph_alignment_starts_typical_graph_alignment_shrank() {
        let graph = make_str_graph("ATT", "CCG", "CTTT");

        let cases = [
            ("0[2M]1[3M]1[1M]", 1, 2, "0[1S1M]1[3M]1[1M]"),
            ("0[2M]1[3M]1[1M]", 2, 0, "1[2S3M]1[1M]"),
            ("0[2M]1[3M]1[1M]", 5, 0, "1[5S1M]"),
            ("0[1S2M]1[3M]1[1M]", 3, 1, "1[4S2M]1[1M]"),
        ];
        for (cigar, shrink_length, expected_start, expected_cigar) in cases {
            let mut alignment = decode(1, cigar, &graph);
            alignment.shrink_start(&graph, shrink_length).unwrap();
            assert_eq!(alignment, decode(expected_start, expected_cigar, &graph));
        }
    }

    #[test]
    fn shrinking_graph_alignment_starts_shrinking_by_alignment_length_or_more_exception_thrown() {
        let graph = make_str_graph("ATT", "CCG", "CTTT");

        let mut alignment = decode(1, "0[2M]1[3M]1[1M]", &graph);
        let reference_length = alignment.reference_length() as i32;
        assert!(alignment.shrink_start(&graph, reference_length).is_err());
        assert!(alignment
            .shrink_start(&graph, reference_length + 1)
            .is_err());
    }

    #[test]
    fn shrinking_graph_alignment_ends_typical_graph_alignment_shrank() {
        let graph = make_str_graph("ATT", "CCG", "CTTT");

        let cases = [
            ("0[2M]1[3M]1[1M]", 1, "0[2M]1[3M1S]"),
            ("0[2M]1[3M]1[1M]", 2, "0[2M]1[2M2S]"),
            ("0[2M]1[3M]1[1M]", 5, "0[1M5S]"),
            ("0[1S2M]1[3M]1[1M3S]", 4, "0[1S2M7S]"),
        ];
        for (cigar, shrink_length, expected_cigar) in cases {
            let mut alignment = decode(1, cigar, &graph);
            alignment.shrink_end(&graph, shrink_length).unwrap();
            assert_eq!(alignment, decode(1, expected_cigar, &graph));
        }
    }

    #[test]
    fn shrinking_graph_alignment_ends_shrinking_by_alignment_length_or_more_exception_thrown() {
        let graph = make_str_graph("ATT", "CCG", "CTTT");

        let mut alignment = decode(1, "0[2M]1[3M]1[1M]", &graph);
        let reference_length = alignment.reference_length() as i32;
        assert!(alignment.shrink_end(&graph, reference_length).is_err());
        assert!(alignment.shrink_end(&graph, reference_length + 1).is_err());
    }

    // Not in the C++ suite: error messages, alignment-count mismatches and shrinking by zero

    #[test]
    fn errors_carry_the_cpp_messages() {
        let graph = make_str_graph("ATT", "CCG", "CTTT");
        let path = Path::new(&graph, 1, &[0, 1], 3);
        assert_eq!(
            "Path (0@1)-(1@3) is not compatible with graph alignment 0[Ref start: 0, 2M]1[Ref start: 0, 3M]",
            GraphAlignment::new(&graph, path.clone(), vec![aln(0, "2M"), aln(0, "3M")]).unwrap_err().message()
        );
        assert!(GraphAlignment::new(&graph, path.clone(), vec![aln(1, "2M")]).is_err());
        assert!(
            GraphAlignment::new(&graph, path, vec![aln(1, "2M"), aln(0, "3M"), aln(0, "1M")])
                .is_err()
        );

        let mut alignment = decode(1, "0[2M]1[3M]", &graph);
        assert_eq!(
            "Cannot shrink start of 0[Ref start: 1, 2M]1[Ref start: 0, 3M] by 5",
            alignment.shrink_end(&graph, 5).unwrap_err().message()
        );
    }

    #[test]
    fn shrinking_by_zero_adds_an_empty_softclip() {
        let graph = make_str_graph("ATT", "CCG", "CTTT");
        let mut alignment = decode(1, "0[2M]1[3M]", &graph);
        alignment.shrink_start(&graph, 0).unwrap();
        assert_eq!("0[0S2M]1[3M]", alignment.generate_cigar());
        alignment.shrink_end(&graph, 0).unwrap();
        assert_eq!("0[0S2M]1[3M0S]", alignment.generate_cigar());
    }
}
