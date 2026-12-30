//! The read pairs of a locus kept, with their graph alignments, for REViewer and the RFC1 motif analysis (port of
//! `locus/AlignmentBuffer.{hh,cpp}`).

use std::collections::BTreeMap;

use graphtools::GraphAlignment;

/// A paired-end fragment with both read and mate alignments (`locus/AlignmentBuffer.hh:33-57`).
#[derive(Debug, Clone, PartialEq)]
pub struct AlignedFragment {
    pub fragment_id: String,

    /// Read 1
    pub read_bases: String,
    pub read_alignment: GraphAlignment,
    pub read_is_forward_strand: bool,

    /// Read 2 (mate)
    pub mate_bases: String,
    pub mate_alignment: GraphAlignment,
    pub mate_is_forward_strand: bool,

    /// True for an in-repeat read pair that did not align to the locus, found among the locus's unaligned pairs or in its
    /// off-target regions. Its alignments place both mates on the repeat node only.
    pub is_offtarget_irr_pair: bool,
}

/// The fragments of a locus, keyed by fragment id (`locus/AlignmentBuffer.hh:59-94`): the pairs with both mates
/// aligned to the locus graph, plus, in the copy made for the visualization with off-target reads only, in-repeat read
/// pairs laid on the repeat node ([`AlignedFragment::is_offtarget_irr_pair`]).
#[derive(Debug, Clone, Default)]
pub struct AlignmentBuffer {
    fragments: BTreeMap<String, AlignedFragment>,
}

impl AlignmentBuffer {
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds a fragment unless one with the same id is already buffered, in which case the first one is kept
    /// (`locus/AlignmentBuffer.cpp:48-61`). C++ returns `true` unconditionally, and no caller reads it, so the port
    /// returns nothing.
    pub fn insert_fragment(&mut self, fragment: AlignedFragment) {
        self.fragments
            .entry(fragment.fragment_id.clone())
            .or_insert(fragment);
    }

    /// The fragments in fragment-id order (`getBuffer`, `locus/AlignmentBuffer.hh:87`).
    pub fn fragments(&self) -> &BTreeMap<String, AlignedFragment> {
        &self.fragments
    }

    pub fn len(&self) -> usize {
        self.fragments.len()
    }

    pub fn is_empty(&self) -> bool {
        self.fragments.is_empty()
    }
}

#[cfg(test)]
mod tests {
    //! `tests/AlignmentBufferTest.cpp`

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
    use graphtools::Graph;

    fn make_test_graph() -> Graph {
        region_graph("ATAT(CCG)*ATTT")
    }

    fn make_test_fragment(
        fragment_id: &str,
        graph: &Graph,
        read_cigar: &str,
        mate_cigar: &str,
        read_bases: &str,
    ) -> AlignedFragment {
        AlignedFragment {
            fragment_id: fragment_id.to_string(),
            read_bases: read_bases.to_string(),
            read_alignment: decode_graph_alignment(0, read_cigar, graph).unwrap(),
            read_is_forward_strand: true,
            mate_bases: "CCGCCGATTT".to_string(),
            mate_alignment: decode_graph_alignment(0, mate_cigar, graph).unwrap(),
            mate_is_forward_strand: false,
            is_offtarget_irr_pair: false,
        }
    }

    fn make_default_fragment(fragment_id: &str, graph: &Graph) -> AlignedFragment {
        make_test_fragment(
            fragment_id,
            graph,
            "0[4M]1[3M]",
            "1[3M]2[4M]",
            "ATATCCGCCGAT",
        )
    }

    #[test]
    fn construction_sets_all_fields() {
        let graph = make_test_graph();
        let fragment = AlignedFragment {
            fragment_id: "test_fragment_1".to_string(),
            read_bases: "ATATCCG".to_string(),
            read_alignment: decode_graph_alignment(0, "0[4M]1[3M]", &graph).unwrap(),
            read_is_forward_strand: true,
            mate_bases: "CCGATTT".to_string(),
            mate_alignment: decode_graph_alignment(0, "1[3M]2[4M]", &graph).unwrap(),
            mate_is_forward_strand: false,
            is_offtarget_irr_pair: false,
        };
        assert_eq!("test_fragment_1", fragment.fragment_id);
        assert_eq!("ATATCCG", fragment.read_bases);
        assert!(fragment.read_is_forward_strand);
        assert_eq!("CCGATTT", fragment.mate_bases);
        assert!(!fragment.mate_is_forward_strand);
    }

    #[test]
    fn try_insert_fragment_successful_insertion() {
        let graph = make_test_graph();
        let mut buffer = AlignmentBuffer::new();
        buffer.insert_fragment(make_default_fragment("frag1", &graph));
        assert_eq!(1, buffer.len());
        assert!(!buffer.is_empty());
    }

    #[test]
    fn try_insert_fragment_duplicate_fragment_id() {
        let graph = make_test_graph();
        let mut buffer = AlignmentBuffer::new();
        buffer.insert_fragment(make_test_fragment(
            "frag1",
            &graph,
            "0[4M]1[3M]",
            "1[3M]2[4M]",
            "FIRST_READ",
        ));
        buffer.insert_fragment(make_test_fragment(
            "frag1",
            &graph,
            "0[4M]1[3M]",
            "1[3M]2[4M]",
            "SECOND_READ",
        ));
        // The first fragment is kept
        assert_eq!(1, buffer.len());
        assert_eq!("FIRST_READ", buffer.fragments()["frag1"].read_bases);
    }

    #[test]
    fn get_buffer_empty_buffer_returns_empty_map() {
        let buffer = AlignmentBuffer::new();
        assert!(buffer.fragments().is_empty());
        assert_eq!(0, buffer.fragments().len());
    }

    #[test]
    fn get_buffer_multiple_fragments_all_retrievable() {
        let graph = make_test_graph();
        let mut buffer = AlignmentBuffer::new();
        for fragment_id in ["frag1", "frag2", "frag3"] {
            buffer.insert_fragment(make_default_fragment(fragment_id, &graph));
        }
        let fragments = buffer.fragments();
        assert_eq!(3, fragments.len());
        for fragment_id in ["frag1", "frag2", "frag3"] {
            assert_eq!(fragment_id, fragments[fragment_id].fragment_id);
        }
    }

    #[test]
    fn size_returns_correct_count() {
        let graph = make_test_graph();
        let mut buffer = AlignmentBuffer::new();
        assert_eq!(0, buffer.len());
        buffer.insert_fragment(make_default_fragment("frag1", &graph));
        assert_eq!(1, buffer.len());
        buffer.insert_fragment(make_default_fragment("frag2", &graph));
        assert_eq!(2, buffer.len());
        buffer.insert_fragment(make_default_fragment("frag3", &graph));
        assert_eq!(3, buffer.len());
    }

    #[test]
    fn empty_true_when_empty_false_after_insert() {
        let graph = make_test_graph();
        let mut buffer = AlignmentBuffer::new();
        assert!(buffer.is_empty());
        buffer.insert_fragment(make_default_fragment("frag1", &graph));
        assert!(!buffer.is_empty());
    }
}
