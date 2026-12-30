//! In-repeat read pairs: the purity test that finds them and the ungapped alignment that lays an in-repeat read on a
//! repeat node (port of `locus/IrrPairFinder.{hh,cpp}`).

use graphtools::graphalign::graph_alignment_operations::project_alignment_onto_graph;
use graphtools::graphutils::base_matching::check_if_reference_base_matches_query_base;
use graphtools::graphutils::sequence_operations::reverse_complement;
use graphtools::{Alignment, Graph, GraphAlignment, NodeId, Operation, OperationType, Path};

use crate::core::weighted_purity::WeightedPurityCalculator;
use crate::{Error, Result};

/// A read is an in-repeat read when its weighted purity is at least this (`locus/IrrPairFinder.hh:61`).
const PURITY_CUTOFF: f64 = 0.90;

/// An alignment of an in-repeat read to copies of a repeat node (`locus/IrrPairFinder.hh:34-38`).
#[derive(Debug, Clone, PartialEq)]
pub struct RepeatNodeAlignment {
    pub align: GraphAlignment,
    /// Whether `align` is of the reverse complement of the read
    pub is_reverse_complemented: bool,
}

/// Ungapped alignment of an in-repeat read (or its reverse complement, whichever fits better) to copies of a repeat
/// node, starting at the motif rotation with the fewest mismatches; ties go to the forward strand and the earliest
/// rotation. Bases are compared case-insensitively, and a degenerate base of the motif (eg. the R of RFC1's AARRG)
/// matches each base it stands for, as in graph alignment (`locus/IrrPairFinder.cpp:34-91`).
///
/// An empty read or an empty repeat node is an error (C++ builds an invalid path from an empty read and divides by
/// zero on an empty node; neither can reach it, since an empty read is never an in-repeat read).
pub fn align_to_repeat_node(
    graph: &Graph,
    repeat_node: NodeId,
    read: &str,
) -> Result<RepeatNodeAlignment> {
    let motif = graph.node_seq(repeat_node).as_bytes();
    let motif_len = motif.len();
    let read_len = read.len();
    if motif_len == 0 || read_len == 0 {
        return Err(Error::msg(format!(
            "Cannot align read '{read}' to repeat node {repeat_node} with sequence '{}'",
            graph.node_seq(repeat_node)
        )));
    }
    let upper_read = read.to_ascii_uppercase();
    let reverse_complemented_read = reverse_complement(&upper_read);
    let strands = [upper_read.as_bytes(), reverse_complemented_read.as_bytes()];

    let mut best_mismatches = usize::MAX;
    let mut best_strand = 0;
    let mut best_offset = 0;
    for (strand, seq) in strands.iter().enumerate() {
        for offset in 0..motif_len {
            let mismatches = (0..read_len)
                .filter(|&pos| {
                    !check_if_reference_base_matches_query_base(
                        motif[(offset + pos) % motif_len],
                        seq[pos],
                    )
                })
                .count();
            if mismatches < best_mismatches {
                best_mismatches = mismatches;
                best_strand = strand;
                best_offset = offset;
            }
        }
    }

    // Run-length encode matches and mismatches into a linear alignment along the repeat copies
    let seq = strands[best_strand];
    let is_match = |pos: usize| {
        check_if_reference_base_matches_query_base(motif[(best_offset + pos) % motif_len], seq[pos])
    };
    let mut operations = Vec::new();
    let mut run_start = 0;
    for pos in 1..=read_len {
        if pos == read_len || is_match(pos) != is_match(run_start) {
            let op_type = if is_match(run_start) {
                OperationType::Match
            } else {
                OperationType::Mismatch
            };
            operations.push(Operation::new(op_type, (pos - run_start) as u32));
            run_start = pos;
        }
    }

    let num_nodes = (best_offset + read_len).div_ceil(motif_len);
    let end_on_last_node = best_offset + read_len - (num_nodes - 1) * motif_len;
    let path = Path::new(
        graph,
        best_offset as i32,
        &vec![repeat_node; num_nodes],
        end_on_last_node as i32,
    );
    Ok(RepeatNodeAlignment {
        align: project_alignment_onto_graph(graph, Alignment::new(0, operations), path)?,
        is_reverse_complemented: best_strand == 1,
    })
}

/// Tells in-repeat reads of a motif from other reads (`locus/IrrPairFinder.hh:46-60`).
#[derive(Debug, Clone)]
pub struct IrrPairFinder {
    target_motif: String,
    purity_calculator: WeightedPurityCalculator,
}

impl IrrPairFinder {
    /// `locus/IrrPairFinder.cpp:93-97`
    pub fn new(motif: String) -> Self {
        let purity_calculator = WeightedPurityCalculator::new(&motif);
        Self {
            target_motif: motif,
            purity_calculator,
        }
    }

    pub fn target_motif(&self) -> &str {
        &self.target_motif
    }

    /// Whether the read's weighted purity for the motif is at least 0.90 (`locus/IrrPairFinder.cpp:99-102`).
    pub fn is_inrepeat_read(&self, read: &str) -> bool {
        self.purity_calculator.score(read.as_bytes()) >= PURITY_CUTOFF
    }

    /// Whether both reads are in-repeat reads (`locus/IrrPairFinder.cpp:104-107`).
    pub fn check(&self, read: &str, mate: &str) -> bool {
        self.is_inrepeat_read(read) && self.is_inrepeat_read(mate)
    }
}

#[cfg(test)]
mod tests {
    //! `locus/IrrPairFinderTest.cpp`

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;

    #[test]
    fn read_starting_inside_motif_aligned_from_that_rotation() {
        let graph = region_graph("ATTCGA(CGG)*ATGTCG");
        let result = align_to_repeat_node(&graph, 1, "GGCGGCGGC").unwrap();
        assert!(!result.is_reverse_complemented);
        assert_eq!(
            decode_graph_alignment(1, "1[2M]1[3M]1[3M]1[1M]", &graph).unwrap(),
            result.align
        );
    }

    #[test]
    fn reverse_strand_read_aligned_as_reverse_complement() {
        let graph = region_graph("ATTCGA(CGG)*ATGTCG");
        let result = align_to_repeat_node(&graph, 1, "GCCGCCGCC").unwrap();
        assert!(result.is_reverse_complemented);
        assert_eq!(
            decode_graph_alignment(1, "1[2M]1[3M]1[3M]1[1M]", &graph).unwrap(),
            result.align
        );
    }

    #[test]
    fn read_with_mismatch_and_lowercase_bases_mismatch_reported() {
        let graph = region_graph("ATTCGA(CGG)*ATGTCG");
        let result = align_to_repeat_node(&graph, 1, "cggCTGCGG").unwrap();
        assert!(!result.is_reverse_complemented);
        assert_eq!(
            decode_graph_alignment(0, "1[3M]1[1M1X1M]1[3M]", &graph).unwrap(),
            result.align
        );
    }

    #[test]
    fn motif_with_degenerate_bases_bases_they_stand_for_match() {
        // R stands for A or G, so AAGGG and AAAAG both match AARRG, and the C is the only mismatch
        let graph = region_graph("ATTCGA(AARRG)*ATGTCG");
        let result = align_to_repeat_node(&graph, 1, "AAGGGAAAAGAACGG").unwrap();
        assert!(!result.is_reverse_complemented);
        assert_eq!(
            decode_graph_alignment(0, "1[5M]1[5M]1[2M1X2M]", &graph).unwrap(),
            result.align
        );
    }

    #[test]
    fn empty_read_is_an_error() {
        let graph = region_graph("ATTCGA(CGG)*ATGTCG");
        assert!(align_to_repeat_node(&graph, 1, "").is_err());
    }

    #[test]
    fn typical_arguments_created() {
        let finder = IrrPairFinder::new("CGG".to_string());
        assert_eq!("CGG", finder.target_motif());
    }

    #[test]
    fn pair_of_perfect_irrs_check_passed() {
        let finder = IrrPairFinder::new("CGG".to_string());
        assert!(finder.check("CGGCGGCG", "GGCGGC"));
    }

    #[test]
    fn pair_of_irrs_with_wrong_motif_check_failed() {
        let finder = IrrPairFinder::new("ATA".to_string());
        assert!(!finder.check("CGGCGGCG", "GGCGGC"));
    }

    #[test]
    fn not_irr_pair_check_failed() {
        let finder = IrrPairFinder::new("CGG".to_string());
        assert!(!finder.check("ATACT", "GGCGGC"));
        assert!(!finder.check("GGCGGC", "ATACT"));
        assert!(!finder.check("ATACT", "ATACT"));
    }
}
