//! The alignment matrix: for each read, its consistent alignment to every allele size (port of
//! `genotyping/AlignMatrix.{hh,cpp}`).
//!
//! Not ported: `getMaxMotifCount` (unused) and the debugging `operator<<`.

use graphtools::{Graph, GraphAlignment, NodeId};

use crate::genotyping::str_align::{ConsistentAlignmentCalculator, StrAlign, StrAlignType};
use crate::Result;

/// Rows of consistent alignments, one per read, added in read-mate pairs (`AlignMatrix.hh:37-56`). Row `r` holds the
/// read's alignment to alleles of 0, 1, … motifs, up to the size past which the alignment no longer changes; larger
/// sizes use the last entry. The alignment to the allele of the observed size (the "best" alignment) is also kept
/// separately for each read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlignMatrix {
    alignment_calculator: ConsistentAlignmentCalculator,
    best_aligns_by_read: Vec<StrAlign>,
    align_score_matrix: Vec<Vec<StrAlign>>,
}

impl AlignMatrix {
    /// `AlignMatrix.cpp:37-41`
    pub fn new(str_node: NodeId) -> Self {
        Self {
            alignment_calculator: ConsistentAlignmentCalculator::new(str_node),
            best_aligns_by_read: Vec::new(),
            align_score_matrix: Vec::new(),
        }
    }

    pub fn num_reads(&self) -> usize {
        self.align_score_matrix.len()
    }

    pub fn matrix(&self) -> &[Vec<StrAlign>] {
        &self.align_score_matrix
    }

    /// The read's alignment to an allele of `allele_size` motifs (`AlignMatrix.cpp:43-59`).
    ///
    /// # Panics
    /// If the read index is out of range (C++ throws `std::runtime_error`; callers never pass one) or the allele size
    /// is negative.
    pub fn get_align(&self, read_index: usize, allele_size: i32) -> StrAlign {
        assert!(
            read_index < self.align_score_matrix.len(),
            "Encountered invalid alignment matrix index {read_index}"
        );
        let row = &self.align_score_matrix[read_index];
        if allele_size < row.len() as i32 {
            row[usize::try_from(allele_size).expect("non-negative allele size")]
        } else {
            *row.last().expect("rows are never empty")
        }
    }

    /// The read's alignment to the allele of the size it was observed with (`AlignMatrix.cpp:118`)
    pub fn get_best_align(&self, read_index: usize) -> StrAlign {
        self.best_aligns_by_read[read_index]
    }

    /// Adds the read and its mate, in that order, if either of them passes through the repeat node
    /// (`AlignMatrix.cpp:61-71`). An error (a value out of the `StrAlign` field ranges) leaves the matrix unchanged
    /// if it comes from the read; the locus is abandoned either way.
    pub fn add(
        &mut self,
        graph: &Graph,
        read: &GraphAlignment,
        mate: &GraphAlignment,
    ) -> Result<()> {
        let num_motifs_in_read = self.alignment_calculator.count_motifs(read);
        let num_motifs_in_mate = self.alignment_calculator.count_motifs(mate);
        if num_motifs_in_read != 0 || num_motifs_in_mate != 0 {
            self.add_alignment(graph, read)?;
            self.add_alignment(graph, mate)?;
        }
        Ok(())
    }

    /// Builds a read's row: the alignments to alleles of 0 … n-1 motifs (n = motifs in the read's path), the best
    /// alignment (n motifs), then alleles of n+1, n+2, … motifs while the type or score keeps changing
    /// (`AlignMatrix.cpp:73-101`). The sizes below n are computed from n-1 down to 0, as in C++, so that an
    /// out-of-range error reports the same value.
    fn add_alignment(&mut self, graph: &Graph, graph_align: &GraphAlignment) -> Result<()> {
        let calculator = &self.alignment_calculator;
        let num_motifs_in_align = calculator.count_motifs(graph_align);
        let align_to_most_consistent_allele =
            calculator.find_consistent_alignment(graph, num_motifs_in_align, graph_align)?;

        let mut str_aligns = Vec::new();
        for num_motifs in (0..num_motifs_in_align).rev() {
            str_aligns.push(calculator.find_consistent_alignment(
                graph,
                num_motifs,
                graph_align,
            )?);
        }
        str_aligns.reverse();
        str_aligns.push(align_to_most_consistent_allele);
        let mut previous_align = align_to_most_consistent_allele;
        for num_motifs in num_motifs_in_align + 1.. {
            let align = calculator.find_consistent_alignment(graph, num_motifs, graph_align)?;
            if align.align_type() == previous_align.align_type()
                && align.score() == previous_align.score()
            {
                break;
            }
            str_aligns.push(align);
            previous_align = align;
        }

        self.best_aligns_by_read
            .push(align_to_most_consistent_allele);
        self.align_score_matrix.push(str_aligns);
        Ok(())
    }

    /// Removes one read's row (`AlignMatrix.cpp:227-232`)
    pub fn remove(&mut self, read_index: usize) {
        self.best_aligns_by_read.remove(read_index);
        self.align_score_matrix.remove(read_index);
    }
}

/// Appends `2 * num_irr_pairs` copies of the row of the top-scoring long in-repeat read, if there is one: a read whose
/// best alignment is in-repeat with at least int(0.9 * `max_motifs_in_read`) motifs; ties go to the first such read.
/// Returns whether rows were added (`addIrrPairsIfPossibleExpansion`, `AlignMatrix.cpp:188-225`).
pub fn add_irr_pairs_if_possible_expansion(
    max_motifs_in_read: i32,
    align_matrix: &mut AlignMatrix,
    num_irr_pairs: i32,
) -> bool {
    let long_irr_lower_bound = (0.90 * f64::from(max_motifs_in_read)) as i32;

    let mut top_irr_index = None;
    let mut top_irr_score = -1;
    for (read_index, align) in align_matrix.best_aligns_by_read.iter().enumerate() {
        let is_long_irr = align.align_type() == StrAlignType::InRepeat
            && align.num_motifs() >= long_irr_lower_bound;
        if is_long_irr && align.score() > top_irr_score {
            top_irr_score = align.score();
            top_irr_index = Some(read_index);
        }
    }

    let Some(top_irr_index) = top_irr_index else {
        return false;
    };

    let irr_top_align = align_matrix.best_aligns_by_read[top_irr_index];
    let irr_aligns = align_matrix.align_score_matrix[top_irr_index].clone();
    for _ in 0..2 * num_irr_pairs {
        align_matrix.best_aligns_by_read.push(irr_top_align);
        align_matrix.align_score_matrix.push(irr_aligns.clone());
    }
    num_irr_pairs > 0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyping::align_matrix_filtering::filter;
    use crate::genotyping::test_util::{align, str_graph};

    fn sa(type_code: char, num_motifs: i32, score: i32, num_indels: i32) -> StrAlign {
        StrAlign::from_code(type_code, num_motifs, score, num_indels)
    }

    // AlignMatrixTest.cpp

    #[test]
    fn creating_alignment_matrix_likelihood_matrix_initialization_initialized() {
        let align_matrix = AlignMatrix::new(0);
        assert_eq!(0, align_matrix.num_reads());
    }

    #[test]
    fn read_likelihoods_spanning_read_computed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let str_node_id = 1;
        let mut align_matrix = AlignMatrix::new(str_node_id);
        let read = align(3, "0[3M]1[1M]1[1M]2[4M]", &graph);
        let mate = align(0, "0[6M]", &graph);

        align_matrix.add(&graph, &read, &mate).unwrap();
        assert_eq!(align_matrix.get_align(0, 0), sa('F', 0, 20, 0));
        assert_eq!(align_matrix.get_align(0, 1), sa('F', 1, 25, 0));
        assert_eq!(align_matrix.get_align(0, 2), sa('S', 2, 45, 0));
        assert_eq!(align_matrix.get_align(0, 3), sa('F', 2, 30, 0));
        assert_eq!(align_matrix.get_align(0, 4), sa('F', 2, 30, 0));
        assert_eq!(align_matrix.get_align(0, 5), sa('F', 2, 30, 0));
    }

    #[test]
    fn read_likelihoods_left_flanking_read_computed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);
        let read = align(3, "0[3M]1[1M]1[1M]", &graph);
        let mate = align(0, "0[6M]", &graph);

        align_matrix.add(&graph, &read, &mate).unwrap();
        assert_eq!(align_matrix.get_align(0, 0), sa('F', 0, 15, 0));
        assert_eq!(align_matrix.get_align(0, 1), sa('F', 1, 20, 0));
        assert_eq!(align_matrix.get_align(0, 2), sa('F', 2, 25, 0));
        assert_eq!(align_matrix.get_align(0, 3), sa('F', 2, 25, 0));
    }

    #[test]
    fn read_likelihoods_right_flanking_read_computed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);
        let read = align(0, "1[1M]1[1M]1[1M]2[4M]", &graph);
        let mate = align(0, "0[6M]", &graph);

        align_matrix.add(&graph, &read, &mate).unwrap();
        assert_eq!(align_matrix.get_align(0, 0), sa('F', 0, 20, 0));
        assert_eq!(align_matrix.get_align(0, 1), sa('F', 1, 25, 0));
        assert_eq!(align_matrix.get_align(0, 2), sa('F', 2, 30, 0));
        assert_eq!(align_matrix.get_align(0, 3), sa('F', 3, 35, 0));
        assert_eq!(align_matrix.get_align(0, 4), sa('F', 3, 35, 0));
    }

    #[test]
    fn read_likelihoods_in_repeat_read_computed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);
        let read = align(0, "1[1M]1[1M]1[1M]1[1M]", &graph);
        let mate = align(0, "0[6M]", &graph);

        align_matrix.add(&graph, &read, &mate).unwrap();
        assert_eq!(align_matrix.get_align(0, 0), sa('I', 0, 0, 0));
        assert_eq!(align_matrix.get_align(0, 1), sa('I', 1, 5, 0));
        assert_eq!(align_matrix.get_align(0, 2), sa('I', 2, 10, 0));
        assert_eq!(align_matrix.get_align(0, 3), sa('I', 3, 15, 0));
        assert_eq!(align_matrix.get_align(0, 4), sa('I', 4, 20, 0));
        assert_eq!(align_matrix.get_align(0, 5), sa('I', 4, 20, 0));
    }

    #[test]
    fn adding_irr_pairs_no_other_irrs_present_irr_pairs_ignored() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let str_node_id = 1;
        let mut align_matrix = AlignMatrix::new(str_node_id);
        let mate = align(0, "0[5M]", &graph);
        align_matrix
            .add(&graph, &align(0, "1[1M]1[1M]1[1M]", &graph), &mate)
            .unwrap();

        let max_motifs_in_read = 5;
        let num_irr_pairs = 5;
        assert!(!add_irr_pairs_if_possible_expansion(
            max_motifs_in_read,
            &mut align_matrix,
            num_irr_pairs
        ));
        assert_eq!(align_matrix.num_reads(), 2);
    }

    #[test]
    fn adding_irr_pairs_other_irrs_present_irr_pairs_added() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let str_node_id = 1;
        let mut align_matrix = AlignMatrix::new(str_node_id);

        let mate = align(0, "0[5M]", &graph);
        align_matrix
            .add(
                &graph,
                &align(0, "1[1M]1[1M]1[1M]1[1M]1[1M]", &graph),
                &mate,
            )
            .unwrap();

        let max_motifs_in_read = 6;
        let num_irr_pairs = 2;
        assert!(add_irr_pairs_if_possible_expansion(
            max_motifs_in_read,
            &mut align_matrix,
            num_irr_pairs
        ));
        assert_eq!(align_matrix.num_reads(), 6);
    }

    #[test]
    fn filtering_align_matrix_single_str_read_with_indel_not_removed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);

        let mate = align(0, "0[6M]", &graph);
        // Single STR read with an insertion inside the repeat node: numStrReads == 1, numStrReadsWithIndels == 1.
        // Filtering must not discard the only STR read when there are no indel-free STR reads to compare against.
        let read_with_indel = align(3, "0[3M]1[1M]1[1M1I]2[4M]", &graph);
        align_matrix.add(&graph, &read_with_indel, &mate).unwrap();
        assert!(align_matrix.get_best_align(0).num_indels() > 0);

        filter(&mut align_matrix);
        assert_eq!(align_matrix.num_reads(), 2);
    }

    #[test]
    fn filtering_align_matrix_only_fragment_with_an_indel_in_one_of_its_str_reads_not_removed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);

        // Both reads of the only fragment are STR reads; the longer one has an insertion inside the repeat node.
        // Removing that fragment as an outlier would leave nothing to genotype from.
        let read_with_indel = align(3, "0[3M]1[1M]1[1M1I]2[4M]", &graph);
        let mate = align(3, "0[3M]1[1M]", &graph);
        align_matrix.add(&graph, &read_with_indel, &mate).unwrap();
        assert!(align_matrix.get_best_align(0).num_indels() > 0);
        assert_ne!(
            align_matrix.get_best_align(1).align_type(),
            StrAlignType::Outside
        );
        assert_eq!(align_matrix.get_best_align(1).num_indels(), 0);

        filter(&mut align_matrix);
        assert_eq!(align_matrix.num_reads(), 2);
    }

    // Rust-only tests

    #[test]
    fn pairs_without_repeat_motifs_are_not_added() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);
        let read = align(0, "0[6M]", &graph);
        let mate = align(0, "2[6M]", &graph);
        align_matrix.add(&graph, &read, &mate).unwrap();
        assert_eq!(align_matrix.num_reads(), 0);
    }

    #[test]
    fn copied_irr_rows_keep_the_first_top_scoring_read() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);
        let mate = align(0, "0[5M]", &graph);
        // Two equally scoring long in-repeat reads (rows 0 and 2) whose rows differ, since their mismatches are in
        // different motifs
        align_matrix
            .add(
                &graph,
                &align(0, "1[1M]1[1X]1[1M]1[1M]1[1M]", &graph),
                &mate,
            )
            .unwrap();
        align_matrix
            .add(
                &graph,
                &align(0, "1[1X]1[1M]1[1M]1[1M]1[1M]", &graph),
                &mate,
            )
            .unwrap();
        assert_eq!(align_matrix.get_best_align(0), sa('I', 5, 16, 0));
        assert_eq!(
            align_matrix.get_best_align(2),
            align_matrix.get_best_align(0)
        );
        assert_ne!(align_matrix.matrix()[2], align_matrix.matrix()[0]);
        assert!(add_irr_pairs_if_possible_expansion(4, &mut align_matrix, 1));
        assert_eq!(align_matrix.num_reads(), 6);
        assert_eq!(
            align_matrix.get_best_align(4),
            align_matrix.get_best_align(0)
        );
        assert_eq!(align_matrix.matrix()[5], align_matrix.matrix()[0]);
        // Zero pairs: nothing is added and the result is false
        assert!(!add_irr_pairs_if_possible_expansion(
            4,
            &mut align_matrix,
            0
        ));
        assert_eq!(align_matrix.num_reads(), 6);
    }
}
