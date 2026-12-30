//! Outlier filtering and read counting on the alignment matrix (port of `genotyping/AlignMatrixFiltering.{hh,cpp}`).

use crate::core::count_table::CountTable;
use crate::genotyping::align_matrix::AlignMatrix;
use crate::genotyping::str_align::StrAlignType;

/// Removes every fragment (both reads) whose read or mate has indels in its best alignment, when the STR reads with
/// indels are few (at most max(1, int(0.2 * STR reads)), but not all STR reads; each read counts, so a fragment with
/// indels in both reads counts twice) and the longest STR read exceeds the longest STR read without indels by at least
/// 10% of the longest STR read's motif count (`filter`, `AlignMatrixFiltering.cpp:28-90`). STR reads are reads whose
/// best alignment is not Outside, and their lengths are the motif counts of their best alignments. Does nothing when
/// the matrix holds a single pair.
pub fn filter(aligns: &mut AlignMatrix) {
    debug_assert!(aligns.num_reads() % 2 == 0);
    let mut num_str_reads = 0;
    let mut num_str_reads_with_indels = 0;
    let mut longest_str_size = 0;
    let mut longest_str_size_without_indels = 0;
    for read_index in 0..aligns.num_reads() {
        let top_align = aligns.get_best_align(read_index);

        longest_str_size = longest_str_size.max(top_align.num_motifs());

        if top_align.align_type() != StrAlignType::Outside {
            num_str_reads += 1;
            if top_align.num_indels() > 0 {
                num_str_reads_with_indels += 1;
            } else {
                longest_str_size_without_indels =
                    longest_str_size_without_indels.max(top_align.num_motifs());
            }
        }
    }

    // A single fragment has no other fragments to be an outlier among, and removing it would leave nothing
    let max_outliers = 1.max((f64::from(num_str_reads) * 0.20) as i32);
    if aligns.num_reads() <= 2
        || num_str_reads_with_indels == 0
        || max_outliers < num_str_reads_with_indels
        || num_str_reads_with_indels == num_str_reads
        || longest_str_size == 0
    {
        return;
    }

    let increase = (f64::from(longest_str_size) - f64::from(longest_str_size_without_indels))
        / f64::from(longest_str_size);
    if increase < 0.1 {
        return;
    }

    // C++ walks the reads from the last one down and removes a read's whole fragment when the read has indels;
    // removing every fragment that has a read with indels, last fragment first, is the same
    for frag_index in (0..aligns.num_reads() / 2).rev() {
        let (read_index, mate_index) = (2 * frag_index, 2 * frag_index + 1);
        if aligns.get_best_align(read_index).num_indels() > 0
            || aligns.get_best_align(mate_index).num_indels() > 0
        {
            aligns.remove(mate_index);
            aligns.remove(read_index);
        }
    }
}

/// Counts of the motif counts of the best alignments of the given type (`countAligns`,
/// `AlignMatrixFiltering.cpp:92-104`)
pub fn count_aligns(align_type: StrAlignType, aligns: &AlignMatrix) -> CountTable {
    let mut count_table = CountTable::new();
    for read_index in 0..aligns.num_reads() {
        let align = aligns.get_best_align(read_index);
        if align.align_type() == align_type {
            count_table.increment_count_of(align.num_motifs(), 1);
        }
    }
    count_table
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyping::test_util::{align, str_graph};

    #[test]
    fn fragments_with_indel_outliers_are_removed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut aligns = AlignMatrix::new(1);
        let flank = align(0, "0[6M]", &graph);
        // Nine spanning reads of 2 motifs without indels, one of 3 motifs with an insertion in the repeat
        for _ in 0..9 {
            aligns
                .add(&graph, &align(3, "0[3M]1[1M]1[1M]2[4M]", &graph), &flank)
                .unwrap();
        }
        aligns
            .add(
                &graph,
                &flank,
                &align(3, "0[3M]1[1M]1[1M1I]1[1M]2[4M]", &graph),
            )
            .unwrap();
        assert_eq!(aligns.num_reads(), 20);
        assert_eq!(aligns.get_best_align(19).num_indels(), 1);

        filter(&mut aligns);
        assert_eq!(aligns.num_reads(), 18);
        assert!((0..18).all(|read_index| aligns.get_best_align(read_index).num_indels() == 0));
    }

    #[test]
    fn best_alignments_are_counted_by_type() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut aligns = AlignMatrix::new(1);
        let flank = align(0, "0[6M]", &graph);
        aligns
            .add(&graph, &align(3, "0[3M]1[1M]1[1M]2[4M]", &graph), &flank)
            .unwrap();
        aligns
            .add(&graph, &align(0, "1[1M]1[1M]1[1M]", &graph), &flank)
            .unwrap();
        assert_eq!(
            count_aligns(StrAlignType::Spanning, &aligns).to_string(),
            "(2, 1)"
        );
        assert_eq!(
            count_aligns(StrAlignType::InRepeat, &aligns).to_string(),
            "(3, 1)"
        );
        assert_eq!(
            count_aligns(StrAlignType::Outside, &aligns).to_string(),
            "(0, 2)"
        );
        assert_eq!(
            count_aligns(StrAlignType::Flanking, &aligns).to_string(),
            "()"
        );
    }
}
