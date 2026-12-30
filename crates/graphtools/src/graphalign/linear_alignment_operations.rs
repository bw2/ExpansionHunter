//! Operations on linear alignments (port of graph-tools `LinearAlignmentOperations.hh/.cpp`).

use crate::cxx::substr;
use crate::error::{Error, Result};
use crate::graphalign::linear_alignment::Alignment;
use crate::graphalign::operation::{Operation, OperationType};
use crate::graphalign::operation_operations;

/// Checks if the alignment spans the whole query, fits in the reference, and every operation is consistent with its
/// pieces of the sequences (port of graph-tools `LinearAlignmentOperations.cpp:38-67`)
pub fn check_consistency(alignment: &Alignment, reference: &str, query: &str) -> bool {
    let does_alignment_span_whole_query = alignment.query_length() as usize == query.len();
    let is_alignment_within_reference = alignment
        .reference_start()
        .wrapping_add(alignment.reference_length())
        as usize
        <= reference.len();

    if !does_alignment_span_whole_query || !is_alignment_within_reference {
        return false;
    }

    operation_pieces(alignment, reference, query).all(
        |(operation, reference_piece, query_piece)| {
            operation_operations::check_consistency(operation, reference_piece, query_piece)
        },
    )
}

/// Each operation with its pieces of the reference and the query, cut when the iterator reaches it. Panics on an
/// operation that starts past the end of either sequence.
fn operation_pieces<'a, 's>(
    alignment: &'a Alignment,
    reference: &'s str,
    query: &'s str,
) -> impl Iterator<Item = (&'a Operation, &'s str, &'s str)> {
    let mut query_pos = 0u32;
    let mut ref_pos = alignment.reference_start();
    alignment.operations().iter().map(move |operation| {
        let reference_piece = substr(
            reference,
            ref_pos as usize,
            operation.reference_length() as usize,
        );
        let query_piece = substr(query, query_pos as usize, operation.query_length() as usize);
        query_pos = query_pos.wrapping_add(operation.query_length());
        ref_pos = ref_pos.wrapping_add(operation.reference_length());
        (operation, reference_piece, query_piece)
    })
}

/// Splits the reference and the query into the (reference, query) pieces of each operation (port of graph-tools
/// `LinearAlignmentOperations.cpp:69-87`)
///
/// # Panics
///
/// If an operation starts past the end of either sequence (C++ throws `std::out_of_range`).
pub fn get_sequences_for_each_operation<'a>(
    alignment: &Alignment,
    reference: &'a str,
    query: &'a str,
) -> Vec<(&'a str, &'a str)> {
    operation_pieces(alignment, reference, query)
        .map(|(_, reference_piece, query_piece)| (reference_piece, query_piece))
        .collect()
}

fn is_softclip(operation: Option<&Operation>) -> bool {
    operation.is_some_and(|operation| operation.op_type() == OperationType::Softclip)
}

/// Checks if two alignments are bookended: the first ends where the second starts, and neither has a soft clip at
/// the junction unless one of them is entirely soft-clipped (port of graph-tools
/// `LinearAlignmentOperations.cpp:89-114`). An alignment without operations (undefined behavior in C++) counts as not
/// ending or starting with a soft clip.
pub fn check_if_bookended(first_alignment: &Alignment, second_alignment: &Alignment) -> bool {
    let position_after_first_alignment_end = first_alignment
        .reference_start()
        .wrapping_add(first_alignment.reference_length());
    if position_after_first_alignment_end != second_alignment.reference_start() {
        return false;
    }

    let is_first_alignment_ends_with_softclip = is_softclip(first_alignment.operations().last());
    let is_second_alignment_starts_with_softclip =
        is_softclip(second_alignment.operations().first());

    if is_first_alignment_ends_with_softclip || is_second_alignment_starts_with_softclip {
        let is_first_alignment_fully_softclipped =
            first_alignment.num_operations() == 1 && is_first_alignment_ends_with_softclip;
        let is_second_alignment_fully_softclipped =
            second_alignment.num_operations() == 1 && is_second_alignment_starts_with_softclip;

        return is_first_alignment_fully_softclipped || is_second_alignment_fully_softclipped;
    }

    true
}

/// Merges two bookended alignments, joining the boundary operations if they have the same type (port of graph-tools
/// `LinearAlignmentOperations.cpp:116-145`)
pub fn merge_alignments(
    first_alignment: &Alignment,
    second_alignment: &Alignment,
) -> Result<Alignment> {
    if !check_if_bookended(first_alignment, second_alignment) {
        return Err(Error::new(format!(
            "Alignments {first_alignment} and {second_alignment} are not bookended"
        )));
    }

    let mut operations =
        Vec::with_capacity(first_alignment.num_operations() + second_alignment.num_operations());
    operations.extend_from_slice(first_alignment.operations());
    if let Some((boundary_operation, rest)) = second_alignment.operations().split_first() {
        operation_operations::append_operation(
            boundary_operation.op_type(),
            boundary_operation.length(),
            &mut operations,
        );
        operations.extend_from_slice(rest);
    }

    Ok(Alignment::new(
        first_alignment.reference_start(),
        operations,
    ))
}

/// Linear-gap score: matches, mismatches and each inserted or deleted base score `match_score`, `mismatch_score` and
/// `gap_score`; soft clips and missing bases score 0. Arithmetic wraps at 32 bits as in C++ (port of graph-tools
/// `LinearAlignmentOperations.cpp:147-173`).
pub fn score_alignment(
    alignment: &Alignment,
    match_score: i32,
    mismatch_score: i32,
    gap_score: i32,
) -> i32 {
    alignment
        .operations()
        .iter()
        .fold(0i32, |score, operation| {
            let (base_score, num_bases) = match operation.op_type() {
                OperationType::Match => (match_score, operation.reference_length()),
                OperationType::Mismatch => (mismatch_score, operation.reference_length()),
                OperationType::InsertionToRef => (gap_score, operation.query_length()),
                OperationType::DeletionFromRef => (gap_score, operation.reference_length()),
                OperationType::Softclip | OperationType::MissingBases => (0, 0),
            };
            score.wrapping_add(base_score.wrapping_mul(num_bases as i32))
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    // Port of graph-tools tests/LinearAlignmentOperationsTest.cpp

    fn aln(reference_start: u32, cigar: &str) -> Alignment {
        Alignment::from_cigar(reference_start, cigar).unwrap()
    }

    #[test]
    fn checking_consistency_of_alignments_consistent_alignment_check_passed() {
        //   ref: CCCTTCCTTAATT---T----------
        //           ||| ||  ||   |
        // query: ---TTCGNN--TTGGGTCCCCCCCCCC
        let reference = "CCCTTCCTTAATTT";
        let query = "TTCGNNTTGGGTCCCCCCCCCC";

        let alignment = aln(3, "3M1X2N2D2M3I1M10S");

        assert!(check_consistency(&alignment, reference, query));
    }

    #[test]
    fn checking_consistency_of_alignments_inconsistent_alignment_check_failed() {
        let query = "AAAT";
        let reference = "AAAG";

        assert!(!check_consistency(&aln(0, "4M"), reference, query));
        assert!(!check_consistency(&aln(0, "3M1X2S"), reference, query));
        assert!(!check_consistency(&aln(0, "3M2X"), reference, query));
        assert!(!check_consistency(&aln(0, "1M"), reference, query));
    }

    #[test]
    fn getting_sequences_for_each_operation_typical_alignment_sequence_pairs() {
        //   ref: CCCTTCCTTAATT---T----------
        //           ||| ||  ||   |
        // query: ---TTCGNN--TTGGGTCCCCCCCCCC
        let reference = "CCCTTCCTTAATTT";
        let query = "TTCGNNTTGGGTCCCCCCCCCC";

        let alignment = aln(3, "3M1X2N2D2M3I1M10S");

        let expected_sequence_pieces = vec![
            ("TTC", "TTC"),
            ("C", "G"),
            ("TT", "NN"),
            ("AA", ""),
            ("TT", "TT"),
            ("", "GGG"),
            ("T", "T"),
            ("", "CCCCCCCCCC"),
        ];

        assert_eq!(
            expected_sequence_pieces,
            get_sequences_for_each_operation(&alignment, reference, query)
        );
    }

    #[test]
    fn checking_if_alignments_are_bookended_adjacent_alignments_are_bookended() {
        // CCCG--TAG
        //   ||  |||
        // ATCGATTAG
        assert!(check_if_bookended(&aln(2, "2S2M"), &aln(4, "2I3M")));
    }

    #[test]
    fn checking_if_alignments_are_bookended_non_adjacent_alignments_not_bookended() {
        // CCCG--TAG
        //   ||   ||
        // ATCGATTAG
        assert!(!check_if_bookended(&aln(2, "2S2M"), &aln(5, "2M")));
    }

    #[test]
    fn checking_if_alignments_are_bookended_first_alignment_ends_in_softclip_not_bookended() {
        assert!(!check_if_bookended(&aln(0, "2M2S"), &aln(2, "2M")));
    }

    #[test]
    fn checking_if_alignments_are_bookended_second_alignment_starts_in_softclip_not_bookended() {
        assert!(!check_if_bookended(&aln(0, "2M"), &aln(2, "2S2M")));
    }

    #[test]
    fn checking_if_alignments_are_bookended_one_of_the_alignments_entirely_softclipped_are_bookended(
    ) {
        assert!(check_if_bookended(&aln(0, "2M"), &aln(2, "4S")));
        assert!(check_if_bookended(&aln(0, "2M3S"), &aln(2, "4S")));
        assert!(check_if_bookended(&aln(0, "2S"), &aln(0, "2M")));
        assert!(check_if_bookended(&aln(0, "2S"), &aln(0, "1S2M")));
    }

    #[test]
    fn merging_alignments_not_bookendeded_alignments_exception_thrown() {
        assert_eq!(
            "Alignments Ref start: 0, 2M and Ref start: 3, 1M are not bookended",
            merge_alignments(&aln(0, "2M"), &aln(3, "1M"))
                .unwrap_err()
                .message()
        );
    }

    #[test]
    fn merging_alignments_alignments_with_different_boundary_operations_merged() {
        // CCCG--TAG
        //   ||  |||
        // ATCGATTAG
        let merged_alignment = merge_alignments(&aln(2, "2S2M"), &aln(4, "2I3M")).unwrap();
        assert_eq!(aln(2, "2S2M2I3M"), merged_alignment);
    }

    #[test]
    fn merging_alignments_alignments_with_same_boundary_operation_merged() {
        // CCCG---TAG
        //   ||   |||
        // ATCGATGTAG
        assert_eq!(
            aln(2, "2S2M3I3M"),
            merge_alignments(&aln(2, "2S2M1I"), &aln(4, "2I3M")).unwrap()
        );
        assert_eq!(
            aln(0, "2M7S"),
            merge_alignments(&aln(0, "2M3S"), &aln(2, "4S")).unwrap()
        );
        assert_eq!(
            aln(0, "3S2M"),
            merge_alignments(&aln(0, "2S"), &aln(0, "1S2M")).unwrap()
        );
    }

    #[test]
    fn scoring_alignment_typical_alignment_scored() {
        let alignment = aln(3, "2S3M1X2N2D2M3I1M10S");
        let match_score = 1;
        let mismatch_score = -2;
        let gap_score = -3;

        //  2S    3M       1X    2N       2D    2M       3I    1M    10S
        // 2*0 + 3*1 + 1*(-2) + 2*0 + 2*(-3) + 2*1 + 3*(-3) + 1*1 + 10*0 = -11
        let score = score_alignment(&alignment, match_score, mismatch_score, gap_score);

        assert_eq!(-11, score);
    }

    // Not in the C++ suite: alignments without operations and the default aligner scores

    #[test]
    fn empty_alignments_have_no_boundary_operation() {
        assert!(check_if_bookended(&aln(2, ""), &aln(2, "3M")));
        assert_eq!(
            aln(2, "3M"),
            merge_alignments(&aln(2, ""), &aln(2, "3M")).unwrap()
        );
        assert_eq!(
            aln(2, "3M"),
            merge_alignments(&aln(2, "3M"), &aln(5, "")).unwrap()
        );
    }

    #[test]
    fn scoring_with_aligner_parameters() {
        use crate::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
        let parameters = LinearAlignmentParameters::default();
        // 10 matches, 1 mismatch, 1 deleted base, 2 inserted bases, soft clips free
        let score = score_alignment(
            &aln(0, "3S5M1X1D2I5M2S"),
            parameters.match_score,
            parameters.mismatch_score,
            parameters.gap_open_score,
        );
        assert_eq!(50 - 4 - 8 - 16, score);
    }
}
