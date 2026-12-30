//! Consistency checks and splitting of single operations (port of graph-tools `OperationOperations.hh/.cpp`).

use crate::error::{Error, Result};
use crate::graphalign::operation::{Operation, OperationType};
use crate::graphutils::base_matching::{
    check_if_reference_and_query_sequences_match, check_if_reference_base_matches_query_base,
};

/// Checks if the operation is consistent with the given reference and query pieces (port of graph-tools
/// `OperationOperations.cpp:32-97`)
pub fn check_consistency(operation: &Operation, reference: &str, query: &str) -> bool {
    let length = operation.length() as usize;
    let is_query_full_length = query.len() == length;
    let is_ref_full_length = reference.len() == length;

    match operation.op_type() {
        OperationType::Match => {
            is_query_full_length && check_if_reference_and_query_sequences_match(reference, query)
        }
        OperationType::Mismatch => {
            is_query_full_length
                && query.len() == reference.len()
                && !reference
                    .bytes()
                    .zip(query.bytes())
                    .any(|(reference_base, query_base)| {
                        check_if_reference_base_matches_query_base(reference_base, query_base)
                    })
        }
        OperationType::MissingBases => {
            query.len() == reference.len()
                && is_query_full_length
                && query.bytes().all(|base| base == b'N')
        }
        OperationType::DeletionFromRef => {
            query.is_empty() && !reference.is_empty() && is_ref_full_length
        }
        OperationType::InsertionToRef | OperationType::Softclip => {
            !query.is_empty() && reference.is_empty() && is_query_full_length
        }
    }
}

/// Splits an operation into a prefix with the given reference length and the remaining suffix (port of graph-tools
/// `OperationOperations.cpp:99-114`)
pub fn split_by_reference_length(
    operation: &Operation,
    prefix_reference_length: u32,
) -> Result<(Operation, Operation)> {
    if prefix_reference_length == 0 || operation.reference_length() <= prefix_reference_length {
        return Err(Error::new(format!(
            "{operation} cannot be split by reference length {prefix_reference_length}"
        )));
    }

    let suffix_reference_length = operation.reference_length() - prefix_reference_length;
    Ok((
        Operation::new(operation.op_type(), prefix_reference_length),
        Operation::new(operation.op_type(), suffix_reference_length),
    ))
}

/// Appends an operation, extending the last one if it has the same type (port of graph-tools
/// `PinnedDagAligner.hh:90-100`)
pub(crate) fn append_operation(
    op_type: OperationType,
    length: u32,
    operations: &mut Vec<Operation>,
) {
    match operations.last_mut() {
        Some(last) if last.op_type() == op_type => {
            *last = Operation::new(op_type, last.length().wrapping_add(length));
        }
        _ => operations.push(Operation::new(op_type, length)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Port of graph-tools tests/OperationOperationsTest.cpp

    fn op(cigar: &str) -> Operation {
        Operation::from_cigar(cigar).unwrap()
    }

    #[test]
    fn checking_consistency_match_operation_consistency_checked() {
        assert!(check_consistency(&op("3M"), "ATC", "ATC"));
        assert!(check_consistency(&op("4M"), "ATBB", "AtcG"));
        assert!(!check_consistency(&op("4M"), "AYAA", "AAAA"));
        assert!(!check_consistency(&op("4M"), "ATC", "AAAA"));
        assert!(!check_consistency(&op("4M"), "AAA", "AAA"));
    }

    #[test]
    fn checking_consistency_mismatch_operation_consistency_checked() {
        assert!(check_consistency(&op("2X"), "TR", "AT"));
        assert!(!check_consistency(&op("2X"), "TT", "AT"));
        assert!(!check_consistency(&op("2X"), "A", "AT"));
        assert!(!check_consistency(&op("1X"), "W", "T"));
    }

    #[test]
    fn checking_consistency_insertion_operation_consistency_checked() {
        assert!(check_consistency(&op("4I"), "", "ATTG"));
        assert!(!check_consistency(&op("2I"), "T", "AA"));
    }

    #[test]
    fn checking_consistency_deletion_operation_consistency_checked() {
        assert!(check_consistency(&op("3D"), "TRR", ""));
        assert!(!check_consistency(&op("4D"), "", "AAA"));
        assert!(!check_consistency(&op("4D"), "", ""));
    }

    #[test]
    fn checking_consistency_missing_bases_operation_consistency_checked() {
        assert!(check_consistency(&op("3N"), "AAN", "NNN"));
        assert!(!check_consistency(&op("4N"), "NNN", "NNN"));
        assert!(!check_consistency(&op("2N"), "NT", "NT"));
        assert!(!check_consistency(&op("3N"), "NNN", "NNA")); // Reference N means degenerate base, not missing base
    }

    #[test]
    fn checking_consistency_softclip_operation_consistency_checked() {
        assert!(check_consistency(&op("2S"), "", "AA"));
        assert!(!check_consistency(&op("2S"), "", "TTT"));
        assert!(!check_consistency(&op("2S"), "T", "TT"));
    }

    #[test]
    fn splitting_operations_match_operation_split() {
        let operation_parts = split_by_reference_length(&op("3M"), 1).unwrap();
        assert_eq!(op("1M"), operation_parts.0);
        assert_eq!(op("2M"), operation_parts.1);
    }

    #[test]
    fn splitting_operations_mismatch_operation_split() {
        let operation_parts = split_by_reference_length(&op("4X"), 3).unwrap();
        assert_eq!(op("3X"), operation_parts.0);
        assert_eq!(op("1X"), operation_parts.1);
    }

    #[test]
    fn splitting_operations_missing_base_operation_exception_thrown() {
        // Despite the C++ test name, the split succeeds
        let operation_parts = split_by_reference_length(&op("7N"), 4).unwrap();
        assert_eq!(op("4N"), operation_parts.0);
        assert_eq!(op("3N"), operation_parts.1);
    }

    #[test]
    fn splitting_operations_deletion_operation_split() {
        let operation_parts = split_by_reference_length(&op("5D"), 2).unwrap();
        assert_eq!(op("2D"), operation_parts.0);
        assert_eq!(op("3D"), operation_parts.1);
    }

    #[test]
    fn splitting_operations_insertion_operation_exception_thrown() {
        assert!(split_by_reference_length(&op("7I"), 2).is_err());
    }

    #[test]
    fn splitting_operations_softclip_operation_exception_thrown() {
        assert!(split_by_reference_length(&op("10S"), 2).is_err());
    }

    #[test]
    fn splitting_operations_invalid_reference_length_exception_thrown() {
        let operation = op("3M");
        assert!(split_by_reference_length(&operation, 0).is_err());
        assert!(split_by_reference_length(&operation, 3).is_err());
        assert_eq!(
            "3M cannot be split by reference length 4",
            split_by_reference_length(&operation, 4)
                .unwrap_err()
                .message()
        );
    }
}
