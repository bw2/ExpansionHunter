//! Linear alignments (port of graph-tools `LinearAlignment.hh/.cpp`).

use std::cmp::Ordering;
use std::fmt;

use crate::cxx::stoi;
use crate::error::{Error, Result};
use crate::graphalign::operation::{decode_operation_type, Operation, OperationType};
use crate::graphalign::operation_operations::split_by_reference_length;

/// A linear alignment: a reference start position and the ordered alignment operations (port of graph-tools
/// `LinearAlignment.hh:32-97`). The C++ stores the start as `int32_t` but exposes it as `uint32_t`; here it is a
/// `u32`, compared as `i32` to keep the C++ ordering. The per-type base counts are computed on demand instead of
/// cached.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Alignment {
    reference_start: u32,
    operations: Vec<Operation>,
}

/// Port of graph-tools `LinearAlignment.cpp:84-105`. A length that is not followed by an operation code is ignored.
fn decode_cigar(cigar: &str) -> Result<Vec<Operation>> {
    let mut operations = Vec::new();
    let mut length_encoding_start = 0;
    for (index, &symbol) in cigar.as_bytes().iter().enumerate() {
        if symbol.is_ascii_alphabetic() {
            let operation_length = stoi(&cigar[length_encoding_start..index])? as u32;
            let operation_type = decode_operation_type(symbol)?;
            operations.push(Operation::new(operation_type, operation_length));
            length_encoding_start = index + 1;
        } else if !symbol.is_ascii_digit() {
            return Err(Error::new(format!("{cigar} is malformed CIGAR string")));
        }
    }
    Ok(operations)
}

impl Alignment {
    /// Port of graph-tools `LinearAlignment.hh:38-43`
    pub fn new(reference_start: u32, operations: Vec<Operation>) -> Self {
        Self {
            reference_start,
            operations,
        }
    }

    /// Decodes a CIGAR string such as `3M1X2D` (port of graph-tools `LinearAlignment.cpp:43-48`)
    pub fn from_cigar(reference_start: u32, cigar: &str) -> Result<Self> {
        Ok(Self::new(reference_start, decode_cigar(cigar)?))
    }

    /// Port of graph-tools `LinearAlignment.hh:45`
    pub fn operations(&self) -> &[Operation] {
        &self.operations
    }

    /// Port of graph-tools `LinearAlignment.hh:46`
    pub fn num_operations(&self) -> usize {
        self.operations.len()
    }

    /// Port of graph-tools `LinearAlignment.hh:49`
    pub fn reference_start(&self) -> u32 {
        self.reference_start
    }

    /// Port of graph-tools `LinearAlignment.hh:50`
    pub fn set_reference_start(&mut self, reference_start: u32) {
        self.reference_start = reference_start;
    }

    /// Query bases covered, summed with 32-bit wraparound as in C++ (port of graph-tools
    /// `LinearAlignment.cpp:107-115`)
    pub fn query_length(&self) -> u32 {
        self.operations.iter().fold(0u32, |query_span, operation| {
            query_span.wrapping_add(operation.query_length())
        })
    }

    /// Reference bases covered, summed with 32-bit wraparound as in C++ (port of graph-tools
    /// `LinearAlignment.cpp:117-125`)
    pub fn reference_length(&self) -> u32 {
        self.operations
            .iter()
            .fold(0u32, |reference_span, operation| {
                reference_span.wrapping_add(operation.reference_length())
            })
    }

    /// Total length of the operations of the given type (port of graph-tools `LinearAlignment.cpp:50-82`)
    fn count(&self, op_type: OperationType) -> usize {
        self.operations
            .iter()
            .filter(|operation| operation.op_type() == op_type)
            .map(|operation| operation.length() as usize)
            .sum()
    }

    /// Port of graph-tools `LinearAlignment.hh:63`
    pub fn num_matched(&self) -> usize {
        self.count(OperationType::Match)
    }

    /// Port of graph-tools `LinearAlignment.hh:67`
    pub fn num_deleted(&self) -> usize {
        self.count(OperationType::DeletionFromRef)
    }

    /// Port of graph-tools `LinearAlignment.cpp:127-135`
    pub fn generate_cigar(&self) -> String {
        self.operations
            .iter()
            .map(Operation::generate_cigar)
            .collect()
    }

    /// Splits off the part of the alignment at and after the given reference position and returns it; this alignment
    /// keeps the prefix. An operation that spans the position is split in two (port of graph-tools
    /// `LinearAlignment.cpp:137-194`). On error the alignment is unchanged.
    pub fn split_at_reference_position(&mut self, reference_position: usize) -> Result<Alignment> {
        let end_of_reference_positions =
            self.reference_start.wrapping_add(self.reference_length()) as usize;
        if reference_position == 0 || end_of_reference_positions <= reference_position {
            return Err(Error::new(format!(
                "Cannot split {self} at reference position {reference_position}"
            )));
        }

        let mut first_unused_position = self.reference_start as usize;
        let mut operation_index = 0;
        while operation_index < self.operations.len() {
            let first_unused_position_after_applying_operation = first_unused_position
                + self.operations[operation_index].reference_length() as usize;
            if first_unused_position_after_applying_operation > reference_position {
                break;
            }
            operation_index += 1;
            first_unused_position = first_unused_position_after_applying_operation;
        }

        if first_unused_position == reference_position {
            let suffix_operations = self.operations.split_off(operation_index);
            return Ok(Alignment::new(
                first_unused_position as u32,
                suffix_operations,
            ));
        }

        // Wraps like the C++ size_t arithmetic when the alignment starts after the split position, which makes the
        // operation split fail
        let first_piece_reference_length =
            reference_position.wrapping_sub(first_unused_position) as u32;
        let (prefix, suffix) = split_by_reference_length(
            &self.operations[operation_index],
            first_piece_reference_length,
        )?;

        let mut suffix_operations = Vec::with_capacity(self.operations.len() - operation_index);
        suffix_operations.push(suffix);
        suffix_operations.extend_from_slice(&self.operations[operation_index + 1..]);
        self.operations.truncate(operation_index);
        self.operations.push(prefix);
        Ok(Alignment::new(reference_position as u32, suffix_operations))
    }
}

/// Orders by reference start (as the C++ `int32_t`), then the operations lexicographically (port of graph-tools
/// `LinearAlignment.cpp:202-210`)
impl Ord for Alignment {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.reference_start as i32)
            .cmp(&(other.reference_start as i32))
            .then_with(|| self.operations.cmp(&other.operations))
    }
}

impl PartialOrd for Alignment {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Port of graph-tools `LinearAlignment.cpp:212-221`
impl fmt::Display for Alignment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Ref start: {}, ", self.reference_start)?;
        for operation in &self.operations {
            write!(f, "{operation}")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Port of graph-tools tests/LinearAlignmentTest.cpp

    fn op(cigar: &str) -> Operation {
        Operation::from_cigar(cigar).unwrap()
    }

    fn aln(reference_start: u32, cigar: &str) -> Alignment {
        Alignment::from_cigar(reference_start, cigar).unwrap()
    }

    #[test]
    fn alignment_initialization_typical_cigar_string_alignment_created() {
        let alignment = aln(3, "3M1X2N2D2M3I1M10S");
        let operations = vec![
            op("3M"),
            op("1X"),
            op("2N"),
            op("2D"),
            op("2M"),
            op("3I"),
            op("1M"),
            op("10S"),
        ];

        let expected_alignment = Alignment::new(3, operations);
        assert_eq!(expected_alignment, alignment);
    }

    #[test]
    fn getting_alignment_spans_typical_alignment_query_andreference_spans_obtained() {
        let alignment = aln(3, "3M1X2M2D2M3I1M10S");
        assert_eq!(22, alignment.query_length());
        assert_eq!(11, alignment.reference_length());
    }

    #[test]
    fn encoding_alignment_typical_alignment_cigar_string_obtained() {
        let cigar_string = "3M1X2N2D2M3I1M10S";
        let alignment = aln(3, cigar_string);

        assert_eq!(cigar_string, alignment.generate_cigar());
    }

    #[test]
    fn splitting_alignment_split_position_between_operations_pefix_and_suffix_alignments() {
        // query: -AATTCGTT--TTGGGTCCCCCCCCCC
        //           ||| ||  ||   |
        //   ref: CCCTTCCNNAATT---T----------

        let mut alignment = aln(3, "2S3M1X2N2D2M3I1M10S");

        let suffix = alignment.split_at_reference_position(13).unwrap();

        assert_eq!(aln(3, "2S3M1X2N2D2M3I"), alignment);
        assert_eq!(aln(13, "1M10S"), suffix);
    }

    #[test]
    fn splitting_alignment_operation_overlaps_split_position_prefix_and_suffix_alignments() {
        let mut alignment = aln(0, "4M1I4M");

        let suffix = alignment.split_at_reference_position(5).unwrap();

        assert_eq!(alignment, aln(0, "4M1I1M"));
        assert_eq!(suffix, aln(5, "3M"));
    }

    #[test]
    fn splitting_alignment_typical_alignments_alignment_stats_updated() {
        // query: -AATTCGTT--T TGGGTCCCCCCCCCC
        //           ||| ||  | |   |
        //   ref: CCCTTCCNNAAT T---T----------

        let mut alignment = aln(3, "2S3M1X2M2D2M3I1M10S");
        alignment.split_at_reference_position(12).unwrap();

        assert_eq!(6, alignment.num_matched());
        assert_eq!(2, alignment.num_deleted());
    }

    #[test]
    fn splitting_alignment_invalid_split_position_exception_thrown() {
        let mut alignment = aln(0, "3M");
        assert!(alignment.split_at_reference_position(0).is_err());
        assert!(alignment.split_at_reference_position(3).is_err());
        assert!(alignment.split_at_reference_position(4).is_err());
    }

    // Not in the C++ suite: CIGAR decoding errors, split errors and ordering

    #[test]
    fn decoding_cigar_follows_cpp_rules() {
        assert_eq!(
            "3M2[ is malformed CIGAR string",
            Alignment::from_cigar(0, "3M2[").unwrap_err().message()
        );
        assert_eq!("stoi", Alignment::from_cigar(0, "M").unwrap_err().message());
        assert_eq!(
            "stoi",
            Alignment::from_cigar(0, "99999999999M")
                .unwrap_err()
                .message()
        );
        assert_eq!(
            "90 is unknown CIGAR operation",
            Alignment::from_cigar(0, "3Z").unwrap_err().message()
        );
        // Trailing digits without an operation code are dropped
        assert_eq!(aln(0, "3M"), aln(0, "3M5"));
        assert_eq!(0, aln(0, "").num_operations());
    }

    #[test]
    fn splitting_before_alignment_start_fails_and_leaves_alignment_unchanged() {
        let mut alignment = aln(5, "3M");
        assert_eq!(
            "Cannot split Ref start: 5, 3M at reference position 0",
            alignment
                .split_at_reference_position(0)
                .unwrap_err()
                .message()
        );
        assert!(alignment.split_at_reference_position(3).is_err());
        assert_eq!(aln(5, "3M"), alignment);
    }

    #[test]
    fn alignments_are_ordered_by_start_then_operations() {
        assert!(aln(1, "5M") < aln(2, "1M"));
        assert!(aln(1, "1M1X") < aln(1, "1M1I"));
        assert!(aln(1, "1M") < aln(1, "1M1S"));
    }
}
