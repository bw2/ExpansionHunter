//! Single alignment operations (port of graph-tools `Operation.hh/.cpp`).

use std::fmt;

use crate::cxx::stoi;
use crate::error::{Error, Result};

/// Alignment operation types, in the C++ declaration order, which defines their ordering (port of graph-tools
/// `Operation.hh:28-36`)
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum OperationType {
    Match,
    Mismatch,
    InsertionToRef,
    DeletionFromRef,
    Softclip,
    MissingBases,
}

impl OperationType {
    /// CIGAR code of the type (port of graph-tools `Operation.cpp:116-140`)
    pub fn code(self) -> char {
        match self {
            OperationType::Match => 'M',
            OperationType::Mismatch => 'X',
            OperationType::InsertionToRef => 'I',
            OperationType::DeletionFromRef => 'D',
            OperationType::Softclip => 'S',
            OperationType::MissingBases => 'N',
        }
    }
}

impl fmt::Display for OperationType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.code())
    }
}

/// Decodes a CIGAR operation code: M (exact match), X, I, D, S or N (port of graph-tools `Operation.cpp:49-68`)
pub fn decode_operation_type(type_encoding: u8) -> Result<OperationType> {
    match type_encoding {
        b'M' => Ok(OperationType::Match),
        b'N' => Ok(OperationType::MissingBases),
        b'X' => Ok(OperationType::Mismatch),
        b'I' => Ok(OperationType::InsertionToRef),
        b'D' => Ok(OperationType::DeletionFromRef),
        b'S' => Ok(OperationType::Softclip),
        // C++ formats the char with std::to_string, which prints its (signed) numeric value
        _ => Err(Error::new(format!(
            "{} is unknown CIGAR operation",
            type_encoding as i8
        ))),
    }
}

/// A single alignment operation. Ordered by type, then length (port of graph-tools `Operation.hh:39-62`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Operation {
    op_type: OperationType,
    length: u32,
}

impl Operation {
    /// Port of graph-tools `Operation.hh:42-46`
    pub fn new(op_type: OperationType, length: u32) -> Self {
        Self { op_type, length }
    }

    /// Decodes an operation such as `3M`. The length is parsed like `std::stoi` (leading whitespace and a sign are
    /// accepted, trailing characters ignored) and converted to `u32` as in C++ (port of graph-tools
    /// `Operation.cpp:70-75`).
    pub fn from_cigar(cigar: &str) -> Result<Self> {
        let Some((&type_encoding, _)) = cigar.as_bytes().split_last() else {
            return Err(Error::new(" is malformed CIGAR string"));
        };
        let op_type = decode_operation_type(type_encoding)?;
        // The type code is ASCII, so cutting it off leaves valid UTF-8
        let length = stoi(&cigar[..cigar.len() - 1])? as u32;
        Ok(Self { op_type, length })
    }

    /// Port of graph-tools `Operation.hh:49`
    pub fn op_type(&self) -> OperationType {
        self.op_type
    }

    /// Port of graph-tools `Operation.hh:50`
    pub fn length(&self) -> u32 {
        self.length
    }

    /// Port of graph-tools `Operation.cpp:77-89`
    pub fn reference_length(&self) -> u32 {
        match self.op_type {
            OperationType::Match
            | OperationType::Mismatch
            | OperationType::MissingBases
            | OperationType::DeletionFromRef => self.length,
            OperationType::InsertionToRef | OperationType::Softclip => 0,
        }
    }

    /// Port of graph-tools `Operation.cpp:91-104`
    pub fn query_length(&self) -> u32 {
        match self.op_type {
            OperationType::Match
            | OperationType::Mismatch
            | OperationType::MissingBases
            | OperationType::InsertionToRef
            | OperationType::Softclip => self.length,
            OperationType::DeletionFromRef => 0,
        }
    }

    /// Port of graph-tools `Operation.cpp:38-47`
    pub fn generate_cigar(&self) -> String {
        self.to_string()
    }
}

/// Port of graph-tools `Operation.cpp:142-146`
impl fmt::Display for Operation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}{}", self.length, self.op_type)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Port of graph-tools tests/OperationTest.cpp

    fn op(cigar: &str) -> Operation {
        Operation::from_cigar(cigar).unwrap()
    }

    #[test]
    fn initializing_operations_typical_operations_query_and_reference_spans_obtained() {
        let cases = [
            ("3M", OperationType::Match, 3, 3),
            ("4X", OperationType::Mismatch, 4, 4),
            ("5D", OperationType::DeletionFromRef, 0, 5),
            ("7I", OperationType::InsertionToRef, 7, 0),
            ("10S", OperationType::Softclip, 10, 0),
            ("7N", OperationType::MissingBases, 7, 7),
        ];
        for (cigar, op_type, query_length, reference_length) in cases {
            let operation = op(cigar);
            assert_eq!(op_type, operation.op_type());
            assert_eq!(query_length, operation.query_length());
            assert_eq!(reference_length, operation.reference_length());
        }
    }

    #[test]
    fn encoding_operation_typical_operations_cigar_string_obtained() {
        assert_eq!(
            "3M",
            Operation::new(OperationType::Match, 3).generate_cigar()
        );
        assert_eq!(
            "4X",
            Operation::new(OperationType::Mismatch, 4).generate_cigar()
        );
        assert_eq!(
            "5D",
            Operation::new(OperationType::DeletionFromRef, 5).generate_cigar()
        );
        assert_eq!(
            "7I",
            Operation::new(OperationType::InsertionToRef, 7).generate_cigar()
        );
        assert_eq!(
            "10S",
            Operation::new(OperationType::Softclip, 10).generate_cigar()
        );
        assert_eq!(
            "7N",
            Operation::new(OperationType::MissingBases, 7).generate_cigar()
        );
    }

    // Not in the C++ suite: decoding errors, stoi prefix semantics and ordering

    #[test]
    fn decoding_follows_cpp_conversion_rules() {
        assert_eq!(
            "90 is unknown CIGAR operation",
            Operation::from_cigar("3Z").unwrap_err().message()
        );
        assert!(Operation::from_cigar("").is_err());
        assert_eq!("stoi", Operation::from_cigar("M").unwrap_err().message());
        assert_eq!(op("3M"), op(" 3M"));
        assert_eq!(op("3M"), op("3xM"));
        assert_eq!(u32::MAX - 2, op("-3M").length());
    }

    #[test]
    fn operations_are_ordered_by_type_then_length() {
        assert!(op("9M") < op("1X"));
        assert!(op("1X") < op("1I"));
        assert!(op("1I") < op("1D"));
        assert!(op("1D") < op("1S"));
        assert!(op("1S") < op("1N"));
        assert!(op("2M") < op("3M"));
    }
}
