//! Reads, read ids and linear alignment information (port of `core/Read.{hh,cpp}`).

use std::fmt;

use crate::{Error, Result};
use graphtools::graphutils::sequence_operations::reverse_complement;

/// The read name shared by both mates of a fragment.
pub type FragmentId = String;

/// Which mate of a fragment a read is (`core/Read.hh:42-46`); mate 1 is the read with the `BAM_FREAD1` flag.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum MateNumber {
    FirstMate = 1,
    SecondMate = 2,
}

/// Fragment id plus mate number (`core/Read.hh:48-85`).
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ReadId {
    fragment_id: FragmentId,
    mate_number: MateNumber,
}

impl ReadId {
    /// Fails on an empty fragment id (`core/Read.hh:51-59`).
    pub fn new(fragment_id: FragmentId, mate_number: MateNumber) -> Result<Self> {
        if fragment_id.is_empty() {
            return Err(Error::msg("Encountered an empty fragment id"));
        }
        Ok(Self {
            fragment_id,
            mate_number,
        })
    }

    /// The read name.
    pub fn fragment_id(&self) -> &str {
        &self.fragment_id
    }

    /// Mate 1 or 2.
    pub fn mate_number(&self) -> MateNumber {
        self.mate_number
    }
}

impl fmt::Display for ReadId {
    /// "fragment/mate" (`core/Read.cpp:71-75`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}/{}", self.fragment_id, self.mate_number as i32)
    }
}

/// A read's id, bases (lowercase where the base quality is low) and orientation (`core/Read.hh:89-126`).
#[derive(Debug, Clone)]
pub struct Read {
    read_id: ReadId,
    sequence: String,
    is_reversed: bool,
}

impl Read {
    /// Fails on an empty sequence (`core/Read.hh:92-104`).
    pub fn new(read_id: ReadId, sequence: String, is_reversed: bool) -> Result<Self> {
        if sequence.is_empty() {
            return Err(Error::msg(format!("Encountered empty query for {read_id}")));
        }
        Ok(Self {
            read_id,
            sequence,
            is_reversed,
        })
    }

    /// The read's id.
    pub fn read_id(&self) -> &ReadId {
        &self.read_id
    }

    /// The read name.
    pub fn fragment_id(&self) -> &str {
        self.read_id.fragment_id()
    }

    /// Mate 1 or 2.
    pub fn mate_number(&self) -> MateNumber {
        self.read_id.mate_number()
    }

    /// The bases.
    pub fn sequence(&self) -> &str {
        &self.sequence
    }

    /// Whether this is mate 1.
    pub fn is_first_mate(&self) -> bool {
        self.mate_number() == MateNumber::FirstMate
    }

    /// Whether this is mate 2.
    pub fn is_second_mate(&self) -> bool {
        self.mate_number() == MateNumber::SecondMate
    }

    /// Whether the read is reverse-complemented relative to the direction it was sequenced in.
    pub fn is_reversed(&self) -> bool {
        self.is_reversed
    }

    /// Reverse-complements the bases and flips the orientation flag (`core/Read.hh:117-121`).
    pub fn reverse_complement(&mut self) {
        self.sequence = reverse_complement(&self.sequence);
        self.is_reversed = !self.is_reversed;
    }
}

impl PartialEq for Read {
    /// Reads are equal when their ids and bases are (`core/Read.cpp:33-38`); the orientation flag is not compared.
    fn eq(&self, other: &Self) -> bool {
        self.read_id == other.read_id && self.sequence == other.sequence
    }
}

impl fmt::Display for Read {
    /// "fragment/mate bases" (`core/Read.cpp:77-81`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {}", self.read_id, self.sequence)
    }
}

/// The read's alignment in the reads file (`core/Read.hh:128-143`).
#[derive(Debug, Clone)]
pub struct LinearAlignmentStats {
    pub chrom_id: i32,
    pub pos: i32,
    pub mapq: i32,
    pub mate_chrom_id: i32,
    pub mate_pos: i32,
    pub is_paired: bool,
    pub is_mapped: bool,
    pub is_mate_mapped: bool,
    pub is_supplementary_alignment: bool,
    pub is_secondary_alignment: bool,
    /// SAM flag 0x400
    pub is_flagged_as_duplicate: bool,
    /// SAM flag 0x200
    pub is_flagged_as_failing_quality_checks: bool,
    /// BAM-encoded CIGAR operations
    pub cigar: Vec<u32>,
}

impl Default for LinearAlignmentStats {
    fn default() -> Self {
        Self {
            chrom_id: -1,
            pos: -1,
            mapq: -1,
            mate_chrom_id: -1,
            mate_pos: -1,
            is_paired: false,
            is_mapped: false,
            is_mate_mapped: false,
            is_supplementary_alignment: false,
            is_secondary_alignment: false,
            is_flagged_as_duplicate: false,
            is_flagged_as_failing_quality_checks: false,
            cigar: Vec::new(),
        }
    }
}

/// A read with its linear alignment (`core/Read.hh:175-184`).
#[derive(Debug, Clone)]
pub struct FullRead {
    pub r: Read,
    pub s: LinearAlignmentStats,
}

/// The mates of a fragment that were found (`core/Read.hh:186-199`).
#[derive(Debug, Clone, Default)]
pub struct FullReadPair {
    pub first_mate: Option<FullRead>,
    pub second_mate: Option<FullRead>,
}

#[cfg(test)]
mod tests {
    use super::*;

    // ReadTest.cpp

    #[test]
    fn typical_core_info_added_to_read() {
        let read_id = ReadId::new("frag1".to_string(), MateNumber::SecondMate).unwrap();
        let read = Read::new(read_id, "ATTC".to_string(), true).unwrap();
        assert_eq!("frag1", read.fragment_id());
        assert!(read.is_reversed());
    }

    #[test]
    fn sequence_reversed_reversed_flag_reversed() {
        let read_id = ReadId::new("frag1".to_string(), MateNumber::SecondMate).unwrap();
        let mut read = Read::new(read_id, "ATTCCG".to_string(), true).unwrap();
        assert_eq!("ATTCCG", read.sequence());
        assert!(read.is_reversed());
        read.reverse_complement();
        assert_eq!("CGGAAT", read.sequence());
        assert!(!read.is_reversed());
    }

    // Rust-only tests

    #[test]
    fn empty_ids_and_sequences_are_errors() {
        assert_eq!(
            ReadId::new(String::new(), MateNumber::FirstMate)
                .unwrap_err()
                .to_string(),
            "Encountered an empty fragment id"
        );
        let read_id = ReadId::new("frag1".to_string(), MateNumber::FirstMate).unwrap();
        assert_eq!(
            Read::new(read_id, String::new(), false)
                .unwrap_err()
                .to_string(),
            "Encountered empty query for frag1/1"
        );
    }

    #[test]
    fn reads_are_shown_with_their_id_and_sequence() {
        let read_id = ReadId::new("frag1".to_string(), MateNumber::FirstMate).unwrap();
        let read = Read::new(read_id, "ACGT".to_string(), false).unwrap();
        assert_eq!(read.to_string(), "frag1/1 ACGT");
    }
}
