//! Substitution scores of the DAG aligner (port of graph-tools `dagAligner/BaseMatchingPenaltyMatrix.hh`, and of the
//! test-only `FixedPenaltyMatrix` from `dagAligner/PenaltyMatrix.hh`).

use super::details::Score;
use crate::graphutils::base_matching::{
    codes, QUERY_BASE_ENCODING_TABLE, REFERENCE_BASE_ENCODING_TABLE,
    REFERENCE_QUERY_CODE_MATCH_LOOKUP_TABLE,
};

/// Scores a query character against a target character, after both are translated to small codes
pub(crate) trait PenaltyMatrix {
    /// Largest target character code (the C++ `TARGET_CHAR_MAX_`); must be below 32
    const TARGET_CHAR_MAX: u8;

    fn translate_query(base: u8) -> u8;
    fn translate_target(base: u8) -> u8;
    fn score(&self, query_char: u8, target_char: u8) -> Score;
    fn is_match(&self, query_char: u8, target_char: u8) -> bool;
}

/// Match or mismatch score by graph-tools base matching: degenerate reference bases match the bases they stand for,
/// and query bases other than A, C, G and T mismatch everything (port of graph-tools
/// `BaseMatchingPenaltyMatrix.hh:34-115`)
#[derive(Debug, Clone)]
pub(crate) struct BaseMatchingPenaltyMatrix {
    /// Indexed by reference code, then query code
    matrix: [[Score; 5]; 16],
}

impl BaseMatchingPenaltyMatrix {
    /// Port of graph-tools `BaseMatchingPenaltyMatrix.hh:45-58`
    pub(crate) fn new(match_score: Score, mismatch_score: Score) -> Self {
        let matrix = REFERENCE_QUERY_CODE_MATCH_LOOKUP_TABLE.map(|row| {
            row.map(|is_match| {
                if is_match {
                    match_score
                } else {
                    mismatch_score
                }
            })
        });
        Self { matrix }
    }
}

impl PenaltyMatrix for BaseMatchingPenaltyMatrix {
    const TARGET_CHAR_MAX: u8 = codes::MAX_REFERENCE_BASE_CODE as u8;

    fn translate_query(base: u8) -> u8 {
        QUERY_BASE_ENCODING_TABLE[usize::from(base)]
    }

    fn translate_target(base: u8) -> u8 {
        REFERENCE_BASE_ENCODING_TABLE[usize::from(base)]
    }

    /// The C++ range checks cannot fail on translated codes; an out-of-range code panics here (port of graph-tools
    /// `BaseMatchingPenaltyMatrix.hh:60-72`)
    fn score(&self, query_char: u8, target_char: u8) -> Score {
        self.matrix[usize::from(target_char)][usize::from(query_char)]
    }

    /// Port of graph-tools `BaseMatchingPenaltyMatrix.hh:74-77`
    fn is_match(&self, query_char: u8, target_char: u8) -> bool {
        REFERENCE_QUERY_CODE_MATCH_LOOKUP_TABLE[usize::from(target_char)][usize::from(query_char)]
    }
}

/// Fixed match and mismatch scores over A, C, G, T, N and X, where N matches everything (port of graph-tools
/// `PenaltyMatrix.hh:143-223` with `matchQueryN = matchTargetN = true`, the only instantiation the tests use)
#[cfg(test)]
#[derive(Debug, Clone)]
pub(crate) struct FixedPenaltyMatrix {
    match_score: Score,
    mismatch_score: Score,
}

#[cfg(test)]
impl FixedPenaltyMatrix {
    const A: u8 = 0;
    const C: u8 = 1;
    const G: u8 = 2;
    const T: u8 = 3;
    const N: u8 = 4;
    const X: u8 = 5;

    pub(crate) fn new(match_score: Score, mismatch_score: Score) -> Self {
        Self {
            match_score,
            mismatch_score,
        }
    }

    /// The C++ `TRANSLATION_TABLE_`: A, C, G, T and X in either case; everything else is N
    fn translate(base: u8) -> u8 {
        match base.to_ascii_uppercase() {
            b'A' => Self::A,
            b'C' => Self::C,
            b'G' => Self::G,
            b'T' => Self::T,
            b'X' => Self::X,
            _ => Self::N,
        }
    }
}

#[cfg(test)]
impl PenaltyMatrix for FixedPenaltyMatrix {
    const TARGET_CHAR_MAX: u8 = Self::X;

    fn translate_query(base: u8) -> u8 {
        Self::translate(base)
    }

    fn translate_target(base: u8) -> u8 {
        Self::translate(base)
    }

    fn score(&self, query_char: u8, target_char: u8) -> Score {
        if self.is_match(query_char, target_char) {
            self.match_score
        } else {
            self.mismatch_score
        }
    }

    fn is_match(&self, query_char: u8, target_char: u8) -> bool {
        query_char == target_char || query_char == Self::N || target_char == Self::N
    }
}
