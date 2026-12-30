//! Scores for linear sequence alignment (port of graph-tools `LinearAlignmentParameters.hh`).

/// Scores for linear sequence alignment; the defaults are match +5, mismatch -4, gap open -8, gap extend -2 (port
/// of graph-tools `LinearAlignmentParameters.hh:28-49`)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LinearAlignmentParameters {
    pub match_score: i32,
    pub mismatch_score: i32,
    pub gap_open_score: i32,
    pub gap_extend_score: i32,
}

impl LinearAlignmentParameters {
    /// The scores must satisfy `match >= 0` and `mismatch, gap open, gap extend <= 0`; like the C++ `assert`, this is
    /// checked only with `debug_assertions` (port of graph-tools `LinearAlignmentParameters.hh:31-43`)
    pub fn new(
        match_score: i32,
        mismatch_score: i32,
        gap_open_score: i32,
        gap_extend_score: i32,
    ) -> Self {
        debug_assert!(
            0 <= match_score && mismatch_score <= 0 && gap_open_score <= 0 && gap_extend_score <= 0,
            "invalid linear alignment scores"
        );
        Self {
            match_score,
            mismatch_score,
            gap_open_score,
            gap_extend_score,
        }
    }
}

impl Default for LinearAlignmentParameters {
    fn default() -> Self {
        Self::new(5, -4, -8, -2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_scores_match_cpp() {
        let parameters = LinearAlignmentParameters::default();
        assert_eq!(
            (5, -4, -8, -2),
            (
                parameters.match_score,
                parameters.mismatch_score,
                parameters.gap_open_score,
                parameters.gap_extend_score
            )
        );
    }
}
