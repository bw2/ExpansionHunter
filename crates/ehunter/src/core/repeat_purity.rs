//! Flat comparison of a sequence with a perfect repeat of a motif (port of `core/RepeatPurity.{hh,cpp}`).

use graphtools::graphutils::base_matching::check_if_reference_base_matches_query_base;

/// Result of comparing a sequence with a perfect repeat of a motif (`core/RepeatPurity.hh:28-32`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct RepeatSequencePurity {
    /// Bases of the sequence that match the motif base at the same phase.
    pub matched_bases: i64,
    /// Length of the sequence.
    pub total_bases: i64,
}

/// Counts the bases of `sequence` that match a perfect repeat of `motif` anchored at its first base (base i is compared
/// with motif base i % motif length). Port of `computeRepeatSequencePurity` (`core/RepeatPurity.cpp:30-50`).
///
/// The motif may contain IUPAC codes, which match every base they stand for. Case is ignored, so soft-masked reference
/// still matches; a sequence base other than A, C, G or T (e.g. N) never matches. Returns {0, 0} for an empty motif.
/// This is a gap-free comparison: an indel shifts the phase of every later base.
pub fn compute_repeat_sequence_purity(sequence: &str, motif: &str) -> RepeatSequencePurity {
    let motif = motif.as_bytes();
    if motif.is_empty() {
        return RepeatSequencePurity::default();
    }
    let matched_bases = sequence
        .bytes()
        .enumerate()
        .filter(|&(index, base)| {
            check_if_reference_base_matches_query_base(
                motif[index % motif.len()].to_ascii_uppercase(),
                base,
            )
        })
        .count();
    RepeatSequencePurity {
        matched_bases: matched_bases as i64,
        total_bases: sequence.len() as i64,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // RepeatPurityTest.cpp

    #[test]
    fn perfect_repeat_all_bases_match() {
        let purity = compute_repeat_sequence_purity("CAGCAGCAGCAG", "CAG");
        assert_eq!(purity.matched_bases, 12);
        assert_eq!(purity.total_bases, 12);
    }

    #[test]
    fn partial_trailing_motif_counted_against_phase() {
        // "CAGCA" = perfect "CAG" plus the first two bases of the next motif copy; all 5 match.
        let purity = compute_repeat_sequence_purity("CAGCA", "CAG");
        assert_eq!(purity.matched_bases, 5);
        assert_eq!(purity.total_bases, 5);
    }

    #[test]
    fn single_substitution_one_mismatch() {
        // Position 4 (second copy, offset 1) is T instead of A.
        let purity = compute_repeat_sequence_purity("CAGCTGCAG", "CAG");
        assert_eq!(purity.matched_bases, 8);
        assert_eq!(purity.total_bases, 9);
    }

    #[test]
    fn indel_shifts_downstream_phase() {
        // A single inserted base throws off the phase for everything after it.
        let purity = compute_repeat_sequence_purity("CAGTCAGCAG", "CAG");
        assert_eq!(purity.total_bases, 10);
        assert!(purity.matched_bases < 9);
    }

    #[test]
    fn lowercase_soft_masked_reference_matches() {
        let purity = compute_repeat_sequence_purity("cagCAGcag", "CAG");
        assert_eq!(purity.matched_bases, 9);
        assert_eq!(purity.total_bases, 9);
    }

    #[test]
    fn n_base_counts_as_mismatch() {
        let purity = compute_repeat_sequence_purity("CANCAG", "CAG");
        assert_eq!(purity.matched_bases, 5);
        assert_eq!(purity.total_bases, 6);
    }

    #[test]
    fn empty_motif_returns_zero_total() {
        let purity = compute_repeat_sequence_purity("CAGCAG", "");
        assert_eq!(purity.matched_bases, 0);
        assert_eq!(purity.total_bases, 0);
    }

    #[test]
    fn empty_sequence_returns_zero_total() {
        let purity = compute_repeat_sequence_purity("", "CAG");
        assert_eq!(purity.matched_bases, 0);
        assert_eq!(purity.total_bases, 0);
    }

    #[test]
    fn iupac_motif_matches_every_base_it_stands_for() {
        // RFC1's AARRG: R is A or G
        assert_eq!(
            compute_repeat_sequence_purity("AAAAGAAGGGaagag", "AARRG").matched_bases,
            15
        );
        assert_eq!(
            compute_repeat_sequence_purity("AACCG", "AARRG").matched_bases,
            3
        );
        // PHOX2B's GCN: N is any base
        assert_eq!(
            compute_repeat_sequence_purity("GCAGCCGCGGCT", "GCN").matched_bases,
            12
        );
    }

    #[test]
    fn n_base_never_matches() {
        let purity = compute_repeat_sequence_purity("GCNGCnNCA", "GCN");
        assert_eq!(purity.matched_bases, 6);
        assert_eq!(purity.total_bases, 9);
    }

    // Rust-only test: a lowercase motif is upper-cased first, so its IUPAC codes still match
    #[test]
    fn lowercase_motif_is_upper_cased() {
        assert_eq!(
            compute_repeat_sequence_purity("AAGGG", "aarrg").matched_bases,
            5
        );
    }
}
