//! The weighted purity score used to detect in-repeat reads (port of `core/WeightedPurityCalculator.{hh,cpp}`).

use std::ops::ControlFlow;

use graphtools::graphutils::base_matching::{
    codes, encode_reference_base, QUERY_BASE_ENCODING_TABLE,
    REFERENCE_QUERY_CODE_MATCH_LOOKUP_TABLE,
};
use graphtools::graphutils::sequence_operations::reverse_complement;

const NUM_REFERENCE_CODES: usize = codes::MAX_REFERENCE_BASE_CODE as usize + 1;

/// The score of a query byte against a reference base, indexed by the graph-tools code of the reference base and then by
/// the query byte: 1 for a match, 0.5 for a mismatch of a low-quality base (a, c, g or t), -1 for any other mismatch. In
/// half units, since every score is a multiple of 0.5. The C++ has encodings and a score matrix of its own that give the
/// same scores (`core/WeightedPurityCalculator.cpp:47-125`, with the unsigned index of commit 44b3607).
static HALF_UNIT_SCORES: [[i8; 256]; NUM_REFERENCE_CODES] = half_unit_score_table();

const fn half_unit_score_table() -> [[i8; 256]; NUM_REFERENCE_CODES] {
    let mut table = [[0; 256]; NUM_REFERENCE_CODES];
    let mut reference_code = 0;
    while reference_code < NUM_REFERENCE_CODES {
        let mut query_base = 0;
        while query_base < 256 {
            let query_code = QUERY_BASE_ENCODING_TABLE[query_base] as usize;
            table[reference_code][query_base] =
                if REFERENCE_QUERY_CODE_MATCH_LOOKUP_TABLE[reference_code][query_code] {
                    2
                } else if matches!(query_base as u8, b'a' | b'c' | b'g' | b't') {
                    1
                } else {
                    -2
                };
            query_base += 1;
        }
        reference_code += 1;
    }
    table
}

/// Scores how well a sequence matches a perfect repeat of a motif, in any phase and on either strand
/// (`core/WeightedPurityCalculator.hh:30-44`).
#[derive(Debug, Clone)]
pub struct WeightedPurityCalculator {
    /// Every rotation of the motif and of its reverse complement, sorted and deduplicated, as graph-tools reference base
    /// codes
    repeat_units: Vec<Vec<u8>>,
    /// The rotations grouped by their set of reference bases: one group per strand, or one for both
    rotation_groups: Vec<RotationGroup>,
}

/// Rotations with the same set of reference bases, and the best score of each query byte against any of those bases:
/// summed over a query, an upper bound on the score of every rotation of the group
#[derive(Debug, Clone)]
struct RotationGroup {
    /// Indices into `repeat_units`
    units: Vec<usize>,
    /// In half units, indexed by query byte
    best_half_unit_scores: [i8; 256],
}

impl WeightedPurityCalculator {
    /// `core/WeightedPurityCalculator.cpp:127-135`. An empty motif gives a calculator that scores everything 0 (the
    /// C++ loops forever on it; no caller passes one).
    pub fn new(repeat_unit: &str) -> Self {
        let mut repeat_units = circular_permutations(repeat_unit.as_bytes());
        repeat_units.extend(circular_permutations(
            reverse_complement(repeat_unit).as_bytes(),
        ));
        repeat_units.sort();
        repeat_units.dedup();
        for repeat_unit in &mut repeat_units {
            for base in repeat_unit.iter_mut() {
                *base = encode_reference_base(*base);
            }
        }

        let mut rotation_groups: Vec<(Vec<u8>, RotationGroup)> = Vec::new();
        for (index, repeat_unit) in repeat_units.iter().enumerate() {
            let mut reference_codes = repeat_unit.clone();
            reference_codes.sort_unstable();
            reference_codes.dedup();
            match rotation_groups
                .iter_mut()
                .find(|(group_codes, _)| *group_codes == reference_codes)
            {
                Some((_, group)) => group.units.push(index),
                None => {
                    let best_half_unit_scores = std::array::from_fn(|query_base| {
                        reference_codes
                            .iter()
                            .map(|&code| HALF_UNIT_SCORES[usize::from(code)][query_base])
                            .max()
                            .expect("a rotation has a base")
                    });
                    rotation_groups.push((
                        reference_codes,
                        RotationGroup {
                            units: vec![index],
                            best_half_unit_scores,
                        },
                    ));
                }
            }
        }
        Self {
            repeat_units,
            rotation_groups: rotation_groups
                .into_iter()
                .map(|(_, group)| group)
                .collect(),
        }
    }

    /// The best score over the motif rotations divided by the query length; 0 for an empty query
    /// (`core/WeightedPurityCalculator.cpp:137-158`).
    pub fn score(&self, query: &[u8]) -> f64 {
        if query.is_empty() || self.repeat_units.is_empty() {
            return 0.0;
        }
        let best_score = self
            .repeat_units
            .iter()
            .map(|repeat_unit| score_against_unit(repeat_unit, query, f64::MIN))
            .fold(
                f64::MIN,
                |best, score| if score > best { score } else { best },
            );
        best_score / query.len() as f64
    }

    /// Whether [`Self::score`] would be at least `min_purity`, stopping early once the result is known
    /// (`core/WeightedPurityCalculator.cpp:160-179`).
    pub fn meets_min_purity(&self, query: &[u8], min_purity: f64) -> bool {
        if query.is_empty() || self.repeat_units.is_empty() {
            return false;
        }
        let query_length = query.len() as f64;
        // Conservative margin for the early-exit bound; the final check uses exact division
        let prune_below = min_purity * query_length - 1e-9;
        let meets = |score: f64| score / query_length >= min_purity;
        // A group whose bound falls short (most queries do within a few bases) has no rotation that meets the purity
        self.rotation_groups.iter().any(|group| {
            meets(score_against_best_bases(
                &group.best_half_unit_scores,
                query,
                prune_below,
            )) && group.units.iter().any(|&unit| {
                meets(score_against_unit(
                    &self.repeat_units[unit],
                    query,
                    prune_below,
                ))
            })
        })
    }
}

/// The query's score against a repeat of one motif rotation (see [`sum_scores`])
fn score_against_unit(repeat_unit: &[u8], query: &[u8], prune_below: f64) -> f64 {
    let half_unit_scores = query.chunks(repeat_unit.len()).flat_map(|query_chunk| {
        query_chunk
            .iter()
            .zip(repeat_unit)
            .map(|(&query_base, &reference_code)| {
                HALF_UNIT_SCORES[usize::from(reference_code)][usize::from(query_base)]
            })
    });
    sum_scores(half_unit_scores, query.len(), prune_below)
}

/// The upper bound of a rotation group on the query's score (see [`sum_scores`])
fn score_against_best_bases(
    best_half_unit_scores: &[i8; 256],
    query: &[u8],
    prune_below: f64,
) -> f64 {
    let half_unit_scores = query
        .iter()
        .map(|&query_base| best_half_unit_scores[usize::from(query_base)]);
    sum_scores(half_unit_scores, query.len(), prune_below)
}

/// Sums the scores of a query's `query_len` bases, given in half units, stopping with a partial score below
/// `prune_below` once even a perfect remainder could not reach it (`core/WeightedPurityCalculator.cpp:181-203`). Every
/// score and partial sum is a multiple of 0.5, exact both in the C++ doubles and in integers.
fn sum_scores(
    mut half_unit_scores: impl Iterator<Item = i8>,
    query_len: usize,
    prune_below: f64,
) -> f64 {
    // The score reached if every base not scored yet scored 1 (2 half units). It never grows, and as a whole number of
    // half units it is below 2 * prune_below exactly when it is below that rounded up. A NaN prune_below becomes 0,
    // which only changes where a rotation that cannot meet a NaN purity stops.
    let prune_below_in_half_units = (2.0 * prune_below).ceil() as i64;
    let mut max_reachable_half_unit_score = 2 * query_len as i64;
    let mut num_scored_bases = 0;
    // `try_for_each` runs the nested iterator of `score_against_unit` as two nested loops, which a `for` loop would not
    let _ = half_unit_scores.try_for_each(|half_unit_score| {
        max_reachable_half_unit_score -= 2 - i64::from(half_unit_score);
        num_scored_bases += 1;
        if max_reachable_half_unit_score < prune_below_in_half_units {
            ControlFlow::Break(())
        } else {
            ControlFlow::Continue(())
        }
    });
    let half_unit_score = max_reachable_half_unit_score - 2 * (query_len - num_scored_bases) as i64;
    half_unit_score as f64 / 2.0
}

/// The sequence and each of its rotations by one base to the left (`core/WeightedPurityCalculator.cpp:205-215`).
/// Empty for an empty sequence.
fn circular_permutations(sequence: &[u8]) -> Vec<Vec<u8>> {
    (0..sequence.len())
        .map(|rotation| {
            let mut permutation = sequence.to_vec();
            permutation.rotate_left(rotation);
            permutation
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use graphtools::test_support::Rng;

    use super::*;

    fn assert_near(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} is not within {tolerance} of {expected}"
        );
    }

    // WeightedPurityCalculatorTest.cpp

    #[test]
    fn perfect_repeat_calculated() {
        let calculator = WeightedPurityCalculator::new("GGCCGG");
        assert_near(calculator.score(b"GGCCCCGGCCCC"), 1.0, 0.005);
    }

    #[test]
    fn imperfect_repeat_calculated() {
        let calculator = WeightedPurityCalculator::new("AACCCC");
        assert_near(
            calculator.score(b"ACCCCAACCCCAACCCCAACCCCAACCCCAACCCCA"),
            1.0,
            0.005,
        );
        assert_near(
            calculator.score(b"tCCCCttCCCCttCCCCttCCCCtTCCCCttCCCCT"),
            0.75,
            0.005,
        );
    }

    #[test]
    fn meets_min_purity_matches_score() {
        for motif in ["AT", "CAG", "AACCCC", "AATT"] {
            let calculator = WeightedPurityCalculator::new(motif);
            let queries: [&[u8]; 5] = [
                b"ATATATATATATATATATATATATATATAT",
                b"CAGCAGCAGCAGCAGCAGTTTTTTGGGGGG",
                b"tCCCCttCCCCttCCCCttCCCCtTCCCCttCCCCT",
                b"ACGTACGTACGTACGTACGTACGTACGTAC",
                b"GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG",
            ];
            for query in queries {
                let exact = calculator.score(query);
                for threshold in [
                    -1.0,
                    0.0,
                    0.5,
                    0.75,
                    0.90,
                    exact,
                    exact + 1e-6,
                    exact - 1e-6,
                    1.0,
                ] {
                    assert_eq!(
                        calculator.meets_min_purity(query, threshold),
                        exact >= threshold
                    );
                }
            }
            assert_eq!(0.0, calculator.score(b""));
            assert!(!calculator.meets_min_purity(b"", 0.0));
        }
    }

    #[test]
    fn non_ascii_query_bytes_scored_as_mismatches() {
        // Bytes >= 128 are negative as a signed char; they must score like any other non-ACGT base (N)
        let calculator = WeightedPurityCalculator::new("CAG");
        let with_n = b"CAGCAGNAGCAGCAGCAG".to_vec();
        let mut with_non_ascii = with_n.clone();
        with_non_ascii[6] = 0xC3;
        assert_eq!(calculator.score(&with_n), calculator.score(&with_non_ascii));
        assert_eq!(
            calculator.meets_min_purity(&with_n, 0.9),
            calculator.meets_min_purity(&with_non_ascii, 0.9)
        );
    }

    // Rust-only tests

    #[test]
    fn rotations_and_reverse_complements_are_deduplicated() {
        assert_eq!(WeightedPurityCalculator::new("CAG").repeat_units.len(), 6);
        assert_eq!(
            WeightedPurityCalculator::new("AT").repeat_units,
            vec![vec![codes::A, codes::T], vec![codes::T, codes::A]]
        );
        assert!(WeightedPurityCalculator::new("").repeat_units.is_empty());
        assert_eq!(WeightedPurityCalculator::new("").score(b"CAG"), 0.0);
    }

    /// `scoreBases` through the half-unit table
    fn score_bases(reference_base: u8, query_base: u8) -> f64 {
        f64::from(
            HALF_UNIT_SCORES[usize::from(encode_reference_base(reference_base))]
                [usize::from(query_base)],
        ) / 2.0
    }

    #[test]
    fn non_ascii_reference_bytes_are_x() {
        assert_eq!(score_bases(0xC3, b'A'), -1.0);
        assert_eq!(score_bases(0xC3, b'a'), 0.5);
        assert_eq!(score_bases(b'R', b'g'), 1.0);
    }

    #[test]
    fn meets_min_purity_matches_score_on_random_motifs_and_queries() {
        // Random motifs (with degenerate bases) and queries (with low-quality and other bytes), many of them a motif
        // repeat with substitutions so that the scores fall near the thresholds
        let mut rng = Rng(7);
        const MOTIF_BASES: &[u8] = b"ACGTACGTACGTNRY";
        const BASES: &[u8] = b"ACGTACGTACGTacgtNRY";
        let mut num_degenerate_motifs = 0;
        for _ in 0..3000 {
            let motif: String = (0..rng.integer(1, 8))
                .map(|_| char::from(rng.pick(MOTIF_BASES)))
                .collect();
            if motif.contains(['N', 'R', 'Y']) {
                num_degenerate_motifs += 1;
            }
            let calculator = WeightedPurityCalculator::new(&motif);
            let query_len = rng.integer(1, 150);
            let mut query: Vec<u8> = if rng.percent(50) {
                (0..query_len).map(|_| rng.pick(BASES)).collect()
            } else {
                motif
                    .bytes()
                    .cycle()
                    .skip(rng.integer(0, motif.len() as i64 - 1) as usize)
                    .take(query_len as usize)
                    .collect()
            };
            for _ in 0..rng.integer(0, query_len / 4) {
                query[rng.integer(0, query_len - 1) as usize] = rng.pick(BASES);
            }
            let exact = calculator.score(&query);
            for threshold in [0.5, 0.75, 0.9, exact, exact + 1e-6, exact - 1e-6] {
                assert_eq!(
                    calculator.meets_min_purity(&query, threshold),
                    exact >= threshold,
                    "{motif} {} {threshold}",
                    String::from_utf8_lossy(&query)
                );
            }
        }
        assert!(num_degenerate_motifs >= 1000, "{num_degenerate_motifs}");
    }

    #[test]
    fn scores_are_those_of_the_cpp_score_matrix() {
        for reference_base in 0..=255u8 {
            // The rows of the matrix (`core/WeightedPurityCalculator.cpp:92-116`)
            let matching_bases: &[u8] = match reference_base {
                b'A' | b'a' => b"A",
                b'C' | b'c' => b"C",
                b'G' | b'g' => b"G",
                b'T' | b't' => b"T",
                b'B' => b"CGT",
                b'D' => b"AGT",
                b'H' => b"ACT",
                b'K' => b"GT",
                b'M' => b"AC",
                b'N' => b"ACGT",
                b'R' => b"AG",
                b'S' => b"CG",
                b'V' => b"ACG",
                b'W' => b"AT",
                b'Y' => b"CT",
                _ => b"",
            };
            for query_base in 0..=255u8 {
                let expected = if matching_bases.contains(&query_base.to_ascii_uppercase()) {
                    1.0
                } else if b"acgt".contains(&query_base) {
                    0.5
                } else {
                    -1.0
                };
                assert_eq!(
                    score_bases(reference_base, query_base),
                    expected,
                    "{reference_base} {query_base}"
                );
            }
        }
    }
}
