//! Predicts whether a read, its reverse complement, or neither aligns to a locus graph (port of
//! `alignment/OrientationPredictor.{hh,cpp}`).

use std::fmt;

use graphtools::graphalign::kmer_index::for_each_kmer_path;
use graphtools::graphutils::kmer_encoding::KmerKey;
use graphtools::Graph;

use crate::Result;

/// `OrientationPredictor.hh:34-39`
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OrientationPrediction {
    AlignsInOriginalOrientation,
    AlignsInReverseComplementOrientation,
    DoesNotAlign,
}

impl fmt::Display for OrientationPrediction {
    /// The C++ enumerator name (`OrientationPredictor.cpp:93-110`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::AlignsInOriginalOrientation => "kAlignsInOriginalOrientation",
            Self::AlignsInReverseComplementOrientation => "kAlignsInReverseComplementOrientation",
            Self::DoesNotAlign => "kDoesNotAlign",
        })
    }
}

/// Counts the graph's kmers in a read and in its reverse complement (`OrientationPredictor.hh:43-59`).
#[derive(Debug, Clone)]
pub struct OrientationPredictor {
    kmer_len: usize,
    min_kmer_matches_to_pass: i32,
    /// The keys of the kmers of the C++ predictor's kmer index, the only thing it looks up in that index, as one bit per
    /// possible key (4^kmer_len bits: 128 KiB for EH's 10-mers, cheaper to fill and to look up than a hash set)
    kmer_keys: Vec<u64>,
}

impl OrientationPredictor {
    /// Indexes the graph's kmers of length `kmer_len` (`OrientationPredictor.hh:46-52`; EH uses 10 and 3): the keys of
    /// the kmer paths graph-tools `KmerIndex` indexes, without the paths. Fails where building that index fails.
    pub fn new(graph: &Graph, kmer_len: usize, min_kmer_matches_to_pass: i32) -> Result<Self> {
        let mut kmer_keys = vec![0_u64; (1_usize << (2 * kmer_len)).div_ceil(64)];
        for_each_kmer_path(graph, kmer_len, |key, _| {
            kmer_keys[key as usize / 64] |= 1 << (key % 64);
        })?;
        Ok(Self {
            kmer_len,
            min_kmer_matches_to_pass,
            kmer_keys,
        })
    }

    /// Whether the key is one of the graph's kmers
    fn has_kmer(&self, key: KmerKey) -> bool {
        self.kmer_keys[key as usize / 64] & (1 << (key % 64)) != 0
    }

    /// The orientation with more non-overlapping kmer matches, forward on a tie, or `DoesNotAlign` when neither
    /// reaches the minimum (`OrientationPredictor.cpp:69-91`).
    pub fn predict(&self, query: &str) -> OrientationPrediction {
        let bases = query.as_bytes();
        let num_forward_matches =
            self.count_nonoverlapping_kmer_matches(forward_codes(bases), None);
        // The reverse complement wins when it has more matches than the query and at least the minimum, so its scan
        // stops once that is decided
        let min_reverse_complement_matches =
            (num_forward_matches + 1).max(self.min_kmer_matches_to_pass);
        let num_reverse_complement_matches = self.count_nonoverlapping_kmer_matches(
            reverse_complement_codes(bases),
            Some(min_reverse_complement_matches),
        );

        if num_reverse_complement_matches >= min_reverse_complement_matches {
            OrientationPrediction::AlignsInReverseComplementOrientation
        } else if num_forward_matches >= self.min_kmer_matches_to_pass {
            OrientationPrediction::AlignsInOriginalOrientation
        } else {
            OrientationPrediction::DoesNotAlign
        }
    }

    /// Scans the uppercased query, given as the 2-bit code of each base (`None` for a byte that is not A, C, G or T in
    /// either case), for indexed kmers, jumping a whole kmer past each match and one base otherwise
    /// (`OrientationPredictor.cpp:41-67`). The key of each kmer is rolled along the query; a kmer with a byte that is
    /// not a base is not in the index, so the scan just restarts after that byte. The count is exact without
    /// `stop_at`. With it, the scan stops once the count reaches it or can no longer reach it, so the count only tells
    /// whether `stop_at` was reached.
    fn count_nonoverlapping_kmer_matches(
        &self,
        mut codes: impl ExactSizeIterator<Item = Option<u32>>,
        stop_at: Option<i32>,
    ) -> i32 {
        let key_mask = ((1_u64 << (2 * self.kmer_len)) - 1) as u32;
        let mut match_count = 0;
        let mut key = 0_u32;
        let mut num_bases_in_key = 0;
        while let Some(code) = codes.next() {
            if let Some(code) = code {
                key = ((key << 2) | code) & key_mask;
                num_bases_in_key += 1;
                if num_bases_in_key >= self.kmer_len && self.has_kmer(key) {
                    match_count += 1;
                    num_bases_in_key = 0;
                }
            } else {
                num_bases_in_key = 0;
            }
            if let Some(stop_at) = stop_at {
                // A further match takes kmer_len bases of the rest of the query and of the last kmer_len - 1 bases
                // scanned since the last match or non-base
                let max_further_matches =
                    (num_bases_in_key.min(self.kmer_len - 1) + codes.len()) / self.kmer_len;
                if match_count >= stop_at || match_count + (max_further_matches as i32) < stop_at {
                    break;
                }
            }
        }
        match_count
    }
}

/// The 2-bit code of each base of a query (`None` for a byte that is not A, C, G or T in either case)
fn forward_codes(bases: &[u8]) -> impl ExactSizeIterator<Item = Option<u32>> + '_ {
    bases.iter().map(|&base| base_code(base))
}

/// The 2-bit code of each base of the reverse complement of a query, read from the end of the query; the complement
/// of a 2-bit code is 3 minus the code
fn reverse_complement_codes(bases: &[u8]) -> impl ExactSizeIterator<Item = Option<u32>> + '_ {
    bases
        .iter()
        .rev()
        .map(|&base| base_code(base).map(|code| 3 - code))
}

/// The 2-bit code of the kmer index (`KmerEncoding.hh`) of a base, upper or lower case
fn base_code(base: u8) -> Option<u32> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use graphtools::graphalign::kmer_index::KmerIndex;
    use graphtools::graphutils::kmer_encoding::TwoBitKmerEncoder;
    use graphtools::graphutils::sequence_operations::reverse_complement;
    use graphtools::test_support::{make_str_graph, Rng};

    use OrientationPrediction::*;

    fn make_predictor(min_kmer_matches_to_pass: i32) -> OrientationPredictor {
        let graph = make_str_graph("GATTACAGGCTTAACG", "CAG", "TCCGATGGAAGCTCTA");
        OrientationPredictor::new(&graph, 6, min_kmer_matches_to_pass).unwrap()
    }

    #[test]
    fn orientation_follows_the_strand_with_more_kmer_matches() {
        let predictor = make_predictor(3);
        let forward_read = "GATTACAGGCTTAACGCAGCAG";
        assert_eq!(AlignsInOriginalOrientation, predictor.predict(forward_read));
        assert_eq!(
            AlignsInReverseComplementOrientation,
            predictor.predict(&reverse_complement(forward_read))
        );
    }

    #[test]
    fn low_quality_bases_are_uppercased_before_the_kmer_lookup() {
        let predictor = make_predictor(3);
        let read = "gattacaggcTTAACGcagcag";
        assert_eq!(AlignsInOriginalOrientation, predictor.predict(read));
        assert_eq!(
            AlignsInReverseComplementOrientation,
            predictor.predict(&reverse_complement(read))
        );
    }

    #[test]
    fn kmer_matches_are_counted_without_overlaps() {
        let predictor = make_predictor(2);
        // All 6 overlapping kmers of these 11 bases are in the graph, but only one fits without overlap
        assert_eq!(DoesNotAlign, predictor.predict("GATTACAGGCT"));
        assert_eq!(
            AlignsInOriginalOrientation,
            predictor.predict("GATTACAGGCTT")
        );
        // N is not a base, so no kmer with an N matches
        assert_eq!(DoesNotAlign, predictor.predict("GATTACNGGCTTNACGCA"));
    }

    /// The C++ scan (`OrientationPredictor.cpp:41-67`): uppercase the query, then look up each window in the kmer
    /// index
    fn count_window_by_window(kmer_index: &KmerIndex, kmer_len: usize, query: &str) -> i32 {
        let upper_query = query.to_ascii_uppercase();
        let mut match_count = 0;
        let mut position = 0;
        while position + kmer_len <= upper_query.len() {
            let kmer = upper_query.get(position..position + kmer_len);
            if kmer.is_some_and(|kmer| kmer_index.contains(kmer)) {
                match_count += 1;
                position += kmer_len;
            } else {
                position += 1;
            }
        }
        match_count
    }

    #[test]
    fn indexes_the_kmers_of_the_kmer_index() {
        // IUPAC codes in the graph expand to several kmers, and X encodes as A
        let graph = make_str_graph("GATTRCAGGCTTAACG", "CAG", "TCCGATGXAAGCTNTA");
        let predictor = OrientationPredictor::new(&graph, 4, 1).unwrap();
        let kmer_index = KmerIndex::new(&graph, 4).unwrap();
        let kmer_coder = TwoBitKmerEncoder::new(4).unwrap();
        assert!(predictor.kmer_keys.iter().any(|&bits| bits != 0));
        for key in 0..256 {
            assert_eq!(
                predictor.has_kmer(key),
                kmer_index.contains(&kmer_coder.decode(key))
            );
        }
    }

    #[test]
    fn rolling_scan_gives_the_counts_and_predictions_of_the_window_by_window_scan() {
        // IUPAC codes in the graph expand to several kmers, and X encodes as A
        let graph = make_str_graph("GATTRCAGGCTTAACG", "CAG", "TCCGATGXAAGCTNTA");
        let predictor = OrientationPredictor::new(&graph, 4, 1).unwrap();
        let kmer_index = KmerIndex::new(&graph, 4).unwrap();
        // `predict` as the C++ computes it from both counts
        let expected_prediction = |forward, reverse_complement, min_kmer_matches_to_pass| {
            if i32::max(forward, reverse_complement) < min_kmer_matches_to_pass {
                DoesNotAlign
            } else if forward >= reverse_complement {
                AlignsInOriginalOrientation
            } else {
                AlignsInReverseComplementOrientation
            }
        };
        // Bases in both cases, N, IUPAC codes, a two-byte character and stretches of the graph
        let pieces: Vec<&str> = "A C G T a c g t N n R \u{e9} CAG GATTGCA gcttaa ATGAAAGCTC"
            .split(' ')
            .collect();
        let mut rng = Rng(20261221);
        for _ in 0..5000 {
            let query: String = (0..rng.integer(0, 29))
                .map(|_| pieces[rng.integer(0, pieces.len() as i64 - 1) as usize])
                .collect();
            let num_forward_matches = count_window_by_window(&kmer_index, 4, &query);
            let num_reverse_complement_matches =
                count_window_by_window(&kmer_index, 4, &reverse_complement(&query));
            let bases = query.as_bytes();
            assert_eq!(
                predictor.count_nonoverlapping_kmer_matches(forward_codes(bases), None),
                num_forward_matches,
                "{query}"
            );
            assert_eq!(
                predictor.count_nonoverlapping_kmer_matches(reverse_complement_codes(bases), None),
                num_reverse_complement_matches,
                "{query}"
            );
            for min_kmer_matches_to_pass in 0..5 {
                let predictor = OrientationPredictor {
                    min_kmer_matches_to_pass,
                    ..predictor.clone()
                };
                assert_eq!(
                    predictor.predict(&query),
                    expected_prediction(
                        num_forward_matches,
                        num_reverse_complement_matches,
                        min_kmer_matches_to_pass
                    ),
                    "{query} {min_kmer_matches_to_pass}"
                );
            }
        }
    }

    #[test]
    fn a_tie_goes_to_the_original_orientation() {
        // A palindromic read matches the same kmers on both strands
        let graph = make_str_graph("ACGTACGTACGT", "CAG", "TTTT");
        let predictor = OrientationPredictor::new(&graph, 4, 1).unwrap();
        assert_eq!(reverse_complement("ACGTACGT"), "ACGTACGT");
        assert_eq!(AlignsInOriginalOrientation, predictor.predict("ACGTACGT"));
    }

    #[test]
    fn predictions_print_as_the_cpp_enumerators() {
        assert_eq!(
            "kAlignsInOriginalOrientation",
            AlignsInOriginalOrientation.to_string()
        );
        assert_eq!(
            "kAlignsInReverseComplementOrientation",
            AlignsInReverseComplementOrientation.to_string()
        );
        assert_eq!("kDoesNotAlign", DoesNotAlign.to_string());
    }
}
