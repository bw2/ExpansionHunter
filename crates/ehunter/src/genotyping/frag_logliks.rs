//! Log-likelihoods of fragments given an allele size (port of `genotyping/FragLogliks.{hh,cpp}`).

use crate::genotyping::align_matrix::AlignMatrix;
use crate::genotyping::str_align::{StrAlign, StrAlignType};
use crate::util::LookupMap;

/// Computes and caches the log-likelihood of each fragment (a read-mate pair of matrix rows 2f and 2f+1) given an
/// allele of a given number of motifs (`FragLogliks.hh:35-61`)
#[derive(Debug)]
pub struct FragLogliks<'a> {
    motif_len: i32,
    read_len: i32,
    frag_len: i32,
    align_matrix: &'a AlignMatrix,
    frag_logliks_by_size: LookupMap<(usize, i32), f64>,
}

impl<'a> FragLogliks<'a> {
    pub fn new(
        motif_len: i32,
        read_len: i32,
        frag_len: i32,
        align_matrix: &'a AlignMatrix,
    ) -> Self {
        debug_assert!(align_matrix.num_reads() % 2 == 0);
        Self {
            motif_len,
            read_len,
            frag_len,
            align_matrix,
            frag_logliks_by_size: LookupMap::new(),
        }
    }

    pub fn num_frags(&self) -> usize {
        self.align_matrix.num_reads() / 2
    }

    /// `FragLogliks.cpp:43-62`
    pub fn get_loglik(&mut self, frag_index: usize, allele_motif_count: i32) -> f64 {
        let index = (frag_index, allele_motif_count);
        if let Some(&loglik) = self.frag_logliks_by_size.get(&index) {
            return loglik;
        }

        let read_index = 2 * frag_index;
        let mate_index = read_index + 1;
        let read_align = self.align_matrix.get_align(read_index, allele_motif_count);
        let mate_align = self.align_matrix.get_align(mate_index, allele_motif_count);

        let loglik = self.compute_loglik(read_align, mate_align, allele_motif_count);
        self.frag_logliks_by_size.insert(index, loglik);
        loglik
    }

    /// ln(origins of this fragment) - ln(possible origins) + both reads' alignment log-likelihoods, where each read
    /// contributes score * ln(1.3) - 2 * readLen * ln(2) (`FragLogliks.cpp:64-103`). The possible origins are
    /// max(1, starts² / 2) with starts = alleleMotifCount * motifLen + fragLen + 1; in-repeat reads shorter than the
    /// allele add the positions they could come from.
    fn compute_loglik(
        &self,
        read_align: StrAlign,
        mate_align: StrAlign,
        allele_motif_count: i32,
    ) -> f64 {
        let num_possible_starts = i64::from(allele_motif_count) * i64::from(self.motif_len)
            + i64::from(self.frag_len)
            + 1;
        // At least 1: a single possible start (a 0-copy allele with a fragment length of 0) would otherwise give 0
        // origins and a log-likelihood of +Inf
        let num_possible_origins = 1.max(num_possible_starts * num_possible_starts / 2);
        let mut num_origins_for_this_frag: i64 = 1;

        let is_read_in_repeat = read_align.align_type() == StrAlignType::InRepeat;
        let is_mate_in_repeat = mate_align.align_type() == StrAlignType::InRepeat;
        if !is_read_in_repeat && is_mate_in_repeat {
            if mate_align.num_motifs() < allele_motif_count {
                num_origins_for_this_frag +=
                    i64::from(allele_motif_count - mate_align.num_motifs());
            }
        } else if is_read_in_repeat && !is_mate_in_repeat {
            if read_align.num_motifs() < allele_motif_count {
                num_origins_for_this_frag +=
                    i64::from(allele_motif_count - read_align.num_motifs());
            }
        } else if is_read_in_repeat
            && is_mate_in_repeat
            && read_align.num_motifs() < allele_motif_count
            && mate_align.num_motifs() < allele_motif_count
        {
            let num_read_origins =
                i64::from(allele_motif_count) - i64::from(read_align.num_motifs());
            let num_mate_origins =
                i64::from(allele_motif_count) - i64::from(mate_align.num_motifs());
            num_origins_for_this_frag += num_read_origins * num_mate_origins / 2;
        }

        let read_align_loglik =
            f64::from(read_align.score()) * 1.3f64.ln() - f64::from(2 * self.read_len) * 2f64.ln();
        let mate_align_loglik =
            f64::from(mate_align.score()) * 1.3f64.ln() - f64::from(2 * self.read_len) * 2f64.ln();
        (num_origins_for_this_frag as f64).ln() - (num_possible_origins as f64).ln()
            + read_align_loglik
            + mate_align_loglik
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyping::test_util::{align, str_graph};

    fn assert_near(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} is not within {tolerance} of {expected}"
        );
    }

    // FragLogliksTest.cpp

    #[test]
    fn read_logliks_typical_reads_computed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");

        let mut align_matrix = AlignMatrix::new(1);
        let mate = align(0, "0[6M]", &graph);
        let add = |align_matrix: &mut AlignMatrix, read: &str, start| {
            align_matrix
                .add(&graph, &align(start, read, &graph), &mate)
                .unwrap()
        };
        add(&mut align_matrix, "0[3M]1[1M]1[1M]2[4M]", 3);
        add(&mut align_matrix, "0[3M]1[1M]1[1M]", 3);
        add(&mut align_matrix, "1[1M]1[1M]1[1M]2[4M]", 0);
        align_matrix
            .add(&graph, &mate, &align(0, "1[1M]1[1M]1[1M]1[1M]", &graph))
            .unwrap();
        assert_eq!(align_matrix.num_reads(), 8);

        let motif_len = 1;
        let read_len = 8;
        let frag_len = 20;

        let mut logliks = FragLogliks::new(motif_len, read_len, frag_len, &align_matrix);

        assert_near(logliks.get_loglik(0, 0), -14.45, 0.1);
        assert_near(logliks.get_loglik(0, 1), -13.23, 0.1);
        assert_near(logliks.get_loglik(0, 2), -8.07, 0.1);
        assert_near(logliks.get_loglik(0, 3), -12.10, 0.1);
        assert_near(logliks.get_loglik(0, 3), -12.10, 0.1); // Test return of cached values

        assert_near(logliks.get_loglik(1, 0), -15.76, 0.1);
        assert_near(logliks.get_loglik(1, 1), -14.55, 0.1);
        assert_near(logliks.get_loglik(1, 2), -13.32, 0.1);
        assert_near(logliks.get_loglik(1, 3), -13.41, 0.1);

        assert_near(logliks.get_loglik(2, 0), -14.45, 0.1);
        assert_near(logliks.get_loglik(2, 1), -13.23, 0.1);
        assert_near(logliks.get_loglik(2, 2), -12.01, 0.1);
        assert_near(logliks.get_loglik(2, 3), -10.79, 0.1);

        assert_near(logliks.get_loglik(3, 0), -19.70, 0.1);
        assert_near(logliks.get_loglik(3, 1), -18.48, 0.1);
        assert_near(logliks.get_loglik(3, 2), -17.26, 0.1);
        assert_near(logliks.get_loglik(3, 3), -16.03, 0.1);
    }

    #[test]
    fn read_logliks_large_allele_does_not_overflow_int32() {
        let graph = str_graph("ATTCGA", "CAG", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);
        let irr = align(0, "1[3M]1[3M]", &graph);
        align_matrix.add(&graph, &irr, &irr).unwrap();

        // alleleMotifCount * motifLen + fragLen + 1 = 20000 * 3 + 400 + 1 = 60401 > 46340 (sqrt(INT32_MAX))
        let mut logliks = FragLogliks::new(3, 6, 400, &align_matrix);
        let ll = logliks.get_loglik(0, 20000);
        assert!(ll.is_finite());
        assert!(ll < 0.0);
    }

    #[test]
    fn read_logliks_irr_pair_loglik_is_symmetric_in_read_and_mate() {
        let graph = str_graph("ATTCGA", "CAG", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);
        let irr2 = align(0, "1[3M]1[3M]", &graph);
        let irr4 = align(0, "1[3M]1[3M]1[3M]1[3M]", &graph);
        align_matrix.add(&graph, &irr2, &irr4).unwrap();
        align_matrix.add(&graph, &irr4, &irr2).unwrap();

        let mut logliks = FragLogliks::new(3, 12, 400, &align_matrix);
        for allele_size in [2, 3, 4, 5, 10, 25] {
            let (ll0, ll1) = (
                logliks.get_loglik(0, allele_size),
                logliks.get_loglik(1, allele_size),
            );
            // EXPECT_DOUBLE_EQ: within 4 ULPs
            assert!(
                (ll0 - ll1).abs() <= 4.0 * f64::EPSILON * ll0.abs().max(ll1.abs()),
                "alleleSize={allele_size}: {ll0} vs {ll1}"
            );
        }
    }

    #[test]
    fn read_logliks_zero_copy_allele_with_zero_frag_len_is_finite() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);
        // The mate reaches the repeat, so the pair is added along with the read that skips it
        align_matrix
            .add(
                &graph,
                &align(3, "0[3M]2[4M]", &graph),
                &align(0, "1[1M]2[4M]", &graph),
            )
            .unwrap();

        // alleleMotifCount * motifLen + fragLen + 1 = 1 possible start
        let mut logliks = FragLogliks::new(1, 7, 0, &align_matrix);
        assert!(logliks.get_loglik(0, 0).is_finite());
    }
}
