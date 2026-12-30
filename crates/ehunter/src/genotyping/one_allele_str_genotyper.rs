//! The haploid STR genotyper (port of `genotyping/OneAlleleStrGenotyper.{hh,cpp}`, with the oracle's patch P2).

use std::collections::BTreeSet;

use crate::genotyping::frag_logliks::FragLogliks;
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::genotyping::str_genotyper::{get_ci, get_genotype_loglik};

/// Genotypes a repeat with one allele (`OneAlleleStrGenotyper.hh:36-55`)
pub struct OneAlleleGenotyper<'f, 'a> {
    motif_len: i32,
    top_frag_logliks: Vec<f64>,
    frag_logliks: &'f mut FragLogliks<'a>,
}

impl<'f, 'a> OneAlleleGenotyper<'f, 'a> {
    /// `top_frag_logliks` holds each fragment's log-likelihood under mismapping
    pub fn new(
        motif_len: i32,
        top_frag_logliks: Vec<f64>,
        frag_logliks: &'f mut FragLogliks<'a>,
    ) -> Self {
        Self {
            motif_len,
            top_frag_logliks,
            frag_logliks,
        }
    }

    /// The most likely candidate size, which the CI walk may then move to a more likely neighbor, with its CI
    /// (`OneAlleleStrGenotyper.cpp:128-138`)
    pub fn genotype(&mut self, allele_size_candidates: &BTreeSet<i32>) -> RepeatGenotype {
        let mut best_size = self.get_most_likely_allele_size(allele_size_candidates);
        let (ci_start, ci_end) = get_ci_along_x(&mut best_size, |motif_count| {
            self.get_allele_loglik(motif_count)
        });
        let mut gt = RepeatGenotype::new(self.motif_len, &[best_size]).expect("one allele");
        gt.set_short_allele_size_in_units_ci(ci_start, ci_end);
        gt
    }

    /// The first candidate (in ascending order) with the highest likelihood, or 0 if none beats `f64::MIN`
    /// (`getMostLikelyGenotype`, `OneAlleleStrGenotyper.cpp:140-157`)
    fn get_most_likely_allele_size(&mut self, allele_size_candidates: &BTreeSet<i32>) -> i32 {
        let mut max_gt_loglik = f64::MIN;
        let mut best_motif_count = 0;
        for &motif_count in allele_size_candidates {
            let gt_loglik = self.get_allele_loglik(motif_count);
            if max_gt_loglik < gt_loglik {
                max_gt_loglik = gt_loglik;
                best_motif_count = motif_count;
            }
        }
        best_motif_count
    }

    /// Sum over fragments of logsum(ln(0.001) + mismapped loglik, ln(0.999) + loglik given the allele); `f64::MIN`
    /// for a negative size (`OneAlleleStrGenotyper.cpp:159-178`)
    fn get_allele_loglik(&mut self, motif_count: i32) -> f64 {
        if motif_count < 0 {
            return f64::MIN;
        }

        get_genotype_loglik(&self.top_frag_logliks, |frag_index| {
            self.frag_logliks.get_loglik(frag_index, motif_count)
        })
    }
}

/// Grows the CI one size at a time towards the more likely side (left on ties) while the newly added size is at
/// least 1% as likely as the best one and the interval is at most 750 wide, moving `best_x` to any more likely size
/// found on the way, then narrows it back (`getCiAlongX`, `OneAlleleStrGenotyper.cpp:63-126`). The C++ evaluates the
/// chosen size's likelihood a second time; the likelihood is deterministic, so the value already computed is reused.
fn get_ci_along_x(best_x: &mut i32, mut likelihood: impl FnMut(i32) -> f64) -> (i32, i32) {
    let mut top_gt_loglik = likelihood(*best_x);
    get_ci(*best_x, top_gt_loglik, |x_from, x_to| {
        let ll_shift_left = likelihood(*x_from - 1);
        let ll_shift_right = likelihood(*x_to + 1);

        let (new_x, gt_loglik) = if ll_shift_left >= ll_shift_right {
            *x_from -= 1;
            (*x_from, ll_shift_left)
        } else {
            *x_to += 1;
            (*x_to, ll_shift_right)
        };
        if gt_loglik > top_gt_loglik {
            top_gt_loglik = gt_loglik;
            *best_x = new_x;
        }
        (gt_loglik, top_gt_loglik)
    })
}
