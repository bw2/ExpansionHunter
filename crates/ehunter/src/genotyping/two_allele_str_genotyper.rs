//! The diploid STR genotyper (port of `genotyping/TwoAlleleStrGenotyper.{hh,cpp}`, with the oracle's patch P2).

use std::collections::BTreeSet;

use crate::core::log_sum::get_log_sum;
use crate::genotyping::frag_logliks::FragLogliks;
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::genotyping::str_genotyper::{get_ci, get_genotype_loglik};

/// Genotypes a repeat with two alleles (`TwoAlleleStrGenotyper.hh:37-66`)
pub struct TwoAlleleGenotyper<'f, 'a> {
    motif_len: i32,
    frag_len: i32,
    read_len: i32,
    top_frag_logliks: Vec<f64>,
    frag_logliks: &'f mut FragLogliks<'a>,
    is_optimized_streaming_mode: bool,
}

/// `std::max(a, b)`: `b` if `a < b`, else `a`
fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// Of the three genotypes one step further along x, with y moved the same way as x (`ll0`), y unchanged (`ll1`) or
/// y moved the opposite way (`ll2`), how far y moves the same way as x for the most likely one: 1, 0 or -1. Ties go
/// to leaving y unchanged, then to moving y the same way as x (`getYStepAlongX`, `TwoAlleleStrGenotyper.cpp:66-79`).
fn get_y_step_along_x(ll0: f64, ll1: f64, ll2: f64) -> i32 {
    if ll0 > ll1 && ll0 >= ll2 {
        return 1;
    }
    if ll2 > ll1 {
        return -1;
    }
    0
}

impl<'f, 'a> TwoAlleleGenotyper<'f, 'a> {
    /// `top_frag_logliks` holds each fragment's log-likelihood under mismapping
    pub fn new(
        motif_len: i32,
        frag_len: i32,
        read_len: i32,
        top_frag_logliks: Vec<f64>,
        frag_logliks: &'f mut FragLogliks<'a>,
        is_optimized_streaming_mode: bool,
    ) -> Self {
        Self {
            motif_len,
            frag_len,
            read_len,
            top_frag_logliks,
            frag_logliks,
            is_optimized_streaming_mode,
        }
    }

    /// The most likely pair of candidate sizes with a CI for each allele; the CI walks do not move the call
    /// (`TwoAlleleStrGenotyper.cpp:143-155`)
    pub fn genotype(&mut self, allele_size_candidates: &BTreeSet<i32>) -> RepeatGenotype {
        let mut gt = self.get_most_likely_genotype(allele_size_candidates);
        let best_short_size = gt.short_allele_size_in_units();
        let best_long_size = gt.long_allele_size_in_units();
        let short_str_ci = get_ci_along_x(best_short_size, best_long_size, |x, y| {
            self.get_short_and_long_allele_loglik(x, y)
        });
        let long_str_ci = get_ci_along_x(best_long_size, best_short_size, |x, y| {
            self.get_short_and_long_allele_loglik(y, x)
        });

        gt.set_short_allele_size_in_units_ci(short_str_ci.0, short_str_ci.1);
        gt.set_long_allele_size_in_units_ci(long_str_ci.0, long_str_ci.1);
        gt
    }

    /// The first pair (short <= long, both in ascending order) with the highest likelihood, or 0/0 if none beats
    /// `f64::MIN` (`getMostLikelyGenotype`, `TwoAlleleStrGenotyper.cpp:157-182`)
    fn get_most_likely_genotype(
        &mut self,
        allele_size_candidates: &BTreeSet<i32>,
    ) -> RepeatGenotype {
        let mut max_gt_loglik = f64::MIN;
        let mut best_short_allele_size = 0;
        let mut best_long_allele_size = 0;

        for &short_allele_size in allele_size_candidates {
            for &long_allele_size in allele_size_candidates {
                if short_allele_size > long_allele_size {
                    continue;
                }

                let gt_loglik =
                    self.get_short_and_long_allele_loglik(short_allele_size, long_allele_size);
                if max_gt_loglik < gt_loglik {
                    max_gt_loglik = gt_loglik;
                    best_short_allele_size = short_allele_size;
                    best_long_allele_size = long_allele_size;
                }
            }
        }

        RepeatGenotype::new(
            self.motif_len,
            &[best_short_allele_size, best_long_allele_size],
        )
        .expect("ordered allele sizes")
    }

    /// Sum over fragments of logsum(ln(0.001) + mismapped loglik, ln(0.999) + logsum(ln(w) + loglik given the short
    /// allele, ln(1 - w) + loglik given the long allele)), where the mixing weight w is (short tract + fragLen + 1) /
    /// (short tract + long tract + 2 * (fragLen + 1)); in optimized-streaming mode each tract is capped at the read
    /// length. `f64::MIN` for a negative or unordered pair (`TwoAlleleStrGenotyper.cpp:184-229`).
    fn get_short_and_long_allele_loglik(
        &mut self,
        short_allele_size: i32,
        long_allele_size: i32,
    ) -> f64 {
        if short_allele_size < 0 || long_allele_size < 0 || short_allele_size > long_allele_size {
            return f64::MIN;
        }

        let tract = |allele_size: i32| {
            if self.is_optimized_streaming_mode {
                (allele_size * self.motif_len).min(self.read_len)
            } else {
                allele_size * self.motif_len
            }
        };
        let short_allele_len = tract(short_allele_size) + self.frag_len + 1;
        let long_allele_len = tract(long_allele_size) + self.frag_len + 1;
        let short_allele_frac =
            f64::from(short_allele_len) / f64::from(short_allele_len + long_allele_len);
        let short_allele_prior = short_allele_frac.ln();
        let long_allele_prior = (1.0 - short_allele_frac).ln();

        get_genotype_loglik(&self.top_frag_logliks, |frag_index| {
            let frag_loglik_for_short_allele =
                self.frag_logliks.get_loglik(frag_index, short_allele_size);
            let frag_loglik_for_long_allele =
                self.frag_logliks.get_loglik(frag_index, long_allele_size);

            let short_allele_term = short_allele_prior + frag_loglik_for_short_allele;
            let long_allele_term = long_allele_prior + frag_loglik_for_long_allele;
            get_log_sum(short_allele_term, long_allele_term)
        })
    }
}

/// Grows the CI of allele x one size at a time towards the more likely side (left on ties), letting the other
/// allele y follow the most likely of three steps, while the newly added genotype is at least 1% as likely as the
/// called one and the interval is at most 750 wide, then narrows it back (`getCiAlongX`,
/// `TwoAlleleStrGenotyper.cpp:81-141`). Unlike the one-allele walk, it never moves the call.
fn get_ci_along_x(
    best_x: i32,
    best_y: i32,
    mut likelihood: impl FnMut(i32, i32) -> f64,
) -> (i32, i32) {
    let mut y_from = best_y;
    let mut y_to = best_y;

    let top_gt_loglik = likelihood(best_x, best_y);
    get_ci(best_x, top_gt_loglik, |x_from, x_to| {
        let ll_shift_left0 = likelihood(*x_from - 1, y_from - 1);
        let ll_shift_left1 = likelihood(*x_from - 1, y_from);
        let ll_shift_left2 = likelihood(*x_from - 1, y_from + 1);
        let ll_shift_left = cpp_max(cpp_max(ll_shift_left0, ll_shift_left1), ll_shift_left2);

        let ll_shift_right0 = likelihood(*x_to + 1, y_to + 1);
        let ll_shift_right1 = likelihood(*x_to + 1, y_to);
        let ll_shift_right2 = likelihood(*x_to + 1, y_to - 1);
        let ll_shift_right = cpp_max(cpp_max(ll_shift_right0, ll_shift_right1), ll_shift_right2);

        let gt_loglik = if ll_shift_left >= ll_shift_right {
            *x_from -= 1;
            y_from -= get_y_step_along_x(ll_shift_left0, ll_shift_left1, ll_shift_left2);
            ll_shift_left
        } else {
            *x_to += 1;
            y_to += get_y_step_along_x(ll_shift_right0, ll_shift_right1, ll_shift_right2);
            ll_shift_right
        };
        (gt_loglik, top_gt_loglik)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn y_steps_prefer_staying_then_following_x() {
        assert_eq!(get_y_step_along_x(1.0, 1.0, 1.0), 0);
        assert_eq!(get_y_step_along_x(2.0, 1.0, 2.0), 1);
        assert_eq!(get_y_step_along_x(1.0, 1.0, 2.0), -1);
        assert_eq!(get_y_step_along_x(2.0, 1.0, 3.0), -1);
        assert_eq!(get_y_step_along_x(1.0, 2.0, 1.0), 0);
    }
}
