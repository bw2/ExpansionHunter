//! Checks for the presence of an allele from read counts (port of `genotyping/AlleleChecker.{hh,cpp}`).

use std::fmt;

use crate::util::boost_math::lgamma;
use crate::{Error, Result};

/// `AlleleChecker.hh:28-33`
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlleleStatus {
    Present,
    Absent,
    Uncertain,
}

impl fmt::Display for AlleleStatus {
    /// `AlleleChecker.cpp:76-93`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            AlleleStatus::Absent => "Absent",
            AlleleStatus::Present => "Present",
            AlleleStatus::Uncertain => "Uncertain",
        })
    }
}

/// `AlleleChecker.hh:35-46`
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AlleleCheckSummary {
    pub status: AlleleStatus,
    /// log10 of the likelihood ratio for the allele being present
    pub log_likelihood_ratio: f64,
}

/// Decides whether an allele is present (at least one copy) by comparing a Poisson model of its read count with a
/// binomial model of erroneous reads (`AlleleChecker.hh:51-76`)
#[derive(Debug, Clone, Copy)]
pub struct AlleleChecker {
    /// Rate of reads that support the allele by error
    error_rate: f64,
    /// The likelihood ratio needed to call the allele present or absent
    likelihood_ratio_threshold: f64,
}

/// count * ln(lambda) - lambda - lgamma(count + 1) (`poissonLogPmf`, `AlleleChecker.cpp:31-34`)
fn poisson_log_pmf(lambda: f64, count: f64) -> f64 {
    count * lambda.ln() - lambda - lgamma(count + 1.0)
}

/// `logBeta`, `AlleleChecker.cpp:36`
fn log_beta(a: i32, b: i32) -> f64 {
    lgamma(f64::from(a)) + lgamma(f64::from(b)) - lgamma(f64::from(a + b))
}

/// `logBinomCoef`, `AlleleChecker.cpp:38`. Boost's `log1p` of an integer argument computes log(1 + n).
fn log_binom_coef(n: i32, k: i32) -> f64 {
    -(1.0 + f64::from(n)).ln() - log_beta(n - k + 1, k + 1)
}

/// `binomLogPmf`, `AlleleChecker.cpp:40-43`
fn binom_log_pmf(n: i32, p: f64, count: i32) -> f64 {
    log_binom_coef(n, count) + f64::from(count) * p.ln() + f64::from(n - count) * (-p).ln_1p()
}

impl AlleleChecker {
    /// Fails, with the C++ messages, unless 0 < error rate < 1 and the threshold is not negative; both come from the
    /// catalog, or are valid defaults
    /// (`AlleleChecker.hh:54-66`)
    pub fn new(error_rate: f64, llr_threshold: f64) -> Result<Self> {
        if error_rate <= 0.0 || error_rate >= 1.0 {
            return Err(Error::unusable_locus(
                "locus_definition_invalid_genotyping_parameter",
                "Error rate must be positive and less than 1",
            ));
        }
        if llr_threshold < 0.0 {
            return Err(Error::unusable_locus(
                "locus_definition_invalid_genotyping_parameter",
                "Likelihood Ratio threshold must be positive",
            ));
        }
        Ok(Self {
            error_rate,
            likelihood_ratio_threshold: llr_threshold,
        })
    }

    /// The allele is present if log10(LR) > log10(threshold), absent if it is < -log10(threshold), else uncertain,
    /// where LR compares a Poisson(haplotype depth) model of the allele's read count with a binomial model in which
    /// each read supports the allele by error (`AlleleChecker.cpp:47-74`). Fails, with the C++ messages, for a
    /// non-positive depth or negative counts.
    pub fn check(
        &self,
        haplotype_depth: f64,
        target_allele_count: i32,
        other_allele_count: i32,
    ) -> Result<AlleleCheckSummary> {
        if haplotype_depth <= 0.0 {
            return Err(Error::msg("Haplotype depth must be positive"));
        }
        if target_allele_count < 0 || other_allele_count < 0 {
            return Err(Error::msg("Negative read counts are not allowed"));
        }

        let total_read_count = target_allele_count + other_allele_count;
        let ll0 = if total_read_count > 0 {
            binom_log_pmf(total_read_count, self.error_rate, target_allele_count)
        } else {
            0.0
        };
        let ll1 = poisson_log_pmf(haplotype_depth, f64::from(target_allele_count));

        let mut status = AlleleStatus::Uncertain;
        let log_likelihood_ratio = (ll1 - ll0) / 10f64.ln();
        if log_likelihood_ratio < -self.likelihood_ratio_threshold.log10() {
            status = AlleleStatus::Absent;
        } else if log_likelihood_ratio > self.likelihood_ratio_threshold.log10() {
            status = AlleleStatus::Present;
        }

        Ok(AlleleCheckSummary {
            status,
            log_likelihood_ratio,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn status(checker: &AlleleChecker, depth: f64, target: i32, other: i32) -> AlleleStatus {
        checker.check(depth, target, other).unwrap().status
    }

    // AlleleCheckerTest.cpp

    #[test]
    fn allele_checker_throws_with_illegal_parameter() {
        assert_eq!(
            AlleleChecker::new(1.0, 10000.0).unwrap_err(),
            Error::unusable_locus(
                "locus_definition_invalid_genotyping_parameter",
                "Error rate must be positive and less than 1"
            )
        );
        assert_eq!(
            AlleleChecker::new(0.01, -1.0).unwrap_err(),
            Error::unusable_locus(
                "locus_definition_invalid_genotyping_parameter",
                "Likelihood Ratio threshold must be positive"
            )
        );

        let checker = AlleleChecker::new(0.02, 10000.0).unwrap();
        assert_eq!(
            checker.check(0.0, 10, 20).unwrap_err().to_string(),
            "Haplotype depth must be positive"
        );
        assert_eq!(
            checker.check(15.0, -1, 20).unwrap_err().to_string(),
            "Negative read counts are not allowed"
        );
    }

    #[test]
    fn allele_checker_no_reads() {
        let checker = AlleleChecker::new(0.02, 10000.0).unwrap();
        assert_eq!(AlleleStatus::Absent, status(&checker, 15.0, 0, 0));
    }

    #[test]
    fn allele_checker_normal_coverage() {
        let checker = AlleleChecker::new(0.02, 10000.0).unwrap();
        assert_eq!(AlleleStatus::Present, status(&checker, 15.0, 30, 30));
        assert_eq!(AlleleStatus::Present, status(&checker, 15.0, 10, 45));
        assert_eq!(AlleleStatus::Present, status(&checker, 15.0, 10, 0));
        assert_eq!(AlleleStatus::Present, status(&checker, 15.0, 50, 60));

        assert_eq!(AlleleStatus::Absent, status(&checker, 15.0, 0, 30));
        assert_eq!(AlleleStatus::Absent, status(&checker, 15.0, 1, 60));
        assert_eq!(AlleleStatus::Absent, status(&checker, 15.0, 1, 5));

        assert_eq!(AlleleStatus::Uncertain, status(&checker, 15.0, 5, 30));
        assert_eq!(AlleleStatus::Uncertain, status(&checker, 15.0, 1, 0));
    }

    #[test]
    fn allele_checker_low_coverage_call() {
        let checker = AlleleChecker::new(0.02, 10000.0).unwrap();
        assert_eq!(AlleleStatus::Uncertain, status(&checker, 5.0, 0, 15));
        assert_eq!(AlleleStatus::Uncertain, status(&checker, 5.0, 1, 5));
        assert_eq!(AlleleStatus::Present, status(&checker, 5.0, 7, 5));
    }

    #[test]
    fn allele_presence_checker_high_coverage() {
        let checker = AlleleChecker::new(0.02, 10000.0).unwrap();
        assert_eq!(AlleleStatus::Present, status(&checker, 1500.0, 1000, 4500));
        assert_eq!(AlleleStatus::Absent, status(&checker, 1500.0, 300, 4500));
        assert_eq!(AlleleStatus::Uncertain, status(&checker, 1500.0, 509, 4500));
    }

    // Rust-only tests

    #[test]
    fn statuses_print_their_names() {
        assert_eq!(AlleleStatus::Present.to_string(), "Present");
        assert_eq!(AlleleStatus::Absent.to_string(), "Absent");
        assert_eq!(AlleleStatus::Uncertain.to_string(), "Uncertain");
    }
}
