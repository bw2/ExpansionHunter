//! Repeat genotypes: one or two allele sizes with confidence intervals (port of
//! `genotyping/RepeatGenotype.{hh,cpp}`).
//!
//! Not ported: `setShortAlleleSizeInUnits`/`setLongAlleleSizeInUnits` (unused).

use std::fmt;

use crate::core::common::NumericInterval;
use crate::{Error, Result};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct RepeatAllele {
    num_repeat_units: i32,
    ci: NumericInterval,
}

/// A haploid or diploid repeat genotype in repeat units, each allele with a confidence interval that contains it
/// (`RepeatGenotype.hh:36-111`). The short allele is the first, the long allele the last (the same allele for a
/// haploid genotype).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RepeatGenotype {
    repeat_unit_len: i32,
    alleles: Vec<RepeatAllele>,
}

impl RepeatGenotype {
    /// A genotype whose confidence intervals are the allele sizes themselves. Fails, with the C++ `std::logic_error`
    /// message, unless there are one or two sizes and the first is not longer (in bp) than the last
    /// (`RepeatGenotype.hh:39-51` and `assertValidity`, `RepeatGenotype.cpp:32-56`).
    pub fn new(repeat_unit_len: i32, allele_sizes: &[i32]) -> Result<Self> {
        let genotype = Self {
            repeat_unit_len,
            alleles: allele_sizes
                .iter()
                .map(|&size| RepeatAllele {
                    num_repeat_units: size,
                    ci: NumericInterval {
                        start: size,
                        end: size,
                    },
                })
                .collect(),
        };
        if genotype.alleles.is_empty() || genotype.alleles.len() > 2 {
            return Err(Error::msg(format!(
                "{} is not a valid number of alleles",
                genotype.alleles.len()
            )));
        }
        if genotype.short_allele_size_in_bp() > genotype.long_allele_size_in_bp() {
            return Err(Error::msg("Allele sizes are not ordered"));
        }
        Ok(genotype)
    }

    pub fn repeat_unit_len(&self) -> i32 {
        self.repeat_unit_len
    }

    pub fn num_alleles(&self) -> usize {
        self.alleles.len()
    }

    pub fn is_homozygous(&self) -> bool {
        self.short_allele_size_in_units() == self.long_allele_size_in_units()
    }

    fn short_allele(&self) -> &RepeatAllele {
        self.alleles.first().expect("one or two alleles")
    }

    fn long_allele(&self) -> &RepeatAllele {
        self.alleles.last().expect("one or two alleles")
    }

    pub fn short_allele_size_in_units(&self) -> i32 {
        self.short_allele().num_repeat_units
    }

    pub fn short_allele_size_in_bp(&self) -> i32 {
        self.short_allele().num_repeat_units * self.repeat_unit_len
    }

    pub fn short_allele_size_in_units_ci(&self) -> NumericInterval {
        self.short_allele().ci
    }

    /// Sets the short allele's CI, widened to contain the allele size (`RepeatGenotype.hh:57-64`)
    pub fn set_short_allele_size_in_units_ci(&mut self, lower_bound: i32, upper_bound: i32) {
        let allele = self.alleles.first_mut().expect("one or two alleles");
        allele.ci = widened_ci(allele.num_repeat_units, lower_bound, upper_bound);
    }

    pub fn long_allele_size_in_units(&self) -> i32 {
        self.long_allele().num_repeat_units
    }

    pub fn long_allele_size_in_bp(&self) -> i32 {
        self.long_allele().num_repeat_units * self.repeat_unit_len
    }

    pub fn long_allele_size_in_units_ci(&self) -> NumericInterval {
        self.long_allele().ci
    }

    /// Sets the long allele's CI, widened to contain the allele size (`RepeatGenotype.hh:75-82`)
    pub fn set_long_allele_size_in_units_ci(&mut self, lower_bound: i32, upper_bound: i32) {
        let allele = self.alleles.last_mut().expect("one or two alleles");
        allele.ci = widened_ci(allele.num_repeat_units, lower_bound, upper_bound);
    }
}

/// The CI [min(lower, size), max(upper, size)], which always passes the C++ validity check
fn widened_ci(allele_size: i32, lower_bound: i32, upper_bound: i32) -> NumericInterval {
    NumericInterval {
        start: lower_bound.min(allele_size),
        end: upper_bound.max(allele_size),
    }
}

impl fmt::Display for RepeatGenotype {
    /// "start-end" of the short allele's CI, then "/start-end" of the long allele's for a diploid genotype
    /// (`RepeatGenotype.cpp:58-72`)
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.short_allele_size_in_units_ci())?;
        if self.num_alleles() == 2 {
            write!(f, "/{}", self.long_allele_size_in_units_ci())?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn interval(start: i32, end: i32) -> NumericInterval {
        NumericInterval { start, end }
    }

    // RepeatGenotypeTest.cpp

    #[test]
    fn initializing_repeat_genotype_haploid_genotype_initialized() {
        let repeat_unit_len = 3;
        let genotype = RepeatGenotype::new(repeat_unit_len, &[2]).unwrap();

        assert_eq!(1, genotype.num_alleles());
        assert_eq!(2, genotype.short_allele_size_in_units());
        assert_eq!(2, genotype.long_allele_size_in_units());
    }

    #[test]
    fn initializing_repeat_genotype_diploid_genotype_initialized() {
        let genotype = RepeatGenotype::new(3, &[2, 3]).unwrap();

        assert_eq!(2, genotype.num_alleles());
        assert_eq!(2, genotype.short_allele_size_in_units());
        assert_eq!(3, genotype.long_allele_size_in_units());
    }

    #[test]
    fn extracting_allele_sizes_in_bases_diploid_genotype_sizes_extracted() {
        let genotype = RepeatGenotype::new(3, &[2, 3]).unwrap();

        assert_eq!(6, genotype.short_allele_size_in_bp());
        assert_eq!(9, genotype.long_allele_size_in_bp());
    }

    #[test]
    fn initializing_repeat_genotype_nether_diploid_nor_haploid_genotype_exception_thrown() {
        assert_eq!(
            RepeatGenotype::new(3, &[]).unwrap_err().to_string(),
            "0 is not a valid number of alleles"
        );
        assert_eq!(
            RepeatGenotype::new(3, &[1, 2, 3]).unwrap_err().to_string(),
            "3 is not a valid number of alleles"
        );
    }

    #[test]
    fn initializing_repeat_genotype_unordered_allele_sizes_exception_thrown() {
        assert_eq!(
            RepeatGenotype::new(3, &[5, 2]).unwrap_err().to_string(),
            "Allele sizes are not ordered"
        );
    }

    #[test]
    fn setting_allele_sizes_cis_typical_genotype_ci_set() {
        let mut genotype = RepeatGenotype::new(3, &[2, 3]).unwrap();

        genotype.set_short_allele_size_in_units_ci(1, 5);
        genotype.set_long_allele_size_in_units_ci(2, 8);

        assert_eq!(interval(1, 5), genotype.short_allele_size_in_units_ci());
        assert_eq!(interval(2, 8), genotype.long_allele_size_in_units_ci());
    }

    #[test]
    fn setting_allele_sizes_cis_ci_not_covering_repeat_size_ci_size_extended() {
        let mut genotype = RepeatGenotype::new(3, &[2, 3]).unwrap();
        genotype.set_short_allele_size_in_units_ci(0, 1);
        genotype.set_long_allele_size_in_units_ci(4, 5);

        assert_eq!(interval(0, 2), genotype.short_allele_size_in_units_ci());
        assert_eq!(interval(3, 5), genotype.long_allele_size_in_units_ci());
    }

    #[test]
    fn testing_homozygosity_typical_genotypes_homozygosity_determined() {
        assert!(RepeatGenotype::new(3, &[2]).unwrap().is_homozygous());
        assert!(!RepeatGenotype::new(3, &[2, 3]).unwrap().is_homozygous());
        assert!(RepeatGenotype::new(3, &[3, 3]).unwrap().is_homozygous());
    }

    // Rust-only tests

    #[test]
    fn genotypes_print_their_confidence_intervals() {
        let mut genotype = RepeatGenotype::new(3, &[2, 12]).unwrap();
        genotype.set_short_allele_size_in_units_ci(2, 17);
        genotype.set_long_allele_size_in_units_ci(2, 73);
        assert_eq!(genotype.to_string(), "2-17/2-73");
        assert_eq!(RepeatGenotype::new(3, &[4]).unwrap().to_string(), "4-4");
    }

    #[test]
    fn a_haploid_genotype_has_one_allele_for_both_short_and_long() {
        let mut genotype = RepeatGenotype::new(2, &[7]).unwrap();
        genotype.set_long_allele_size_in_units_ci(5, 9);
        assert_eq!(interval(5, 9), genotype.short_allele_size_in_units_ci());
        assert_eq!(14, genotype.long_allele_size_in_bp());
    }
}
