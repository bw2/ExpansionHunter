//! The small-variant genotyper (port of `genotyping/SmallVariantGenotyper.{hh,cpp}`).

use crate::core::common::AlleleCount;
use crate::genotyping::small_variant_genotype::{AlleleType, SmallVariantGenotype};
use crate::util::boost_math::PoissonDistribution;
use crate::{Error, Result};

/// Rate of reads supporting an allele that is not present; hard-coded (`SmallVariantGenotyper.hh:74`)
const ERROR_RATE: f64 = 0.05;

/// Calls the most likely genotype from the read counts supporting the reference and the alternate allele
/// (`SmallVariantGenotyper.hh:34-75`)
#[derive(Debug, Clone, Copy)]
pub struct SmallVariantGenotyper {
    haplotype_depth: f64,
    expected_allele_count: AlleleCount,
}

impl SmallVariantGenotyper {
    /// `haplotype_depth` is the expected read depth of one allele. C++ also rejects a ploidy above 2 when
    /// genotyping; `AlleleCount` cannot hold one.
    pub fn new(haplotype_depth: f64, expected_allele_count: AlleleCount) -> Self {
        Self {
            haplotype_depth,
            expected_allele_count,
        }
    }

    /// The most likely genotype, trying RR, RA, AA (or R, A for one allele) in that order and keeping the first of
    /// equally likely ones; `None` without reads (`SmallVariantGenotyper.cpp:34-74`). Fails, with the C++ messages,
    /// for negative counts, and when there are reads but the haplotype depth is not finite and positive (Boost's
    /// Poisson distribution rejects the mean).
    pub fn genotype(&self, ref_count: i32, alt_count: i32) -> Result<Option<SmallVariantGenotype>> {
        if ref_count < 0 || alt_count < 0 {
            return Err(Error::msg(format!(
                "Invalid read counts: {ref_count} {alt_count}"
            )));
        }

        use AlleleType::{Alt, Ref};
        let possible_genotypes: &[SmallVariantGenotype] = match self.expected_allele_count {
            AlleleCount::One => &[
                SmallVariantGenotype::Haploid(Ref),
                SmallVariantGenotype::Haploid(Alt),
            ],
            AlleleCount::Two => &[
                SmallVariantGenotype::Diploid(Ref, Ref),
                SmallVariantGenotype::Diploid(Ref, Alt),
                SmallVariantGenotype::Diploid(Alt, Alt),
            ],
        };

        let total_read_count = ref_count + alt_count;
        if total_read_count == 0 {
            // Missing genotype
            return Ok(None);
        }

        let mut most_likely_genotype_index = 0;
        let mut best_likelihood = 0.0;
        for (genotype_index, genotype) in possible_genotypes.iter().enumerate() {
            let current_likelihood = self.genotype_likelihood(*genotype, ref_count, alt_count)?;
            if genotype_index == 0 || current_likelihood > best_likelihood {
                best_likelihood = current_likelihood;
                most_likely_genotype_index = genotype_index;
            }
        }
        Ok(Some(possible_genotypes[most_likely_genotype_index]))
    }

    /// log P(alt count) + log P(ref count), each from a Poisson distribution: with mean 0.05 for an allele absent
    /// from the genotype, else with mean copy number * haplotype depth, where homozygous genotypes (haploid ones
    /// included) have copy number 2. The pdf is computed in linear space, so a count it rates impossible gives -inf,
    /// and an infinite sum becomes `f64::MIN` (`SmallVariantGenotyper.cpp:94-115`).
    fn genotype_likelihood(
        &self,
        current_genotype: SmallVariantGenotype,
        ref_count: i32,
        alt_count: i32,
    ) -> Result<f64> {
        let error_distribution = PoissonDistribution::new(ERROR_RATE).map_err(Error::Msg)?;

        let is_homozygous = current_genotype.is_hom_ref() || current_genotype.is_hom_alt();
        let copy_number_of_existing_allele = if is_homozygous { 2 } else { 1 };
        let count_distribution = PoissonDistribution::new(
            f64::from(copy_number_of_existing_allele) * self.haplotype_depth,
        )
        .map_err(Error::Msg)?;

        // The counts were checked to be non-negative
        let (ref_count, alt_count) = (ref_count as u32, alt_count as u32);
        let mut genotype_likelihood = if current_genotype.is_hom_ref() {
            error_distribution.pdf(alt_count).ln()
        } else {
            count_distribution.pdf(alt_count).ln()
        };
        genotype_likelihood += if current_genotype.is_hom_alt() {
            error_distribution.pdf(ref_count).ln()
        } else {
            count_distribution.pdf(ref_count).ln()
        };

        if genotype_likelihood.is_infinite() {
            genotype_likelihood = f64::MIN;
        }
        Ok(genotype_likelihood)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use AlleleType::{Alt, Ref};

    // SmallVariantGenotyperTest.cpp

    #[test]
    fn small_variant_genotyper_throws_with_illegal_parameter() {
        // The triploid case of the C++ test cannot be expressed: AlleleCount has no third value
        let neg_count_genotyper = SmallVariantGenotyper::new(30.0, AlleleCount::Two);
        assert_eq!(
            neg_count_genotyper
                .genotype(-1, 20)
                .unwrap_err()
                .to_string(),
            "Invalid read counts: -1 20"
        );
    }

    #[test]
    fn small_variant_genotyper_regular_genotye() {
        let genotyper = SmallVariantGenotyper::new(30.0, AlleleCount::Two);

        let ref_genotype = SmallVariantGenotype::Diploid(Ref, Ref);
        let gt0 = genotyper.genotype(20, 1).unwrap().unwrap();
        assert_eq!(ref_genotype, gt0);

        let het_genotype = SmallVariantGenotype::Diploid(Ref, Alt);
        let gt1 = genotyper.genotype(20, 19).unwrap().unwrap();
        assert_eq!(het_genotype, gt1);

        let alt_genotype = SmallVariantGenotype::Diploid(Alt, Alt);
        let gt2 = genotyper.genotype(1, 20).unwrap().unwrap();
        assert_eq!(alt_genotype, gt2);
    }

    // Rust-only tests

    #[test]
    fn no_reads_give_no_genotype() {
        let genotyper = SmallVariantGenotyper::new(30.0, AlleleCount::Two);
        assert_eq!(genotyper.genotype(0, 0).unwrap(), None);
        // Even with an invalid depth, which is only checked once there are reads
        let genotyper = SmallVariantGenotyper::new(0.0, AlleleCount::Two);
        assert_eq!(genotyper.genotype(0, 0).unwrap(), None);
        assert_eq!(
            genotyper.genotype(1, 0).unwrap_err().to_string(),
            "Error in function boost::math::poisson_distribution<double>::poisson_distribution: Mean argument is 0, \
             but must be > 0 !"
        );
    }

    #[test]
    fn haploid_genotypes_use_twice_the_haplotype_depth() {
        let genotyper = SmallVariantGenotyper::new(15.0, AlleleCount::One);
        assert_eq!(
            genotyper.genotype(30, 0).unwrap(),
            Some(SmallVariantGenotype::Haploid(Ref))
        );
        assert_eq!(
            genotyper.genotype(1, 29).unwrap(),
            Some(SmallVariantGenotype::Haploid(Alt))
        );
    }

    #[test]
    fn deep_coverage_ties_at_the_lowest_likelihood_keep_the_first_genotype() {
        // At this depth every genotype's likelihood underflows to -inf and is clamped to f64::MIN; RR is kept
        let genotyper = SmallVariantGenotyper::new(10.0, AlleleCount::Two);
        assert_eq!(
            genotyper.genotype(20000, 20000).unwrap(),
            Some(SmallVariantGenotype::Diploid(Ref, Ref))
        );
    }
}
