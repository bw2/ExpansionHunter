//! Small-variant genotypes (port of `genotyping/SmallVariantGenotype.{hh,cpp}`).

use std::fmt;

/// `SmallVariantGenotype.hh:30-34`
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlleleType {
    Ref,
    Alt,
}

/// A haploid or diploid genotype of reference and alternate alleles (`SmallVariantGenotype.hh:36-56`). As in C++, a
/// haploid genotype is never equal to a diploid one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SmallVariantGenotype {
    Haploid(AlleleType),
    Diploid(AlleleType, AlleleType),
}

impl SmallVariantGenotype {
    pub fn first_allele_type(&self) -> AlleleType {
        match *self {
            SmallVariantGenotype::Haploid(allele_type) => allele_type,
            SmallVariantGenotype::Diploid(first, _) => first,
        }
    }

    /// The last allele: the only allele of a haploid genotype
    pub fn second_allele_type(&self) -> AlleleType {
        match *self {
            SmallVariantGenotype::Haploid(allele_type) => allele_type,
            SmallVariantGenotype::Diploid(_, second) => second,
        }
    }

    /// True for a haploid reference genotype too
    pub fn is_hom_ref(&self) -> bool {
        self.first_allele_type() == AlleleType::Ref && self.second_allele_type() == AlleleType::Ref
    }

    /// True for a haploid alternate genotype too
    pub fn is_hom_alt(&self) -> bool {
        self.first_allele_type() == AlleleType::Alt && self.second_allele_type() == AlleleType::Alt
    }
}

impl fmt::Display for SmallVariantGenotype {
    /// "0" or "1" for a haploid genotype; "0/0", "1/1" or "0/1" for a diploid one (`SmallVariantGenotype.cpp:29-53`)
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        use AlleleType::{Alt, Ref};
        use SmallVariantGenotype::{Diploid, Haploid};

        f.write_str(match self {
            Haploid(Ref) => "0",
            Haploid(Alt) => "1",
            Diploid(Ref, Ref) => "0/0",
            Diploid(Alt, Alt) => "1/1",
            Diploid(Ref, Alt) | Diploid(Alt, Ref) => "0/1",
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use AlleleType::{Alt, Ref};

    #[test]
    fn genotypes_print_as_vcf_genotypes() {
        assert_eq!(SmallVariantGenotype::Haploid(Ref).to_string(), "0");
        assert_eq!(SmallVariantGenotype::Haploid(Alt).to_string(), "1");
        assert_eq!(SmallVariantGenotype::Diploid(Ref, Ref).to_string(), "0/0");
        assert_eq!(SmallVariantGenotype::Diploid(Alt, Alt).to_string(), "1/1");
        assert_eq!(SmallVariantGenotype::Diploid(Ref, Alt).to_string(), "0/1");
        assert_eq!(SmallVariantGenotype::Diploid(Alt, Ref).to_string(), "0/1");
    }

    #[test]
    fn haploid_genotypes_count_as_homozygous() {
        assert!(SmallVariantGenotype::Haploid(Ref).is_hom_ref());
        assert!(SmallVariantGenotype::Haploid(Alt).is_hom_alt());
        assert_ne!(
            SmallVariantGenotype::Haploid(Ref),
            SmallVariantGenotype::Diploid(Ref, Ref)
        );
    }
}
