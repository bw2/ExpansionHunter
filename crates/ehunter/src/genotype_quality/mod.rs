//! The genotype-quality annotation: each called repeat allele's feature vector and its prediction by the
//! genotype-quality model (`gqmodel`), which the JSON writers add to the allele's quality metrics as
//! PredictedLengthCorrectionFactor, pOk, pTooShort and pTooLong (port of `genotype_quality/GenotypeQualityFeatures`
//! and `genotype_quality/GenotypeQualityAnnotator`).

pub mod annotator;
pub mod features;
