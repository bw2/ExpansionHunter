//! The genotype-quality model's per-allele features (port of `genotype_quality/GenotypeQualityFeatures.{hh,cpp}`): the
//! feature vector of one called allele, in the canonical order of `gqmodel::canonical_feature_names` (the training
//! side's features.py order), and the genotyping regime that picks the model set.
//!
//! The model was trained on values parsed from the emitted JSON, so the inputs the JSON rounds are rounded the same
//! way here: the coverage (2 decimals, by the caller) and the allele quality metrics and repeat purities (3 decimals).
//! Derived ratios stay unrounded. A missing value is NaN, which the model's trees route along their learned
//! missing-value branch.

use gqmodel::GenotypingRegime;

use crate::core::common::NumericInterval;
use crate::core::count_table::CountTable;
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::locus::allele_quality_metrics::AlleleMetrics;
use crate::locus::variant_findings::RepeatFindings;

/// The locus- and variant-level inputs shared by the alleles of a repeat variant (`LocusFeatureContext`,
/// `GenotypeQualityFeatures.hh:35-62`). The sentinels mean "not supplied" and become NaN features; production always
/// supplies every field, so only tests leave them unset.
#[derive(Debug, Clone, Copy)]
pub struct LocusFeatureContext<'a> {
    pub motif_size: i32,
    pub ref_size_bp: i32,
    pub spanning_reads: &'a CountTable,
    pub flanking_reads: &'a CountTable,
    pub hq_unambiguous_reads: &'a CountTable,
    /// The fraction of the reference repeat's bases that match a perfect repeat of the motif; -1.0 when not computed
    pub reference_repeat_purity: f64,
    /// The locus depth exactly as the JSON writes it (Coverage, rounded to 2 decimals); NaN when not supplied
    pub coverage: f64,
    /// The number of called alleles (1 hemizygous, 2 diploid) and of distinct sizes among them; 0 when not supplied
    pub num_alleles: i32,
    pub num_distinct_alleles: i32,
    /// The variant's in-repeat read counts, which give the full regimes' `inrepeat_total`
    pub inrepeat_reads: Option<&'a CountTable>,
    /// The other allele's size in repeat units in a diploid genotype; -1 when hemizygous or not supplied
    pub other_allele_size: i32,
}

impl<'a> LocusFeatureContext<'a> {
    /// A context with the given required inputs and every other field unset (the C++ member defaults).
    pub fn new(
        motif_size: i32,
        ref_size_bp: i32,
        spanning_reads: &'a CountTable,
        flanking_reads: &'a CountTable,
        hq_unambiguous_reads: &'a CountTable,
    ) -> Self {
        Self {
            motif_size,
            ref_size_bp,
            spanning_reads,
            flanking_reads,
            hq_unambiguous_reads,
            reference_repeat_purity: -1.0,
            coverage: f64::NAN,
            num_alleles: 0,
            num_distinct_alleles: 0,
            inrepeat_reads: None,
            other_allele_size: -1,
        }
    }
}

/// The number of distinct sizes in a genotype, the `n_distinct_alleles` feature: 1 for a homozygous or hemizygous
/// call, 2 for a heterozygous one (`numDistinctAllelesOf`, `GenotypeQualityFeatures.cpp:106-109`).
fn num_distinct_alleles_of(is_homozygous: bool, num_alleles: i32) -> i32 {
    if is_homozygous {
        1
    } else {
        num_alleles
    }
}

/// The model inputs of one allele of a repeat variant besides its quality metrics: the allele's rank (0 is the shorter
/// allele), its confidence interval and the context (`io/JsonWriter.cpp:436-459`). `coverage` is the locus depth as the
/// JSON writes it.
pub fn allele_feature_inputs<'a>(
    genotype: &RepeatGenotype,
    findings: &'a RepeatFindings,
    allele_number: i32,
    reference_repeat_purity: f64,
    coverage: f64,
    motif_size: i32,
    ref_size_bp: i32,
) -> (i32, NumericInterval, LocusFeatureContext<'a>) {
    let allele_rank = allele_number - 1;
    let ci = if allele_rank <= 0 {
        genotype.short_allele_size_in_units_ci()
    } else {
        genotype.long_allele_size_in_units_ci()
    };
    let num_alleles = genotype.num_alleles() as i32;
    let other_allele_size = if num_alleles < 2 {
        -1
    } else if allele_rank <= 0 {
        genotype.long_allele_size_in_units()
    } else {
        genotype.short_allele_size_in_units()
    };
    let ctx = LocusFeatureContext {
        reference_repeat_purity,
        coverage,
        num_alleles,
        num_distinct_alleles: num_distinct_alleles_of(genotype.is_homozygous(), num_alleles),
        inrepeat_reads: Some(&findings.counts_of_inrepeat_reads),
        other_allele_size,
        ..LocusFeatureContext::new(
            motif_size,
            ref_size_bp,
            &findings.counts_of_spanning_reads,
            &findings.counts_of_flanking_reads,
            &findings.counts_of_high_quality_unambiguous_reads,
        )
    };
    (allele_rank, ci, ctx)
}

/// The regime of an allele: Quick for a quick-genotyper call, otherwise FullSpanning when a spanning read has the
/// called size and FullNonspanning when none has (`genotypingRegimeOf`, `GenotypeQualityFeatures.cpp:111-118`).
pub fn genotyping_regime_of(quick_genotype: bool, spanning_at_called: i32) -> GenotypingRegime {
    if quick_genotype {
        GenotypingRegime::Quick
    } else if spanning_at_called >= 1 {
        GenotypingRegime::FullSpanning
    } else {
        GenotypingRegime::FullNonspanning
    }
}

/// Rounds to 3 decimals as the JSON writer does; NaN stays NaN (`roundLikeJson3`, `GenotypeQualityFeatures.cpp:58-61`).
fn round_like_json3(value: f64) -> f64 {
    (value * 1000.0).round() / 1000.0
}

/// The sum of a table's counts (`sumCounts`, `GenotypeQualityFeatures.cpp:63-71`).
fn sum_counts(table: &CountTable) -> i32 {
    table.iter().map(|(_, count)| count).sum()
}

/// The sum of the counts of elements above `threshold` (`countsAbove`, `GenotypeQualityFeatures.cpp:73-84`).
fn counts_above(table: &CountTable, threshold: i32) -> i32 {
    table
        .iter()
        .filter(|&(element, _)| element > threshold)
        .map(|(_, count)| count)
        .sum()
}

/// The (size, count) with the most spanning reads, the smallest size on a tie; (-1, 0) for an empty table
/// (`naiveSpanningMode`, `GenotypeQualityFeatures.cpp:86-102`).
fn naive_spanning_mode(table: &CountTable) -> (i32, i32) {
    let mut best = (-1, 0);
    for (size, count) in table.iter() {
        if count > best.1 {
            best = (size, count);
        }
    }
    best
}

/// The feature vector of one allele in the canonical order of `regime` (41 values for Quick, 49 for the full
/// regimes): `eh` is the called size in repeat units, `ci_start`/`ci_end` its confidence interval, `allele_rank` 0
/// for the short allele and 1 for the long one, and `aqm` the allele's quality metrics (`assembleFeatures`,
/// `GenotypeQualityFeatures.cpp:120-289`).
pub fn assemble_features(
    ctx: &LocusFeatureContext,
    allele_rank: i32,
    eh: i32,
    ci_start: i32,
    ci_end: i32,
    aqm: &AlleleMetrics,
    regime: GenotypingRegime,
) -> Vec<f64> {
    let motif_size = f64::from(ctx.motif_size);
    let ref_size_bp = f64::from(ctx.ref_size_bp);
    let num_repeats_in_reference = if motif_size > 0.0 {
        ref_size_bp / motif_size
    } else {
        f64::NAN
    };
    let eh_d = f64::from(eh);
    let eh_minus_ref = eh_d - num_repeats_in_reference;

    let ci_width = f64::from(ci_end - ci_start);
    let ci_asymmetry = f64::from((ci_end - eh) - (eh - ci_start)) / (ci_width + 1.0);
    let ci_over_eh = ci_width / (eh_d + 1.0);

    let spanning_total = sum_counts(ctx.spanning_reads);
    let hq_unamb_total = sum_counts(ctx.hq_unambiguous_reads);
    let flanking_total = sum_counts(ctx.flanking_reads);
    let spanning_at_called = ctx.spanning_reads.count_of(eh);
    let spanning_above_called = counts_above(ctx.spanning_reads, eh);
    let flanking_above_called = counts_above(ctx.flanking_reads, eh);
    let support_frac = if spanning_total > 0 {
        f64::from(spanning_at_called) / f64::from(spanning_total)
    } else {
        f64::NAN
    };
    // 0, not NaN, without flanking reads (also when there are no reads at all), as the training side computes it
    let flanking_frac = if flanking_total > 0 {
        f64::from(flanking_total) / f64::from(flanking_total + spanning_total)
    } else {
        0.0
    };

    let num_alleles = if ctx.num_alleles > 0 {
        f64::from(ctx.num_alleles)
    } else {
        f64::NAN
    };
    let num_distinct_alleles = if ctx.num_distinct_alleles > 0 {
        f64::from(ctx.num_distinct_alleles)
    } else {
        f64::NAN
    };

    // A purity of -1.0 (not computed) is missing (NaN), as the JSON leaves it out
    let reference_repeat_purity = if ctx.reference_repeat_purity >= 0.0 {
        round_like_json3(ctx.reference_repeat_purity)
    } else {
        f64::NAN
    };
    let read_repeat_purity = if aqm.read_repeat_purity >= 0.0 {
        round_like_json3(aqm.read_repeat_purity)
    } else {
        f64::NAN
    };

    let depth = round_like_json3(aqm.depth);
    let hq_reads = f64::from(aqm.high_quality_unambiguous_reads);
    let cov = ctx.coverage;
    let has_cov = !cov.is_nan() && cov > 0.0;

    let het_gap = if ctx.other_allele_size >= 0 {
        f64::from(eh - ctx.other_allele_size)
    } else {
        f64::NAN
    };
    let het_gap_bp = het_gap * motif_size;

    let (mode_size, mode_support) = naive_spanning_mode(ctx.spanning_reads);
    let eh_minus_spanning_mode = if mode_support > 0 {
        f64::from(eh - mode_size)
    } else {
        f64::NAN
    };

    let called_bp = eh_d * motif_size;
    let eh_minus_ref_bp = eh_minus_ref * motif_size;
    let log_eh_over_ref =
        if eh_d > 0.0 && !num_repeats_in_reference.is_nan() && num_repeats_in_reference > 0.0 {
            (eh_d / num_repeats_in_reference).ln()
        } else {
            f64::NAN
        };

    let per_cov = |value: f64| if has_cov { value / cov } else { f64::NAN };
    let hq_over_depth = if !depth.is_nan() && depth > 0.0 {
        hq_reads / depth
    } else {
        f64::NAN
    };

    let spanning_below_called = 0.0_f64.max(f64::from(
        spanning_total - spanning_at_called - spanning_above_called,
    ));
    let spanning_above_frac = if spanning_total > 0 {
        f64::from(spanning_above_called) / f64::from(spanning_total)
    } else {
        f64::NAN
    };
    let flanking_above_frac = if flanking_total > 0 {
        f64::from(flanking_above_called) / f64::from(flanking_total)
    } else {
        f64::NAN
    };

    let mut features = vec![
        motif_size,
        num_repeats_in_reference,
        ref_size_bp,
        eh_d,
        eh_minus_ref,
        f64::from(allele_rank),
        num_alleles,
        num_distinct_alleles,
        ci_width,
        ci_asymmetry,
        ci_over_eh,
        f64::from(spanning_total),
        f64::from(flanking_total),
        f64::from(spanning_at_called),
        f64::from(spanning_above_called),
        f64::from(flanking_above_called),
        support_frac,
        flanking_frac,
        cov,
        depth,
        hq_reads,
        round_like_json3(aqm.strand_bias_binomial_phred),
        round_like_json3(aqm.mean_inserted_bases_within_repeats),
        round_like_json3(aqm.mean_deleted_bases_within_repeats),
        reference_repeat_purity,
        read_repeat_purity,
        het_gap,
        het_gap_bp,
        eh_minus_spanning_mode,
        f64::from(mode_support),
        called_bp,
        eh_minus_ref_bp,
        log_eh_over_ref,
        per_cov(depth),
        per_cov(f64::from(spanning_total)),
        per_cov(f64::from(flanking_total)),
        per_cov(hq_reads),
        hq_over_depth,
        spanning_below_called,
        spanning_above_frac,
        flanking_above_frac,
    ];

    // The full regimes add the high-quality unambiguous read total, the flank-normalized depths and the in-repeat
    // features
    if regime != GenotypingRegime::Quick {
        let left_flank = round_like_json3(aqm.left_flank_normalized_depth);
        let right_flank = round_like_json3(aqm.right_flank_normalized_depth);
        let inrepeat_total = ctx
            .inrepeat_reads
            .map_or(f64::NAN, |table| f64::from(sum_counts(table)));
        let inrepeat_frac = if inrepeat_total.is_nan() {
            f64::NAN
        } else {
            let total_informative =
                f64::from(spanning_total) + f64::from(flanking_total) + inrepeat_total;
            if total_informative > 0.0 {
                inrepeat_total / total_informative
            } else {
                0.0
            }
        };
        features.extend([
            f64::from(hq_unamb_total),
            left_flank,
            right_flank,
            inrepeat_total,
            (left_flank - right_flank).abs(),
            left_flank.min(right_flank),
            per_cov(inrepeat_total),
            inrepeat_frac,
        ]);
    }

    debug_assert_eq!(
        features.len(),
        gqmodel::canonical_feature_names(regime).len()
    );
    features
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;

    // GenotypeQualityFeaturesTest.cpp (11 tests)

    fn table(entries: &[(i32, i32)]) -> CountTable {
        CountTable::from(entries.iter().copied().collect::<BTreeMap<_, _>>())
    }

    fn make_aqm() -> AlleleMetrics {
        AlleleMetrics {
            allele_number: 1,
            allele_size: 20,
            depth: 30.5,
            qd: 4.0,
            mean_inserted_bases_within_repeats: 0.3,
            mean_deleted_bases_within_repeats: 0.1,
            read_repeat_purity: 0.97,
            strand_bias_binomial_phred: 1.2,
            left_flank_normalized_depth: 0.9,
            right_flank_normalized_depth: 1.1,
            high_quality_unambiguous_reads: 12,
        }
    }

    #[test]
    fn genotyping_regime_routing() {
        assert_eq!(genotyping_regime_of(true, 0), GenotypingRegime::Quick);
        assert_eq!(genotyping_regime_of(true, 5), GenotypingRegime::Quick);
        assert_eq!(
            genotyping_regime_of(false, 1),
            GenotypingRegime::FullSpanning
        );
        assert_eq!(
            genotyping_regime_of(false, 8),
            GenotypingRegime::FullSpanning
        );
        assert_eq!(
            genotyping_regime_of(false, 0),
            GenotypingRegime::FullNonspanning
        );
    }

    #[test]
    fn full_genotyping_regime_vector_matches_features_py_order() {
        let spanning = table(&[(20, 8), (22, 1)]);
        let flanking = table(&[(18, 1), (25, 2)]);
        let hq = table(&[(20, 5)]);
        let inrepeat = table(&[(33, 4), (34, 1)]);
        let ctx = LocusFeatureContext {
            reference_repeat_purity: 0.92,
            coverage: 41.5,
            num_alleles: 2,
            num_distinct_alleles: 2,
            inrepeat_reads: Some(&inrepeat),
            other_allele_size: 26,
            ..LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq)
        };

        let f = assemble_features(
            &ctx,
            0,
            20,
            18,
            24,
            &make_aqm(),
            GenotypingRegime::FullSpanning,
        );

        assert_eq!(f.len(), 49);
        let expected = [
            3.0,               // motif_size
            10.0,              // num_repeats_in_reference = 30/3
            30.0,              // ref_size_bp
            20.0,              // eh
            10.0,              // eh_minus_ref = 20 - 10
            0.0,               // allele_rank
            2.0,               // n_alleles
            2.0,               // n_distinct_alleles (het)
            6.0,               // ci_width = 24 - 18
            (4.0 - 2.0) / 7.0, // ci_asymmetry = ((24-20)-(20-18))/(6+1)
            6.0 / 21.0,        // ci_over_eh = 6/(20+1)
            9.0,               // spanning_total = 8 + 1
            3.0,               // flanking_total = 1 + 2
            8.0,               // spanning_at_called = count at 20
            1.0,               // spanning_above_called = count of 22
            2.0,               // flanking_above_called = count of 25
            8.0 / 9.0,         // support_frac
            3.0 / 12.0,        // flanking_frac = 3 / (3 flanking + 9 spanning)
            41.5,              // coverage
            30.5,              // depth
            12.0,              // hq_unambiguous_reads
            1.2,               // strand_bias_phred
            0.3,               // mean_inserted_bases
            0.1,               // mean_deleted_bases
            0.92,              // reference_repeat_purity
            0.97,              // read_repeat_purity
            -6.0,              // het_gap = 20 - 26
            -18.0,             // het_gap_bp = -6 * 3
            0.0,               // eh_minus_spanning_mode_naive = 20 - 20
            8.0,               // spanning_mode_naive_support = 8
            60.0,              // called_bp = 20 * 3
            30.0,              // eh_minus_ref_bp = 10 * 3
            2.0_f64.ln(),      // log_eh_over_ref = log(20/10)
            30.5 / 41.5,       // depth_over_cov
            9.0 / 41.5,        // spanning_over_cov
            3.0 / 41.5,        // flanking_over_cov
            12.0 / 41.5,       // hq_over_cov
            12.0 / 30.5,       // hq_over_depth
            0.0,               // spanning_below_called = 9 - 8 - 1
            1.0 / 9.0,         // spanning_above_frac
            2.0 / 3.0,         // flanking_above_frac
            5.0,               // hq_unamb_total (full-only)
            0.9,               // left_flank_norm_depth
            1.1,               // right_flank_norm_depth
            5.0,               // inrepeat_total = 4 + 1
            f64::NAN,          // flank_norm_depth_diff, checked below
            0.9,               // min_flank_norm_depth
            5.0 / 41.5,        // inrepeat_over_cov
            5.0 / 17.0,        // inrepeat_frac = 5 / (9 + 3 + 5)
        ];
        for (index, (&actual, &expected)) in f.iter().zip(&expected).enumerate() {
            if index != 45 {
                assert_eq!(actual, expected, "feature {index}");
            }
        }
        assert!((f[45] - 0.2).abs() <= 1e-12); // flank_norm_depth_diff = |0.9 - 1.1|
                                               // An unsupplied in-repeat table is NaN, not 0
        let without_inrepeat = assemble_features(
            &LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq),
            0,
            20,
            18,
            24,
            &make_aqm(),
            GenotypingRegime::FullSpanning,
        );
        assert!(without_inrepeat[44].is_nan());
    }

    #[test]
    fn num_distinct_alleles_of_matches_len_set_genotype() {
        assert_eq!(num_distinct_alleles_of(true, 1), 1); // "20" -> {20}
        assert_eq!(num_distinct_alleles_of(true, 2), 1); // "20/20" -> {20}
        assert_eq!(num_distinct_alleles_of(false, 2), 2); // "20/97" -> {20, 97}
    }

    #[test]
    fn homozygous_and_hemizygous_distinct_allele_counts() {
        let spanning = table(&[(20, 8)]);
        let flanking = CountTable::new();
        let hq = table(&[(20, 5)]);
        let base = LocusFeatureContext {
            reference_repeat_purity: 0.92,
            coverage: 41.5,
            ..LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq)
        };
        // Diploid homozygous call (20/20): two alleles, one distinct size
        let hom = LocusFeatureContext {
            num_alleles: 2,
            num_distinct_alleles: 1,
            ..base
        };
        let f_hom = assemble_features(&hom, 0, 20, 18, 24, &make_aqm(), GenotypingRegime::Quick);
        assert_eq!(f_hom[6], 2.0);
        assert_eq!(f_hom[7], 1.0);
        // Hemizygous call (20): one allele, one distinct size
        let hemi = LocusFeatureContext {
            num_alleles: 1,
            num_distinct_alleles: 1,
            ..base
        };
        let f_hemi = assemble_features(&hemi, 0, 20, 18, 24, &make_aqm(), GenotypingRegime::Quick);
        assert_eq!(f_hemi[6], 1.0);
        assert_eq!(f_hemi[7], 1.0);
    }

    #[test]
    fn unset_locus_context_fields_map_to_nan() {
        let spanning = table(&[(20, 8)]);
        let flanking = CountTable::new();
        let hq = table(&[(20, 5)]);
        let ctx = LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq);

        let f = assemble_features(&ctx, 0, 20, 18, 24, &make_aqm(), GenotypingRegime::Quick);
        assert!(f[6].is_nan()); // n_alleles
        assert!(f[7].is_nan()); // n_distinct_alleles
        assert!(f[18].is_nan()); // coverage
        assert!(f[26].is_nan()); // het_gap
    }

    #[test]
    fn quick_genotyping_regime_omits_flank_depths() {
        let spanning = table(&[(20, 8)]);
        let flanking = CountTable::new();
        let hq = table(&[(20, 5)]);
        let ctx = LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq);

        let f = assemble_features(&ctx, 0, 20, 18, 24, &make_aqm(), GenotypingRegime::Quick);
        assert_eq!(f.len(), 41);
    }

    #[test]
    fn repeat_purity_sentinel_maps_to_nan() {
        let spanning = table(&[(20, 8)]);
        let flanking = CountTable::new();
        let hq = table(&[(20, 5)]);
        // The default reference purity (-1.0, not computed) and a read purity of -1.0 are both NaN
        let ctx = LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq);
        let aqm = AlleleMetrics {
            read_repeat_purity: -1.0,
            ..make_aqm()
        };

        let f = assemble_features(&ctx, 0, 20, 18, 24, &aqm, GenotypingRegime::Quick);
        assert!(f[24].is_nan()); // reference_repeat_purity
        assert!(f[25].is_nan()); // read_repeat_purity
    }

    #[test]
    fn support_frac_is_nan_when_no_spanning_reads() {
        let empty = CountTable::new();
        let ctx = LocusFeatureContext::new(3, 30, &empty, &empty, &empty);

        let f = assemble_features(&ctx, 0, 20, 18, 24, &make_aqm(), GenotypingRegime::Quick);
        assert!(f[16].is_nan()); // support_frac is undefined with 0 spanning reads
        assert_eq!(f[11], 0.0); // spanning_total
        assert_eq!(f[13], 0.0); // spanning_at_called
        assert_eq!(f[12], 0.0); // flanking_total
        assert_eq!(f[17], 0.0); // flanking_frac is 0, not NaN, with no reads of either kind
        assert!(f[28].is_nan()); // eh_minus_spanning_mode_naive
        assert_eq!(f[29], 0.0); // spanning_mode_naive_support
    }

    #[test]
    fn values_keep_full_double_precision_for_the_model() {
        // 47.47 and 21/53 are not exactly representable in single precision, so a round trip through f32 would show
        let spanning = table(&[(20, 32)]);
        let flanking = table(&[(25, 21)]);
        let hq = table(&[(20, 5)]);
        let ctx = LocusFeatureContext {
            reference_repeat_purity: 0.92,
            coverage: 47.47,
            num_alleles: 2,
            num_distinct_alleles: 2,
            ..LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq)
        };

        let f = assemble_features(&ctx, 0, 20, 18, 24, &make_aqm(), GenotypingRegime::Quick);
        assert_eq!(f[18], 47.47); // coverage, not its f32 image
        assert_eq!(f[17], 21.0 / 53.0); // flanking_frac, not its f32 image
        assert_ne!(f[18], f64::from(47.47_f32));
        assert_ne!(f[17], f64::from((21.0 / 53.0) as f32));
        assert_eq!(f[12], 21.0); // flanking_total
        let unsupplied = assemble_features(
            &LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq),
            0,
            20,
            18,
            24,
            &make_aqm(),
            GenotypingRegime::Quick,
        );
        assert!(unsupplied[18].is_nan()); // an unsupplied coverage is still NaN
    }

    #[test]
    fn allele_metrics_are_rounded_to_3_decimals_like_the_emitted_json() {
        let spanning = table(&[(20, 8)]);
        let flanking = CountTable::new();
        let hq = table(&[(20, 5)]);
        let ctx = LocusFeatureContext {
            reference_repeat_purity: 0.9166666,
            coverage: 41.5,
            num_alleles: 2,
            num_distinct_alleles: 2,
            ..LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq)
        };
        let aqm = AlleleMetrics {
            depth: 22.3333333,
            strand_bias_binomial_phred: 5.4321987,
            read_repeat_purity: 0.9594999,
            left_flank_normalized_depth: 0.7776666,
            ..make_aqm()
        };

        let f = assemble_features(&ctx, 0, 20, 18, 24, &aqm, GenotypingRegime::FullSpanning);
        assert_eq!(f[19], 22.333); // depth
        assert_eq!(f[21], 5.432); // strand_bias_phred
        assert_eq!(f[24], 0.917); // reference_repeat_purity
        assert_eq!(f[25], 0.959); // read_repeat_purity
        assert_eq!(f[42], 0.778); // left_flank_norm_depth (full-only)
        assert_ne!(f[19], 22.3333333); // the unrounded value must not reach the model
    }

    #[test]
    fn canonical_names_match_assembler_order() {
        let quick = gqmodel::canonical_feature_names(GenotypingRegime::Quick);
        let full = gqmodel::canonical_feature_names(GenotypingRegime::FullSpanning);
        assert_eq!(quick.len(), 41);
        assert_eq!(full.len(), 49);
        assert_eq!(quick[0], "motif_size");
        assert_eq!(quick[6], "n_alleles");
        assert_eq!(quick[7], "n_distinct_alleles");
        assert_eq!(quick[12], "flanking_total");
        assert_eq!(quick[17], "flanking_frac");
        assert_eq!(quick[18], "coverage");
        assert_eq!(quick[19], "depth");
        assert_eq!(quick[23], "mean_deleted_bases");
        assert_eq!(quick[24], "reference_repeat_purity");
        assert_eq!(quick[25], "read_repeat_purity");
        assert_eq!(quick[26], "het_gap");
        assert_eq!(quick[40], "flanking_above_frac");
        assert_eq!(full[41], "hq_unamb_total");
        assert_eq!(full[42], "left_flank_norm_depth");
        assert_eq!(full[43], "right_flank_norm_depth");
        assert_eq!(full[44], "inrepeat_total");
        assert_eq!(full[48], "inrepeat_frac");
        assert_eq!(&full[..41], quick); // full is quick + 8
        assert_eq!(
            gqmodel::canonical_feature_names(GenotypingRegime::FullNonspanning),
            full
        );
    }
}
