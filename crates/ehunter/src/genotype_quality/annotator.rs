//! One allele's genotype-quality prediction: its regime, its features in the model's order and both model heads (port
//! of `genotype_quality/GenotypeQualityAnnotator.{hh,cpp}`). The JSON writers call it for every allele that gets the
//! GQ fields (`output::json_writer`).

use gqmodel::{AllelePrediction, GenotypeQualityModel};

use crate::genotype_quality::features::{
    assemble_features, genotyping_regime_of, LocusFeatureContext,
};
use crate::locus::allele_quality_metrics::AlleleMetrics;

/// Predicts one allele: `quick_genotype` is the quick-genotyper flag, `eh` the called size in repeat units,
/// `ci_start`/`ci_end` its confidence interval and `aqm` its quality metrics. The allele's canonical features are put
/// in the model's feature order by the model's feature-name map; every index is valid, since loading a model rejects
/// a feature this build does not produce (C++ checks it here, `:54-66`). The length-correction head is skipped, giving
/// a factor of 1, when the 3-decimal pOk is at least 0.5 (`predictAllele`, `GenotypeQualityAnnotator.cpp:37-69`).
#[allow(clippy::too_many_arguments)]
pub fn predict_allele(
    model: &GenotypeQualityModel,
    quick_genotype: bool,
    ctx: &LocusFeatureContext,
    allele_rank: i32,
    eh: i32,
    ci_start: i32,
    ci_end: i32,
    aqm: &AlleleMetrics,
) -> AllelePrediction {
    let regime = genotyping_regime_of(quick_genotype, ctx.spanning_reads.count_of(eh));
    let canonical_values = assemble_features(ctx, allele_rank, eh, ci_start, ci_end, aqm, regime);
    let features: Vec<f64> = model
        .canonical_feature_indices(regime)
        .iter()
        .map(|&index| canonical_values[index])
        .collect();
    model.predict(regime, &features, true)
}

#[cfg(test)]
mod tests {
    use serde_json::{json, Value};

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::core::common::{AlleleCount, ChromType};
    use crate::core::contig_info::ReferenceContigInfo;
    use crate::core::count_table::CountTable;
    use crate::core::genomic_region::GenomicRegion;
    use crate::core::locus_stats::LocusStats;
    use crate::core::params::GenotyperParameters;
    use crate::genotyping::repeat_genotype::RepeatGenotype;
    use crate::locus::locus_findings::LocusFindings;
    use crate::locus::locus_specification::LocusSpecification;
    use crate::locus::variant_findings::{GenotypeFilter, RepeatFindings, VariantFindings};
    use crate::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};
    use crate::output::json_writer::build_locus_record;
    use gqmodel::GenotypingRegime;

    // GenotypeQualityAnnotatorTest.cpp

    /// The quick q head routes on motif_size (threshold 5); the full regimes have an empty q head (factor 1) and
    /// differ only in their direction heads, so a prediction tells which regime scored the allele
    /// (`GenotypeQualityAnnotatorTest.cpp:32-62`).
    const MODEL: &str = r#"
    {
      "format_version": 2,
      "feature_names": { "quick": ["motif_size"], "full": ["motif_size"] },
      "genotyping_regimes": {
        "quick": {
          "q_median": { "baseline": 0.1, "trees": [ { "nodes": [
            { "feature": 0, "threshold": 5.0, "missing_left": true, "left": 1, "right": 2 },
            { "leaf": true, "value": 0.2 },
            { "leaf": true, "value": -0.3 } ] } ] },
          "direction": { "classes": ["OK", "TOO_LONG", "TOO_SHORT"], "baseline": [0.0, 0.0, 0.0], "trees": [],
            "calibrators": [ {"x":[],"y":[]}, {"x":[],"y":[]}, {"x":[],"y":[]} ] }
        },
        "full_spanning": {
          "q_median": { "baseline": 0.0, "trees": [] },
          "direction": { "classes": ["OK", "TOO_LONG", "TOO_SHORT"], "baseline": [1.0, 0.0, 0.0], "trees": [],
            "calibrators": [ {"x":[],"y":[]}, {"x":[],"y":[]}, {"x":[],"y":[]} ] }
        },
        "full_nonspanning": {
          "q_median": { "baseline": 0.0, "trees": [] },
          "direction": { "classes": ["OK", "TOO_LONG", "TOO_SHORT"], "baseline": [0.0, 0.0, 0.0], "trees": [],
            "calibrators": [ {"x":[0.0,1.0],"y":[0.0,0.0]}, {"x":[0.0,1.0],"y":[0.0,0.0]},
                             {"x":[0.0,1.0],"y":[0.0,0.0]} ] }
        }
      }
    }
    "#;

    fn make_aqm() -> AlleleMetrics {
        AlleleMetrics {
            depth: 30.0,
            ..AlleleMetrics::default()
        }
    }

    fn model() -> GenotypeQualityModel {
        GenotypeQualityModel::from_json(MODEL).unwrap()
    }

    fn assert_near(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 1e-12,
            "{actual} is not {expected}"
        );
    }

    #[test]
    fn quick_genotyping_regime_uses_q_tree() {
        let empty = CountTable::new();
        let ctx = LocusFeatureContext::new(3, 30, &empty, &empty, &empty);

        // Quick regime; motif_size 3 <= 5 gives leaf 0.2, so t = 0.3
        let p = predict_allele(&model(), true, &ctx, 0, 20, 18, 24, &make_aqm());
        assert_near(p.length_correction_factor, 0.3_f64.exp());
        assert_near(p.p_ok, 1.0 / 3.0);
        assert_near(p.p_too_long, 1.0 / 3.0);
        assert_near(p.p_too_short, 1.0 / 3.0);
    }

    #[test]
    fn routes_to_full_spanning_when_spanning_supports_call() {
        let spanning = CountTable::from(std::collections::BTreeMap::from([(20, 3)]));
        let empty = CountTable::new();
        let ctx = LocusFeatureContext::new(3, 30, &spanning, &empty, &empty);

        let p = predict_allele(&model(), false, &ctx, 0, 20, 18, 24, &make_aqm());
        assert_near(p.length_correction_factor, 1.0);
        let denominator = 1.0_f64.exp() + 2.0;
        assert_near(p.p_too_long, 1.0 / denominator); // full_spanning baseline [1, 0, 0]
        assert_near(p.p_too_short, 1.0 / denominator);
    }

    #[test]
    fn routes_to_full_nonspanning_without_spanning_support() {
        let empty = CountTable::new();
        let ctx = LocusFeatureContext::new(3, 30, &empty, &empty, &empty);

        let p = predict_allele(&model(), false, &ctx, 0, 20, 18, 24, &make_aqm());
        assert_near(p.length_correction_factor, 1.0);
        assert_near(p.p_too_long, 1.0 / 3.0); // zero calibrators: uniform fallback
        assert_near(p.p_too_short, 1.0 / 3.0);
    }

    /// Adapted: C++ rejects a feature the assembler does not produce when an allele is scored; the port rejects the
    /// model when it is loaded, with the same message
    #[test]
    fn rejects_model_feature_the_assembler_does_not_produce() {
        let empty_head = json!({
            "q_median": {"baseline": 0.0, "trees": []},
            "direction": {"classes": ["OK", "TOO_LONG", "TOO_SHORT"], "baseline": [0.0, 0.0, 0.0], "trees": [],
                          "calibrators": [{"x": [], "y": []}, {"x": [], "y": []}, {"x": [], "y": []}]}
        });
        let bad = json!({
            "format_version": 2,
            "feature_names": {"quick": ["not_a_real_feature"], "full": ["not_a_real_feature"]},
            "genotyping_regimes": {"quick": empty_head, "full_spanning": empty_head, "full_nonspanning": empty_head}
        });
        assert_eq!(
            GenotypeQualityModel::from_json(&bad.to_string())
                .unwrap_err()
                .to_string(),
            "genotype-quality model requires feature 'not_a_real_feature' that ExpansionHunter does not produce"
        );
    }

    /// A model that declares every canonical feature, whose one quick q tree goes to leaf +0.2 when the feature at
    /// `feature_index` is <= `threshold` and to leaf -0.3 otherwise (`GenotypeQualityAnnotatorTest.cpp:161-216`)
    fn model_splitting_on(feature_index: usize, threshold: f64) -> GenotypeQualityModel {
        let empty_direction = json!({
            "classes": ["OK", "TOO_LONG", "TOO_SHORT"], "baseline": [0.0, 0.0, 0.0], "trees": [],
            "calibrators": [{"x": [], "y": []}, {"x": [], "y": []}, {"x": [], "y": []}]
        });
        let tree = json!({"nodes": [
            {"feature": feature_index, "threshold": threshold, "missing_left": true, "left": 1, "right": 2},
            {"leaf": true, "value": 0.2},
            {"leaf": true, "value": -0.3}
        ]});
        let empty_regime =
            json!({"q_median": {"baseline": 0.0, "trees": []}, "direction": empty_direction});
        let model = json!({
            "format_version": 2,
            "feature_names": {
                "quick": gqmodel::canonical_feature_names(GenotypingRegime::Quick),
                "full": gqmodel::canonical_feature_names(GenotypingRegime::FullSpanning)
            },
            "genotyping_regimes": {
                "quick": {"q_median": {"baseline": 0.0, "trees": [tree]}, "direction": empty_direction},
                "full_spanning": empty_regime,
                "full_nonspanning": empty_regime
            }
        });
        GenotypeQualityModel::from_json(&model.to_string()).unwrap()
    }

    #[test]
    fn model_may_declare_every_assembled_feature() {
        let full = model_splitting_on(0, 5.0);
        assert_eq!(
            full.canonical_feature_indices(GenotypingRegime::Quick)
                .len(),
            41
        );
        assert_eq!(
            full.canonical_feature_indices(GenotypingRegime::FullSpanning)
                .len(),
            49
        );

        let spanning = CountTable::from(std::collections::BTreeMap::from([(20, 4)]));
        let flanking = CountTable::from(std::collections::BTreeMap::from([(22, 6)]));
        let hq = CountTable::new();
        let ctx = LocusFeatureContext {
            coverage: 47.47,
            num_alleles: 2,
            num_distinct_alleles: 2,
            ..LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq)
        };
        let p = predict_allele(&full, true, &ctx, 0, 20, 18, 24, &make_aqm());
        assert_near(p.length_correction_factor, 0.2_f64.exp());
    }

    #[test]
    fn legacy_v2_quick_model_hq_unamb_total_aliases_to_spanning_total() {
        let mut j: Value = serde_json::from_str(MODEL).unwrap();
        j["feature_names"]["quick"] = json!(["hq_unamb_total"]);
        let legacy = GenotypeQualityModel::from_json(&j.to_string()).unwrap();

        // spanning_total = 8 > threshold 5 gives the right leaf -0.3, so t = -0.2
        let spanning = CountTable::from(std::collections::BTreeMap::from([(20, 8)]));
        let empty = CountTable::new();
        let ctx = LocusFeatureContext::new(3, 30, &spanning, &empty, &empty);
        let p = predict_allele(&legacy, true, &ctx, 0, 20, 18, 24, &make_aqm());
        assert_near(p.length_correction_factor, (-0.2_f64).exp());
    }

    #[test]
    fn coverage_flanking_and_allele_count_features_reach_the_model_with_the_right_value() {
        let spanning = CountTable::from(std::collections::BTreeMap::from([(20, 4)]));
        let flanking = CountTable::from(std::collections::BTreeMap::from([(22, 6)]));
        let hq = CountTable::new();
        let ctx = LocusFeatureContext {
            coverage: 47.47,
            num_alleles: 2,
            num_distinct_alleles: 2,
            ..LocusFeatureContext::new(3, 30, &spanning, &flanking, &hq)
        };

        // A threshold just below the expected value must route right (leaf -0.3), one just above left (leaf +0.2)
        let expected_values = [
            ("coverage", 47.47),
            ("flanking_frac", 0.6),
            ("flanking_total", 6.0),
            ("n_alleles", 2.0),
            ("n_distinct_alleles", 2.0),
        ];
        let quick_names = gqmodel::canonical_feature_names(GenotypingRegime::Quick);
        for (name, value) in expected_values {
            let index = quick_names
                .iter()
                .position(|&canonical| canonical == name)
                .unwrap_or_else(|| panic!("{name} is not an assembled feature"));
            let below = predict_allele(
                &model_splitting_on(index, value - 0.5),
                true,
                &ctx,
                0,
                20,
                18,
                24,
                &make_aqm(),
            );
            assert_near(below.length_correction_factor, (-0.3_f64).exp());
            let above = predict_allele(
                &model_splitting_on(index, value + 0.5),
                true,
                &ctx,
                0,
                20,
                18,
                24,
                &make_aqm(),
            );
            assert_near(above.length_correction_factor, 0.2_f64.exp());
        }
    }

    /// The Haplotypes that the JSON writer writes with `model` for a heterozygous 3/7 CAG call; it has no spanning
    /// reads and is not a quick call, so the full_nonspanning model scores it
    /// (`GenotypeQualityAnnotatorTest.cpp:300-336`)
    fn write_heterozygous_call_record(model: &GenotypeQualityModel) -> Value {
        let contig_info = ReferenceContigInfo::new(vec![("chr1".to_string(), 1000)]);
        let graph = region_graph("ATTCGA(CAG)*ATGTCG");
        let mut locus_spec = LocusSpecification::new(
            "LOCUS".to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, 100, 200)],
            graph,
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            Vec::new(),
            None,
            Vec::new(),
        );
        locus_spec
            .add_variant_specification(
                "LOCUS".to_string(),
                VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
                GenomicRegion::new(0, 106, 115),
                vec![1],
                None,
                -1.0,
            )
            .unwrap();

        let mut findings = RepeatFindings::new(
            CountTable::new(),
            CountTable::new(),
            CountTable::new(),
            AlleleCount::Two,
            Some(RepeatGenotype::new(3, &[3, 7]).unwrap()),
            GenotypeFilter::Pass,
        );
        findings.allele_quality_metrics = Some(
            [3, 7]
                .into_iter()
                .zip(1..)
                .map(|(allele_size, allele_number)| AlleleMetrics {
                    allele_number,
                    allele_size,
                    ..make_aqm()
                })
                .collect(),
        );
        // Coverage 30
        let mut locus_findings =
            LocusFindings::new(LocusStats::new(AlleleCount::Two, 150, 300, 30.0));
        locus_findings.findings_for_each_variant.insert(
            "LOCUS".to_string(),
            VariantFindings::Repeat(Box::new(findings)),
        );
        let record = build_locus_record(
            &contig_info,
            &locus_spec,
            &locus_findings,
            false,
            true,
            Some(model),
        )
        .unwrap();
        record["Haplotypes"].clone()
    }

    #[test]
    fn json_writes_the_length_correction_factor_only_where_the_written_p_ok_is_below_half() {
        // The full_nonspanning model predicts a factor of exp(0.2) for every allele, and a pOk set by the OK class's
        // baseline logit b: with pass-through calibrators, pOk = e^b / (e^b + 2)
        let written_alleles = |p_ok: f64| {
            let mut model_json: Value = serde_json::from_str(MODEL).unwrap();
            let regime = &mut model_json["genotyping_regimes"]["full_nonspanning"];
            regime["q_median"]["baseline"] = json!(0.2);
            regime["direction"]["baseline"] = json!([(2.0 * p_ok / (1.0 - p_ok)).ln(), 0.0, 0.0]);
            let pass_through = json!({"x": [], "y": []});
            regime["direction"]["calibrators"] = json!([pass_through, pass_through, pass_through]);
            let model = GenotypeQualityModel::from_json(&model_json.to_string()).unwrap();
            write_heterozygous_call_record(&model)
        };
        let factor = (0.2_f64.exp() * 1000.0).round() / 1000.0;
        // pOk, the pOk written (3 decimals) and the factor written: the model's below 0.5, else 1
        for (p_ok, written_p_ok, written_factor) in [
            (1.0 / 3.0, 0.333, factor),
            (0.4994, 0.499, factor),
            (0.4996, 0.5, 1.0),
            (0.8, 0.8, 1.0),
        ] {
            let alleles = written_alleles(p_ok);
            let alleles = alleles.as_array().unwrap();
            assert_eq!(alleles.len(), 2);
            for allele in alleles {
                assert_eq!(allele["pOk"].as_f64(), Some(written_p_ok), "pOk {p_ok}");
                assert_eq!(
                    allele["PredictedLengthCorrectionFactor"].as_f64(),
                    Some(written_factor),
                    "pOk {p_ok}"
                );
            }
        }
    }
}
