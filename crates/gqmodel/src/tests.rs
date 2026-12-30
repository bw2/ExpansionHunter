//! Port of `tests/GenotypeQualityModelTest.cpp` (23 tests, same fixtures and expected values), plus tests of the
//! skip flag, the embedded model and the version string.

use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;
use std::sync::OnceLock;

use flate2::write::GzEncoder;
use flate2::Compression;
use serde_json::{json, Value};

use crate::load::{parse, read_path, version_from_path};
use crate::*;

/// A fixture model with one model set per regime. The quick q head adds a tree that routes on feature 0 (threshold
/// 5, NaN goes left); the quick direction head is three single-leaf trees (raw logits [0,0,0] -> uniform) with
/// passthrough calibrators, so the regimes differ only where noted (`GenotypeQualityModelTest.cpp:23-91`).
const FIXTURE_MODEL: &str = r#"
{
  "format_version": 2,
  "feature_names": {
    "quick": ["f0", "f1"],
    "full": ["f0", "f1", "f2", "f3"]
  },
  "genotyping_regimes": {
    "quick": {
      "q_median": {
        "baseline": 0.1,
        "trees": [
          { "nodes": [
            { "feature": 0, "threshold": 5.0, "missing_left": true, "left": 1, "right": 2 },
            { "leaf": true, "value": 0.2 },
            { "leaf": true, "value": -0.3 }
          ] }
        ]
      },
      "direction": {
        "classes": ["OK", "TOO_LONG", "TOO_SHORT"],
        "baseline": [0.0, 0.0, 0.0],
        "trees": [
          [
            { "nodes": [ { "leaf": true, "value": 0.0 } ] },
            { "nodes": [ { "leaf": true, "value": 0.0 } ] },
            { "nodes": [ { "leaf": true, "value": 0.0 } ] }
          ]
        ],
        "calibrators": [
          { "x": [], "y": [] },
          { "x": [], "y": [] },
          { "x": [], "y": [] }
        ]
      }
    },
    "full_spanning": {
      "q_median": { "baseline": 0.0, "trees": [] },
      "direction": {
        "classes": ["OK", "TOO_LONG", "TOO_SHORT"],
        "baseline": [1.0, 0.0, 0.0],
        "trees": [],
        "calibrators": [
          { "x": [], "y": [] },
          { "x": [], "y": [] },
          { "x": [], "y": [] }
        ]
      }
    },
    "full_nonspanning": {
      "q_median": { "baseline": 0.0, "trees": [] },
      "direction": {
        "classes": ["OK", "TOO_LONG", "TOO_SHORT"],
        "baseline": [0.0, 0.0, 0.0],
        "trees": [],
        "calibrators": [
          { "x": [0.0, 1.0], "y": [0.0, 0.0] },
          { "x": [0.0, 1.0], "y": [0.0, 0.0] },
          { "x": [0.0, 1.0], "y": [0.0, 0.0] }
        ]
      }
    }
  }
}
"#;

/// Compact v3 model (`GenotypeQualityModelTest.cpp:318-379`):
/// - the quick direction head has baseline [1.0, 0.0, 0.0], one tree triple adding [+0.5, -0.5, 0.0] when f0 <= 5,
///   and multinomial logit calibration z' = z @ W + b with W = diag(2, 1, 1) plus W[0][1] = 1 (asymmetric, so a
///   transposed W gives different probabilities), b = [0.1, -0.2, 0.3];
/// - the quick q_median has uses_direction_raw_proba = true and routes on feature 2 (raw pOk, which is
///   exp(1.5)/(exp(1.5)+exp(-0.5)+1) ~= 0.737 when f0 <= 5, and exp(1)/(exp(1)+2) ~= 0.576 when f0 > 5).
const V3_MODEL: &str = r#"
{
  "format_version": 3,
  "feature_names": { "quick": ["f0", "f1"], "full": ["f0", "f1"] },
  "genotyping_regimes": {
    "quick": {
      "q_median": {
        "baseline": 0.1,
        "uses_direction_raw_proba": true,
        "trees": [
          [[2, 0.65, 1, 1, 2], [-0.4], [0.25]]
        ]
      },
      "direction": {
        "classes": ["OK", "TOO_LONG", "TOO_SHORT"],
        "baseline": [1.0, 0.0, 0.0],
        "trees": [
          [
            [[0, 5.0, 1, 1, 2], [0.5], [0.0]],
            [[0, 5.0, 1, 1, 2], [-0.5], [0.0]],
            [[0.0]]
          ]
        ],
        "logit_calibration": {
          "W": [[2.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
          "b": [0.1, -0.2, 0.3]
        }
      }
    },
    "full_spanning": {
      "q_median": { "baseline": 0.0, "trees": [] },
      "direction": {
        "classes": ["OK", "TOO_LONG", "TOO_SHORT"],
        "baseline": [0.0, 0.0, 0.0],
        "trees": [],
        "logit_calibration": {
          "W": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
          "b": [0.0, 0.0, 0.0]
        }
      }
    },
    "full_nonspanning": {
      "q_median": { "baseline": 0.0, "trees": [] },
      "direction": {
        "classes": ["OK", "TOO_LONG", "TOO_SHORT"],
        "baseline": [0.0, 0.0, 0.0],
        "trees": [],
        "logit_calibration": {
          "W": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
          "b": [0.0, 0.0, 0.0]
        }
      }
    }
  }
}
"#;

use GenotypingRegime::{FullNonspanning, FullSpanning, Quick};

fn parse_str(json: &str) -> Result<GenotypeQualityModel, Error> {
    parse(json.as_bytes(), "JSON value")
}

fn fixture_model() -> GenotypeQualityModel {
    parse_str(FIXTURE_MODEL).unwrap()
}

fn fixture_json() -> Value {
    serde_json::from_str(FIXTURE_MODEL).unwrap()
}

fn parse_value(j: &Value) -> Result<GenotypeQualityModel, Error> {
    parse_str(&j.to_string())
}

/// Asserts that loading fails with an error naming `expected`.
fn assert_rejected(j: &Value, expected: &str) {
    let err = parse_value(j).unwrap_err();
    assert!(
        err.0.starts_with("genotype-quality model: ") && err.0.contains(expected),
        "{err}"
    );
}

fn assert_near(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} != {expected} within {tolerance}"
    );
}

/// A per-process temporary file path, so parallel test runs do not collide.
fn temp_path(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("gqmodel_{}_{name}", std::process::id()))
}

fn write_gzip(path: &PathBuf, contents: &str) {
    let mut encoder = GzEncoder::new(File::create(path).unwrap(), Compression::default());
    encoder.write_all(contents.as_bytes()).unwrap();
    encoder.finish().unwrap();
}

/// The embedded model, parsed once for all tests that use it.
fn embedded() -> &'static GenotypeQualityModel {
    static MODEL: OnceLock<GenotypeQualityModel> = OnceLock::new();
    MODEL.get_or_init(|| GenotypeQualityModel::load_embedded().unwrap())
}

/// One tree: the root splits feature 0 at 5.0 into leaves 0.2 (left) and -0.3 (right).
fn single_split_forest(missing_left: bool) -> Forest {
    let leaf = |value| Node {
        value_or_threshold: value,
        left: 0,
        right: 0,
        feature: 0,
        leaf: true,
        missing_left: false,
    };
    Forest {
        nodes: vec![
            Node {
                value_or_threshold: 5.0,
                left: 1,
                right: 2,
                feature: 0,
                leaf: false,
                missing_left,
            },
            leaf(0.2),
            leaf(-0.3),
        ],
        tree_offsets: vec![0],
    }
}

#[test]
fn tree_routes_on_threshold() {
    let forest = single_split_forest(true);
    assert_eq!(forest.eval_trees::<1>(0, &[3.0, 0.0]), [0.2]); // 3 <= 5 -> left
    assert_eq!(forest.eval_trees::<1>(0, &[9.0, 0.0]), [-0.3]); // 9 > 5 -> right
    assert_eq!(forest.eval_trees::<1>(0, &[5.0, 0.0]), [0.2]); // boundary is <= -> left
}

#[test]
fn tree_routes_nan_to_missing_child() {
    let missing = [f64::NAN, 0.0];
    assert_eq!(
        single_split_forest(true).eval_trees::<1>(0, &missing),
        [0.2]
    ); // NaN -> left
    assert_eq!(
        single_split_forest(false).eval_trees::<1>(0, &missing),
        [-0.3]
    ); // NaN -> right
}

#[test]
fn trees_of_different_depths_descend_in_lockstep() {
    // Tree 0 splits feature 0 at 5, tree 1 is a single leaf, and tree 2 splits feature 1 at 0 and then feature 0 at 2
    let split = |feature, threshold, missing_left, left, right| Node {
        value_or_threshold: threshold,
        left,
        right,
        feature,
        leaf: false,
        missing_left,
    };
    let leaf = |value| Node {
        value_or_threshold: value,
        left: 0,
        right: 0,
        feature: 0,
        leaf: true,
        missing_left: false,
    };
    let mut forest = single_split_forest(true);
    forest.tree_offsets.extend([3, 4]);
    forest.nodes.extend([
        leaf(7.0),
        split(1, 0.0, false, 1, 4),
        split(0, 2.0, true, 2, 3),
        leaf(1.0),
        leaf(2.0),
        leaf(3.0),
    ]);
    for (x, expected) in [
        ([3.0, -1.0], [0.2, 7.0, 2.0]),
        ([1.0, -1.0], [0.2, 7.0, 1.0]),
        ([9.0, 1.0], [-0.3, 7.0, 3.0]),
        ([f64::NAN, -1.0], [0.2, 7.0, 1.0]),
        ([f64::NAN, f64::NAN], [0.2, 7.0, 3.0]),
    ] {
        assert_eq!(forest.eval_trees::<3>(0, &x), expected);
        assert_eq!(
            [0, 1, 2].map(|tree| forest.eval_trees::<1>(tree, &x)[0]),
            expected
        );
        let mut sums = [10.0, 20.0];
        forest.add_leaf_values(&x, &mut sums);
        assert_eq!(sums, [10.0 + expected[0] + expected[2], 20.0 + expected[1]]);
    }
}

#[test]
fn isotonic_clips_and_interpolates() {
    let iso = Isotonic {
        x: vec![0.0, 1.0, 2.0],
        y: vec![10.0, 20.0, 50.0],
    };
    assert_eq!(iso.apply(-1.0), 10.0); // below first knot -> clip to y.front
    assert_eq!(iso.apply(3.0), 50.0); // above last knot -> clip to y.back
    assert_eq!(iso.apply(0.0), 10.0);
    assert_eq!(iso.apply(2.0), 50.0);
    assert_eq!(iso.apply(0.5), 15.0); // halfway on [0,1] of [10,20]
    assert_eq!(iso.apply(1.5), 35.0); // halfway on [1,2] of [20,50]
}

#[test]
fn isotonic_empty_is_passthrough() {
    let iso = Isotonic::default();
    assert_eq!(iso.apply(0.42), 0.42);
    assert_eq!(iso.apply(-7.0), -7.0);
}

#[test]
fn isotonic_propagates_nan() {
    let iso = Isotonic {
        x: vec![0.0, 1.0],
        y: vec![0.2, 0.8],
    };
    assert!(iso.apply(f64::NAN).is_nan());
}

#[test]
fn q_head_length_correction_factor() {
    let model = fixture_model();
    // x[0] = 3 (<= 5) -> leaf 0.2, t = 0.1 + 0.2 = 0.3
    assert_near(
        model
            .predict(Quick, &[3.0, 0.0], false)
            .length_correction_factor,
        0.3_f64.exp(),
        1e-12,
    );
    // x[0] = 9 (> 5) -> leaf -0.3, t = 0.1 - 0.3 = -0.2
    assert_near(
        model
            .predict(Quick, &[9.0, 0.0], false)
            .length_correction_factor,
        (-0.2_f64).exp(),
        1e-12,
    );
}

#[test]
fn direction_uniform_when_logits_equal() {
    let p = fixture_model().predict(Quick, &[3.0, 0.0], false);
    assert_near(p.p_ok, 1.0 / 3.0, 1e-12);
    assert_near(p.p_too_long, 1.0 / 3.0, 1e-12);
    assert_near(p.p_too_short, 1.0 / 3.0, 1e-12);
    assert_near(p.p_ok + p.p_too_long + p.p_too_short, 1.0, 1e-12);
}

#[test]
fn direction_softmax_of_baseline_logits() {
    // full_spanning baseline logits [1,0,0]; passthrough calibrators -> softmax
    let p = fixture_model().predict(FullSpanning, &[0.0, 0.0], false);
    let denom = 1.0_f64.exp() + 0.0_f64.exp() + 0.0_f64.exp();
    assert_near(p.p_ok, 1.0_f64.exp() / denom, 1e-12);
    assert_near(p.p_too_long, 0.0_f64.exp() / denom, 1e-12);
    assert_near(p.p_too_short, 0.0_f64.exp() / denom, 1e-12);
}

#[test]
fn direction_falls_back_to_uniform_when_calibrators_zero() {
    // full_nonspanning calibrators map every probability to 0 -> renormalization fallback
    let p = fixture_model().predict(FullNonspanning, &[0.0, 0.0], false);
    assert_near(p.p_too_long, 1.0 / 3.0, 1e-12);
    assert_near(p.p_too_short, 1.0 / 3.0, 1e-12);
}

#[test]
fn rejects_unsupported_format_version() {
    let mut j = fixture_json();
    j["format_version"] = json!(4);
    assert_rejected(&j, "unsupported format_version 4");
    j["format_version"] = json!(3.0);
    assert_rejected(&j, "format_version must be an integer");
}

#[test]
fn rejects_out_of_range_feature_index() {
    // feature_names.quick has 2 entries, so a quick tree routing on feature 5 is invalid
    let mut j = fixture_json();
    j["genotyping_regimes"]["quick"]["q_median"]["trees"][0]["nodes"][0]["feature"] = json!(5);
    assert_rejected(
        &j,
        "tree feature index 5 out of range for a 2-feature genotypingRegime",
    );
}

#[test]
fn rejects_direction_missing_class_label() {
    let mut j = fixture_json();
    j["genotyping_regimes"]["quick"]["direction"]["classes"] = json!(["OK", "TOO_LONG", "BOGUS"]);
    assert_rejected(&j, "direction classes missing 'TOO_SHORT'");
}

#[test]
fn direction_relabels_by_class_order_not_position() {
    // Permute the class labels and the parallel arrays the same way, TOO_LONG first: P_OK must stay mapped to the
    // high-logit column
    let mut j = fixture_json();
    j["genotyping_regimes"]["full_spanning"]["direction"]["classes"] =
        json!(["TOO_LONG", "OK", "TOO_SHORT"]);
    j["genotyping_regimes"]["full_spanning"]["direction"]["baseline"] = json!([0.0, 1.0, 0.0]);
    let p = parse_value(&j)
        .unwrap()
        .predict(FullSpanning, &[0.0, 0.0], false);
    let denom = 1.0_f64.exp() + 2.0;
    assert_near(p.p_ok, 1.0_f64.exp() / denom, 1e-12);
    assert_near(p.p_too_long, 1.0 / denom, 1e-12);
    assert_near(p.p_too_short, 1.0 / denom, 1e-12);
}

#[test]
fn rejects_out_of_range_tree_child() {
    let mut j = fixture_json();
    j["genotyping_regimes"]["quick"]["q_median"]["trees"][0]["nodes"][0]["left"] = json!(99);
    assert_rejected(&j, "tree child index out of range");
}

#[test]
fn rejects_tree_cycle() {
    // Node 1 routes back to node 0, its parent: 0 -> 1 -> 0
    let mut j = fixture_json();
    j["genotyping_regimes"]["quick"]["q_median"]["trees"][0]["nodes"][1] =
        json!({ "feature": 0, "threshold": 1.0, "missing_left": true, "left": 0, "right": 2 });
    assert_rejected(&j, "tree child index out of range");
}

#[test]
fn rejects_unsorted_isotonic_knots() {
    let mut j = fixture_json();
    j["genotyping_regimes"]["full_nonspanning"]["direction"]["calibrators"][1]["x"] =
        json!([1.0, 0.0]);
    assert_rejected(&j, "isotonic calibrator x knots must be sorted ascending");
}

#[test]
fn rejects_decreasing_isotonic_calibrator() {
    let mut j = fixture_json();
    j["genotyping_regimes"]["full_nonspanning"]["direction"]["calibrators"][1]["increasing"] =
        json!(false);
    assert_rejected(
        &j,
        "isotonic calibrator with increasing=false is not supported",
    );
    j["genotyping_regimes"]["full_nonspanning"]["direction"]["calibrators"][1]["increasing"] =
        json!(true);
    parse_value(&j).unwrap();
}

#[test]
fn embedded_model_loads() {
    let model = embedded();
    assert_eq!(model.format_version, 3);
    assert_eq!(model.version(), EMBEDDED_MODEL_VERSION);
    assert_eq!(
        EMBEDDED_MODEL_VERSION,
        "genotype_quality_model_from_HG002_and_CHM1_CHM13_plus50.20261221"
    );
    // Its feature lists are exactly the canonical ones, in the canonical order
    assert_eq!(model.feature_names_quick, canonical_feature_names(Quick));
    assert_eq!(
        model.feature_names_full,
        canonical_feature_names(FullSpanning)
    );
    assert_eq!(canonical_feature_names(Quick).len(), 41);
    assert_eq!(canonical_feature_names(FullNonspanning).len(), 49);
    assert_eq!(
        model.canonical_feature_indices(Quick),
        (0..41).collect::<Vec<_>>()
    );
    assert_eq!(
        model.canonical_feature_indices(FullNonspanning),
        (0..49).collect::<Vec<_>>()
    );
    for regime in [&model.quick, &model.full_spanning, &model.full_nonspanning] {
        assert!(regime.q_median.uses_direction_raw_proba);
        assert!(matches!(
            regime.direction.calibration,
            Calibration::Logit(_)
        ));
    }
}

#[test]
fn loads_from_plain_json_file() {
    let path = temp_path("gq_model_plain.json");
    fs::write(&path, FIXTURE_MODEL).unwrap();
    // read_path is C++ loadGenotypeQualityModel, which accepts the fixture's synthetic feature names
    let model = read_path(&path).unwrap();
    assert_eq!(model.format_version, 2);
    assert_eq!(model.feature_names_quick.len(), 2);
    assert_eq!(model.feature_names_full.len(), 4);
    assert_eq!(
        model.version(),
        format!("gqmodel_{}_gq_model_plain", std::process::id())
    );
    // The public loader also runs ParameterLoading's validateCanonicalFeatures, which rejects them
    let err = GenotypeQualityModel::load(&path).unwrap_err();
    assert_eq!(
        err.to_string(),
        "genotype-quality model requires feature 'f0' that ExpansionHunter does not produce"
    );
    fs::remove_file(&path).unwrap();
}

#[test]
fn loads_from_gzipped_json_file() {
    let path = temp_path("gq_model.json.gz");
    write_gzip(&path, FIXTURE_MODEL);
    let model = read_path(&path).unwrap();
    assert_eq!(model.format_version, 2);
    assert_eq!(
        model.version(),
        format!("gqmodel_{}_gq_model", std::process::id())
    );
    assert_near(
        model
            .predict(Quick, &[3.0, 0.0], false)
            .length_correction_factor,
        0.3_f64.exp(),
        1e-12,
    );
    fs::remove_file(&path).unwrap();
}

#[test]
fn throws_on_missing_file() {
    let err = GenotypeQualityModel::load("/nonexistent/path/model.json.gz").unwrap_err();
    assert_eq!(
        err.to_string(),
        "genotype-quality model: cannot open /nonexistent/path/model.json.gz"
    );
}

#[test]
fn format_v3_compact_trees_logit_calibration_and_stacked_q_median() {
    let in_memory_model = parse_str(V3_MODEL).unwrap();
    let path = temp_path("gq_model_v3.json.gz");
    write_gzip(&path, V3_MODEL);
    let file_model = read_path(&path).unwrap();
    fs::remove_file(&path).unwrap();

    for m in [&in_memory_model, &file_model] {
        assert_eq!(m.format_version, 3);
        assert!(m.quick.q_median.uses_direction_raw_proba);
        assert!(matches!(
            m.quick.direction.calibration,
            Calibration::Logit(_)
        ));

        // f0 = 3 <= 5: raw logits = [1.5, -0.5, 0.0], raw pOk ~= 0.737 > 0.65 -> q leaf +0.25 -> t = 0.35
        // calibrated logits = raw @ W + b = [2*1.5 + 0.1, 1*1.5 + 1*(-0.5) - 0.2, 0.0 + 0.3] = [3.1, 0.8, 0.3]
        // (the off-diagonal W[0][1] makes a transposed W give a different first logit, 2.6)
        let lo = m.predict(Quick, &[3.0, 0.0], false);
        let (e0, e1, e2) = (3.1_f64.exp(), 0.8_f64.exp(), 0.3_f64.exp());
        let denom = e0 + e1 + e2;
        assert_near(lo.p_ok, e0 / denom, 1e-12);
        assert_near(lo.p_too_long, e1 / denom, 1e-12);
        assert_near(lo.p_too_short, e2 / denom, 1e-12);
        assert_near(lo.length_correction_factor, 0.35_f64.exp(), 1e-12);

        // f0 = 9 > 5: raw logits = [1.0, 0.0, 0.0], raw pOk ~= 0.576 <= 0.65 -> q leaf -0.4 -> t = -0.3
        let hi = m.predict(Quick, &[9.0, 0.0], false);
        assert_near(hi.length_correction_factor, (-0.3_f64).exp(), 1e-12);
    }
}

#[test]
fn validate_canonical_features_rejects_unknown_feature_and_accepts_known() {
    // The synthetic fixture's feature names ["f0", "f1"] parse, but the canonical feature check rejects them
    let mut synthetic = fixture_model();
    let err = synthetic.resolve_canonical_features().unwrap_err();
    assert_eq!(
        err.to_string(),
        "genotype-quality model requires feature 'f0' that ExpansionHunter does not produce"
    );

    let mut j = fixture_json();
    j["feature_names"]["quick"] = json!(["motif_size", "eh"]);
    j["feature_names"]["full"] = json!(["motif_size", "eh", "inrepeat_total"]);
    let mut valid = parse_value(&j).unwrap();
    valid.resolve_canonical_features().unwrap();
    assert_eq!(valid.canonical_feature_indices(Quick), [0, 3]);
    assert_eq!(valid.canonical_feature_indices(FullSpanning), [0, 3, 44]);
}

// Tests beyond the C++ suite

#[test]
fn skip_flag_skips_q_head_when_rounded_p_ok_is_at_least_half() {
    // full_spanning: baseline logits [a, 0, 0] give p_ok = e^a / (e^a + 2), so a = ln(2p / (1 - p)); its q head
    // baseline 0.5 makes the unskipped factor exp(0.5)
    let model_with_p_ok = |p_ok: f64| {
        let mut j = fixture_json();
        j["genotyping_regimes"]["full_spanning"]["direction"]["baseline"] =
            json!([(2.0 * p_ok / (1.0 - p_ok)).ln(), 0.0, 0.0]);
        j["genotyping_regimes"]["full_spanning"]["q_median"]["baseline"] = json!(0.5);
        parse_value(&j).unwrap()
    };
    for (p_ok, skipped) in [(0.9, true), (0.4996, true), (0.4994, false), (0.2, false)] {
        let model = model_with_p_ok(p_ok);
        let p = model.predict(FullSpanning, &[0.0, 0.0], true);
        assert_near(p.p_ok, p_ok, 1e-12);
        let expected = if skipped { 1.0 } else { 0.5_f64.exp() };
        assert_eq!(p.length_correction_factor, expected, "p_ok {p_ok}");
        // Without the flag the q head always runs
        assert_eq!(
            model
                .predict(FullSpanning, &[0.0, 0.0], false)
                .length_correction_factor,
            0.5_f64.exp()
        );
    }
    // The flag only gates the q head: the fixture's quick p_ok is 1/3, so its q head still runs
    assert_near(
        fixture_model()
            .predict(Quick, &[3.0, 0.0], true)
            .length_correction_factor,
        0.3_f64.exp(),
        1e-12,
    );
}

#[test]
fn embedded_model_gives_probabilities_for_every_regime() {
    // [p_ok, p_too_long, p_too_short, length_correction_factor] from the C++ oracle (a3f2e92, macOS arm64, built
    // without floating-point contraction) for the vectors below.
    let oracle = [
        (
            Quick,
            [
                0.1373901604049929,
                0.11043729334871245,
                0.7521725462462946,
                0.48232147047549534,
            ],
        ),
        (
            FullSpanning,
            [
                0.01690418671457464,
                0.8412667224923764,
                0.14182909079304884,
                1.8452950604412568,
            ],
        ),
        (
            FullNonspanning,
            [
                0.005077192109259135,
                0.9777308309374679,
                0.017191976953273087,
                4.167260262488736,
            ],
        ),
    ];
    let model = embedded();
    for (regime, expected) in oracle {
        let n = canonical_feature_names(regime).len();
        // A fixed vector with one missing value, so NaN routing is exercised too
        let mut features: Vec<f64> = (0..n).map(|i| (i % 7) as f64 * 1.5 + 0.25).collect();
        features[18] = f64::NAN;
        for skip in [false, true] {
            let p = model.predict(regime, &features, skip);
            // p_ok < 0.5 for all three, so the skip flag changes nothing
            let actual = [
                p.p_ok,
                p.p_too_long,
                p.p_too_short,
                p.length_correction_factor,
            ];
            for (a, e) in actual.into_iter().zip(expected) {
                assert_near(a, e, 1e-12);
            }
            for v in [p.p_ok, p.p_too_long, p.p_too_short] {
                assert!(
                    v.is_finite() && (0.0..=1.0).contains(&v),
                    "{regime:?}: {p:?}"
                );
            }
            assert_near(p.p_ok + p.p_too_long + p.p_too_short, 1.0, 1e-12);
            assert!(
                p.length_correction_factor.is_finite() && p.length_correction_factor > 0.0,
                "{regime:?}: {p:?}"
            );
        }
    }
}

#[test]
fn legacy_quick_hq_unamb_total_reads_spanning_total() {
    let mut j = fixture_json();
    j["feature_names"]["quick"] = json!(["hq_unamb_total", "eh"]);
    j["feature_names"]["full"] = json!(["hq_unamb_total", "eh"]);
    let mut model = parse_value(&j).unwrap();
    model.resolve_canonical_features().unwrap();
    assert_eq!(model.canonical_feature_indices(Quick), [11, 3]); // spanning_total
    assert_eq!(model.canonical_feature_indices(FullSpanning), [41, 3]); // hq_unamb_total
}

#[test]
fn compact_node_formats() {
    let mut j: Value = serde_json::from_str(V3_MODEL).unwrap();
    let q_tree = "/genotyping_regimes/quick/q_median/trees/0";
    // missing_left may be a bool or an integer, of which every nonzero one is true
    let mut model_with = |missing_left: Value| {
        j.pointer_mut(q_tree).unwrap()[0] = json!([2, 0.65, missing_left, 1, 2]);
        parse_value(&j).unwrap()
    };
    let (model_true, model_false) = (model_with(json!(true)), model_with(json!(false)));
    assert_ne!(model_true, model_false);
    assert_eq!(model_with(json!(0)), model_false);
    for nonzero in [1, 2, -1] {
        assert_eq!(model_with(json!(nonzero)), model_true);
    }
    for (node, expected) in [
        (
            json!([2, 0.65, 0.5, 1, 2]),
            "compact node missing_left must be 0, 1, or bool",
        ),
        (
            json!([2.0, 0.65, 1, 1, 2]),
            "compact internal node feature must be an integer",
        ),
        (
            json!([2, 0.65, 1, 1.0, 2]),
            "compact node left must be an integer",
        ),
        (
            json!([2, 0.65, 1, 1]),
            "compact tree node must have 1 or 5 elements",
        ),
        (
            json!([2, 0.65, 1, 1, 2, 3]),
            "compact tree node has too many elements",
        ),
        (
            json!([300, 0.65, 1, 1, 2]),
            "tree feature index 300 out of range",
        ),
    ] {
        j.pointer_mut(q_tree).unwrap()[0] = node;
        assert_rejected(&j, expected);
    }
}

#[test]
fn rejects_malformed_heads() {
    let mut j = fixture_json();
    j["genotyping_regimes"]["quick"]["direction"]["trees"][0]
        .as_array_mut()
        .unwrap()
        .pop();
    assert_rejected(&j, "direction tree group must have 3 trees");

    let mut j = fixture_json();
    j["genotyping_regimes"]["quick"]["direction"]["calibrators"]
        .as_array_mut()
        .unwrap()
        .pop();
    assert_rejected(&j, "direction must have 3 calibrators");

    let mut j = fixture_json();
    j["genotyping_regimes"]["quick"]["direction"]["baseline"] = json!([0.0, 0.0]);
    assert_rejected(&j, "direction baseline must have 3 entries");

    let mut j = fixture_json();
    j["genotyping_regimes"]["quick"]
        .as_object_mut()
        .unwrap()
        .remove("q_median");
    assert_rejected(&j, "genotyping regime missing q_median or direction");

    let mut j = fixture_json();
    j["genotyping_regimes"]
        .as_object_mut()
        .unwrap()
        .remove("full_nonspanning");
    assert_rejected(
        &j,
        "genotyping_regimes missing one of quick, full_spanning, full_nonspanning",
    );

    let mut j = fixture_json();
    j.as_object_mut().unwrap().remove("format_version");
    assert_rejected(&j, "model JSON missing required top-level field");

    let mut j: Value = serde_json::from_str(V3_MODEL).unwrap();
    j["genotyping_regimes"]["quick"]["direction"]["logit_calibration"]["W"][1] = json!([0.0, 1.0]);
    assert_rejected(&j, "logit_calibration.W row must have 3 entries");

    assert_rejected(&json!([]), "JSON parse error in JSON value");
}

#[test]
fn version_from_path_strips_directory_and_extensions() {
    assert_eq!(
        version_from_path("/a/b/model.20261216.json.gz"),
        "model.20261216"
    );
    assert_eq!(version_from_path("model.json"), "model");
    assert_eq!(version_from_path("dir\\model.gz"), "model");
    assert_eq!(version_from_path("model.txt"), "model.txt");
    assert_eq!(version_from_path("/a/.json.gz"), ".json");
}
