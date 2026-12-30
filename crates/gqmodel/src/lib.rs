//! Genotype-quality (GQ) model: loader and evaluator.
//!
//! Port of `genotype_quality/GenotypeQualityModel.{hh,cpp}` (ExpansionHunter commit b694ffc). For each genotyping
//! regime the model has a 3-class gradient-boosted direction classifier (OK / TOO_LONG / TOO_SHORT) with a logit or
//! per-class isotonic calibrator, and a q head, a boosted median regressor of t = log(eh/true) whose exponential is
//! the PredictedLengthCorrectionFactor. Evaluation follows the C++ code operation for operation (sequential sums
//! in file order, no FMA), so it matches, bit for bit on the same libm, a C++ build without floating-point
//! contraction. The oracle is built with `-ffp-contract=off`, so the port matches it bit for bit. A C++ build that
//! enables contraction (Apple clang's default `-ffp-contract=on`) fuses the multiply-adds in `LogitCalibrator::apply`
//! and `Isotonic::apply`, so its probabilities can differ in the last bit.

mod load;
#[cfg(test)]
mod tests;

use std::fmt;
use std::io::BufReader;
use std::path::Path;

use flate2::bufread::MultiGzDecoder;

/// A model that cannot be read, parsed or validated. The message of a failed validation is the C++ loader's
/// `std::runtime_error` text, followed by the position in the JSON (` at line L column C`) if the check runs while the
/// trees are parsed. JSON syntax and type errors have serde_json's wording, which differs from the C++ parser's.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Error(String);

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for Error {}

/// The genotyping regime an allele is evaluated under; each has its own model set
/// (`GenotypingRegime`, `GenotypeQualityFeatures.hh:28-33`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GenotypingRegime {
    Quick,
    FullSpanning,
    FullNonspanning,
}

/// The number of quick-regime features: the first entries of `FULL_FEATURE_NAMES`.
const NUM_QUICK_FEATURES: usize = 41;

/// The full regimes' canonical feature names (`GenotypeQualityFeatures.cpp:20-48`): the quick regime's features
/// (features.py QUICK_FEATURES) followed by the full-only ones.
const FULL_FEATURE_NAMES: [&str; 49] = [
    "motif_size",
    "num_repeats_in_reference",
    "ref_size_bp",
    "eh",
    "eh_minus_ref",
    "allele_rank",
    "n_alleles",
    "n_distinct_alleles",
    "ci_width",
    "ci_asymmetry",
    "ci_over_eh",
    "spanning_total",
    "flanking_total",
    "spanning_at_called",
    "spanning_above_called",
    "flanking_above_called",
    "support_frac",
    "flanking_frac",
    "coverage",
    "depth",
    "hq_unambiguous_reads",
    "strand_bias_phred",
    "mean_inserted_bases",
    "mean_deleted_bases",
    "reference_repeat_purity",
    "read_repeat_purity",
    "het_gap",
    "het_gap_bp",
    "eh_minus_spanning_mode_naive",
    "spanning_mode_naive_support",
    "called_bp",
    "eh_minus_ref_bp",
    "log_eh_over_ref",
    "depth_over_cov",
    "spanning_over_cov",
    "flanking_over_cov",
    "hq_over_cov",
    "hq_over_depth",
    "spanning_below_called",
    "spanning_above_frac",
    "flanking_above_frac",
    // Full regimes only
    "hq_unamb_total",
    "left_flank_norm_depth",
    "right_flank_norm_depth",
    "inrepeat_total",
    "flank_norm_depth_diff",
    "min_flank_norm_depth",
    "inrepeat_over_cov",
    "inrepeat_frac",
];

/// The canonical feature names the feature assembler produces for `regime`, in its output order: 41 for the quick
/// regime and 49 for the full regimes (`featureNamesForGenotypingRegime`, `GenotypeQualityFeatures.cpp:17-50`).
pub fn canonical_feature_names(regime: GenotypingRegime) -> &'static [&'static str] {
    match regime {
        GenotypingRegime::Quick => &FULL_FEATURE_NAMES[..NUM_QUICK_FEATURES],
        GenotypingRegime::FullSpanning | GenotypingRegime::FullNonspanning => &FULL_FEATURE_NAMES,
    }
}

/// The embedded model file's name without `.json.gz`.
macro_rules! embedded_model_name {
    () => {
        "genotype_quality_model_from_HG002_and_CHM1_CHM13_plus50.20261221"
    };
}

/// `RunInfo.GenotypeQualityModelVersion` for the embedded model: its file name without `.json.gz`
/// (`GQ_MODEL_NAME`, `ehunter/CMakeLists.txt:185-190`).
pub const EMBEDDED_MODEL_VERSION: &str = embedded_model_name!();

/// The gzipped model JSON compiled into the binary (`cmake/EmbedModel.cmake`).
const EMBEDDED_MODEL_GZ: &[u8] =
    include_bytes!(concat!("../data/", embedded_model_name!(), ".json.gz"));

/// One tree node (`CompactTreeNode`, `GenotypeQualityModel.hh:33-46`): a leaf holding a value, or a split on
/// `feature` where x <= threshold goes left and NaN goes left only if `missing_left`. Children are tree-local indices.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Node {
    /// The leaf value, or the split threshold of an internal node.
    value_or_threshold: f64,
    left: u16,
    right: u16,
    feature: u8,
    leaf: bool,
    missing_left: bool,
}

/// All trees of one head in flat storage; tree i's root is `nodes[tree_offsets[i]]` (`CompactForest`,
/// `GenotypeQualityModel.hh:50-57`).
#[derive(Clone, Debug, Default, PartialEq)]
struct Forest {
    nodes: Vec<Node>,
    tree_offsets: Vec<u32>,
}

impl Forest {
    fn num_trees(&self) -> usize {
        self.tree_offsets.len()
    }

    /// The leaf values trees `first_tree..first_tree + N` reach for features `x` (`CompactForest::evalTree`,
    /// `GenotypeQualityModel.cpp:69-84`). The trees descend in lockstep without branching on the split outcomes, so
    /// the node loads of different trees overlap.
    fn eval_trees<const N: usize>(&self, first_tree: usize, x: &[f64]) -> [f64; N] {
        let trees: [&[Node]; N] =
            std::array::from_fn(|i| &self.nodes[self.tree_offsets[first_tree + i] as usize..]);
        let mut current = [0_usize; N];
        while (0..N).fold(false, |any_split, i| any_split | !trees[i][current[i]].leaf) {
            for i in 0..N {
                let node = &trees[i][current[i]];
                // x is not empty, since a tree of the group is at a split; a tree at a leaf stays there
                let xv = x[usize::from(node.feature)];
                // NaN fails every comparison, so it goes left only when the node sends missing values left
                let go_left = (xv <= node.value_or_threshold) | (node.missing_left & xv.is_nan());
                let child = usize::from(if go_left { node.left } else { node.right });
                current[i] = if node.leaf { current[i] } else { child };
            }
        }
        std::array::from_fn(|i| trees[i][current[i]].value_or_threshold)
    }

    /// Adds the leaf value of each tree to `sums[tree % S]`, in tree order, so that each sum is the sequential sum of
    /// the C++.
    fn add_leaf_values<const S: usize>(&self, x: &[f64], sums: &mut [f64; S]) {
        // Enough trees to keep many node loads in flight, few enough for their state to stay in registers
        const GROUP: usize = 12;
        let num_trees = self.num_trees();
        let num_grouped = num_trees - num_trees % GROUP;
        for first_tree in (0..num_grouped).step_by(GROUP) {
            for (i, leaf_value) in self
                .eval_trees::<GROUP>(first_tree, x)
                .into_iter()
                .enumerate()
            {
                sums[(first_tree + i) % S] += leaf_value;
            }
        }
        for tree in num_grouped..num_trees {
            let [leaf_value] = self.eval_trees::<1>(tree, x);
            sums[tree % S] += leaf_value;
        }
    }
}

/// The q head: a boosted median regressor of t = log(eh/true) (`QHead`, `GenotypeQualityModel.hh:61-70`).
#[derive(Clone, Debug, PartialEq)]
struct QHead {
    baseline: f64,
    forest: Forest,
    /// The input is the features followed by the uncalibrated direction probabilities (OK, TOO_LONG, TOO_SHORT).
    uses_direction_raw_proba: bool,
}

impl QHead {
    /// The baseline plus every tree's leaf, summed in file order (`QHead::predictT`, `GenotypeQualityModel.cpp:86-96`).
    fn predict_t(&self, x: &[f64]) -> f64 {
        let mut t = [self.baseline];
        self.forest.add_leaf_values(x, &mut t);
        t[0]
    }
}

/// A fitted sklearn IsotonicRegression (increasing, out_of_bounds='clip'); no knots means passthrough
/// (`Isotonic`, `GenotypeQualityModel.hh:75-81`).
#[derive(Clone, Debug, Default, PartialEq)]
struct Isotonic {
    /// Ascending knots
    x: Vec<f64>,
    y: Vec<f64>,
}

impl Isotonic {
    /// `Isotonic::apply`, `GenotypeQualityModel.cpp:98-127`.
    fn apply(&self, v: f64) -> f64 {
        let (Some(&x_first), Some(&x_last)) = (self.x.first(), self.x.last()) else {
            return v;
        };
        if v.is_nan() {
            return v;
        }
        if v <= x_first {
            return self.y[0];
        }
        if v >= x_last {
            return self.y[self.y.len() - 1];
        }
        // std::upper_bound: the first knot > v
        let hi = self.x.partition_point(|&knot| knot <= v);
        let lo = hi - 1;
        let span = self.x[hi] - self.x[lo];
        if span <= 0.0 {
            return self.y[lo];
        }
        let frac = (v - self.x[lo]) / span;
        self.y[lo] + frac * (self.y[hi] - self.y[lo])
    }
}

/// A multinomial matrix-scaling calibrator: softmax(raw_logits @ w + b) (`LogitCalibrator`,
/// `GenotypeQualityModel.hh:84-91`).
#[derive(Clone, Debug, PartialEq)]
struct LogitCalibrator {
    w: [[f64; 3]; 3],
    b: [f64; 3],
}

impl LogitCalibrator {
    /// `LogitCalibrator::apply`, `GenotypeQualityModel.cpp:129-137`.
    fn apply(&self, raw: &[f64; 3]) -> [f64; 3] {
        let w = &self.w;
        softmax3(&std::array::from_fn(|c| {
            self.b[c] + (raw[0] * w[0][c] + raw[1] * w[1][c] + raw[2] * w[2][c])
        }))
    }
}

/// The direction head's calibrator. A model with `logit_calibration` uses it and ignores any isotonic calibrators.
#[derive(Clone, Debug, PartialEq)]
enum Calibration {
    Logit(LogitCalibrator),
    Isotonic([Isotonic; 3]),
}

/// The direction head: a 3-class boosted classifier plus its calibrator (`DirectionHead`,
/// `GenotypeQualityModel.hh:101-118`). Baseline, trees and calibrators are in the stored class order of the model's
/// `classes` labels.
#[derive(Clone, Debug, PartialEq)]
struct DirectionHead {
    baseline: [f64; 3],
    /// Tree `iteration * 3 + class`
    forest: Forest,
    calibration: Calibration,
    /// The stored positions of the OK, TOO_LONG and TOO_SHORT classes
    class_positions: [usize; 3],
}

impl DirectionHead {
    /// `DirectionHead::predictRawLogits`, `GenotypeQualityModel.cpp:139-151`.
    fn predict_raw_logits(&self, x: &[f64]) -> [f64; 3] {
        let mut raw = self.baseline;
        self.forest.add_leaf_values(x, &mut raw);
        raw
    }

    /// The calibrated and the uncalibrated class probabilities, both in stored class order
    /// (`DirectionHead::predictProbaAndRaw`, `GenotypeQualityModel.cpp:153-186`).
    fn predict_proba_and_raw(&self, x: &[f64]) -> ([f64; 3], [f64; 3]) {
        let raw_logits = self.predict_raw_logits(x);
        let raw_proba = softmax3(&raw_logits);
        let proba = match &self.calibration {
            Calibration::Logit(logit) => logit.apply(&raw_logits),
            Calibration::Isotonic(calibrators) => {
                // Clip into [0, 1] like std::min(1.0, std::max(0.0, v)), which also maps NaN and -0.0 to +0.0, then
                // renormalize; an all-zero row falls back to uniform
                let mut cal = [0.0; 3];
                let mut cal_sum = 0.0;
                for c in 0..3 {
                    let v = calibrators[c].apply(raw_proba[c]);
                    let v = if 0.0 < v { v } else { 0.0 };
                    cal[c] = if v < 1.0 { v } else { 1.0 };
                    cal_sum += cal[c];
                }
                if cal_sum > 0.0 {
                    cal.map(|v| v / cal_sum)
                } else {
                    [1.0 / 3.0; 3]
                }
            }
        };
        (proba, raw_proba)
    }
}

/// Max-shifted softmax of three logits (`softmax3`, `GenotypeQualityModel.cpp:51-67`).
fn softmax3(z: &[f64; 3]) -> [f64; 3] {
    // std::max({z0, z1, z2}): keep the first of equal maxima, replace only on a strictly greater value
    let mut m = z[0];
    for &v in &z[1..] {
        if m < v {
            m = v;
        }
    }
    let mut p = [0.0; 3];
    let mut sum = 0.0;
    for c in 0..3 {
        p[c] = (z[c] - m).exp();
        sum += p[c];
    }
    p.map(|v| v / sum)
}

/// One regime's model set (`GenotypingRegimeModel`, `GenotypeQualityModel.hh:121-125`).
#[derive(Clone, Debug, PartialEq)]
struct RegimeModel {
    q_median: QHead,
    direction: DirectionHead,
}

/// One allele's prediction (`AllelePrediction`, `GenotypeQualityModel.hh:128-134`), with the classes relabeled from
/// the model's stored order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AllelePrediction {
    /// PredictedLengthCorrectionFactor = eh/true = exp(q head); 1.0 when the q head is skipped.
    pub length_correction_factor: f64,
    pub p_ok: f64,
    pub p_too_long: f64,
    pub p_too_short: f64,
}

/// A loaded genotype-quality model (`GenotypeQualityModel`, `GenotypeQualityModel.hh:143-174`).
#[derive(Clone, Debug, PartialEq)]
pub struct GenotypeQualityModel {
    format_version: i64,
    /// Reported as RunInfo.GenotypeQualityModelVersion; set from the file name, not the JSON
    version: String,
    /// The model's feature order for the quick regime and for both full regimes
    feature_names_quick: Vec<String>,
    feature_names_full: Vec<String>,
    /// Each model feature's index into `canonical_feature_names`; empty until `resolve_canonical_features` runs
    canonical_indices_quick: Vec<usize>,
    canonical_indices_full: Vec<usize>,
    quick: RegimeModel,
    full_spanning: RegimeModel,
    full_nonspanning: RegimeModel,
}

impl GenotypeQualityModel {
    /// Loads the model compiled into the binary and checks that this build produces all its features
    /// (`loadEmbeddedGenotypeQualityModel`, `GenotypeQualityModel.cpp:1282-1302`, plus `validateCanonicalFeatures` as
    /// called at `ParameterLoading.cpp:676-680`).
    pub fn load_embedded() -> Result<Self, Error> {
        let mut model = load::parse(
            BufReader::new(MultiGzDecoder::new(EMBEDDED_MODEL_GZ)),
            "embedded model",
        )?;
        model.version = EMBEDDED_MODEL_VERSION.to_string();
        model.resolve_canonical_features()?;
        Ok(model)
    }

    /// Loads a `.json` or `.json.gz` model file (gzip is auto-detected) and checks that this build produces all its
    /// features (`loadGenotypeQualityModel`, `GenotypeQualityModel.cpp:1264-1275`, plus `validateCanonicalFeatures` as
    /// called at `ParameterLoading.cpp:664-665`). Its version is the file's basename without `.gz` and `.json`.
    pub fn load(path: impl AsRef<Path>) -> Result<Self, Error> {
        let mut model = load::read_path(path.as_ref())?;
        model.resolve_canonical_features()?;
        Ok(model)
    }

    /// Parses a model from its JSON text and checks that this build produces all its features; its version is empty
    /// (`GenotypeQualityModel::fromJson`, `GenotypeQualityModel.cpp:1258-1262`). C++ reports a feature it does not
    /// produce only when an allele is scored (`GenotypeQualityAnnotator.cpp:54-66`); here it is a load error, as for
    /// the model files.
    pub fn from_json(json: &str) -> Result<Self, Error> {
        let mut model = load::parse(json.as_bytes(), "JSON value")?;
        model.resolve_canonical_features()?;
        Ok(model)
    }

    /// The model's identity, reported as RunInfo.GenotypeQualityModelVersion (`GenotypeQualityModel.hh:146-148`).
    pub fn version(&self) -> &str {
        &self.version
    }

    /// For each feature in the model's `regime` order, its index into `canonical_feature_names(regime)`. The
    /// annotator builds the `predict` input as `indices.iter().map(|&i| canonical_values[i])`
    /// (`canonicalFeatureIndices*`, `GenotypeQualityModel.hh:151-153`, used at `GenotypeQualityAnnotator.cpp:47-65`).
    pub fn canonical_feature_indices(&self, regime: GenotypingRegime) -> &[usize] {
        match regime {
            GenotypingRegime::Quick => &self.canonical_indices_quick,
            GenotypingRegime::FullSpanning | GenotypingRegime::FullNonspanning => {
                &self.canonical_indices_full
            }
        }
    }

    /// Evaluates both heads of `regime`'s model set for one allele (`GenotypeQualityModel::predict`,
    /// `GenotypeQualityModel.cpp:188-219`).
    ///
    /// `features` are in the model's feature order (see `canonical_feature_indices`). When
    /// `skip_q_median_if_confident` is set (the production annotator sets it, `GenotypeQualityAnnotator.cpp:68`) and
    /// p_ok rounded to 3 decimals is >= 0.5, the q head is not evaluated and the factor is 1.0.
    ///
    /// # Panics
    ///
    /// If a tree splits on a feature index beyond `features` (impossible when it has one value per model feature).
    pub fn predict(
        &self,
        regime: GenotypingRegime,
        features: &[f64],
        skip_q_median_if_confident: bool,
    ) -> AllelePrediction {
        let model = self.regime_model(regime);
        let (proba, raw) = model.direction.predict_proba_and_raw(features);
        let [ok, too_long, too_short] = model.direction.class_positions;
        let length_correction_factor =
            if skip_q_median_if_confident && (proba[ok] * 1000.0).round() / 1000.0 >= 0.5 {
                1.0
            } else if model.q_median.uses_direction_raw_proba {
                let mut stacked = features.to_vec();
                stacked.extend([raw[ok], raw[too_long], raw[too_short]]);
                model.q_median.predict_t(&stacked).exp()
            } else {
                model.q_median.predict_t(features).exp()
            };
        AllelePrediction {
            length_correction_factor,
            p_ok: proba[ok],
            p_too_long: proba[too_long],
            p_too_short: proba[too_short],
        }
    }

    fn regime_model(&self, regime: GenotypingRegime) -> &RegimeModel {
        match regime {
            GenotypingRegime::Quick => &self.quick,
            GenotypingRegime::FullSpanning => &self.full_spanning,
            GenotypingRegime::FullNonspanning => &self.full_nonspanning,
        }
    }

    /// Maps every declared model feature to its canonical index, rejecting a feature this build does not produce
    /// (`buildCanonicalFeatureMap` and `validateCanonicalFeatures`, `GenotypeQualityModel.cpp:221-236, 348-375`).
    fn resolve_canonical_features(&mut self) -> Result<(), Error> {
        self.canonical_indices_quick =
            canonical_indices(&self.feature_names_quick, GenotypingRegime::Quick)?;
        self.canonical_indices_full =
            canonical_indices(&self.feature_names_full, GenotypingRegime::FullSpanning)?;
        Ok(())
    }
}

/// `GenotypeQualityModel.cpp:348-375` and `:221-236` for one feature list.
fn canonical_indices(
    model_names: &[String],
    regime: GenotypingRegime,
) -> Result<Vec<usize>, Error> {
    let canonical = canonical_feature_names(regime);
    model_names
        .iter()
        .map(|name| {
            // Legacy v2 quick models name "hq_unamb_total", which equals "spanning_total" in the quick regime
            let lookup = if regime == GenotypingRegime::Quick && name == "hq_unamb_total" { "spanning_total" } else { name };
            canonical.iter().position(|&c| c == lookup).ok_or_else(|| {
                Error(format!("genotype-quality model requires feature '{name}' that ExpansionHunter does not produce"))
            })
        })
        .collect()
}
