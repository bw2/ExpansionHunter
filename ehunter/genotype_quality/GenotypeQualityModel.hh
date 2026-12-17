//
// ExpansionHunter
//
// Genotype-quality model: a per-allele quality predictor exported from the
// python `genotype_quality/` training harness. Given a feature vector it returns
// a PredictedLengthCorrectionFactor (= eh/true, the q-head median) and the direction
// probabilities pTooShort / pTooLong. The model is a small ensemble of
// gradient-boosted trees plus per-class isotonic calibrators, evaluated here in
// raw-threshold space so it reproduces sklearn's predictions without any heavy
// runtime dependency. See GENOTYPE_QUALITY_CPP_INTEGRATION_PLAN.md.
//

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "thirdparty/json/json.hpp"

namespace ehunter
{
namespace gq
{

// One node of a gradient-boosted tree, evaluated in raw (un-binned) feature space: 16 bytes, with exact
// float64 thresholds/values. A leaf carries a value; an internal node routes on a single feature, with
// x[feature] <= threshold going left and NaN going left only when missingLeft (matching sklearn
// HistGradientBoosting).
struct CompactTreeNode
{
    double valueOrThreshold = 0.0; // leaf value if isLeaf(), else split threshold
    uint16_t left = 0;             // tree-local node index
    uint16_t right = 0;            // tree-local node index
    uint8_t feature = 0;           // feature index into the regime's feature vector
    uint8_t flags = 0;             // bit 0: isLeaf, bit 1: missingLeft

    static constexpr uint8_t kLeafFlag = 1u;
    static constexpr uint8_t kMissingLeftFlag = 2u;

    bool isLeaf() const { return (flags & kLeafFlag) != 0; }
    bool missingLeft() const { return (flags & kMissingLeftFlag) != 0; }
};
static_assert(sizeof(CompactTreeNode) == 16, "CompactTreeNode must be 16 bytes");

// Flat contiguous storage of all trees in a single head (tree i's root is nodes[treeOffsets[i]]).
struct CompactForest
{
    std::vector<CompactTreeNode> nodes;
    std::vector<uint32_t> treeOffsets;

    // Returns the leaf value that tree treeIndex reaches for feature vector x.
    double evalTree(std::size_t treeIndex, const double* x) const;
};

// The q head: a quantile (median) regressor predicting t = log(eh/true).
// PredictedLengthCorrectionFactor = exp(predictT).
struct QHead
{
    double baseline = 0.0;
    CompactForest forest;
    // When true (format_version >= 3), q_median expects the 3 raw direction softmax probabilities
    // [rawOk, rawTooLong, rawTooShort] appended to the feature vector.
    bool usesDirectionRawProba = false;

    double predictT(const std::vector<double>& x) const;
};

// A fitted sklearn IsotonicRegression (out_of_bounds='clip', increasing). Empty
// knots == passthrough (used where a calib class was absent and python kept the
// raw probability unchanged).
struct Isotonic
{
    std::vector<double> x; // strictly ascending knots; empty => passthrough
    std::vector<double> y;

    double apply(double v) const;
};

// Multinomial matrix-scaling logit calibrator: z' = raw_logits @ W + b, followed by softmax.
struct LogitCalibrator
{
    bool enabled = false;
    std::array<std::array<double, 3>, 3> W = {{{{1.0, 0.0, 0.0}}, {{0.0, 1.0, 0.0}}, {{0.0, 0.0, 1.0}}}};
    std::array<double, 3> b = {{0.0, 0.0, 0.0}};

    std::array<double, 3> apply(const std::array<double, 3>& rawLogits) const;
};

// The direction head: a 3-class boosted classifier (one tree triple per boosting
// iteration) plus a calibrator: per-class isotonic calibrators, or a multinomial logit
// calibrator when the model has `logit_calibration`. The model carries an explicit
// `classes` label array (e.g. ["OK","TOO_LONG","TOO_SHORT"]) that defines what each
// position of baseline/trees/calibrators means; posOk/posTooLong/posTooShort are
// resolved from those labels at load so the consumer never assumes a positional
// order. predictProbaAndRaw returns the calibrated probabilities in the model's stored
// (label) order; predict() relabels them by the resolved indices.
struct DirectionHead
{
    std::array<double, 3> baseline = {{0.0, 0.0, 0.0}};
    CompactForest forest; // 3 trees per boosting iteration: [iter*3 + class]
    std::array<Isotonic, 3> calibrators;
    LogitCalibrator logitCalibrator;

    // Positions of the OK / TOO_LONG / TOO_SHORT classes within the parallel arrays
    // above, resolved from the model's explicit `classes` labels.
    int posOk = 0;
    int posTooLong = 1;
    int posTooShort = 2;

    std::array<double, 3> predictRawLogits(const std::vector<double>& x) const;
    // Returns calibrated probabilities in stored class order and writes uncalibrated softmax
    // probabilities (also in stored class order) to rawProbaOut.
    std::array<double, 3> predictProbaAndRaw(const std::vector<double>& x, std::array<double, 3>& rawProbaOut) const;
};

// The model set for one genotyping genotypingRegime (fast / full_spanning / full_nonspanning).
struct GenotypingRegimeModel
{
    QHead qMedian;
    DirectionHead direction;
};

// Per-allele prediction emitted into the JSON output.
struct AllelePrediction
{
    double lengthCorrectionFactor = 1.0; // eh/true
    double pOk = 1.0;
    double pTooShort = 0.0;
    double pTooLong = 0.0;
};

// The full genotype-quality model: per-genotypingRegime model sets plus the per-branch
// feature-name lists. The feature names are an explicit part of the contract: the
// annotator builds each allele's feature vector in the order named here, looking up
// each name in the C++ feature assembler (an unknown name is rejected), so the model
// and binary never rely on a shared positional convention. Tree `feature` indices
// reference positions in the matching list (quick genotypingRegime -> featureNamesQuick, full
// genotyping_regimes -> featureNamesFull); fromJson validates they are in range.
struct GenotypeQualityModel
{
    int formatVersion = 0;
    // Model identity (the model file's basename without extension), reported in the output JSON as
    // GenotypeQualityModelVersion. Set by the loader from the file name; not part of the model JSON.
    std::string version;
    std::vector<std::string> featureNamesQuick;
    std::vector<std::string> featureNamesFull;
    // Precomputed indices into featureNamesForGenotypingRegime() for each model feature (-1 if absent).
    std::vector<int> canonicalFeatureIndicesQuick;
    std::vector<int> canonicalFeatureIndicesFull;
    GenotypingRegimeModel quick;
    GenotypingRegimeModel fullSpanning;
    GenotypingRegimeModel fullNonspanning;

    // Runs both heads for the given genotypingRegime and feature vector. When skipQMedianIfConfident
    // is true, skips qMedian and leaves lengthCorrectionFactor == 1.0 whenever the rounded 3-decimal
    // pOk is >= 0.5. This is the rule the JSON output follows (predictAllele always sets the flag), since
    // the q head is trained only on calls the model doubts.
    AllelePrediction predict(
        const GenotypingRegimeModel& genotypingRegime, const std::vector<double>& x,
        bool skipQMedianIfConfident = false) const;

    // Verifies that every feature declared in featureNamesQuick and featureNamesFull is produced by
    // this build's feature assembler (i.e. resolved to a non-negative canonical index). Throws
    // std::runtime_error naming the first unknown feature so incompatible models fail fast at startup.
    void validateCanonicalFeatures() const;

    // Parses a model from its JSON representation, with the same streaming parser the file loaders use.
    // Throws std::runtime_error on a malformed/unsupported document.
    static GenotypeQualityModel fromJson(const nlohmann::json& j);
};

// Loads a model from a .json or .json.gz file (gzip auto-detected). Throws
// std::runtime_error if the file cannot be read or parsed.
GenotypeQualityModel loadGenotypeQualityModel(const std::string& path);

// Loads the model compiled into the binary at build time from the gzip named by
// GQ_MODEL_FILE in ehunter/CMakeLists.txt. Returns nullptr when no model was
// embedded (the checked-in placeholder is empty until the trained model is dropped
// in), so the caller emits no quality fields by default. Throws on a corrupt blob.
std::shared_ptr<const GenotypeQualityModel> loadEmbeddedGenotypeQualityModel();

} // namespace gq
} // namespace ehunter
