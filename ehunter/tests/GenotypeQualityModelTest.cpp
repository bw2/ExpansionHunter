//
// ExpansionHunter
//
// Unit tests for the genotype-quality model evaluator and JSON(.gz) loader.
//

#include "genotype_quality/GenotypeQualityModel.hh"

#include <cmath>
#include <fstream>
#include <limits>

#include <zlib.h>

#include "gmock/gmock.h"

using namespace ehunter;
using namespace ehunter::gq;

namespace
{

// A fixture model with one genotypingRegime model set per genotypingRegime. The q head adds a tree
// that routes on feature 0 (threshold 5, NaN goes left); the direction head is
// three single-leaf trees (raw logits [0,0,0] -> uniform) with passthrough
// calibrators, so the genotyping_regimes differ only where noted.
const char* kFixtureModel = R"JSON(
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
)JSON";

GenotypeQualityModel fixtureModel()
{
    return GenotypeQualityModel::fromJson(nlohmann::json::parse(kFixtureModel));
}

} // namespace

namespace
{
// One tree: the root splits feature 0 at 5.0 into leaves 0.2 (left) and -0.3 (right).
CompactForest makeSingleSplitForest(bool missingLeft)
{
    CompactForest forest;
    forest.nodes = {
        CompactTreeNode{5.0, 1, 2, 0, missingLeft ? CompactTreeNode::kMissingLeftFlag : uint8_t(0)},
        CompactTreeNode{0.2, 0, 0, 0, CompactTreeNode::kLeafFlag},
        CompactTreeNode{-0.3, 0, 0, 0, CompactTreeNode::kLeafFlag},
    };
    forest.treeOffsets = {0};
    return forest;
}
} // namespace

TEST(GenotypeQualityModel, TreeRoutesOnThreshold)
{
    const CompactForest forest = makeSingleSplitForest(true);
    const std::vector<double> below = {3.0, 0.0};
    const std::vector<double> above = {9.0, 0.0};
    const std::vector<double> atThreshold = {5.0, 0.0};
    EXPECT_DOUBLE_EQ(forest.evalTree(0, below.data()), 0.2);        // 3 <= 5 -> left
    EXPECT_DOUBLE_EQ(forest.evalTree(0, above.data()), -0.3);       // 9 > 5 -> right
    EXPECT_DOUBLE_EQ(forest.evalTree(0, atThreshold.data()), 0.2);  // boundary is <= -> left
}

TEST(GenotypeQualityModel, TreeRoutesNaNToMissingChild)
{
    const std::vector<double> missing = {std::numeric_limits<double>::quiet_NaN(), 0.0};
    EXPECT_DOUBLE_EQ(makeSingleSplitForest(true).evalTree(0, missing.data()), 0.2);    // NaN -> left
    EXPECT_DOUBLE_EQ(makeSingleSplitForest(false).evalTree(0, missing.data()), -0.3);  // NaN -> right
}

TEST(GenotypeQualityModel, IsotonicClipsAndInterpolates)
{
    Isotonic iso;
    iso.x = {0.0, 1.0, 2.0};
    iso.y = {10.0, 20.0, 50.0};

    EXPECT_DOUBLE_EQ(iso.apply(-1.0), 10.0); // below first knot -> clip to y.front
    EXPECT_DOUBLE_EQ(iso.apply(3.0), 50.0);  // above last knot  -> clip to y.back
    EXPECT_DOUBLE_EQ(iso.apply(0.0), 10.0);
    EXPECT_DOUBLE_EQ(iso.apply(2.0), 50.0);
    EXPECT_DOUBLE_EQ(iso.apply(0.5), 15.0);  // halfway on [0,1] of [10,20]
    EXPECT_DOUBLE_EQ(iso.apply(1.5), 35.0);  // halfway on [1,2] of [20,50]
}

TEST(GenotypeQualityModel, IsotonicEmptyIsPassthrough)
{
    Isotonic iso; // no knots
    EXPECT_DOUBLE_EQ(iso.apply(0.42), 0.42);
    EXPECT_DOUBLE_EQ(iso.apply(-7.0), -7.0);
}

TEST(GenotypeQualityModel, IsotonicPropagatesNaN)
{
    // Regression: NaN used to fall through to upper_bound() == end() and read past the knots
    Isotonic iso;
    iso.x = {0.0, 1.0};
    iso.y = {0.2, 0.8};
    EXPECT_TRUE(std::isnan(iso.apply(std::numeric_limits<double>::quiet_NaN())));
}

TEST(GenotypeQualityModel, QHeadLengthCorrectionFactor)
{
    const GenotypeQualityModel model = fixtureModel();

    // x[0] = 3 (<=5) -> leaf 0.2, t = 0.1 + 0.2 = 0.3
    AllelePrediction lo = model.predict(model.quick, {3.0, 0.0});
    EXPECT_NEAR(lo.lengthCorrectionFactor, std::exp(0.3), 1e-12);

    // x[0] = 9 (>5) -> leaf -0.3, t = 0.1 - 0.3 = -0.2
    AllelePrediction hi = model.predict(model.quick, {9.0, 0.0});
    EXPECT_NEAR(hi.lengthCorrectionFactor, std::exp(-0.2), 1e-12);
}

TEST(GenotypeQualityModel, DirectionUniformWhenLogitsEqual)
{
    const GenotypeQualityModel model = fixtureModel();
    AllelePrediction p = model.predict(model.quick, {3.0, 0.0});
    EXPECT_NEAR(p.pOk, 1.0 / 3.0, 1e-12);
    EXPECT_NEAR(p.pTooLong, 1.0 / 3.0, 1e-12);
    EXPECT_NEAR(p.pTooShort, 1.0 / 3.0, 1e-12);
    EXPECT_NEAR(p.pOk + p.pTooLong + p.pTooShort, 1.0, 1e-12);
}

TEST(GenotypeQualityModel, DirectionSoftmaxOfBaselineLogits)
{
    const GenotypeQualityModel model = fixtureModel();
    // full_spanning baseline logits [1,0,0]; passthrough calibrators -> softmax.
    AllelePrediction p = model.predict(model.fullSpanning, {0.0, 0.0});
    const double denom = std::exp(1.0) + std::exp(0.0) + std::exp(0.0);
    EXPECT_NEAR(p.pOk, std::exp(1.0) / denom, 1e-12);      // class OK
    EXPECT_NEAR(p.pTooLong, std::exp(0.0) / denom, 1e-12);  // class TOO_LONG
    EXPECT_NEAR(p.pTooShort, std::exp(0.0) / denom, 1e-12); // class TOO_SHORT
}

TEST(GenotypeQualityModel, DirectionFallsBackToUniformWhenCalibratorsZero)
{
    const GenotypeQualityModel model = fixtureModel();
    // full_nonspanning calibrators map every probability to 0 -> renorm fallback.
    AllelePrediction p = model.predict(model.fullNonspanning, {0.0, 0.0});
    EXPECT_NEAR(p.pTooLong, 1.0 / 3.0, 1e-12);
    EXPECT_NEAR(p.pTooShort, 1.0 / 3.0, 1e-12);
}

TEST(GenotypeQualityModel, RejectsUnsupportedFormatVersion)
{
    nlohmann::json j = nlohmann::json::parse(kFixtureModel);
    j["format_version"] = 4;
    EXPECT_THROW(GenotypeQualityModel::fromJson(j), std::runtime_error);
}

TEST(GenotypeQualityModel, RejectsOutOfRangeFeatureIndex)
{
    // feature_names.quick has 2 entries, so a quick-genotypingRegime tree routing on feature 5 is invalid.
    nlohmann::json j = nlohmann::json::parse(kFixtureModel);
    j["genotyping_regimes"]["quick"]["q_median"]["trees"][0]["nodes"][0]["feature"] = 5;
    EXPECT_THROW(GenotypeQualityModel::fromJson(j), std::runtime_error);
}

TEST(GenotypeQualityModel, RejectsDirectionMissingClassLabel)
{
    nlohmann::json j = nlohmann::json::parse(kFixtureModel);
    j["genotyping_regimes"]["quick"]["direction"]["classes"] = {"OK", "TOO_LONG", "BOGUS"};
    EXPECT_THROW(GenotypeQualityModel::fromJson(j), std::runtime_error);
}

TEST(GenotypeQualityModel, DirectionRelabelsByClassOrderNotPosition)
{
    // Permute the class labels and the parallel arrays the same way: TOO_LONG first.
    // full_spanning's logits are [1,0,0] for [OK,TOO_LONG,TOO_SHORT]; moving the OK
    // column to position 1 with classes ["TOO_LONG","OK","TOO_SHORT"] must keep P_OK
    // mapped to the high-logit column.
    nlohmann::json j = nlohmann::json::parse(kFixtureModel);
    j["genotyping_regimes"]["full_spanning"]["direction"]["classes"] = {"TOO_LONG", "OK", "TOO_SHORT"};
    j["genotyping_regimes"]["full_spanning"]["direction"]["baseline"] = {0.0, 1.0, 0.0};
    GenotypeQualityModel model = GenotypeQualityModel::fromJson(j);
    AllelePrediction p = model.predict(model.fullSpanning, {0.0, 0.0});
    const double denom = std::exp(1.0) + 2.0;
    EXPECT_NEAR(p.pOk, std::exp(1.0) / denom, 1e-12);   // OK still maps to the high-logit column
    EXPECT_NEAR(p.pTooLong, 1.0 / denom, 1e-12);
    EXPECT_NEAR(p.pTooShort, 1.0 / denom, 1e-12);
}

TEST(GenotypeQualityModel, RejectsOutOfRangeTreeChild)
{
    nlohmann::json j = nlohmann::json::parse(kFixtureModel);
    j["genotyping_regimes"]["quick"]["q_median"]["trees"][0]["nodes"][0]["left"] = 99;
    EXPECT_THROW(GenotypeQualityModel::fromJson(j), std::runtime_error);
}

TEST(GenotypeQualityModel, RejectsTreeCycle)
{
    // Node 1 routes back to node 0, its parent: 0 -> 1 -> 0
    nlohmann::json j = nlohmann::json::parse(kFixtureModel);
    j["genotyping_regimes"]["quick"]["q_median"]["trees"][0]["nodes"][1]
        = { { "feature", 0 }, { "threshold", 1.0 }, { "missing_left", true }, { "left", 0 }, { "right", 2 } };
    EXPECT_THROW(GenotypeQualityModel::fromJson(j), std::runtime_error);
}

TEST(GenotypeQualityModel, RejectsUnsortedIsotonicKnots)
{
    nlohmann::json j = nlohmann::json::parse(kFixtureModel);
    j["genotyping_regimes"]["full_nonspanning"]["direction"]["calibrators"][1]["x"] = {1.0, 0.0};
    EXPECT_THROW(GenotypeQualityModel::fromJson(j), std::runtime_error);
}

TEST(GenotypeQualityModel, RejectsDecreasingIsotonicCalibrator)
{
    nlohmann::json j = nlohmann::json::parse(kFixtureModel);
    j["genotyping_regimes"]["full_nonspanning"]["direction"]["calibrators"][1]["increasing"] = false;
    EXPECT_THROW(GenotypeQualityModel::fromJson(j), std::runtime_error);
    j["genotyping_regimes"]["full_nonspanning"]["direction"]["calibrators"][1]["increasing"] = true;
    EXPECT_NO_THROW(GenotypeQualityModel::fromJson(j));
}

TEST(GenotypeQualityModel, EmbeddedModelLoads)
{
    EXPECT_NE(loadEmbeddedGenotypeQualityModel(), nullptr);
}

TEST(GenotypeQualityModel, LoadsFromPlainJsonFile)
{
    const std::string path = std::string(testing::TempDir()) + "/gq_model_plain.json";
    {
        std::ofstream out(path);
        out << kFixtureModel;
    }
    GenotypeQualityModel model = loadGenotypeQualityModel(path);
    EXPECT_EQ(model.formatVersion, 2);
    EXPECT_EQ(model.featureNamesQuick.size(), 2u);
    EXPECT_EQ(model.featureNamesFull.size(), 4u);
}

TEST(GenotypeQualityModel, LoadsFromGzippedJsonFile)
{
    const std::string path = std::string(testing::TempDir()) + "/gq_model.json.gz";
    {
        gzFile out = gzopen(path.c_str(), "wb");
        ASSERT_NE(out, nullptr);
        gzwrite(out, kFixtureModel, static_cast<unsigned>(std::char_traits<char>::length(kFixtureModel)));
        gzclose(out);
    }
    GenotypeQualityModel model = loadGenotypeQualityModel(path);
    EXPECT_EQ(model.formatVersion, 2);
    AllelePrediction p = model.predict(model.quick, {3.0, 0.0});
    EXPECT_NEAR(p.lengthCorrectionFactor, std::exp(0.3), 1e-12);
}

TEST(GenotypeQualityModel, ThrowsOnMissingFile)
{
    EXPECT_THROW(loadGenotypeQualityModel("/nonexistent/path/model.json.gz"), std::runtime_error);
}

TEST(GenotypeQualityModel, FormatV3CompactTreesLogitCalibrationAndStackedQMedian)
{
    // Compact v3 model:
    // - quick direction has baseline [1.0, 0.0, 0.0], one tree adding [+0.5, -0.5, 0.0] when f0 <= 5,
    //   and multinomial logit calibration z' = z @ W + b with W = diag(2, 1, 1) plus W[0][1] = 1 (asymmetric,
    //   so a transposed W gives different probabilities), b = [0.1, -0.2, 0.3].
    // - quick q_median has uses_direction_raw_proba = true and routes on feature 2 (raw pOk, which is
    //   exp(1.5)/(exp(1.5)+exp(-0.5)+1) ~= 0.737 when f0 <= 5, and exp(1)/(exp(1)+2) ~= 0.576 when f0 > 5).
    const char* kV3Model = R"JSON(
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
    )JSON";

    const GenotypeQualityModel inMemoryModel = GenotypeQualityModel::fromJson(nlohmann::json::parse(kV3Model));
    const std::string path = std::string(testing::TempDir()) + "/gq_model_v3.json.gz";
    {
        gzFile out = gzopen(path.c_str(), "wb");
        ASSERT_NE(out, nullptr);
        gzwrite(out, kV3Model, static_cast<unsigned>(std::char_traits<char>::length(kV3Model)));
        gzclose(out);
    }
    const GenotypeQualityModel fileModel = loadGenotypeQualityModel(path);

    for (const GenotypeQualityModel* m : {&inMemoryModel, &fileModel})
    {
        EXPECT_EQ(m->formatVersion, 3);
        EXPECT_TRUE(m->quick.qMedian.usesDirectionRawProba);
        EXPECT_TRUE(m->quick.direction.logitCalibrator.enabled);

        // f0 = 3 <= 5: raw logits = [1.5, -0.5, 0.0], raw pOk ~= 0.737 > 0.65 -> q leaf +0.25 -> t = 0.35
        // calibrated logits = raw @ W + b = [2*1.5 + 0.1, 1*1.5 + 1*(-0.5) - 0.2, 0.0 + 0.3] = [3.1, 0.8, 0.3]
        // (the off-diagonal W[0][1] makes a transposed W give a different first logit, 2.6)
        const AllelePrediction lo = m->predict(m->quick, {3.0, 0.0});
        const double e0 = std::exp(3.1), e1 = std::exp(0.8), e2 = std::exp(0.3);
        const double denom = e0 + e1 + e2;
        EXPECT_NEAR(lo.pOk, e0 / denom, 1e-12);
        EXPECT_NEAR(lo.pTooLong, e1 / denom, 1e-12);
        EXPECT_NEAR(lo.pTooShort, e2 / denom, 1e-12);
        EXPECT_NEAR(lo.lengthCorrectionFactor, std::exp(0.35), 1e-12);

        // f0 = 9 > 5: raw logits = [1.0, 0.0, 0.0], raw pOk ~= 0.576 <= 0.65 -> q leaf -0.4 -> t = -0.3
        const AllelePrediction hi = m->predict(m->quick, {9.0, 0.0});
        EXPECT_NEAR(hi.lengthCorrectionFactor, std::exp(-0.3), 1e-12);
    }
}

TEST(GenotypeQualityModel, ValidateCanonicalFeaturesRejectsUnknownFeatureAndAcceptsKnown)
{
    // Synthetic fixture uses feature names ["f0", "f1"], which are allowed by fromJson() for unit tests
    // but must be rejected by validateCanonicalFeatures() at startup.
    const GenotypeQualityModel synthetic = fixtureModel();
    EXPECT_THROW(synthetic.validateCanonicalFeatures(), std::runtime_error);

    nlohmann::json validJson = nlohmann::json::parse(kFixtureModel);
    validJson["feature_names"]["quick"] = { "motif_size", "eh" };
    validJson["feature_names"]["full"] = { "motif_size", "eh", "inrepeat_total" };
    const GenotypeQualityModel validModel = GenotypeQualityModel::fromJson(validJson);
    EXPECT_NO_THROW(validModel.validateCanonicalFeatures());
}
