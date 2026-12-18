//
// ExpansionHunter
//
// Implementation of the genotype-quality model evaluator and JSON(.gz) loader.
//

#include "genotype_quality/GenotypeQualityModel.hh"

#include <algorithm>
#include <cmath>
#include <istream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <streambuf>
#include <unordered_map>

#include <boost/iostreams/device/array.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <zlib.h>

#include "genotype_quality/GenotypeQualityFeatures.hh"

// Basename of the embedded model file, injected by CMake (see ehunter/CMakeLists.txt). Fallback keeps
// the file compilable in builds that don't define it.
#ifndef GQ_MODEL_NAME
#define GQ_MODEL_NAME "unknown"
#endif

namespace ehunter
{
namespace gq
{

// Model identity string from a file path: strip the directory and a trailing .json or .json.gz.
static std::string modelVersionFromPath(const std::string& path)
{
    std::string name = path.substr(path.find_last_of("/\\") + 1);
    if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0)
    {
        name.erase(name.size() - 3);
    }
    if (name.size() > 5 && name.compare(name.size() - 5, 5, ".json") == 0)
    {
        name.erase(name.size() - 5);
    }
    return name;
}

// Softmax of three logits, shifted by their max for numerical stability.
static std::array<double, 3> softmax3(const std::array<double, 3>& z)
{
    const double m = std::max({z[0], z[1], z[2]});
    std::array<double, 3> p;
    double sum = 0.0;
    for (int c = 0; c < 3; ++c)
    {
        p[c] = std::exp(z[c] - m);
        sum += p[c];
    }
    for (int c = 0; c < 3; ++c)
    {
        p[c] /= sum;
    }
    return p;
}

double CompactForest::evalTree(std::size_t treeIndex, const double* x) const
{
    const CompactTreeNode* base = nodes.data() + treeOffsets[treeIndex];
    uint16_t n = 0;
    for (;;)
    {
        const CompactTreeNode& node = base[n];
        if (node.isLeaf())
        {
            return node.valueOrThreshold;
        }
        const double xv = x[node.feature];
        const bool goLeft = std::isnan(xv) ? node.missingLeft() : (xv <= node.valueOrThreshold);
        n = goLeft ? node.left : node.right;
    }
}

double QHead::predictT(const std::vector<double>& x) const
{
    double t = baseline;
    const double* xp = x.data();
    const std::size_t nTrees = forest.treeOffsets.size();
    for (std::size_t i = 0; i < nTrees; ++i)
    {
        t += forest.evalTree(i, xp);
    }
    return t;
}

double Isotonic::apply(double v) const
{
    if (x.empty())
    {
        return v; // passthrough calibrator
    }
    if (std::isnan(v))
    {
        return v; // NaN fails every comparison below; the caller's [0,1] clamp maps it to 0
    }
    if (v <= x.front())
    {
        return y.front();
    }
    if (v >= x.back())
    {
        return y.back();
    }
    // x is strictly ascending; find the bracketing interval [lo, hi].
    const std::size_t hi = static_cast<std::size_t>(
        std::upper_bound(x.begin(), x.end(), v) - x.begin());
    const std::size_t lo = hi - 1;
    const double span = x[hi] - x[lo];
    if (span <= 0.0)
    {
        return y[lo];
    }
    const double frac = (v - x[lo]) / span;
    return y[lo] + frac * (y[hi] - y[lo]);
}

std::array<double, 3> LogitCalibrator::apply(const std::array<double, 3>& rawLogits) const
{
    std::array<double, 3> z = b;
    for (int c = 0; c < 3; ++c)
    {
        z[c] += rawLogits[0] * W[0][c] + rawLogits[1] * W[1][c] + rawLogits[2] * W[2][c];
    }
    return softmax3(z);
}

std::array<double, 3> DirectionHead::predictRawLogits(const std::vector<double>& x) const
{
    std::array<double, 3> raw = baseline;
    const double* xp = x.data();
    const std::size_t nTrees = forest.treeOffsets.size();
    for (std::size_t i = 0; i < nTrees; i += 3)
    {
        raw[0] += forest.evalTree(i, xp);
        raw[1] += forest.evalTree(i + 1, xp);
        raw[2] += forest.evalTree(i + 2, xp);
    }
    return raw;
}

std::array<double, 3> DirectionHead::predictProbaAndRaw(
    const std::vector<double>& x, std::array<double, 3>& rawProbaOut) const
{
    const std::array<double, 3> raw = predictRawLogits(x);
    rawProbaOut = softmax3(raw);

    if (logitCalibrator.enabled)
    {
        return logitCalibrator.apply(raw);
    }

    // Per-class isotonic calibration, then renormalize onto the simplex (matching
    // model_direction.predict_proba). All-zero calibrated rows fall back to uniform.
    std::array<double, 3> cal;
    double calSum = 0.0;
    for (int c = 0; c < 3; ++c)
    {
        cal[c] = std::min(1.0, std::max(0.0, calibrators[c].apply(rawProbaOut[c])));
        calSum += cal[c];
    }
    std::array<double, 3> out;
    if (calSum > 0.0)
    {
        for (int c = 0; c < 3; ++c)
        {
            out[c] = cal[c] / calSum;
        }
    }
    else
    {
        out = {{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}};
    }
    return out;
}

AllelePrediction GenotypeQualityModel::predict(
    const GenotypingRegimeModel& genotypingRegime, const std::vector<double>& x,
    bool skipQMedianIfConfident) const
{
    AllelePrediction prediction;
    std::array<double, 3> rawProba;
    const std::array<double, 3> proba = genotypingRegime.direction.predictProbaAndRaw(x, rawProba);
    // proba is in the model's stored class order; relabel by the resolved positions.
    const int posOk = genotypingRegime.direction.posOk;
    const int posTooLong = genotypingRegime.direction.posTooLong;
    const int posTooShort = genotypingRegime.direction.posTooShort;
    prediction.pOk = proba[posOk];
    prediction.pTooLong = proba[posTooLong];
    prediction.pTooShort = proba[posTooShort];
    if (skipQMedianIfConfident && (std::round(prediction.pOk * 1000.0) / 1000.0) >= 0.5)
    {
        prediction.lengthCorrectionFactor = 1.0;
    }
    else if (genotypingRegime.qMedian.usesDirectionRawProba)
    {
        std::vector<double> stacked(x);
        stacked.push_back(rawProba[posOk]);
        stacked.push_back(rawProba[posTooLong]);
        stacked.push_back(rawProba[posTooShort]);
        prediction.lengthCorrectionFactor = std::exp(genotypingRegime.qMedian.predictT(stacked));
    }
    else
    {
        prediction.lengthCorrectionFactor = std::exp(genotypingRegime.qMedian.predictT(x));
    }
    return prediction;
}

void GenotypeQualityModel::validateCanonicalFeatures() const
{
    auto checkRegime = [](const std::vector<std::string>& modelNames, const std::vector<int>& canonIndices) {
        for (std::size_t i = 0; i < modelNames.size(); ++i)
        {
            if (i >= canonIndices.size() || canonIndices[i] < 0)
            {
                throw std::runtime_error(
                    "genotype-quality model requires feature '" + modelNames[i]
                    + "' that ExpansionHunter does not produce");
            }
        }
    };
    checkRegime(featureNamesQuick, canonicalFeatureIndicesQuick);
    checkRegime(featureNamesFull, canonicalFeatureIndicesFull);
}

namespace
{

// Resolves the position of a required class label within the direction head's
// explicit `classes` array. Throws if it is absent (which also rejects duplicate
// labels, since a duplicate displaces one of the three required names).
int classPosition(const std::vector<std::string>& classes, const std::string& name)
{
    const auto it = std::find(classes.begin(), classes.end(), name);
    if (it == classes.end())
    {
        throw std::runtime_error("genotype-quality model: direction classes missing '" + name + "'");
    }
    return static_cast<int>(it - classes.begin());
}

struct PendingNode
{
    bool isLeaf = false;
    bool hasValue = false;
    bool hasFeature = false;
    bool hasThreshold = false;
    bool hasMissingLeft = false;
    bool hasLeft = false;
    bool hasRight = false;

    double value = 0.0;
    double threshold = 0.0;
    int feature = -1;
    bool missingLeft = false;
    int left = -1;
    int right = -1;
};

void appendPendingTreeToForest(const std::vector<PendingNode>& rawNodes, CompactForest& forest)
{
    if (rawNodes.empty())
    {
        throw std::runtime_error("genotype-quality model: tree with no nodes");
    }
    if (rawNodes.size() > std::numeric_limits<uint16_t>::max())
    {
        throw std::runtime_error("genotype-quality model: tree exceeds 65535 nodes");
    }
    if (forest.nodes.size() + rawNodes.size() > std::numeric_limits<uint32_t>::max())
    {
        throw std::runtime_error("genotype-quality model: forest exceeds 2^32 nodes");
    }

    const int count = static_cast<int>(rawNodes.size());
    forest.treeOffsets.push_back(static_cast<uint32_t>(forest.nodes.size()));
    for (int i = 0; i < count; ++i)
    {
        const PendingNode& pn = rawNodes[i];
        CompactTreeNode cn;
        if (pn.isLeaf)
        {
            if (!pn.hasValue)
            {
                throw std::runtime_error("genotype-quality model: leaf node missing 'value'");
            }
            cn.valueOrThreshold = pn.value;
            cn.flags = CompactTreeNode::kLeafFlag;
        }
        else
        {
            if (!pn.hasFeature || !pn.hasThreshold || !pn.hasMissingLeft || !pn.hasLeft || !pn.hasRight)
            {
                throw std::runtime_error("genotype-quality model: internal node missing required field");
            }
            // A child must come after its parent, which rules out cycles (evalTree would loop forever on one)
            if (pn.left <= i || pn.left >= count || pn.right <= i || pn.right >= count)
            {
                throw std::runtime_error("genotype-quality model: tree child index out of range");
            }
            if (pn.feature < 0 || pn.feature > 255)
            {
                throw std::runtime_error(
                    "genotype-quality model: tree feature index " + std::to_string(pn.feature) + " out of range");
            }
            cn.valueOrThreshold = pn.threshold;
            cn.left = static_cast<uint16_t>(pn.left);
            cn.right = static_cast<uint16_t>(pn.right);
            cn.feature = static_cast<uint8_t>(pn.feature);
            cn.flags = pn.missingLeft ? CompactTreeNode::kMissingLeftFlag : 0u;
        }
        forest.nodes.push_back(cn);
    }
}

void validateForestFeatureIndices(const CompactForest& forest, std::size_t featureCount)
{
    for (const CompactTreeNode& node : forest.nodes)
    {
        if (!node.isLeaf() && static_cast<std::size_t>(node.feature) >= featureCount)
        {
            throw std::runtime_error(
                "genotype-quality model: tree feature index " + std::to_string(node.feature)
                + " out of range for a " + std::to_string(featureCount) + "-feature genotypingRegime");
        }
    }
}

void validateGenotypingRegimeFeatureIndices(const GenotypingRegimeModel& genotypingRegime, std::size_t featureCount)
{
    const std::size_t qFeatureCount = genotypingRegime.qMedian.usesDirectionRawProba ? featureCount + 3 : featureCount;
    validateForestFeatureIndices(genotypingRegime.qMedian.forest, qFeatureCount);
    validateForestFeatureIndices(genotypingRegime.direction.forest, featureCount);
}

std::vector<int> buildCanonicalFeatureMap(
    const std::vector<std::string>& modelNames, GenotypingRegime sampleRegime)
{
    const std::vector<std::string>& canonNames = featureNamesForGenotypingRegime(sampleRegime);
    std::unordered_map<std::string, int> canonIndexByName;
    canonIndexByName.reserve(canonNames.size() + 1);
    for (std::size_t i = 0; i < canonNames.size(); ++i)
    {
        canonIndexByName.emplace(canonNames[i], static_cast<int>(i));
    }
    // Legacy v2 models list "hq_unamb_total" in quick, where it is identically equal to "spanning_total".
    if (sampleRegime == GenotypingRegime::Quick)
    {
        const auto spanIt = canonIndexByName.find("spanning_total");
        if (spanIt != canonIndexByName.end())
        {
            canonIndexByName.emplace("hq_unamb_total", spanIt->second);
        }
    }
    std::vector<int> indices;
    indices.reserve(modelNames.size());
    for (const std::string& name : modelNames)
    {
        const auto it = canonIndexByName.find(name);
        indices.push_back(it == canonIndexByName.end() ? -1 : it->second);
    }
    return indices;
}

void shrinkRegime(GenotypingRegimeModel& r)
{
    r.qMedian.forest.nodes.shrink_to_fit();
    r.qMedian.forest.treeOffsets.shrink_to_fit();
    r.direction.forest.nodes.shrink_to_fit();
    r.direction.forest.treeOffsets.shrink_to_fit();
}

void finalizeModel(GenotypeQualityModel& model)
{
    if (model.formatVersion != 2 && model.formatVersion != 3)
    {
        throw std::runtime_error(
            "genotype-quality model: unsupported format_version " + std::to_string(model.formatVersion));
    }
    validateGenotypingRegimeFeatureIndices(model.quick, model.featureNamesQuick.size());
    validateGenotypingRegimeFeatureIndices(model.fullSpanning, model.featureNamesFull.size());
    validateGenotypingRegimeFeatureIndices(model.fullNonspanning, model.featureNamesFull.size());
    shrinkRegime(model.quick);
    shrinkRegime(model.fullSpanning);
    shrinkRegime(model.fullNonspanning);
    model.canonicalFeatureIndicesQuick = buildCanonicalFeatureMap(model.featureNamesQuick, GenotypingRegime::Quick);
    model.canonicalFeatureIndicesFull = buildCanonicalFeatureMap(model.featureNamesFull, GenotypingRegime::FullSpanning);
}

// Streaming SAX parser for format_version 2 and 3 model JSON. Builds CompactForest arrays directly
// without materializing a JSON DOM or uncompressed file string.
class ModelSaxParser : public nlohmann::json_sax<nlohmann::json>
{
public:
    explicit ModelSaxParser(GenotypeQualityModel& out) : model_(out) {}

    bool null() override
    {
        if (state() == State::Skip)
        {
            return true;
        }
        if (state() == State::DirHeadObj && key_ == "logit_calibration")
        {
            return true;
        }
        return fail("unexpected null value");
    }

    bool boolean(bool val) override
    {
        if (state() == State::Skip)
        {
            return true;
        }
        if (state() == State::QHeadObj && key_ == "uses_direction_raw_proba")
        {
            currentRegime_->qMedian.usesDirectionRawProba = val;
            return true;
        }
        if (state() == State::CompactNodeArr)
        {
            if (compactNodeFieldIdx_ == 2)
            {
                pendingNode_.missingLeft = val;
                pendingNode_.hasMissingLeft = true;
                ++compactNodeFieldIdx_;
                return true;
            }
            return fail("unexpected boolean in compact tree node");
        }
        if (state() == State::NodeObj)
        {
            if (key_ == "leaf")
            {
                pendingNode_.isLeaf = val;
                return true;
            }
            if (key_ == "missing_left")
            {
                pendingNode_.missingLeft = val;
                pendingNode_.hasMissingLeft = true;
                return true;
            }
            return true;
        }
        if (state() == State::CalibObj && key_ == "increasing")
        {
            if (!val)
            {
                return fail("isotonic calibrator with increasing=false is not supported");
            }
            return true;
        }
        return fail("unexpected boolean for key '" + key_ + "'");
    }

    bool number_integer(number_integer_t val) override
    {
        return handleNumber(static_cast<double>(val), true, val);
    }

    bool number_unsigned(number_unsigned_t val) override
    {
        const bool fitsInt = val <= static_cast<number_unsigned_t>(std::numeric_limits<number_integer_t>::max());
        return handleNumber(static_cast<double>(val), fitsInt, static_cast<number_integer_t>(val));
    }

    bool number_float(number_float_t val, const string_t&) override
    {
        return handleNumber(val, false, 0);
    }

    bool string(string_t& val) override
    {
        if (state() == State::Skip)
        {
            return true;
        }
        switch (state())
        {
        case State::FeatureNamesQuickArr:
            model_.featureNamesQuick.push_back(std::move(val));
            return true;
        case State::FeatureNamesFullArr:
            model_.featureNamesFull.push_back(std::move(val));
            return true;
        case State::DirClassesArr:
            dirClasses_.push_back(std::move(val));
            return true;
        default:
            return fail("unexpected string");
        }
    }

    bool binary(binary_t&) override { return fail("unexpected binary token"); }

    bool start_object(std::size_t) override
    {
        if (state() == State::Skip)
        {
            ++skipDepth_;
            return true;
        }
        switch (state())
        {
        case State::Root:
            stack_.push_back(State::TopObj);
            return true;
        case State::TopObj:
            if (key_ == "feature_names")
            {
                stack_.push_back(State::FeatureNamesObj);
                return true;
            }
            if (key_ == "genotyping_regimes")
            {
                stack_.push_back(State::RegimesObj);
                return true;
            }
            return pushSkipObject();
        case State::RegimesObj:
            if (key_ == "quick")
            {
                currentRegime_ = &model_.quick;
                hasQuick_ = true;
            }
            else if (key_ == "full_spanning")
            {
                currentRegime_ = &model_.fullSpanning;
                hasFullSpanning_ = true;
            }
            else if (key_ == "full_nonspanning")
            {
                currentRegime_ = &model_.fullNonspanning;
                hasFullNonspanning_ = true;
            }
            else
            {
                return pushSkipObject();
            }
            regimeHasQ_ = false;
            regimeHasDir_ = false;
            stack_.push_back(State::RegimeObj);
            return true;
        case State::RegimeObj:
            if (key_ == "q_median")
            {
                regimeHasQ_ = true;
                headHasBaseline_ = false;
                headHasTrees_ = false;
                currentForest_ = &currentRegime_->qMedian.forest;
                stack_.push_back(State::QHeadObj);
                return true;
            }
            if (key_ == "direction")
            {
                regimeHasDir_ = true;
                headHasBaseline_ = false;
                headHasTrees_ = false;
                dirHasClasses_ = false;
                dirHasCalibs_ = false;
                dirHasLogitCalib_ = false;
                dirClasses_.clear();
                dirBaseline_.clear();
                dirCalibIdx_ = 0;
                currentForest_ = &currentRegime_->direction.forest;
                stack_.push_back(State::DirHeadObj);
                return true;
            }
            return pushSkipObject();
        case State::DirHeadObj:
            if (key_ == "logit_calibration")
            {
                dirHasLogitCalib_ = true;
                logitWRow_ = 0;
                logitBIdx_ = 0;
                stack_.push_back(State::LogitCalibObj);
                return true;
            }
            return pushSkipObject();
        case State::QTreesArr:
        case State::DirTripleArr:
            pendingTree_.clear();
            treeHasNodes_ = false;
            stack_.push_back(State::TreeObj);
            return true;
        case State::NodesArr:
            pendingNode_ = PendingNode{};
            stack_.push_back(State::NodeObj);
            return true;
        case State::DirCalibsArr:
            if (dirCalibIdx_ >= 3)
            {
                return fail("direction must have 3 calibrators");
            }
            calibHasX_ = false;
            calibHasY_ = false;
            stack_.push_back(State::CalibObj);
            return true;
        default:
            return pushSkipObject();
        }
    }

    bool key(string_t& val) override
    {
        if (state() == State::Skip)
        {
            return true;
        }
        key_ = std::move(val);
        return true;
    }

    bool end_object() override
    {
        if (state() == State::Skip)
        {
            if (--skipDepth_ == 0)
            {
                stack_.pop_back();
            }
            return true;
        }
        const State s = state();
        stack_.pop_back();
        switch (s)
        {
        case State::NodeObj:
            pendingTree_.push_back(pendingNode_);
            return true;
        case State::TreeObj:
            if (!treeHasNodes_)
            {
                return fail("tree missing 'nodes'");
            }
            return finishTree();
        case State::CalibObj:
        {
            if (!calibHasX_ || !calibHasY_)
            {
                return fail("isotonic calibrator missing x or y");
            }
            const Isotonic& iso = currentRegime_->direction.calibrators[dirCalibIdx_];
            if (iso.x.size() != iso.y.size())
            {
                return fail("isotonic x/y length mismatch");
            }
            if (!std::is_sorted(iso.x.begin(), iso.x.end()))
            {
                return fail("isotonic calibrator x knots must be sorted ascending");
            }
            ++dirCalibIdx_;
            return true;
        }
        case State::LogitCalibObj:
            if (logitWRow_ != 3 || logitBIdx_ != 3)
            {
                return fail("logit_calibration must have 3x3 W and 3-element b");
            }
            currentRegime_->direction.logitCalibrator.enabled = true;
            return true;
        case State::QHeadObj:
            if (!headHasBaseline_ || !headHasTrees_)
            {
                return fail("q_median missing baseline or trees");
            }
            return true;
        case State::DirHeadObj:
        {
            if (!headHasBaseline_ || !dirHasClasses_ || !headHasTrees_ || (!dirHasCalibs_ && !dirHasLogitCalib_))
            {
                return fail("direction head missing required field");
            }
            if (dirBaseline_.size() != 3)
            {
                return fail("direction baseline must have 3 entries");
            }
            for (int c = 0; c < 3; ++c)
            {
                currentRegime_->direction.baseline[c] = dirBaseline_[c];
            }
            if (dirClasses_.size() != 3)
            {
                return fail("direction classes must have 3 entries");
            }
            try
            {
                currentRegime_->direction.posOk = classPosition(dirClasses_, "OK");
                currentRegime_->direction.posTooLong = classPosition(dirClasses_, "TOO_LONG");
                currentRegime_->direction.posTooShort = classPosition(dirClasses_, "TOO_SHORT");
            }
            catch (const std::exception& e)
            {
                errorMessage_ = e.what();
                return false;
            }
            if (!dirHasLogitCalib_ && dirCalibIdx_ != 3)
            {
                return fail("direction must have 3 calibrators");
            }
            return true;
        }
        case State::RegimeObj:
            if (!regimeHasQ_ || !regimeHasDir_)
            {
                return fail("genotyping regime missing q_median or direction");
            }
            return true;
        case State::FeatureNamesObj:
            if (!hasFeatQuick_ || !hasFeatFull_)
            {
                return fail("feature_names missing quick or full");
            }
            return true;
        case State::RegimesObj:
            if (!hasQuick_ || !hasFullSpanning_ || !hasFullNonspanning_)
            {
                return fail("genotyping_regimes missing one of quick, full_spanning, full_nonspanning");
            }
            return true;
        case State::TopObj:
            if (!hasFormatVersion_ || !hasFeatQuick_ || !hasFeatFull_
                || !hasQuick_ || !hasFullSpanning_ || !hasFullNonspanning_)
            {
                return fail("model JSON missing required top-level field");
            }
            return true;
        default:
            return true;
        }
    }

    bool start_array(std::size_t) override
    {
        if (state() == State::Skip)
        {
            ++skipDepth_;
            return true;
        }
        switch (state())
        {
        case State::FeatureNamesObj:
            if (key_ == "quick")
            {
                hasFeatQuick_ = true;
                stack_.push_back(State::FeatureNamesQuickArr);
                return true;
            }
            if (key_ == "full")
            {
                hasFeatFull_ = true;
                stack_.push_back(State::FeatureNamesFullArr);
                return true;
            }
            return pushSkipArray();
        case State::QHeadObj:
            if (key_ == "trees")
            {
                headHasTrees_ = true;
                stack_.push_back(State::QTreesArr);
                return true;
            }
            return pushSkipArray();
        case State::QTreesArr:
        case State::DirTripleArr:
            pendingTree_.clear();
            stack_.push_back(State::CompactTreeArr);
            return true;
        case State::CompactTreeArr:
            pendingNode_ = PendingNode{};
            compactNodeFieldIdx_ = 0;
            stack_.push_back(State::CompactNodeArr);
            return true;
        case State::TreeObj:
            if (key_ == "nodes")
            {
                treeHasNodes_ = true;
                stack_.push_back(State::NodesArr);
                return true;
            }
            return pushSkipArray();
        case State::DirHeadObj:
            if (key_ == "classes")
            {
                dirHasClasses_ = true;
                stack_.push_back(State::DirClassesArr);
                return true;
            }
            if (key_ == "baseline")
            {
                headHasBaseline_ = true;
                stack_.push_back(State::DirBaselineArr);
                return true;
            }
            if (key_ == "trees")
            {
                headHasTrees_ = true;
                stack_.push_back(State::DirTreesArr);
                return true;
            }
            if (key_ == "calibrators")
            {
                dirHasCalibs_ = true;
                stack_.push_back(State::DirCalibsArr);
                return true;
            }
            return pushSkipArray();
        case State::LogitCalibObj:
            if (key_ == "W")
            {
                logitWRow_ = 0;
                stack_.push_back(State::LogitWArr);
                return true;
            }
            if (key_ == "b")
            {
                logitBIdx_ = 0;
                stack_.push_back(State::LogitBArr);
                return true;
            }
            return pushSkipArray();
        case State::LogitWArr:
            if (logitWRow_ >= 3)
            {
                return fail("logit_calibration.W must have 3 rows");
            }
            logitWCol_ = 0;
            stack_.push_back(State::LogitWRowArr);
            return true;
        case State::DirTreesArr:
            tripleTreeCount_ = 0;
            stack_.push_back(State::DirTripleArr);
            return true;
        case State::CalibObj:
            if (key_ == "x")
            {
                calibHasX_ = true;
                stack_.push_back(State::CalibXArr);
                return true;
            }
            if (key_ == "y")
            {
                calibHasY_ = true;
                stack_.push_back(State::CalibYArr);
                return true;
            }
            return pushSkipArray();
        default:
            return pushSkipArray();
        }
    }

    bool end_array() override
    {
        if (state() == State::Skip)
        {
            if (--skipDepth_ == 0)
            {
                stack_.pop_back();
            }
            return true;
        }
        const State s = state();
        stack_.pop_back();
        if (s == State::CompactNodeArr)
        {
            if (compactNodeFieldIdx_ == 1)
            {
                pendingNode_.isLeaf = true;
            }
            else if (compactNodeFieldIdx_ == 5)
            {
                if (!pendingNode_.hasFeature)
                {
                    return fail("compact internal node feature must be an integer");
                }
                pendingNode_.isLeaf = false;
            }
            else
            {
                return fail("compact tree node must have 1 or 5 elements");
            }
            pendingTree_.push_back(pendingNode_);
            return true;
        }
        if (s == State::CompactTreeArr)
        {
            return finishTree();
        }
        if (s == State::LogitWRowArr)
        {
            if (logitWCol_ != 3)
            {
                return fail("logit_calibration.W row must have 3 entries");
            }
            ++logitWRow_;
            return true;
        }
        if (s == State::DirTripleArr && tripleTreeCount_ != 3)
        {
            return fail("direction tree group must have 3 trees");
        }
        return true;
    }

    bool parse_error(std::size_t, const std::string&, const nlohmann::detail::exception& ex) override
    {
        errorMessage_ = ex.what();
        return false;
    }

    const std::string& errorMessage() const { return errorMessage_; }

private:
    enum class State
    {
        Root,
        TopObj,
        FeatureNamesObj,
        FeatureNamesQuickArr,
        FeatureNamesFullArr,
        RegimesObj,
        RegimeObj,
        QHeadObj,
        QTreesArr,
        TreeObj,
        NodesArr,
        NodeObj,
        CompactTreeArr,
        CompactNodeArr,
        DirHeadObj,
        DirClassesArr,
        DirBaselineArr,
        DirTreesArr,
        DirTripleArr,
        DirCalibsArr,
        CalibObj,
        CalibXArr,
        CalibYArr,
        LogitCalibObj,
        LogitWArr,
        LogitWRowArr,
        LogitBArr,
        Skip,
    };

    State state() const { return stack_.empty() ? State::Root : stack_.back(); }

    bool fail(const std::string& msg)
    {
        errorMessage_ = "genotype-quality model: " + msg;
        return false;
    }

    // Appends the completed pendingTree_ (in either the legacy or compact encoding) to the current forest,
    // counting it toward the enclosing direction-head tree triple.
    bool finishTree()
    {
        try
        {
            appendPendingTreeToForest(pendingTree_, *currentForest_);
        }
        catch (const std::exception& e)
        {
            errorMessage_ = e.what();
            return false;
        }
        if (state() == State::DirTripleArr)
        {
            ++tripleTreeCount_;
        }
        return true;
    }

    bool pushSkipObject()
    {
        stack_.push_back(State::Skip);
        skipDepth_ = 1;
        return true;
    }

    bool pushSkipArray()
    {
        stack_.push_back(State::Skip);
        skipDepth_ = 1;
        return true;
    }

    bool handleNumber(double dval, bool isInt, number_integer_t ival)
    {
        if (state() == State::Skip)
        {
            return true;
        }
        switch (state())
        {
        case State::TopObj:
            if (key_ == "format_version")
            {
                if (!isInt)
                {
                    return fail("format_version must be an integer");
                }
                model_.formatVersion = static_cast<int>(ival);
                hasFormatVersion_ = true;
                return true;
            }
            return true;
        case State::QHeadObj:
            if (key_ == "baseline")
            {
                currentRegime_->qMedian.baseline = dval;
                headHasBaseline_ = true;
                return true;
            }
            return true;
        case State::DirBaselineArr:
            dirBaseline_.push_back(dval);
            return true;
        case State::CalibXArr:
            currentRegime_->direction.calibrators[dirCalibIdx_].x.push_back(dval);
            return true;
        case State::CalibYArr:
            currentRegime_->direction.calibrators[dirCalibIdx_].y.push_back(dval);
            return true;
        case State::LogitWRowArr:
            if (logitWCol_ >= 3)
            {
                return fail("logit_calibration.W row must have 3 entries");
            }
            currentRegime_->direction.logitCalibrator.W[logitWRow_][logitWCol_++] = dval;
            return true;
        case State::LogitBArr:
            if (logitBIdx_ >= 3)
            {
                return fail("logit_calibration.b must have 3 entries");
            }
            currentRegime_->direction.logitCalibrator.b[logitBIdx_++] = dval;
            return true;
        case State::CompactNodeArr:
            switch (compactNodeFieldIdx_)
            {
            case 0:
                pendingNode_.value = dval;
                pendingNode_.hasValue = true;
                if (isInt)
                {
                    pendingNode_.feature = static_cast<int>(ival);
                    pendingNode_.hasFeature = true;
                }
                break;
            case 1:
                pendingNode_.threshold = dval;
                pendingNode_.hasThreshold = true;
                break;
            case 2:
                if (!isInt)
                {
                    return fail("compact node missing_left must be 0, 1, or bool");
                }
                pendingNode_.missingLeft = (ival != 0);
                pendingNode_.hasMissingLeft = true;
                break;
            case 3:
                if (!isInt)
                {
                    return fail("compact node left must be an integer");
                }
                pendingNode_.left = static_cast<int>(ival);
                pendingNode_.hasLeft = true;
                break;
            case 4:
                if (!isInt)
                {
                    return fail("compact node right must be an integer");
                }
                pendingNode_.right = static_cast<int>(ival);
                pendingNode_.hasRight = true;
                break;
            default:
                return fail("compact tree node has too many elements");
            }
            ++compactNodeFieldIdx_;
            return true;
        case State::NodeObj:
            if (key_ == "value")
            {
                pendingNode_.value = dval;
                pendingNode_.hasValue = true;
                return true;
            }
            if (key_ == "threshold")
            {
                pendingNode_.threshold = dval;
                pendingNode_.hasThreshold = true;
                return true;
            }
            if (key_ == "feature")
            {
                if (!isInt)
                {
                    return fail("node feature must be an integer");
                }
                pendingNode_.feature = static_cast<int>(ival);
                pendingNode_.hasFeature = true;
                return true;
            }
            if (key_ == "left")
            {
                if (!isInt)
                {
                    return fail("node left must be an integer");
                }
                pendingNode_.left = static_cast<int>(ival);
                pendingNode_.hasLeft = true;
                return true;
            }
            if (key_ == "right")
            {
                if (!isInt)
                {
                    return fail("node right must be an integer");
                }
                pendingNode_.right = static_cast<int>(ival);
                pendingNode_.hasRight = true;
                return true;
            }
            return true;
        default:
            return true;
        }
    }

    GenotypeQualityModel& model_;
    std::vector<State> stack_;
    std::string key_;
    std::string errorMessage_;
    int skipDepth_ = 0;

    bool hasFormatVersion_ = false;
    bool hasFeatQuick_ = false;
    bool hasFeatFull_ = false;
    bool hasQuick_ = false;
    bool hasFullSpanning_ = false;
    bool hasFullNonspanning_ = false;

    GenotypingRegimeModel* currentRegime_ = nullptr;
    CompactForest* currentForest_ = nullptr;
    bool regimeHasQ_ = false;
    bool regimeHasDir_ = false;
    bool headHasBaseline_ = false;
    bool headHasTrees_ = false;
    bool dirHasClasses_ = false;
    bool dirHasCalibs_ = false;
    bool dirHasLogitCalib_ = false;
    std::vector<std::string> dirClasses_;
    std::vector<double> dirBaseline_;
    std::size_t dirCalibIdx_ = 0;
    int tripleTreeCount_ = 0;
    bool calibHasX_ = false;
    bool calibHasY_ = false;
    std::size_t logitWRow_ = 0;
    std::size_t logitWCol_ = 0;
    std::size_t logitBIdx_ = 0;

    std::vector<PendingNode> pendingTree_;
    bool treeHasNodes_ = false;
    PendingNode pendingNode_;
    int compactNodeFieldIdx_ = 0;
};

// Streaming std::streambuf backed by gzFile (handles plain and gzip files in 64 KB chunks).
class GzFileStreamBuf : public std::streambuf
{
public:
    explicit GzFileStreamBuf(const std::string& path)
    {
        file_ = gzopen(path.c_str(), "rb");
        if (file_ == nullptr)
        {
            throw std::runtime_error("genotype-quality model: cannot open " + path);
        }
        gzbuffer(file_, sizeof(buffer_));
        setg(buffer_, buffer_, buffer_);
    }

    ~GzFileStreamBuf() override
    {
        if (file_ != nullptr)
        {
            gzclose(file_);
        }
    }

    bool hasReadError() const { return readError_; }

protected:
    int_type underflow() override
    {
        if (gptr() < egptr())
        {
            return traits_type::to_int_type(*gptr());
        }
        const int n = gzread(file_, buffer_, sizeof(buffer_));
        if (n < 0)
        {
            readError_ = true;
            return traits_type::eof();
        }
        if (n == 0)
        {
            return traits_type::eof();
        }
        setg(buffer_, buffer_, buffer_ + n);
        return traits_type::to_int_type(*gptr());
    }

private:
    gzFile file_ = nullptr;
    bool readError_ = false;
    char buffer_[1 << 16];
};

GenotypeQualityModel parseModelFromStream(std::istream& in, const std::string& sourceDesc)
{
    GenotypeQualityModel model;
    ModelSaxParser handler(model);
    const bool ok = nlohmann::json::sax_parse(in, &handler);
    if (!ok)
    {
        const std::string& msg = handler.errorMessage();
        if (msg.rfind("genotype-quality model:", 0) == 0)
        {
            throw std::runtime_error(msg);
        }
        throw std::runtime_error("genotype-quality model: JSON parse error in " + sourceDesc + ": " + msg);
    }
    finalizeModel(model);
    return model;
}

} // namespace

GenotypeQualityModel GenotypeQualityModel::fromJson(const nlohmann::json& j)
{
    std::istringstream in(j.dump());
    return parseModelFromStream(in, "JSON value");
}

GenotypeQualityModel loadGenotypeQualityModel(const std::string& path)
{
    GzFileStreamBuf buf(path);
    std::istream in(&buf);
    GenotypeQualityModel model = parseModelFromStream(in, path);
    if (buf.hasReadError())
    {
        throw std::runtime_error("genotype-quality model: error reading " + path);
    }
    model.version = modelVersionFromPath(path);
    return model;
}

// Defined in the generated GenotypeQualityModelData.cpp: the bytes of the gzipped model
// file named by GQ_MODEL_FILE in ehunter/CMakeLists.txt (length 0 only if that file is empty).
extern const unsigned char kEmbeddedModelGz[];
extern const std::size_t kEmbeddedModelGzLen;

std::shared_ptr<const GenotypeQualityModel> loadEmbeddedGenotypeQualityModel()
{
    if (kEmbeddedModelGzLen == 0)
    {
        return nullptr;
    }
    boost::iostreams::filtering_istream in;
    in.push(boost::iostreams::gzip_decompressor());
    in.push(boost::iostreams::array_source(reinterpret_cast<const char*>(kEmbeddedModelGz), kEmbeddedModelGzLen));
    GenotypeQualityModel model;
    try
    {
        model = parseModelFromStream(in, "embedded model");
    }
    catch (const boost::iostreams::gzip_error&)
    {
        throw std::runtime_error("genotype-quality model: corrupt embedded gzip blob");
    }
    model.version = GQ_MODEL_NAME;
    return std::make_shared<const GenotypeQualityModel>(std::move(model));
}

} // namespace gq
} // namespace ehunter
