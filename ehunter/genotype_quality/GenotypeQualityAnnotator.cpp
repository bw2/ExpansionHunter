//
// ExpansionHunter
//
// Implementation of the per-allele genotype-quality prediction glue.
//

#include "genotype_quality/GenotypeQualityAnnotator.hh"

#include <stdexcept>
#include <string>
#include <vector>

namespace ehunter
{
namespace gq
{

namespace
{

const GenotypingRegimeModel& genotypingRegimeModelFor(const GenotypeQualityModel& model, GenotypingRegime genotypingRegime)
{
    switch (genotypingRegime)
    {
    case GenotypingRegime::Quick:
        return model.quick;
    case GenotypingRegime::FullSpanning:
        return model.fullSpanning;
    case GenotypingRegime::FullNonspanning:
        return model.fullNonspanning;
    }
    return model.quick; // unreachable; silences -Werror
}

} // namespace

AllelePrediction predictAllele(
    const GenotypeQualityModel& model, bool quickGenotype, const LocusFeatureContext& ctx,
    int alleleRank, int eh, int ciStart, int ciEnd, const AlleleMetrics& aqm)
{
    const int spanningAtCalled = ctx.spanningReads.countOf(eh);
    const GenotypingRegime genotypingRegime = genotypingRegimeOf(quickGenotype, spanningAtCalled);

    // Assemble this allele's features in the C++ canonical order, then materialize the
    // model's feature vector using the feature-name index map precomputed at model load,
    // so the model and binary never rely on a shared positional layout. A model that asks
    // for a feature this build does not produce is rejected rather than mis-evaluated.
    const std::vector<double> canonValues = assembleFeatures(ctx, alleleRank, eh, ciStart, ciEnd, aqm, genotypingRegime);
    const bool isQuick = (genotypingRegime == GenotypingRegime::Quick);
    const std::vector<std::string>& modelNames = isQuick ? model.featureNamesQuick : model.featureNamesFull;
    const std::vector<int>& canonIndices
        = isQuick ? model.canonicalFeatureIndicesQuick : model.canonicalFeatureIndicesFull;

    std::vector<double> x;
    x.reserve(modelNames.size());
    for (std::size_t i = 0; i < modelNames.size(); ++i)
    {
        const int idx = (i < canonIndices.size()) ? canonIndices[i] : -1;
        if (idx < 0 || static_cast<std::size_t>(idx) >= canonValues.size())
        {
            throw std::runtime_error(
                "genotype-quality model requires feature '" + modelNames[i]
                + "' that ExpansionHunter does not produce");
        }
        x.push_back(canonValues[static_cast<std::size_t>(idx)]);
    }

    return model.predict(genotypingRegimeModelFor(model, genotypingRegime), x, /*skipQMedianIfConfident=*/true);
}

} // namespace gq
} // namespace ehunter
