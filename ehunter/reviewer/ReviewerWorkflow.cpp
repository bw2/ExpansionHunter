//
// ExpansionHunter
// Copyright 2016-2021 Illumina, Inc.
// All rights reserved.
//
// Author: Egor Dolzhenko <edolzhenko@illumina.com>
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// Adapted from REViewer (Copyright 2020 Illumina, Inc., GPL-3.0 license)
//

#include "reviewer/ReviewerWorkflow.hh"

#include <algorithm>
#include <cstdlib>
#include <optional>
#include <set>
#include <stdexcept>

#include "spdlog/spdlog.h"

#include "reviewer/Aligns.hh"
#include "reviewer/ConsensusSequence.hh"
#include "reviewer/FragLenFilter.hh"
#include "reviewer/GenerateSvg.hh"
#include "reviewer/GenotypePaths.hh"
#include "reviewer/LanePlot.hh"
#include "reviewer/Origin.hh"
#include "reviewer/Phasing.hh"
#include "reviewer/Projection.hh"

namespace ehunter
{
namespace reviewer
{

/// Evaluate a single plot condition against the genotype.
/// Iterates locusSpec.variantSpecs() (a deterministic std::vector) rather than the unordered
/// findings map, so the "first repeat variant" chosen for the condition is reproducible across
/// builds, optimization levels, and ASLR.
static bool evaluateCondition(
    const PlotReadVisualization& cond, const LocusSpecification& locusSpec, const LocusFindings& findings)
{
    int shortAllele = 0;
    int longAllele = 0;

    bool foundRepeatGenotype = false;
    for (const auto& variantSpec : locusSpec.variantSpecs())
    {
        if (variantSpec.classification().type != VariantType::kRepeat)
        {
            continue;
        }
        auto it = findings.findingsForEachVariant.find(variantSpec.id());
        if (it == findings.findingsForEachVariant.end())
        {
            continue;
        }
        const RepeatFindings* repeatFindings = dynamic_cast<const RepeatFindings*>(it->second.get());
        if (repeatFindings && repeatFindings->optionalGenotype())
        {
            shortAllele = repeatFindings->optionalGenotype()->shortAlleleSizeInUnits();
            longAllele = repeatFindings->optionalGenotype()->longAlleleSizeInUnits();
            foundRepeatGenotype = true;
            break;
        }
    }

    // Fallback: if the locus spec carries no matching repeat variant spec, evaluate the repeat
    // genotype directly from the findings. The smallest variant id is chosen so the selection stays
    // deterministic despite findingsForEachVariant being an unordered map.
    if (!foundRepeatGenotype)
    {
        const std::string* selectedId = nullptr;
        for (const auto& variantIdAndFindings : findings.findingsForEachVariant)
        {
            const RepeatFindings* repeatFindings
                = dynamic_cast<const RepeatFindings*>(variantIdAndFindings.second.get());
            if (repeatFindings && repeatFindings->optionalGenotype()
                && (!selectedId || variantIdAndFindings.first < *selectedId))
            {
                selectedId = &variantIdAndFindings.first;
                shortAllele = repeatFindings->optionalGenotype()->shortAlleleSizeInUnits();
                longAllele = repeatFindings->optionalGenotype()->longAlleleSizeInUnits();
            }
        }
    }

    int alleleValue = (cond.appliedTo == PlotThresholdAppliedTo::kShortAllele) ? shortAllele : longAllele;

    switch (cond.op)
    {
    case PlotThresholdComparisonOp::kLessThan:
        return alleleValue < cond.threshold;
    case PlotThresholdComparisonOp::kLessThanOrEqual:
        return alleleValue <= cond.threshold;
    case PlotThresholdComparisonOp::kEqual:
        return alleleValue == cond.threshold;
    case PlotThresholdComparisonOp::kNotEqual:
        return alleleValue != cond.threshold;
    case PlotThresholdComparisonOp::kGreaterThanOrEqual:
        return alleleValue >= cond.threshold;
    case PlotThresholdComparisonOp::kGreaterThan:
        return alleleValue > cond.threshold;
    }
    return false;
}

/// Check if any plot condition is met
static bool anyConditionMet(
    const std::vector<PlotReadVisualization>& conditions, const LocusSpecification& locusSpec,
    const LocusFindings& findings)
{
    for (const auto& cond : conditions)
    {
        if (evaluateCondition(cond, locusSpec, findings))
        {
            return true;
        }
    }
    return false;
}

bool shouldPlotReadVisualization(
    const LocusSpecification& locusSpec,
    const LocusFindings& findings)
{
    switch (locusSpec.plotPolicy())
    {
    case PlotPolicy::kNone:
        return false;
    case PlotPolicy::kAll:
        return true;
    case PlotPolicy::kConditional:
        if (locusSpec.hasPlotConditions())
        {
            return anyConditionMet(locusSpec.plotConditions(), locusSpec, findings);
        }
        return false;
    }
    return false;
}

/// Convert ExpansionHunter AlignmentBuffer to FragById format using ehunter::Read
static FragById convertToFragById(const locus::AlignmentBuffer& buffer)
{
    FragById fragById;
    for (const auto& [fragId, alignedFrag] : buffer.getBuffer())
    {
        // Create ReadId for the read (mate 1)
        ReadId readId(fragId, MateNumber::kFirstMate);
        // isReversed is the opposite of isForwardStrand
        bool readIsReversed = !alignedFrag.readIsForwardStrand;
        ehunter::Read ehRead(readId, alignedFrag.readBases, readIsReversed);
        ReadWithAlign read(std::move(ehRead), alignedFrag.readAlignment);

        // Create ReadId for the mate (mate 2)
        ReadId mateId(fragId, MateNumber::kSecondMate);
        bool mateIsReversed = !alignedFrag.mateIsForwardStrand;
        ehunter::Read ehMate(mateId, alignedFrag.mateBases, mateIsReversed);
        ReadWithAlign mate(std::move(ehMate), alignedFrag.mateAlignment);

        fragById.emplace(fragId, Frag(std::move(read), std::move(mate), alignedFrag.isOfftargetIrrPair));
    }
    return fragById;
}

std::optional<ReviewerContext> runReviewerWorkflow(
    const LocusSpecification& locusSpec,
    const locus::AlignmentBuffer& alignmentBuffer,
    const LocusFindings& findings,
    int meanFragLen,
    bool buildConsensus)
{
    const std::string& locusId = locusSpec.locusId();

    spdlog::debug("REViewer workflow: Processing locus {}", locusId);

    // Consensus building with multiple repeat variants would produce a mixed consensus
    // that doesn't correspond to any single variant, so it is skipped for such loci.
    int repeatVariantCount = 0;
    for (const auto& variantSpec : locusSpec.variantSpecs())
    {
        if (variantSpec.classification().type == VariantType::kRepeat)
        {
            repeatVariantCount++;
        }
    }
    if (buildConsensus && repeatVariantCount > 1)
    {
        spdlog::warn("REViewer workflow: Locus {} has {} repeat variants; skipping consensus building, which only supports single repeat variant loci",
                     locusId, repeatVariantCount);
    }

    // For reproducibility - same seed as standalone REViewer. Use a local PRNG so we don't pollute
    // the process-global rand() state (which is reset once per locus and shared with any other code in
    // the process that calls rand()).
    std::mt19937 rng(14345);

    // Convert alignment buffer to REViewer format
    auto fragById = convertToFragById(alignmentBuffer);
    if (fragById.empty())
    {
        spdlog::warn("REViewer workflow: No fragments available for locus {}", locusId);
        return std::nullopt;
    }
    spdlog::debug("REViewer workflow: Converted {} fragments", fragById.size());

    // Use provided mean fragment length, or calculate from flanking reads
    int effectiveMeanFragLen = meanFragLen;
    if (effectiveMeanFragLen <= 0)
    {
        try
        {
            effectiveMeanFragLen = getMeanFragLen(fragById);
        }
        catch (const std::exception& e)
        {
            // Silently fall back to default fragment length
            effectiveMeanFragLen = 350;  // Default fallback
        }
    }
    spdlog::debug("REViewer workflow: Using mean fragment length {}", effectiveMeanFragLen);

    // Generate candidate diplotypes from genotype findings (not VCF)
    auto candidateDiplotypes = getCandidateDiplotypes(locusSpec, findings);
    if (candidateDiplotypes.empty())
    {
        spdlog::warn("REViewer workflow: No candidate diplotypes generated for {}", locusId);
        return std::nullopt;
    }
    spdlog::debug("REViewer workflow: Generated {} candidate diplotypes", candidateDiplotypes.size());

    // Haplotype paths have the genotyped repeat size (getCandidateDiplotypes), which at a locus that uses off-target
    // regions can be thousands of units. Projecting an off-target in-repeat read pair (scoring the diplotypes, then
    // resolveByFragLen) enumerates every placement of both mates, so such pairs are set aside here and placed by
    // placeInrepeatPairsByFragLen. They cannot tell candidate diplotypes apart: their mates lie on one repeat node,
    // whose alleles every candidate shares.
    FragById inrepeatFragById;
    for (auto fragIt = fragById.begin(); fragIt != fragById.end();)
    {
        if (fragIt->second.isOfftargetIrrPair)
        {
            inrepeatFragById.insert(fragById.extract(fragIt++));
        }
        else
        {
            ++fragIt;
        }
    }

    // Score diplotypes by alignment support. A lone candidate, as at every single-repeat locus, gets an unused
    // placeholder score instead, since scoring it would project every fragment onto it only to rank it against nothing.
    const ScoredDiplotypes scoredDiplotypes = candidateDiplotypes.size() == 1
        ? ScoredDiplotypes { { candidateDiplotypes.front(), 0 } }
        : scoreDiplotypes(fragById, candidateDiplotypes);
    const DiplotypeChoiceSupport diplotypeChoiceSupport = compareTopTwoDiplotypes(fragById, scoredDiplotypes);
    auto topDiplotype = scoredDiplotypes.front().first;
    spdlog::debug("REViewer workflow: Top diplotype has {} haplotype paths", topDiplotype.size());

    // Project reads onto best diplotype
    auto pairPathAlignById = project(topDiplotype, fragById);
    spdlog::debug("REViewer workflow: Projected {} read pairs", pairPathAlignById.size());

    // The fragments that score best on one path alone, before the fragment-length filter below picks a path for
    // the fragments that score equally well on several
    std::set<std::string> fragIdsPlacedOnOnePathByAlignmentScore;
    for (const auto& fragIdAndPairPathAlign : pairPathAlignById)
    {
        const auto& readAligns = fragIdAndPairPathAlign.second.readAligns;
        const bool fitsOnePath = !readAligns.empty()
            && std::all_of(readAligns.begin(), readAligns.end(), [&readAligns](const ReadPathAlign& readAlign) {
                   return readAlign.pathIndex == readAligns.front().pathIndex;
               });
        if (fitsOnePath)
        {
            fragIdsPlacedOnOnePathByAlignmentScore.insert(fragIdAndPairPathAlign.first);
        }
    }

    // Filter by fragment length
    auto fragPathAlignsById = resolveByFragLen(effectiveMeanFragLen, topDiplotype, pairPathAlignById);

    // Assign fragment origins (determines which alignment to use for each fragment)
    // This must happen before consensus building so consensus uses the same alignments as visualization
    auto fragAssignment = getBestFragAssignment(topDiplotype, fragPathAlignsById, rng);

    // Place the in-repeat read pairs set aside above with a generator of their own, after the other fragments, so that
    // they do not change which haplotype the other fragments are assigned to (and thus the allele quality metrics,
    // which skip them). Each pair is assigned its first placement, the one placeInrepeatPairsByFragLen chose. They stay
    // out of fragIdsPlacedOnOnePathByAlignmentScore, which only the flanking variant search reads, and they have no
    // flank bases. They are drawn only when the genotype counted them (RepeatFindings::offtargetIrrPairsWereCounted).
    const auto& variantSpecs = locusSpec.variantSpecs();
    const bool offtargetIrrPairsWereCounted
        = std::any_of(variantSpecs.begin(), variantSpecs.end(), [&findings](const VariantSpecification& variantSpec) {
              const auto findingsIt = findings.findingsForEachVariant.find(variantSpec.id());
              const auto* repeatFindings = findingsIt == findings.findingsForEachVariant.end()
                  ? nullptr
                  : dynamic_cast<const RepeatFindings*>(findingsIt->second.get());
              return repeatFindings && repeatFindings->offtargetIrrPairsWereCounted();
          });
    std::mt19937 inrepeatRng(14345);
    auto inrepeatFragPathAlignsById = offtargetIrrPairsWereCounted
        ? placeInrepeatPairsByFragLen(effectiveMeanFragLen, topDiplotype, inrepeatFragById, inrepeatRng)
        : FragPathAlignsById();
    for (const auto& fragIdAndPlacements : inrepeatFragPathAlignsById)
    {
        fragAssignment.fragIds.push_back(fragIdAndPlacements.first);
        fragAssignment.alignIndexByFrag.push_back(0);
    }
    fragPathAlignsById.merge(inrepeatFragPathAlignsById);
    fragById.merge(inrepeatFragById);
    spdlog::debug("REViewer workflow: Assigned {} fragments", fragAssignment.fragIds.size());

    // Build consensus sequences from anchor reads using the same alignment selection as visualization.
    // Skipped (leaving an empty ConsensusResult) when consensus output is disabled via
    // --dont-output-consensus-sequences, since SVG visualization does not depend on the consensus,
    // and at loci with more than one repeat variant (see above).
    ConsensusResult consensusResult;
    if (buildConsensus && repeatVariantCount <= 1)
    {
        consensusResult = buildConsensusFromAnchors(topDiplotype, fragById, fragPathAlignsById, fragAssignment);
        spdlog::debug("REViewer workflow: Built consensus from {} anchors ({} total fragments)",
                      consensusResult.totalAnchors, consensusResult.totalFragments);

        // Log per-allele consensus details
        for (size_t i = 0; i < consensusResult.alleleConsensuses.size(); ++i)
        {
            const auto& allele = consensusResult.alleleConsensuses[i];
            spdlog::debug("REViewer workflow: Allele {} consensus: {} bp repeat, {} known positions, {} anchor reads",
                          i, allele.repeatLength, allele.knownPositions(), allele.anchorReadCount);
        }
    }

    ReviewerContext reviewerContext(
        std::move(topDiplotype),
        std::move(fragById),
        std::move(fragPathAlignsById),
        std::move(fragAssignment),
        std::move(consensusResult));
    reviewerContext.diplotypeChoiceSupport = diplotypeChoiceSupport;
    reviewerContext.fragIdsPlacedOnOnePathByAlignmentScore = std::move(fragIdsPlacedOnOnePathByAlignmentScore);
    return reviewerContext;
}


}  // namespace reviewer
}  // namespace ehunter
