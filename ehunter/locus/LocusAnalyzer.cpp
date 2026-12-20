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
//

#include "locus/LocusAnalyzer.hh"

#include <algorithm>
#include <iterator>

#include "graphutils/SequenceOperations.hh"

#include "locus/AlleleQualityMetrics.hh"
#include "locus/LocusAligner.hh"
#include "locus/RFC1MotifAnalysis.hh"
#include "locus/RepeatAnalyzer.hh"
#include "locus/SmallVariantAnalyzer.hh"
#include "reviewer/CompressedReadViz.hh"
#include "reviewer/FlankingVariantsByAllele.hh"
#include "reviewer/GenerateSvg.hh"
#include "reviewer/LanePlot.hh"
#include "reviewer/Metrics.hh"
#include "reviewer/ReviewerWorkflow.hh"

#include "spdlog/spdlog.h"

using boost::optional;
using graphtools::GraphAlignment;
using graphtools::NodeId;
using std::string;
using std::vector;

namespace ehunter
{
namespace locus
{

static bool hasMoreThanOneRepeatVariant(const LocusSpecification& locusSpec)
{
    const auto& variantSpecs = locusSpec.variantSpecs();
    return std::count_if(variantSpecs.begin(), variantSpecs.end(), [](const VariantSpecification& variantSpec) {
        return variantSpec.classification().type == VariantType::kRepeat;
    }) > 1;
}

// The reviewer workflow's path-construction step (getCandidateDiplotypes) throws if any of the locus's variants is a
// SmallVariant
static bool hasSmallVariant(const LocusSpecification& locusSpec)
{
    const auto& variantSpecs = locusSpec.variantSpecs();
    return std::any_of(variantSpecs.begin(), variantSpecs.end(), [](const VariantSpecification& variantSpec) {
        return variantSpec.classification().type == VariantType::kSmallVariant;
    });
}

// The locus's repeat variant, or nullptr unless the locus has exactly one
static const VariantSpecification* findOnlyRepeatVariantSpec(const LocusSpecification& locusSpec)
{
    const VariantSpecification* repeatVariantSpec = nullptr;
    for (const auto& variantSpec : locusSpec.variantSpecs())
    {
        if (variantSpec.classification().type == VariantType::kRepeat)
        {
            if (repeatVariantSpec)
            {
                return nullptr;
            }
            repeatVariantSpec = &variantSpec;
        }
    }
    return repeatVariantSpec;
}

// The findings of a repeat variant, or nullptr if it has none
static RepeatFindings* findRepeatFindings(const VariantSpecification& repeatVariantSpec, LocusFindings& locusFindings)
{
    const auto findingsIt = locusFindings.findingsForEachVariant.find(repeatVariantSpec.id());
    return findingsIt == locusFindings.findingsForEachVariant.end()
        ? nullptr
        : dynamic_cast<RepeatFindings*>(findingsIt->second.get());
}

// The findings of the locus's repeat variant, or nullptr unless the locus has exactly one repeat variant
static RepeatFindings* findOnlyRepeatFindings(const LocusSpecification& locusSpec, LocusFindings& locusFindings)
{
    const VariantSpecification* repeatVariantSpec = findOnlyRepeatVariantSpec(locusSpec);
    return repeatVariantSpec ? findRepeatFindings(*repeatVariantSpec, locusFindings) : nullptr;
}

// An in-repeat read pair with no position at the locus, as an off-target in-repeat read pair for REViewer: both mates
// are laid on the repeat node alone, and REViewer places them inside the repeat. Read 1 goes in the read slot, as in
// LocusAligner::align.
static AlignedFragment
layInrepeatPairOnRepeatNode(const graphtools::Graph& graph, NodeId repeatNode, const Read& read, const Read& mate)
{
    const bool isMateRead1 = mate.isFirstMate() && !read.isFirstMate();
    const Read& read1 = isMateRead1 ? mate : read;
    const Read& read2 = isMateRead1 ? read : mate;
    RepeatNodeAlignment align1 = alignToRepeatNode(graph, repeatNode, read1.sequence());
    RepeatNodeAlignment align2 = alignToRepeatNode(graph, repeatNode, read2.sequence());
    return { read1.fragmentId(),
             align1.isReverseComplemented ? graphtools::reverseComplement(read1.sequence()) : read1.sequence(),
             std::move(align1.align), read1.isReversed() == align1.isReverseComplemented,
             align2.isReverseComplemented ? graphtools::reverseComplement(read2.sequence()) : read2.sequence(),
             std::move(align2.align), read2.isReversed() == align2.isReverseComplemented, true };
}

LocusAnalyzer::LocusAnalyzer(LocusSpecification locusSpec, const HeuristicParameters& params, BamletWriterPtr writer,
                             bool enableAlleleQualityMetrics, bool enableConsensusSequences,
                             bool enableFlankingVariants, bool enableCompressedReadViz)
    : locusSpec_(std::move(locusSpec))
    , enableAlleleQualityMetrics_(enableAlleleQualityMetrics)
    , enableConsensusSequences_(enableConsensusSequences)
    , enableFlankingVariants_(enableFlankingVariants)
    , enableCompressedReadViz_(enableCompressedReadViz)
    // Create buffer if requiresAlignmentBuffer() (RFC1, plot-all policy, or has plot conditions)
    // or if allele quality metrics, consensus sequences, flanking variants or compressed read visualization
    // are enabled (all run via the reviewer workflow, which needs the buffer). Keep these independent so e.g.
    // --dont-output-quality-metrics does not suppress consensus or CompressedReadViz output. Loci with more
    // than one repeat variant always get the buffer, since the reviewer workflow also decides how their
    // repeat alleles pair onto haplotypes.
    , alignmentBuffer_((locusSpec_.requiresAlignmentBuffer() || enableAlleleQualityMetrics || enableConsensusSequences
                        || enableFlankingVariants || enableCompressedReadViz || hasMoreThanOneRepeatVariant(locusSpec_))
                       ? std::make_shared<locus::AlignmentBuffer>() : nullptr)
    , aligner_(locusSpec_.locusId(), &locusSpec_.regionGraph(), params, std::move(writer), alignmentBuffer_)
    , statsCalc_(locusSpec_.typeOfChromLocusLocatedOn(), locusSpec_.regionGraph())
{
    if (aligner_.bamletWriter())
    {
        aligner_.bamletWriter()->initLocusSpec(locusSpec_);
    }

    const auto& variantSpecs = locusSpec_.variantSpecs();
    for (size_t variantIndex = 0; variantIndex != variantSpecs.size(); ++variantIndex)
    {
        const VariantSpecification& variantSpec = variantSpecs[variantIndex];
        if (variantSpec.classification().type == VariantType::kRepeat)
        {
            const auto& graph = locusSpec_.regionGraph();
            const int repeatNodeId = static_cast<int>(variantSpec.nodes().front());
            const auto& motif = graph.nodeSeq(repeatNodeId);

            if (variantSpec.classification().subtype == VariantSubtype::kRareRepeat)
            {
                if (irrPairFinder())
                {
                    const string message
                        = "Region " + locusSpec_.locusId() + " must not have more than one rare repeat";
                    throw std::logic_error(message);
                }
                addIrrPairFinder(motif);
            }
            addRepeatAnalyzer(variantSpec.id(), repeatNodeId);
            // Catalog loading lets discovery run only for a Repeat variant
            if (locusSpec_.offtargetDiscoveryVariantIndex() == variantIndex)
            {
                offtargetDiscoveryIrrPairFinder_ = IrrPairFinder(motif);
                offtargetDiscoveryRepeatAnalyzer_ = static_cast<RepeatAnalyzer*>(variantAnalyzers_.back().get());
            }
        }
        else if (variantSpec.classification().type == VariantType::kSmallVariant)
        {
            addSmallVariantAnalyzer(
                variantSpec.id(), variantSpec.classification().subtype, variantSpec.nodes(),
                variantSpec.optionalRefNode());
        }
        else
        {
            std::stringstream encoding;
            encoding << variantSpec.classification().type << "/" << variantSpec.classification().subtype;
            throw std::logic_error("Missing logic to create an analyzer for " + encoding.str());
        }
    }
}

LocusAnalyzer::~LocusAnalyzer()
{
    // Optimized-streaming creates and destroys an analyzer per locus as it goes, so drop the locus's bamlet
    // mapping with its analyzer instead of keeping one per catalog locus for the whole run
    if (aligner_.bamletWriter())
    {
        aligner_.bamletWriter()->removeLocusSpec(locusSpec_.locusId());
    }
}

void LocusAnalyzer::processMates(
    Read& read, Read* mate, RegionType regionType, graphtools::AlignerSelector& alignerSelector)
{
    if (regionType == RegionType::kTarget)
    {
        processOntargetMates(read, mate, alignerSelector);
    }
    else if (mate)
    {
        processOfftargetMates(read, *mate);
    }
}

void LocusAnalyzer::processOntargetMates(Read& read, Read* mate, graphtools::AlignerSelector& alignerSelector)
{
    auto alignedPair = aligner_.align(read, mate, alignerSelector);

    const bool neitherMateAligned = !alignedPair.first && !alignedPair.second;
    const bool bothMatesAligned = alignedPair.first && alignedPair.second;

    if (irrPairFinder_ && neitherMateAligned && mate)
    {
        processOfftargetMates(read, *mate);
        return;
    }

    // An in-repeat read pair placed at the locus fails to align to it, since its reads have no flanking sequence. The
    // regular genotype of a Repeat drops it, but like a RareRepeat's, the genotype with off-target reads counts it.
    if (offtargetDiscoveryIrrPairFinder_ && neitherMateAligned && mate
        && offtargetDiscoveryIrrPairFinder_->check(read.sequence(), mate->sequence()))
    {
        offtargetDiscoveryRepeatAnalyzer_->addUnalignedInrepeatReadPair();
        if (alignmentBuffer_)
        {
            offtargetReadPairs_.emplace_back(read, *mate);
        }
        return;
    }

    if (bothMatesAligned)
    {
        statsCalc_.inspect(*alignedPair.first, *alignedPair.second);
        runVariantAnalysis(read, *alignedPair.first, *mate, *alignedPair.second);
    }
    else
    {
        if (alignedPair.first)
        {
            statsCalc_.inspectRead(*alignedPair.first);
        }
        if (alignedPair.second)
        {
            statsCalc_.inspectRead(*alignedPair.second);
        }
    }
}

void LocusAnalyzer::processOfftargetMates(const Read& read, const Read& mate)
{
    if (!irrPairFinder_)
    {
        const string message = "Locus " + locusSpec_.locusId() + " is not supposed to have offtarget read pairs";
        throw std::logic_error(message);
    }

    if (irrPairFinder_->check(read.sequence(), mate.sequence()))
    {
        int numAnalyzersFound = 0;
        graphtools::NodeId repeatNode = 0;
        for (auto& variantAnalyzer : variantAnalyzers_)
        {
            auto repeatAnalyzer = dynamic_cast<RepeatAnalyzer*>(variantAnalyzer.get());
            if (repeatAnalyzer != nullptr && repeatAnalyzer->repeatUnit() == irrPairFinder_->targetMotif())
            {
                numAnalyzersFound++;
                repeatNode = repeatAnalyzer->nodeIds().front();
                repeatAnalyzer->addInrepeatReadPair();
            }
        }

        if (numAnalyzersFound != 1)
        {
            const string message = "Locus " + locusSpec_.locusId() + " must have exactly one rare motif";
            throw std::logic_error(message);
        }

        // Buffer the pair so REViewer can show it
        if (alignmentBuffer_ && locusSpec_.usesOfftargetRegions())
        {
            alignmentBuffer_->tryInsertFragment(
                layInrepeatPairOnRepeatNode(locusSpec_.regionGraph(), repeatNode, read, mate));
        }
    }
}

LocusFindings LocusAnalyzer::analyze(
    Sex sampleSex, boost::optional<double> genomeWideDepth,
    const std::string& outputPrefix)
{
    LocusFindings locusFindings(statsCalc_.estimate(sampleSex));
    if (genomeWideDepth && locusSpec_.requiresGenomeWideDepth())
    {
        locusFindings.stats.setDepth(*genomeWideDepth);
    }

    for (auto& variantAnalyzer : variantAnalyzers_)
    {
        std::unique_ptr<VariantFindings> variantFindingsPtr = variantAnalyzer->analyze(locusFindings.stats);
        const string& variantId = variantAnalyzer->variantId();
        locusFindings.findingsForEachVariant.emplace(variantId, std::move(variantFindingsPtr));
    }

    // Run RFC1 caller if required for this locus.
    // RFC1 dereferences the variant's optionalGenotype unconditionally;
    // RepeatAnalyzer returns no genotype on low depth, so guard here to avoid UB.
    if (locusSpec().useRFC1MotifAnalysis())
    {
        assert(alignmentBuffer_);
        const auto firstIt = locusFindings.findingsForEachVariant.begin();
        const auto* repeatFindings = (firstIt != locusFindings.findingsForEachVariant.end())
            ? dynamic_cast<const RepeatFindings*>(firstIt->second.get())
            : nullptr;
        if (repeatFindings && repeatFindings->optionalGenotype())
        {
            runRFC1MotifAnalysis(*alignmentBuffer_, locusFindings);
        }
        else
        {
            spdlog::info("Skipping RFC1 motif analysis for locus {}: no genotype (likely low coverage)",
                locusSpec_.locusId());
        }
    }

    // Run REViewer workflow once if alignment buffer exists (for metrics, SVG, and/or repeat allele phasing)
    std::optional<reviewer::ReviewerContext> reviewerContext;
    const bool phaseRepeatAlleles = hasMoreThanOneRepeatVariant(locusSpec_);
    const bool needsReviewer = alignmentBuffer_ &&
        (reviewer::shouldPlotReadVisualization(locusSpec_, locusFindings)
         || ((enableAlleleQualityMetrics_ || enableConsensusSequences_ || enableFlankingVariants_
              || enableCompressedReadViz_ || phaseRepeatAlleles)
             && alignmentBuffer_->getBuffer().size() > 0));

    // Bail out early at a locus with a SmallVariant (see hasSmallVariant) with an info-level message so the
    // exception isn't caught silently at debug level below (which used to make quality metrics
    // disappear for mixed loci without any visible warning).
    bool reviewerSupportsLocus = true;
    if (needsReviewer && hasSmallVariant(locusSpec_))
    {
        spdlog::info("Skipping reviewer workflow for locus {}: contains SmallVariant specs which REViewer doesn't support",
            locusSpec_.locusId());
        reviewerSupportsLocus = false;
    }

    if (needsReviewer && reviewerSupportsLocus)
    {
        try
        {
            reviewerContext = reviewer::runReviewerWorkflow(
                locusSpec_, *alignmentBuffer_, locusFindings, locusFindings.stats.meanFragLength(),
                enableConsensusSequences_);
        }
        catch (const std::exception& e)
        {
            spdlog::debug("Failed to run reviewer workflow for locus {}: {}", locusSpec_.locusId(), e.what());
        }
    }

    if (phaseRepeatAlleles && reviewerContext)
    {
        locusFindings.repeatAllelePhasing = reviewer::summarizeRepeatAllelePhasing(
            locusSpec_, reviewerContext->paths, reviewerContext->diplotypeChoiceSupport);
    }

    // Compute and attach allele quality metrics if enabled and we have reviewer context
    if (enableAlleleQualityMetrics_ && reviewerContext)
    {
        try
        {
            auto metricsByVariant = reviewer::getMetrics(
                locusSpec_, locusFindings, reviewerContext->paths, reviewerContext->fragById,
                reviewerContext->fragAssignment, reviewerContext->fragPathAlignsById);

            for (const auto& metrics : metricsByVariant)
            {
                auto it = locusFindings.findingsForEachVariant.find(metrics.variantId);
                if (it != locusFindings.findingsForEachVariant.end())
                {
                    RepeatFindings* repeatFindings = dynamic_cast<RepeatFindings*>(it->second.get());
                    if (repeatFindings && repeatFindings->optionalGenotype())
                    {
                        const auto& genotype = *repeatFindings->optionalGenotype();
                        RepeatAlleleQualityMetrics alleleQualityMetrics;
                        alleleQualityMetrics.variantId = metrics.variantId;
                        alleleQualityMetrics.hasMetrics = true;

                        // Count the high-quality unambiguous reads of each allele size
                        CountTable correctedCountsOfHighQualityUnambiguousReads;

                        // Determine if homozygous (single allele metrics) or heterozygous (two)
                        bool isHomozygous = (genotype.numAlleles() == 1) ||
                            (genotype.shortAlleleSizeInUnits() == genotype.longAlleleSizeInUnits());

                        if (isHomozygous)
                        {
                            // Homozygous/hemizygous: produce one AlleleMetrics with combined depth
                            AlleleMetrics allele;
                            allele.alleleNumber = 1;
                            allele.alleleSize = genotype.shortAlleleSizeInUnits();
                            // Sum depths from all paths for homozygous case
                            double totalDepth = 0.0;
                            for (double d : metrics.alleleDepth)
                            {
                                totalDepth += d;
                            }
                            allele.depth = totalDepth;
                            // For homozygous, average QD across paths (weighted by depth if available)
                            double totalQualitySum = 0.0;
                            for (size_t i = 0; i < metrics.qd.size() && i < metrics.alleleDepth.size(); ++i)
                            {
                                totalQualitySum += metrics.qd[i] * metrics.alleleDepth[i];
                            }
                            allele.qd = (totalDepth > 0.0) ? (totalQualitySum / totalDepth) : 0.0;
                            // For homozygous, average meanInsertedBasesWithinRepeats across paths (weighted by depth)
                            double totalMeanInsertedBasesWeighted = 0.0;
                            for (size_t i = 0; i < metrics.meanInsertedBasesWithinRepeats.size() && i < metrics.alleleDepth.size(); ++i)
                            {
                                totalMeanInsertedBasesWeighted += metrics.meanInsertedBasesWithinRepeats[i] * metrics.alleleDepth[i];
                            }
                            allele.meanInsertedBasesWithinRepeats = (totalDepth > 0.0) ? (totalMeanInsertedBasesWeighted / totalDepth) : 0.0;
                            // For homozygous, average meanDeletedBasesWithinRepeats across paths (weighted by depth)
                            double totalMeanDeletedBasesWeighted = 0.0;
                            for (size_t i = 0; i < metrics.meanDeletedBasesWithinRepeats.size() && i < metrics.alleleDepth.size(); ++i)
                            {
                                totalMeanDeletedBasesWeighted += metrics.meanDeletedBasesWithinRepeats[i] * metrics.alleleDepth[i];
                            }
                            allele.meanDeletedBasesWithinRepeats = (totalDepth > 0.0) ? (totalMeanDeletedBasesWeighted / totalDepth) : 0.0;
                            // For homozygous, depth-weight the per-haplotype ReadRepeatPurity, skipping
                            // haplotypes with no repeat-region read bases (purity == -1). -1 if none qualify.
                            double totalReadRepeatPurityWeighted = 0.0;
                            double totalReadRepeatPurityDepth = 0.0;
                            for (size_t i = 0; i < metrics.readRepeatPurity.size() && i < metrics.alleleDepth.size(); ++i)
                            {
                                if (metrics.readRepeatPurity[i] >= 0.0)
                                {
                                    totalReadRepeatPurityWeighted += metrics.readRepeatPurity[i] * metrics.alleleDepth[i];
                                    totalReadRepeatPurityDepth += metrics.alleleDepth[i];
                                }
                            }
                            allele.readRepeatPurity = (totalReadRepeatPurityDepth > 0.0)
                                ? (totalReadRepeatPurityWeighted / totalReadRepeatPurityDepth)
                                : -1.0;
                            // For homozygous, weight the per-haplotype normalized flank depths by allele depth.
                            // An unweighted mean of per-haplotype ratios only equals the correct combined ratio
                            // when allele depths are identical, which is rarely true under stochastic read sampling.
                            double totalLeftFlankWeighted = 0.0;
                            for (size_t i = 0; i < metrics.leftFlankNormalizedDepth.size() && i < metrics.alleleDepth.size(); ++i)
                            {
                                totalLeftFlankWeighted += metrics.leftFlankNormalizedDepth[i] * metrics.alleleDepth[i];
                            }
                            allele.leftFlankNormalizedDepth = (totalDepth > 0.0) ? (totalLeftFlankWeighted / totalDepth) : 0.0;
                            double totalRightFlankWeighted = 0.0;
                            for (size_t i = 0; i < metrics.rightFlankNormalizedDepth.size() && i < metrics.alleleDepth.size(); ++i)
                            {
                                totalRightFlankWeighted += metrics.rightFlankNormalizedDepth[i] * metrics.alleleDepth[i];
                            }
                            allele.rightFlankNormalizedDepth = (totalDepth > 0.0) ? (totalRightFlankWeighted / totalDepth) : 0.0;
                            // Sum highQualityUnambiguousReads from all paths for homozygous case
                            int totalHighQualUnambiguous = 0;
                            for (int count : metrics.highQualityUnambiguousReads)
                            {
                                totalHighQualUnambiguous += count;
                            }
                            allele.highQualityUnambiguousReads = totalHighQualUnambiguous;
                            if (totalHighQualUnambiguous > 0)
                            {
                                correctedCountsOfHighQualityUnambiguousReads.incrementCountOf(
                                    genotype.shortAlleleSizeInUnits(), totalHighQualUnambiguous);
                            }
                            // For homozygous, combine raw strand counts and recompute the binomial p-value
                            // (averaging phred-scaled p-values is statistically invalid)
                            int totalForwardReads = 0;
                            int totalReverseReads = 0;
                            for (size_t i = 0; i < metrics.forwardStrandReads.size(); ++i)
                            {
                                totalForwardReads += metrics.forwardStrandReads[i];
                            }
                            for (size_t i = 0; i < metrics.reverseStrandReads.size(); ++i)
                            {
                                totalReverseReads += metrics.reverseStrandReads[i];
                            }
                            allele.strandBiasBinomialPhred = reviewer::computeStrandBiasBinomialPhred(totalForwardReads, totalReverseReads);
                            // Compute confidenceIntervalDividedByAlleleSize for homozygous case.
                            // Denominator is AlleleSize+1 (Laplace pseudo-count): always defined even at
                            // AlleleSize==0, and matches the calibrator's ci_over_eh = ci_width/(eh+1).
                            const auto ci = genotype.shortAlleleSizeInUnitsCi();
                            allele.confidenceIntervalDividedByAlleleSize = static_cast<double>(ci.end() - ci.start()) / (allele.alleleSize + 1);
                            alleleQualityMetrics.alleles.push_back(allele);
                        }
                        else
                        {
                            // Heterozygous: produce two AlleleMetrics.
                            // metrics.alleleDepth[i] is depth for haplotype i, and metrics.genotype[i] the size of
                            // the allele its REViewer path carries.
                            const int shortSize = genotype.shortAlleleSizeInUnits();
                            const int longSize = genotype.longAlleleSizeInUnits();
                            for (size_t i = 0; i < metrics.genotype.size() && i < metrics.alleleDepth.size(); ++i)
                            {
                                const bool isShortAllele = metrics.genotype[i] == shortSize;
                                AlleleMetrics allele;
                                allele.alleleNumber = isShortAllele ? 1 : 2;
                                allele.alleleSize = isShortAllele ? shortSize : longSize;
                                allele.depth = metrics.alleleDepth[i];
                                // Copy QD for this haplotype
                                if (i < metrics.qd.size())
                                {
                                    allele.qd = metrics.qd[i];
                                }
                                // Copy meanInsertedBasesWithinRepeats for this haplotype
                                if (i < metrics.meanInsertedBasesWithinRepeats.size())
                                {
                                    allele.meanInsertedBasesWithinRepeats = metrics.meanInsertedBasesWithinRepeats[i];
                                }
                                // Copy meanDeletedBasesWithinRepeats for this haplotype
                                if (i < metrics.meanDeletedBasesWithinRepeats.size())
                                {
                                    allele.meanDeletedBasesWithinRepeats = metrics.meanDeletedBasesWithinRepeats[i];
                                }
                                // Copy ReadRepeatPurity for this haplotype (-1 if no repeat-region read bases)
                                if (i < metrics.readRepeatPurity.size())
                                {
                                    allele.readRepeatPurity = metrics.readRepeatPurity[i];
                                }
                                // Copy already-normalized left flank depth for this haplotype
                                if (i < metrics.leftFlankNormalizedDepth.size())
                                {
                                    allele.leftFlankNormalizedDepth = metrics.leftFlankNormalizedDepth[i];
                                }
                                // Copy already-normalized right flank depth for this haplotype
                                if (i < metrics.rightFlankNormalizedDepth.size())
                                {
                                    allele.rightFlankNormalizedDepth = metrics.rightFlankNormalizedDepth[i];
                                }
                                // Copy highQualityUnambiguousReads for this haplotype and record the count
                                // against the allele's size.
                                if (i < metrics.highQualityUnambiguousReads.size())
                                {
                                    allele.highQualityUnambiguousReads = metrics.highQualityUnambiguousReads[i];
                                    if (allele.highQualityUnambiguousReads > 0)
                                    {
                                        correctedCountsOfHighQualityUnambiguousReads.incrementCountOf(
                                            allele.alleleSize, allele.highQualityUnambiguousReads);
                                    }
                                }
                                // Copy strandBiasBinomialPhred for this haplotype
                                if (i < metrics.strandBiasBinomialPhred.size())
                                {
                                    allele.strandBiasBinomialPhred = metrics.strandBiasBinomialPhred[i];
                                }
                                // Match CI to the short/long allele picked above.
                                // Denominator is AlleleSize+1 (Laplace pseudo-count) to match ci_over_eh = ci_width/(eh+1).
                                const auto ci = isShortAllele ? genotype.shortAlleleSizeInUnitsCi() : genotype.longAlleleSizeInUnitsCi();
                                allele.confidenceIntervalDividedByAlleleSize = static_cast<double>(ci.end() - ci.start()) / (allele.alleleSize + 1);
                                alleleQualityMetrics.alleles.push_back(allele);
                            }
                        }

                        repeatFindings->setAlleleQualityMetrics(alleleQualityMetrics);
                        repeatFindings->setCountsOfHighQualityUnambiguousReads(correctedCountsOfHighQualityUnambiguousReads);
                    }
                }
            }
        }
        catch (const std::exception& e)
        {
            spdlog::error("Failed to compute allele quality metrics for locus {}: {}", locusSpec_.locusId(), e.what());
        }
    }

    // Propagate consensus sequences and statistics from ReviewerContext to RepeatFindings. The reviewer workflow builds
    // consensus only for loci with a single repeat variant: at other loci it would mix all the variants.
    if (reviewerContext && !reviewerContext->consensusResult.alleleConsensuses.empty())
    {
        if (RepeatFindings* repeatFindings = findOnlyRepeatFindings(locusSpec_, locusFindings))
        {
            // Extract consensus strings and read support from the consensus result, and the interrupting indels each
            // consensus leaves out. The consensuses are in the genotype's order, shorter allele first.
            std::vector<std::string> consensusStrings;
            std::vector<std::string> consensusReadSupport;
            std::vector<PartsOfAlleleMissingFromConsensus> partsMissingFromConsensus;
            for (const auto& alleleConsensus : reviewerContext->consensusResult.alleleConsensuses)
            {
                consensusStrings.push_back(alleleConsensus.toString());
                consensusReadSupport.push_back(alleleConsensus.toReadSupportString());
                PartsOfAlleleMissingFromConsensus partsMissing;
                partsMissing.interruptingIndels
                    = alleleConsensus.findInterruptingIndels(kLongestPureSegmentMinReadsSupportingEachConsensusBase);
                partsMissingFromConsensus.push_back(std::move(partsMissing));
            }

            // Attach consensus sequences and read support only to the single repeat variant
            repeatFindings->setConsensusSequences(consensusStrings);
            repeatFindings->setConsensusReadSupport(consensusReadSupport);
            repeatFindings->setPartsOfAllelesMissingFromConsensus(std::move(partsMissingFromConsensus));

            spdlog::debug("Consensus sequences for locus {}: {} alleles, {} total anchors", locusSpec_.locusId(),
                consensusStrings.size(), reviewerContext->consensusResult.totalAnchors);
        }
    }

    // --output-flanking-variants: only for loci with a single repeat, whose reads' allele paths differ in that repeat
    // alone
    if (enableFlankingVariants_ && reviewerContext)
    {
        const VariantSpecification* repeatVariantSpec = findOnlyRepeatVariantSpec(locusSpec_);
        RepeatFindings* repeatFindings = findOnlyRepeatFindings(locusSpec_, locusFindings);
        if (repeatFindings && repeatFindings->optionalGenotype())
        {
            auto flankingVariants = reviewer::findFlankingVariantsByAllele(
                locusSpec_.regionGraph(), locusSpec_.referenceProjectionOfNodes(),
                locusSpec_.referenceBaseAfterLeftFlank(), locusSpec_.referenceBaseBeforeRightFlank(),
                repeatVariantSpec->nodes().front(),
                *repeatFindings->optionalGenotype(), reviewerContext->paths, reviewerContext->fragById,
                reviewerContext->fragPathAlignsById, reviewerContext->fragAssignment,
                reviewerContext->fragIdsPlacedOnOnePathByAlignmentScore);
            if (flankingVariants)
            {
                repeatFindings->setFlankingVariants(std::move(*flankingVariants));
            }
            else
            {
                spdlog::debug("Skipping flanking variants for locus {}: a flank has no reference region",
                              locusSpec_.locusId());
            }
        }
    }

    // Encode compact post-REViewer read visualization payload into JSON (default-on unless disabled)
    if (enableCompressedReadViz_ && reviewerContext)
    {
        try
        {
            locusFindings.compressedReadViz = reviewer::encodeCompressedReadViz(
                reviewerContext->paths, reviewerContext->fragById,
                reviewerContext->fragAssignment, reviewerContext->fragPathAlignsById);
        }
        catch (const std::exception& e)
        {
            spdlog::debug("Failed to encode CompressedReadViz for locus {}: {}", locusSpec_.locusId(), e.what());
        }
    }

    // Generate SVG if visualization is requested (controlled separately from quality metrics)
    if (reviewerContext && reviewer::shouldPlotReadVisualization(locusSpec_, locusFindings))
    {
        try
        {
            // Use the context we already have to generate the SVG
            auto lanePlots = reviewer::generateBlueprint(
                reviewerContext->paths, reviewerContext->fragById,
                reviewerContext->fragAssignment, reviewerContext->fragPathAlignsById);
            const std::string svgPath = outputPrefix + "." + locusSpec_.locusId() + ".svg";
            reviewer::generateSvg(lanePlots, svgPath);
            spdlog::info("REViewer: Generated SVG for locus {} at {}", locusSpec_.locusId(), svgPath);
        }
        catch (const std::exception& e)
        {
            spdlog::error("Failed to generate image for locus {}: {}", locusSpec_.locusId(), e.what());
        }
    }

    try
    {
        addReadVisualizationsWithOfftargetReads(locusFindings, outputPrefix);
    }
    catch (const std::exception& e)
    {
        spdlog::error("Failed to visualize the reads of locus {} with off-target reads: {}", locusSpec_.locusId(),
            e.what());
    }

    return locusFindings;
}

void LocusAnalyzer::addReadVisualizationsWithOfftargetReads(
    LocusFindings& locusFindings, const string& outputPrefix) const
{
    // REViewer doesn't support a locus with a SmallVariant (see hasSmallVariant), as for the regular visualizations
    if (!alignmentBuffer_ || !locusSpec_.offtargetDiscoveryVariantIndex() || hasSmallVariant(locusSpec_))
    {
        return;
    }
    const VariantSpecification& repeatVariantSpec
        = locusSpec_.variantSpecs()[*locusSpec_.offtargetDiscoveryVariantIndex()];
    const RepeatFindings* repeatFindings = findRepeatFindings(repeatVariantSpec, locusFindings);
    if (!repeatFindings || !repeatFindings->optionalGenotype() || !repeatFindings->genotypeWithOfftargetReads())
    {
        return;
    }
    const RepeatGenotype& genotype = *repeatFindings->optionalGenotype();
    const RepeatGenotype& genotypeWithOfftargetReads = *repeatFindings->genotypeWithOfftargetReads();
    if (genotypeWithOfftargetReads.shortAlleleSizeInUnits() == genotype.shortAlleleSizeInUnits()
        && genotypeWithOfftargetReads.longAlleleSizeInUnits() == genotype.longAlleleSizeInUnits())
    {
        return;
    }

    // REViewer and the PlotReadVisualization conditions read only the genotypes from the findings
    const auto findingsWithGenotype = [](const RepeatFindings& findings, const RepeatGenotype& repeatGenotype) {
        return std::make_unique<RepeatFindings>(CountTable(), CountTable(), CountTable(), findings.alleleCount(),
            repeatGenotype, findings.genotypeFilter());
    };
    LocusFindings findingsWithRegularGenotype(locusFindings.stats);
    findingsWithRegularGenotype.findingsForEachVariant.emplace(
        repeatVariantSpec.id(), findingsWithGenotype(*repeatFindings, genotype));
    LocusFindings findingsWithOfftargetReads(locusFindings.stats);
    auto repeatFindingsWithOfftargetReads = findingsWithGenotype(*repeatFindings, genotypeWithOfftargetReads);
    // REViewer draws the off-target read pairs only if they were counted
    repeatFindingsWithOfftargetReads->setOfftargetIrrPairsWereCounted(true);
    findingsWithOfftargetReads.findingsForEachVariant.emplace(
        repeatVariantSpec.id(), std::move(repeatFindingsWithOfftargetReads));

    // The conditions are checked against both genotypes of the repeat discovery runs for, so at a locus with several
    // repeats they may hold for a different repeat than the one the regular image checks (the first)
    const bool plotImage = reviewer::shouldPlotReadVisualization(locusSpec_, findingsWithRegularGenotype)
        || reviewer::shouldPlotReadVisualization(locusSpec_, findingsWithOfftargetReads);
    if (!enableCompressedReadViz_ && !plotImage)
    {
        return;
    }

    // REViewer draws every repeat of the locus: the others with their regular genotypes
    for (const auto& variantSpec : locusSpec_.variantSpecs())
    {
        const RepeatFindings* otherRepeatFindings = findRepeatFindings(variantSpec, locusFindings);
        if (&variantSpec != &repeatVariantSpec && otherRepeatFindings && otherRepeatFindings->optionalGenotype())
        {
            findingsWithOfftargetReads.findingsForEachVariant.emplace(
                variantSpec.id(), findingsWithGenotype(*otherRepeatFindings, *otherRepeatFindings->optionalGenotype()));
        }
    }

    AlignmentBuffer alignmentBufferWithOfftargetReads = *alignmentBuffer_;
    for (const auto& [read, mate] : offtargetReadPairs_)
    {
        alignmentBufferWithOfftargetReads.tryInsertFragment(
            layInrepeatPairOnRepeatNode(locusSpec_.regionGraph(), repeatVariantSpec.nodes().front(), read, mate));
    }
    const auto reviewerContext = reviewer::runReviewerWorkflow(locusSpec_, alignmentBufferWithOfftargetReads,
        findingsWithOfftargetReads, locusFindings.stats.meanFragLength(), false);
    if (!reviewerContext)
    {
        return;
    }

    if (enableCompressedReadViz_)
    {
        locusFindings.compressedReadVizWithOfftargetReads = reviewer::encodeCompressedReadViz(reviewerContext->paths,
            reviewerContext->fragById, reviewerContext->fragAssignment, reviewerContext->fragPathAlignsById);
    }
    if (plotImage)
    {
        const std::string svgPath = outputPrefix + "." + locusSpec_.locusId() + ".with_offtarget_reads.svg";
        reviewer::generateSvg(reviewer::generateBlueprint(reviewerContext->paths, reviewerContext->fragById,
                                  reviewerContext->fragAssignment, reviewerContext->fragPathAlignsById),
            svgPath);
        spdlog::info("REViewer: Generated SVG with off-target reads for locus {} at {}", locusSpec_.locusId(), svgPath);
    }
}

void LocusAnalyzer::addIrrPairFinder(std::string motif) { irrPairFinder_ = IrrPairFinder(std::move(motif)); }

void LocusAnalyzer::setDiscoveredOfftargetReadPairs(std::vector<std::pair<Read, Read>> readPairs)
{
    offtargetDiscoveryRepeatAnalyzer_->setCountOfDiscoveredOfftargetReadPairs(static_cast<int>(readPairs.size()));
    if (alignmentBuffer_)
    {
        offtargetReadPairs_.insert(offtargetReadPairs_.end(), std::make_move_iterator(readPairs.begin()),
            std::make_move_iterator(readPairs.end()));
    }
}

void LocusAnalyzer::addRepeatAnalyzer(std::string variantId, graphtools::NodeId nodeId)
{
    variantAnalyzers_.emplace_back(std::make_unique<RepeatAnalyzer>(
        std::move(variantId), locusSpec_.regionGraph(), nodeId, locusSpec_.genotyperParameters()));
}

void LocusAnalyzer::addSmallVariantAnalyzer(
    string variantId, VariantSubtype subtype, vector<NodeId> nodes, optional<NodeId> refNode)
{
    variantAnalyzers_.emplace_back(std::make_unique<SmallVariantAnalyzer>(
        std::move(variantId), subtype, locusSpec_.regionGraph(), std::move(nodes), refNode,
        locusSpec_.genotyperParameters()));
}

void LocusAnalyzer::runVariantAnalysis(
    const Read& read, const LocusAnalyzer::Align& readAlign, const Read& mate, const LocusAnalyzer::Align& mateAlign)
{
    for (auto& analyzer : variantAnalyzers_)
    {
        analyzer->processMates(read, readAlign, mate, mateAlign);
    }
}

}
}
