//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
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

#include "locus/RepeatAnalyzer.hh"


// clang-format off
// Note that spdlog.h must be included before ostr.h
#include "spdlog/spdlog.h"
#include "spdlog/fmt/ostr.h"
// clang-format on

#include "graphalign/GraphAlignmentOperations.hh"
#include "graphutils/SequenceOperations.hh"

#include "alignment/AlignmentFilters.hh"
#include "genotyping/AlignMatrixFiltering.hh"
#include "genotyping/StrGenotyper.hh"

namespace ehunter
{

using boost::optional;
using graphtools::GraphAlignment;
using graphtools::NodeId;
using graphtools::prettyPrint;
using graphtools::splitStringByDelimiter;
using std::list;
using std::string;
using std::unique_ptr;
using std::vector;

void RepeatAnalyzer::processMates(
    const Read& /*read*/, const GraphAlignment& readAlignment, const Read& /*mate*/,
    const GraphAlignment& mateAlignment)
{
    alignMatrix_.add(readAlignment, mateAlignment);
    alignmentStatsCalculator_.inspect(readAlignment);
    alignmentStatsCalculator_.inspect(mateAlignment);
}

unique_ptr<VariantFindings> RepeatAnalyzer::analyze(const LocusStats& stats)
{
    // The read pairs the genotype with off-target reads adds, when off-target region discovery ran
    const boost::optional<int> countOfOfftargetReadPairs = countOfDiscoveredOfftargetReadPairs_
        ? boost::optional<int>(*countOfDiscoveredOfftargetReadPairs_ + countOfUnalignedInrepeatReadPairs_)
        : boost::none;

    if (isLowDepth(stats))
    {
        auto repeatFindings = std::make_unique<RepeatFindings>(
            CountTable(), CountTable(), CountTable(), stats.alleleCount(), boost::none, GenotypeFilter::kLowDepth);
        if (countOfOfftargetReadPairs)
        {
            repeatFindings->setCountOfDiscoveredOfftargetReadPairs(*countOfOfftargetReadPairs);
        }
        return repeatFindings;
    }

    auto genotypeFilter = GenotypeFilter();

    GraphVariantAlignmentStats alignmentStats = alignmentStatsCalculator_.getStats();
    if (hasInsufficientBreakpointCoverage(
            stats.alleleCount(), genotyperParams_.minBreakpointSpanningReads,
            alignmentStats.numReadsSpanningLeftBreakpoint(), alignmentStats.numReadsSpanningRightBreakpoint()))
    {
        genotypeFilter = genotypeFilter | GenotypeFilter::kLowDepth;
    }

    const int maxMotifsInRead = std::ceil(stats.meanReadLength() / static_cast<double>(repeatUnit_.length()));
    bool offtargetIrrPairsWereCounted = false;
    if (countOfInrepeatReadPairs_)
    {
        offtargetIrrPairsWereCounted
            = strgt::addIrrPairsIfPossibleExpansion(maxMotifsInRead, alignMatrix_, countOfInrepeatReadPairs_);
    }

    auto countsOfSpanningReads = countAligns(StrAlign::Type::kSpanning, alignMatrix_);
    auto countsOfFlankingReads = countAligns(StrAlign::Type::kFlanking, alignMatrix_);
    auto countsOfInrepeatReads = countAligns(StrAlign::Type::kInRepeat, alignMatrix_);

    // The genotype with off-target reads is computed from a copy of the matrix, taken before strgt::genotype filters
    // the matrix in place. It is the regular genotype unless the pairs are added, which addIrrPairsIfPossibleExpansion
    // does only when the locus has a long in-repeat read.
    boost::optional<strgt::AlignMatrix> alignMatrixWithOfftargetReadPairs;
    if (countOfOfftargetReadPairs && *countOfOfftargetReadPairs > 0)
    {
        alignMatrixWithOfftargetReadPairs = alignMatrix_;
        if (!strgt::addIrrPairsIfPossibleExpansion(
                maxMotifsInRead, *alignMatrixWithOfftargetReadPairs, *countOfOfftargetReadPairs))
        {
            alignMatrixWithOfftargetReadPairs = boost::none;
        }
    }

    auto genotype = strgt::genotype(
        stats.alleleCount(), repeatUnit_.length(), stats.meanReadLength(), stats.meanFragLength(), alignMatrix_,
        genotyperParams_.isOptimizedStreamingMode);

    auto repeatFindings = std::make_unique<RepeatFindings>(
        countsOfSpanningReads, countsOfFlankingReads, countsOfInrepeatReads, stats.alleleCount(), genotype,
        genotypeFilter);
    repeatFindings->setOfftargetIrrPairsWereCounted(offtargetIrrPairsWereCounted);
    if (countOfOfftargetReadPairs)
    {
        // The genotype with off-target reads never caps the repeat at one read length in the per-allele read-yield
        // weight, even in optimized-streaming mode: the cap assumes the in-repeat read pairs from deep inside a long
        // allele are not counted, and this genotype counts them. Loci that use OfftargetRegions turn the cap off in
        // optimized-streaming mode for the same reason.
        repeatFindings->setCountOfDiscoveredOfftargetReadPairs(*countOfOfftargetReadPairs);
        repeatFindings->setGenotypeWithOfftargetReads(
            alignMatrixWithOfftargetReadPairs
                ? strgt::genotype(
                    stats.alleleCount(), repeatUnit_.length(), stats.meanReadLength(), stats.meanFragLength(),
                    *alignMatrixWithOfftargetReadPairs, false)
                : genotype);
    }
    return repeatFindings;
}

}
