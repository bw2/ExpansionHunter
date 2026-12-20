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

#include <boost/optional/optional_io.hpp>

#include "gtest/gtest.h"

#include "io/GraphBlueprint.hh"
#include "io/RegionGraph.hh"
#include "reviewer/CompressedReadViz.hh"

using namespace ehunter;
using namespace locus;

using graphtools::AlignerType;
using std::vector;

LocusSpecification buildStrSpec(const std::string& structure)
{
    auto graph = makeRegionGraph(decodeFeaturesFromRegex(structure));
    vector<GenomicRegion> referenceRegions = { GenomicRegion(1, 1, 2) };

    NodeToRegionAssociation dummyAssociation;
    GenotyperParameters params(10);
    const bool useRFC1MotifAnalysis(false);
    LocusSpecification locusSpec(
        "region", ChromType::kAutosome, referenceRegions, graph, dummyAssociation, params, useRFC1MotifAnalysis);
    VariantClassification classification(VariantType::kRepeat, VariantSubtype::kCommonRepeat);
    locusSpec.addVariantSpecification("repeat", classification, GenomicRegion(1, 1, 2), { 1 }, 1);
    return locusSpec;
}

TEST(CreatingLocusAnalyzer, TypicalParameters_Created)
{
    auto locusSpec = buildStrSpec("ATTCGA(C)*ATGTCG");

    HeuristicParameters heuristicParams(1000, 10, 20, true, AlignerType::DAG_ALIGNER, 4, 1, 5, 4, 1);
    auto writer = std::make_shared<BamletWriter>();

    graphtools::AlignerSelector selector(heuristicParams.alignerType());
    LocusAnalyzer locusAnalyzer(locusSpec, heuristicParams, writer);

    Read read1(ReadId("read1", MateNumber::kFirstMate), "CGACCCATGT", true);
    Read mate1(ReadId("read1", MateNumber::kSecondMate), "GACCCATGTC", true);
    locusAnalyzer.processMates(read1, &mate1, RegionType::kTarget, selector);

    Read read2(ReadId("read2", MateNumber::kFirstMate), "CGACATGT", true);
    Read mate2(ReadId("read2", MateNumber::kSecondMate), "GACATGTC", true);
    locusAnalyzer.processMates(read2, &mate2, RegionType::kTarget, selector);

    LocusFindings locusFindings = locusAnalyzer.analyze(Sex::kFemale, boost::none);
    RepeatFindings observed = *dynamic_cast<RepeatFindings*>(locusFindings.findingsForEachVariant["repeat"].get());

    CountTable spanningCounts({ { 1, 2 }, { 3, 2 } });
    RepeatGenotype genotype(1, { 1, 3 });
    RepeatFindings repeatFindings(spanningCounts, {}, {}, AlleleCount::kTwo, genotype, {});

    ASSERT_EQ(repeatFindings, observed);
}

TEST(CreatingLocusAnalyzer, LocusWithOfftargetRegionDiscoveryGetsASeparateInrepeatReadTest)
{
    // A regular irrPairFinder() would make the regular genotype count in-repeat pairs that do not align to the locus
    auto locusSpec = buildStrSpec("ATTCGA(C)*ATGTCG");
    locusSpec.setOfftargetDiscoveryVariantIndex(0);
    HeuristicParameters heuristicParams(1000, 10, 20, true, AlignerType::DAG_ALIGNER, 4, 1, 5, 4, 1);
    LocusAnalyzer locusAnalyzer(locusSpec, heuristicParams, std::make_shared<BamletWriter>());
    EXPECT_FALSE(locusAnalyzer.irrPairFinder());
    ASSERT_TRUE(locusAnalyzer.offtargetDiscoveryIrrPairFinder());
    EXPECT_EQ(locusAnalyzer.offtargetDiscoveryIrrPairFinder()->targetMotif(), "C");

    const Read read(ReadId("pair", MateNumber::kFirstMate), "CCCCCCCCCC", false);
    const Read mate(ReadId("pair", MateNumber::kSecondMate), "CCCCCCCCCC", true);
    locusAnalyzer.setDiscoveredOfftargetReadPairs(vector<std::pair<Read, Read>>(7, { read, mate }));
    LocusFindings locusFindings = locusAnalyzer.analyze(Sex::kFemale, boost::none);
    const auto* repeatFindings = dynamic_cast<RepeatFindings*>(locusFindings.findingsForEachVariant["repeat"].get());
    EXPECT_EQ(repeatFindings->countOfDiscoveredOfftargetReadPairs(), 7);
}

TEST(CreatingLocusAnalyzer, LocusWithoutOfftargetRegionDiscoveryHasNoDiscoveryInrepeatReadTest)
{
    HeuristicParameters heuristicParams(1000, 10, 20, true, AlignerType::DAG_ALIGNER, 4, 1, 5, 4, 1);
    LocusAnalyzer locusAnalyzer(buildStrSpec("ATTCGA(C)*ATGTCG"), heuristicParams, std::make_shared<BamletWriter>());
    EXPECT_FALSE(locusAnalyzer.offtargetDiscoveryIrrPairFinder());
}

TEST(CreatingLocusAnalyzer, InrepeatReadPairThatDoesNotAlignCountsOnlyAtALocusWithOfftargetRegionDiscovery)
{
    // Its reads have no flanking sequence, so the pair isn't placed at the locus and the regular genotype drops it
    HeuristicParameters heuristicParams(1000, 10, 20, true, AlignerType::DAG_ALIGNER, 4, 1, 5, 4, 1);
    graphtools::AlignerSelector selector(heuristicParams.alignerType());
    for (bool discoverOfftargetRegions : { false, true })
    {
        auto locusSpec = buildStrSpec("ATTCGA(C)*ATGTCG");
        locusSpec.setOfftargetDiscoveryVariantIndex(discoverOfftargetRegions ? std::optional<size_t>(0) : std::nullopt);
        LocusAnalyzer locusAnalyzer(locusSpec, heuristicParams, std::make_shared<BamletWriter>());
        Read read(ReadId("read", MateNumber::kFirstMate), "CCCCCCCCCC", true);
        Read mate(ReadId("read", MateNumber::kSecondMate), "CCCCCCCCCC", false);
        locusAnalyzer.processMates(read, &mate, RegionType::kTarget, selector);
        if (discoverOfftargetRegions)
        {
            locusAnalyzer.setDiscoveredOfftargetReadPairs({});
        }
        LocusFindings locusFindings = locusAnalyzer.analyze(Sex::kFemale, boost::none);
        const auto* repeatFindings
            = dynamic_cast<RepeatFindings*>(locusFindings.findingsForEachVariant["repeat"].get());
        EXPECT_EQ(repeatFindings->countOfDiscoveredOfftargetReadPairs(),
                  discoverOfftargetRegions ? boost::optional<int>(1) : boost::none);
        EXPECT_TRUE(repeatFindings->countsOfInrepeatReads().getElementsWithNonzeroCounts().empty());
    }
}

TEST(CreatingLocusAnalyzer, AtALocusWithTwoRepeatsOnlyTheRepeatWithDiscoveryCountsOfftargetReadPairs)
{
    auto locusSpec = buildStrSpec("ATTCGA(C)*(AG)*ATGTCG");
    locusSpec.addVariantSpecification("repeat2", VariantClassification(VariantType::kRepeat,
        VariantSubtype::kCommonRepeat), GenomicRegion(1, 2, 3), { 2 }, 2);
    locusSpec.setOfftargetDiscoveryVariantIndex(1);
    HeuristicParameters heuristicParams(1000, 10, 20, true, AlignerType::DAG_ALIGNER, 4, 1, 5, 4, 1);
    graphtools::AlignerSelector selector(heuristicParams.alignerType());
    LocusAnalyzer locusAnalyzer(locusSpec, heuristicParams, std::make_shared<BamletWriter>());
    ASSERT_TRUE(locusAnalyzer.offtargetDiscoveryIrrPairFinder());
    EXPECT_EQ(locusAnalyzer.offtargetDiscoveryIrrPairFinder()->targetMotif(), "AG");

    // An in-repeat pair of each repeat placed at the locus, whose reads don't align: only the second repeat's counts
    for (const std::string sequence : { "CCCCCCCCCC", "AGAGAGAGAG" })
    {
        Read read(ReadId(sequence, MateNumber::kFirstMate), sequence, true);
        Read mate(ReadId(sequence, MateNumber::kSecondMate), sequence, false);
        locusAnalyzer.processMates(read, &mate, RegionType::kTarget, selector);
    }
    const Read read(ReadId("pair", MateNumber::kFirstMate), "AGAGAGAGAG", false);
    const Read mate(ReadId("pair", MateNumber::kSecondMate), "AGAGAGAGAG", true);
    locusAnalyzer.setDiscoveredOfftargetReadPairs(vector<std::pair<Read, Read>>(7, { read, mate }));
    LocusFindings locusFindings = locusAnalyzer.analyze(Sex::kFemale, boost::none);
    const auto* firstRepeatFindings = dynamic_cast<RepeatFindings*>(locusFindings.findingsForEachVariant["repeat"].get());
    const auto* secondRepeatFindings
        = dynamic_cast<RepeatFindings*>(locusFindings.findingsForEachVariant["repeat2"].get());
    EXPECT_EQ(firstRepeatFindings->countOfDiscoveredOfftargetReadPairs(), boost::none);
    EXPECT_EQ(secondRepeatFindings->countOfDiscoveredOfftargetReadPairs(), 8);
}

// Analyzes GCTAGCATTCGA(C)*ATGTCGTACGAT, with off-target region discovery, from two pairs of 20 bp reads spanning the
// repeat with 2 and 3 units and, if `addLongInrepeatRead`, a pair with a read made of 20 units (its mate anchors it
// with 12 flank bases, as a pair needs 10 outside the repeat), which lets the genotype with off-target reads add the
// pairs found in the discovered regions: `numDiscoveredPairs` pairs of in-repeat reads.
static LocusFindings analyzeLocusWithDiscoveredPairs(bool addLongInrepeatRead, int numDiscoveredPairs)
{
    auto locusSpec = buildStrSpec("GCTAGCATTCGA(C)*ATGTCGTACGAT");
    locusSpec.setOfftargetDiscoveryVariantIndex(0);
    HeuristicParameters heuristicParams(1000, 10, 20, true, AlignerType::DAG_ALIGNER, 4, 1, 5, 4, 1);
    graphtools::AlignerSelector selector(heuristicParams.alignerType());
    LocusAnalyzer locusAnalyzer(locusSpec, heuristicParams, std::make_shared<BamletWriter>());

    const std::string inrepeatRead(20, 'C');
    vector<std::pair<std::string, std::string>> sequencesOfPairs
        = { { "AGCATTCGACCATGTCGTAC", "AGCATTCGACCATGTCGTAC" }, { "GCATTCGACCCATGTCGTAC", "GCATTCGACCCATGTCGTAC" } };
    if (addLongInrepeatRead)
    {
        sequencesOfPairs.emplace_back("GCTAGCATTCGACCCCCCCC", inrepeatRead);
    }
    for (size_t pairIndex = 0; pairIndex != sequencesOfPairs.size(); ++pairIndex)
    {
        const std::string fragmentId = "locus" + std::to_string(pairIndex);
        Read read(ReadId(fragmentId, MateNumber::kFirstMate), sequencesOfPairs[pairIndex].first, true);
        Read mate(ReadId(fragmentId, MateNumber::kSecondMate), sequencesOfPairs[pairIndex].second, true);
        locusAnalyzer.processMates(read, &mate, RegionType::kTarget, selector);
    }

    vector<std::pair<Read, Read>> discoveredPairs;
    for (int pairIndex = 0; pairIndex != numDiscoveredPairs; ++pairIndex)
    {
        const std::string fragmentId = "discovered" + std::to_string(pairIndex);
        discoveredPairs.emplace_back(Read(ReadId(fragmentId, MateNumber::kFirstMate), inrepeatRead, false),
            Read(ReadId(fragmentId, MateNumber::kSecondMate), std::string(20, 'G'), true));
    }
    locusAnalyzer.setDiscoveredOfftargetReadPairs(std::move(discoveredPairs));
    return locusAnalyzer.analyze(Sex::kFemale, boost::none);
}

TEST(ReadVisualizationWithOfftargetReads, GenotypeWithOfftargetReadsThatDiffersGetsOne)
{
    LocusFindings locusFindings = analyzeLocusWithDiscoveredPairs(true, 20);
    const auto* repeatFindings = dynamic_cast<RepeatFindings*>(locusFindings.findingsForEachVariant["repeat"].get());
    ASSERT_TRUE(repeatFindings->optionalGenotype());
    ASSERT_TRUE(repeatFindings->genotypeWithOfftargetReads());
    const int longAlleleWithOfftargetReads = repeatFindings->genotypeWithOfftargetReads()->longAlleleSizeInUnits();
    ASSERT_GT(longAlleleWithOfftargetReads, repeatFindings->optionalGenotype()->longAlleleSizeInUnits())
        << *repeatFindings;
    ASSERT_TRUE(locusFindings.compressedReadViz);
    ASSERT_TRUE(locusFindings.compressedReadVizWithOfftargetReads);

    const auto countOfftargetReads = [](const reviewer::DecodedReadViz& viz) {
        int count = 0;
        for (const auto& panel : viz.panels)
        {
            count += std::count_if(panel.reads.begin(), panel.reads.end(),
                [](const reviewer::VizRead& read) { return read.isOfftarget; });
        }
        return count;
    };
    EXPECT_EQ(countOfftargetReads(reviewer::decodeCompressedReadViz(*locusFindings.compressedReadViz)), 0);

    // Both reads of each discovered pair are drawn, on the haplotypes of the genotype with off-target reads
    const reviewer::DecodedReadViz viz
        = reviewer::decodeCompressedReadViz(*locusFindings.compressedReadVizWithOfftargetReads);
    EXPECT_EQ(countOfftargetReads(viz), 2 * 20);
    vector<int> repeatUnitsOnEachPanel;
    for (const auto& panel : viz.panels)
    {
        for (const auto& run : panel.runs)
        {
            if (run.nodeId == 1)
            {
                repeatUnitsOnEachPanel.push_back(static_cast<int>(run.count));
            }
        }
    }
    EXPECT_EQ(*std::max_element(repeatUnitsOnEachPanel.begin(), repeatUnitsOnEachPanel.end()),
        longAlleleWithOfftargetReads);
}

TEST(ReadVisualizationWithOfftargetReads, GenotypeWithOfftargetReadsThatEqualsTheRegularOneGetsNone)
{
    // Without a long in-repeat read the pairs are not added, and without pairs there is nothing to add
    const vector<std::pair<bool, int>> cases = { { false, 20 }, { true, 0 } };
    for (const auto& [addLongInrepeatRead, numDiscoveredPairs] : cases)
    {
        const LocusFindings locusFindings = analyzeLocusWithDiscoveredPairs(addLongInrepeatRead, numDiscoveredPairs);
        EXPECT_TRUE(locusFindings.compressedReadViz);
        EXPECT_FALSE(locusFindings.compressedReadVizWithOfftargetReads) << addLongInrepeatRead;
    }
}
