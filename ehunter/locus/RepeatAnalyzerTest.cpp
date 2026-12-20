//
// ExpansionHunter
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

#include "locus/RepeatAnalyzer.hh"

#include <boost/optional/optional_io.hpp>

#include "gtest/gtest.h"

#include "graphalign/GraphAlignmentOperations.hh"

#include "io/GraphBlueprint.hh"
#include "io/RegionGraph.hh"

using namespace ehunter;
using graphtools::decodeGraphAlignment;
using graphtools::Graph;

namespace
{

// Genotypes the repeat of ATTCGA(C)*ATGTCG from 10 bp reads: two pairs spanning it with 2 and 3 repeat units, and, if
// `addLongInrepeatRead`, a pair with a read made of 10 repeat units. Sets the count of discovered off-target read pairs
// if given, and adds `numUnalignedPairs` in-repeat read pairs that didn't align to the locus.
RepeatFindings
analyzeRepeat(boost::optional<int> countOfDiscoveredPairs, bool addLongInrepeatRead, int numUnalignedPairs = 0)
{
    const Graph graph = makeRegionGraph(decodeFeaturesFromRegex("ATTCGA(C)*ATGTCG"));
    GenotyperParameters genotyperParams(0);
    RepeatAnalyzer repeatAnalyzer("repeat", graph, 1, genotyperParams);

    const auto makeRead = [](const std::string& sequence) {
        return Read(ReadId("read", MateNumber::kFirstMate), sequence, true);
    };
    const auto twoUnits = decodeGraphAlignment(2, "0[4M]1[1M]1[1M]2[4M]", &graph);
    const auto threeUnits = decodeGraphAlignment(3, "0[3M]1[1M]1[1M]1[1M]2[4M]", &graph);
    repeatAnalyzer.processMates(makeRead("TCGACCATGT"), twoUnits, makeRead("TCGACCATGT"), twoUnits);
    repeatAnalyzer.processMates(makeRead("CGACCCATGT"), threeUnits, makeRead("CGACCCATGT"), threeUnits);
    if (addLongInrepeatRead)
    {
        const auto flanking = decodeGraphAlignment(2, "0[4M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]", &graph);
        const auto inrepeat
            = decodeGraphAlignment(0, "1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]1[1M]", &graph);
        repeatAnalyzer.processMates(makeRead("TCGACCCCCC"), flanking, makeRead("CCCCCCCCCC"), inrepeat);
    }
    if (countOfDiscoveredPairs)
    {
        repeatAnalyzer.setCountOfDiscoveredOfftargetReadPairs(*countOfDiscoveredPairs);
    }
    for (int pairIndex = 0; pairIndex != numUnalignedPairs; ++pairIndex)
    {
        repeatAnalyzer.addUnalignedInrepeatReadPair();
    }

    const LocusStats stats(AlleleCount::kTwo, 10, 40, 30.0);
    return *dynamic_cast<RepeatFindings*>(repeatAnalyzer.analyze(stats).get());
}

}

TEST(DiscoveredOfftargetReadPairs, RegularFindingsDoNotDependOnTheCount)
{
    for (bool addLongInrepeatRead : { false, true })
    {
        const RepeatFindings withoutDiscovery = analyzeRepeat(boost::none, addLongInrepeatRead);
        ASSERT_TRUE(withoutDiscovery.optionalGenotype());
        EXPECT_FALSE(withoutDiscovery.countOfDiscoveredOfftargetReadPairs());
        EXPECT_FALSE(withoutDiscovery.genotypeWithOfftargetReads());
        for (int count : { 0, 1, 20 })
        {
            const RepeatFindings withDiscovery = analyzeRepeat(count, addLongInrepeatRead);
            EXPECT_EQ(withDiscovery, withoutDiscovery) << count;
            EXPECT_EQ(withDiscovery.countOfDiscoveredOfftargetReadPairs(), count);
        }
    }
}

TEST(DiscoveredOfftargetReadPairs, SecondGenotypeIsTheRegularOneWhenNoPairsAreAdded)
{
    // No pairs were found
    const RepeatFindings withoutPairs = analyzeRepeat(0, true);
    EXPECT_EQ(withoutPairs.genotypeWithOfftargetReads(), withoutPairs.optionalGenotype());
    // The locus has no long in-repeat read, so the pairs are not added
    const RepeatFindings withoutLongInrepeatRead = analyzeRepeat(20, false);
    EXPECT_EQ(withoutLongInrepeatRead.genotypeWithOfftargetReads(), withoutLongInrepeatRead.optionalGenotype());
}

TEST(DiscoveredOfftargetReadPairs, AddedPairsLengthenTheSecondGenotype)
{
    const RepeatFindings findings = analyzeRepeat(20, true);
    ASSERT_TRUE(findings.optionalGenotype());
    ASSERT_TRUE(findings.genotypeWithOfftargetReads());
    EXPECT_GT(
        findings.genotypeWithOfftargetReads()->longAlleleSizeInUnits(),
        findings.optionalGenotype()->longAlleleSizeInUnits())
        << findings << " / " << *findings.genotypeWithOfftargetReads();
}

TEST(DiscoveredOfftargetReadPairs, CountIsKeptAtALowDepthLocus)
{
    const Graph graph = makeRegionGraph(decodeFeaturesFromRegex("ATTCGA(C)*ATGTCG"));
    RepeatAnalyzer repeatAnalyzer("repeat", graph, 1, GenotyperParameters(10));
    repeatAnalyzer.setCountOfDiscoveredOfftargetReadPairs(3);
    const auto findings = repeatAnalyzer.analyze(LocusStats(AlleleCount::kTwo, 10, 40, 1.0));
    const auto* repeatFindings = dynamic_cast<RepeatFindings*>(findings.get());
    EXPECT_FALSE(repeatFindings->optionalGenotype());
    EXPECT_EQ(repeatFindings->countOfDiscoveredOfftargetReadPairs(), 3);
    EXPECT_FALSE(repeatFindings->genotypeWithOfftargetReads());
}

TEST(DiscoveredOfftargetReadPairs, UnalignedInrepeatReadPairsCountTowardTheSecondGenotypeOnly)
{
    const RepeatFindings withoutUnalignedPairs = analyzeRepeat(0, true);
    const RepeatFindings withUnalignedPairs = analyzeRepeat(0, true, 20);
    EXPECT_EQ(withUnalignedPairs, withoutUnalignedPairs);
    EXPECT_EQ(withUnalignedPairs.countOfDiscoveredOfftargetReadPairs(), 20);
    // They are added together with the pairs found in the discovered regions
    EXPECT_EQ(analyzeRepeat(5, true, 15).genotypeWithOfftargetReads(), analyzeRepeat(20, true).genotypeWithOfftargetReads());
    EXPECT_GT(
        withUnalignedPairs.genotypeWithOfftargetReads()->longAlleleSizeInUnits(),
        withUnalignedPairs.optionalGenotype()->longAlleleSizeInUnits());
}

TEST(DiscoveredOfftargetReadPairs, UnalignedInrepeatReadPairsAreIgnoredWhereDiscoveryDidNotRun)
{
    const RepeatFindings findings = analyzeRepeat(boost::none, true, 20);
    EXPECT_FALSE(findings.countOfDiscoveredOfftargetReadPairs());
    EXPECT_FALSE(findings.genotypeWithOfftargetReads());
    EXPECT_EQ(findings, analyzeRepeat(boost::none, true));
}
