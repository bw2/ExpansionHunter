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

#include "locus/OfftargetRegionDiscovery.hh"

#include <algorithm>
#include <tuple>
#include <vector>

#include "gtest/gtest.h"

using namespace ehunter;

namespace
{

// (contig index, start, end, seeds) of each region
std::vector<std::tuple<int32_t, int64_t, int64_t, int>> summarize(const std::vector<DiscoveredRegion>& regions)
{
    std::vector<std::tuple<int32_t, int64_t, int64_t, int>> summary;
    for (const DiscoveredRegion& region : regions)
    {
        summary.emplace_back(region.region.contigIndex(), region.region.start(), region.region.end(), region.numSeeds);
    }
    return summary;
}

}

TEST(BuildingDiscoveredRegions, SeedsArePaddedMergedRankedAndExcludedFromTheLocus)
{
    // chr1..chr4 are contigs 0..3
    const std::vector<GenomicRegion> seeds = { GenomicRegion(1, 1000, 1150), GenomicRegion(1, 1500, 1650),
        GenomicRegion(0, 5000, 5150), GenomicRegion(3, 100, 250), GenomicRegion(0, 9000, 9150),
        GenomicRegion(0, 9100, 9250) };
    const std::vector<std::tuple<int32_t, int64_t, int64_t, int>> expected
        = { { 0, 8700, 9550, 2 }, { 1, 700, 1950, 2 }, { 0, 4700, 5450, 1 } };
    EXPECT_EQ(summarize(buildDiscoveredRegions(seeds, { GenomicRegion(3, 0, 2000) })), expected);
}

TEST(BuildingDiscoveredRegions, ResultDoesNotDependOnTheOrderOfTheSeeds)
{
    std::vector<GenomicRegion> seeds = { GenomicRegion(2, 50000, 50150), GenomicRegion(0, 70000, 70150),
        GenomicRegion(1, 1000, 1150), GenomicRegion(0, 10000, 10150), GenomicRegion(0, 10100, 10250) };
    const auto expected = summarize(buildDiscoveredRegions(seeds, {}));
    std::reverse(seeds.begin(), seeds.end());
    EXPECT_EQ(summarize(buildDiscoveredRegions(seeds, {})), expected);
    // Ties are in genome order
    const std::vector<std::tuple<int32_t, int64_t, int64_t, int>> expectedOrder = { { 0, 9700, 10550, 2 },
        { 0, 69700, 70450, 1 }, { 1, 700, 1450, 1 }, { 2, 49700, 50450, 1 } };
    EXPECT_EQ(expected, expectedOrder);
}

TEST(BuildingDiscoveredRegions, PaddedSeedsThatTouchAreMerged)
{
    // The padded seeds are 700-1450 and 1450-2200
    const auto regions = buildDiscoveredRegions({ GenomicRegion(0, 1000, 1150), GenomicRegion(0, 1750, 1900) }, {});
    const std::vector<std::tuple<int32_t, int64_t, int64_t, int>> expected = { { 0, 700, 2200, 2 } };
    EXPECT_EQ(summarize(regions), expected);
}

TEST(BuildingDiscoveredRegions, RegionsThatOnlyTouchTheLocusAreKept)
{
    const auto regions = buildDiscoveredRegions({ GenomicRegion(0, 3300, 3450) }, { GenomicRegion(0, 1000, 3000) });
    ASSERT_EQ(regions.size(), 1u);
    EXPECT_EQ(regions.front().region, GenomicRegion(0, 3000, 3750));
}

TEST(BuildingDiscoveredRegions, PaddingIsClippedAtTheContigStart)
{
    const auto regions = buildDiscoveredRegions({ GenomicRegion(0, 100, 250) }, {});
    ASSERT_EQ(regions.size(), 1u);
    EXPECT_EQ(regions.front().region, GenomicRegion(0, 0, 550));
}

TEST(BuildingDiscoveredRegions, AllRegionsAreReturnedForCallersToCap)
{
    std::vector<GenomicRegion> seeds;
    for (int64_t position = 0; position < 100000; position += 2000)
    {
        seeds.emplace_back(0, position, position + 150);
    }
    EXPECT_EQ(buildDiscoveredRegions(seeds, {}).size(), 50u);
}

TEST(MaxReadsInDiscoveredRegion, IsTheDepthFactorTimesTheExpectedReads)
{
    // 0.1 read starts per base over 1,000 + 150 bases: 115 expected reads, so at most 20 * 115 reads
    EXPECT_EQ(maxReadsInDiscoveredRegion(0.1, GenomicRegion(0, 0, 1000), 150), 2300);
}

TEST(MaxReadsInDiscoveredRegion, AtLeastOneReadIsExpected)
{
    EXPECT_EQ(maxReadsInDiscoveredRegion(0.0, GenomicRegion(0, 0, 1000), 150), kMaxDiscoveredRegionDepthFactor);
    EXPECT_EQ(maxReadsInDiscoveredRegion(0.0001, GenomicRegion(0, 0, 1000), 150), kMaxDiscoveredRegionDepthFactor);
}
