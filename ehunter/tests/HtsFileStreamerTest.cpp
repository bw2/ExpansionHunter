//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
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

#include "sample/HtsFileStreamer.hh"

#include <string>
#include <vector>

#include "gtest/gtest.h"

using namespace ehunter;
using htshelpers::HtsFileStreamer;

namespace
{
const std::string kFixtureDir = std::string(EH_TEST_DATA_DIR) + "/parallel_processing_fixtures/";

std::string currentReadAndPosition(const HtsFileStreamer& streamer)
{
    return streamer.decodeRead().readId().toString() + " " + std::to_string(streamer.currentReadContigId()) + ":"
        + std::to_string(streamer.currentReadPosition());
}
}

class SettingRegions : public ::testing::TestWithParam<std::string>
{
};

TEST_P(SettingRegions, StreamsEachReadThatOverlapsAnyRegionOnceInFileOrder)
{
    const std::string readsPath = kFixtureDir + GetParam();
    const std::string referencePath = kFixtureDir + "reference.fa";
    // Some reads overlap both of the first two regions. All contigs share one CRAM slice.
    const std::vector<GenomicRegion> regions = { GenomicRegion(1, 1180, 1190), GenomicRegion(1, 1195, 1196),
                                                 GenomicRegion(3, 1400, 1401), GenomicRegion(4, 1000, 1001),
                                                 GenomicRegion(4, 1800, 1801) };

    std::vector<std::string> expectedReads;
    int readsInFirstTwoRegions = 0;
    HtsFileStreamer wholeFileStreamer(readsPath, referencePath);
    while (wholeFileStreamer.tryReadingNextPrimaryAlignment() && wholeFileStreamer.isStreamingAlignedReads())
    {
        // The fixture's reads align without indels or clipping, so they end one sequence length past their start
        const int64_t start = wholeFileStreamer.currentReadPosition();
        const GenomicRegion readRegion(wholeFileStreamer.currentReadContigId(), start,
            start + static_cast<int64_t>(wholeFileStreamer.decodeRead().sequence().length()));
        int overlapCount = 0;
        for (const GenomicRegion& region : regions)
        {
            overlapCount += region.contigIndex() == readRegion.contigIndex() && region.start() < readRegion.end()
                && readRegion.start() < region.end();
        }
        if (overlapCount > 0)
        {
            expectedReads.push_back(currentReadAndPosition(wholeFileStreamer));
        }
        readsInFirstTwoRegions += overlapCount == 2;
    }
    EXPECT_GT(expectedReads.size(), 10u);
    EXPECT_GT(readsInFirstTwoRegions, 0);

    HtsFileStreamer regionStreamer(readsPath, referencePath, "", 1);
    EXPECT_FALSE(regionStreamer.tryReadingNextPrimaryAlignment());
    // Setting the regions again starts over
    for (int repeat = 0; repeat != 2; ++repeat)
    {
        regionStreamer.setRegions(regions);
        std::vector<std::string> reads;
        while (regionStreamer.tryReadingNextPrimaryAlignment())
        {
            reads.push_back(currentReadAndPosition(regionStreamer));
        }
        EXPECT_EQ(reads, expectedReads);
    }

    regionStreamer.setRegions({});
    EXPECT_FALSE(regionStreamer.tryReadingNextPrimaryAlignment());
}

INSTANTIATE_TEST_SUITE_P(BamAndCram, SettingRegions, ::testing::Values("reads.bam", "reads_cram31.cram"));
