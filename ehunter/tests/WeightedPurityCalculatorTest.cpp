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

#include "core/WeightedPurityCalculator.hh"

#include <vector>

#include "gmock/gmock.h"

using std::string;
using std::vector;
using testing::DoubleNear;

using namespace ehunter;

TEST(CalculatingWeightedPurityScore, PerfectRepeat_Calculated)
{
    const string sequence = "GGCCCCGGCCCC";
    WeightedPurityCalculator wpCalculator("GGCCGG");
    EXPECT_THAT(wpCalculator.score(sequence), DoubleNear(1.0, 0.005));
}

TEST(CalculatingWeightedPurityScore, ImperfectRepeat_Calculated)
{
    WeightedPurityCalculator wpCalculator("AACCCC");
    EXPECT_THAT(wpCalculator.score("ACCCCAACCCCAACCCCAACCCCAACCCCAACCCCA"), DoubleNear(1.0, 0.005));
    EXPECT_THAT(wpCalculator.score("tCCCCttCCCCttCCCCttCCCCtTCCCCttCCCCT"), DoubleNear(0.75, 0.005));
}

TEST(CalculatingWeightedPurityScore, MeetsMinPurityMatchesScore)
{
    for (const string& motif : { string("AT"), string("CAG"), string("AACCCC"), string("AATT") })
    {
        WeightedPurityCalculator wpCalculator(motif);
        const vector<string> queries = {
            "ATATATATATATATATATATATATATATAT",
            "CAGCAGCAGCAGCAGCAGTTTTTTGGGGGG",
            "tCCCCttCCCCttCCCCttCCCCtTCCCCttCCCCT",
            "ACGTACGTACGTACGTACGTACGTACGTAC",
            "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG",
        };
        for (const string& q : queries)
        {
            const double exact = wpCalculator.score(q);
            for (const double thresh : { -1.0, 0.0, 0.5, 0.75, 0.90, exact, exact + 1e-6, exact - 1e-6, 1.0 })
            {
                EXPECT_EQ(wpCalculator.meetsMinPurity(q.data(), q.size(), thresh), exact >= thresh);
            }
        }
        EXPECT_DOUBLE_EQ(0.0, wpCalculator.score(""));
        EXPECT_FALSE(wpCalculator.meetsMinPurity("", 0, 0.0));
    }
}

TEST(CalculatingWeightedPurityScore, NonAsciiQueryBytes_ScoredAsMismatches)
{
    // Bytes >= 128 are negative as a signed char; they must score like any other non-ACGT base (N)
    WeightedPurityCalculator wpCalculator("CAG");
    const string withN = "CAGCAGNAGCAGCAGCAG";
    string withNonAscii = withN;
    withNonAscii[6] = static_cast<char>(0xC3);
    EXPECT_DOUBLE_EQ(wpCalculator.score(withN), wpCalculator.score(withNonAscii));
    EXPECT_EQ(
        wpCalculator.meetsMinPurity(withN.data(), withN.size(), 0.9),
        wpCalculator.meetsMinPurity(withNonAscii.data(), withNonAscii.size(), 0.9));
}
