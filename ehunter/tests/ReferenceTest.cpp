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

#include "core/Reference.hh"

#include <stdexcept>
#include <string>

#include "gtest/gtest.h"

using namespace ehunter;

namespace
{

// Its chr1 is 5,545 bp long.
const std::string kReferencePath = std::string(EH_TEST_DATA_DIR) + "/parallel_processing_fixtures/reference.fa";

}

TEST(FastaReferenceTest, ACachedContigGivesTheSameSequenceAsAnUncachedOne)
{
    FastaReference reference(kReferencePath, ReferenceContigInfo({}));
    const std::string uncached = reference.getSequence("chr1", 5500, 5545);
    reference.loadContigIntoCache("chr1");

    EXPECT_EQ(uncached.size(), 45u);
    EXPECT_EQ(reference.getSequence("chr1", 5500, 5545), uncached);
}

TEST(FastaReferenceTest, ARangeOutsideTheContigIsRejectedWhetherOrNotTheContigIsCached)
{
    FastaReference reference(kReferencePath, ReferenceContigInfo({}));
    for (const bool cached : { false, true })
    {
        if (cached)
        {
            reference.loadContigIntoCache("chr1");
        }
        EXPECT_THROW(reference.getSequence("chr1", 5500, 5546), std::runtime_error) << "cached: " << cached;
        EXPECT_THROW(reference.getSequence("chr1", -1, 10), std::runtime_error) << "cached: " << cached;
    }
}
