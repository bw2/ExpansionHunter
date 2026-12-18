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

#include "io/LocusSpecDecoding.hh"

#include <string>

#include "gtest/gtest.h"

using namespace ehunter;

TEST(DecodingLocusSpecifications, InterruptionNodeSpansTheGapBetweenTheRepeatsAroundIt)
{
    FastaReference reference(
        std::string(EH_TEST_DATA_DIR) + "/parallel_processing_fixtures/reference.fa",
        ReferenceContigInfo({ { "chr1", 5545 }, { "chr2", 5036 }, { "chr3", 4230 }, { "chr4", 4975 }, { "chr5", 5000 } }));
    // Laid out like HTT's (CAG)*CAACAG(CCG)*: the CAACAG interruption sits between the two repeats' regions
    const LocusDescription locus("HTT_LIKE", ChromType::kAutosome, "(CAG)*CAACAG(CCG)*", 0, 1000, 3060, 2000, 2060,
        false, { "CAG", "CCG" }, { GenomicRegion(0, 2000, 2030), GenomicRegion(0, 2036, 2060) }, {}, {},
        { VariantTypeFromUser::kRareRepeat, VariantTypeFromUser::kRareRepeat });
    const HeuristicParameters heuristics(1000, 0.5, 20, false, graphtools::AlignerType::DAG_ALIGNER);

    for (const bool extendFlanks : { true, false })
    {
        const LocusSpecification locusSpec = decodeLocusSpecification(locus, reference, heuristics, extendFlanks);
        const graphtools::NodeId interruptionNode = locusSpec.getVariantSpecById("CAG").nodes().front() + 1;
        ASSERT_EQ(locusSpec.regionGraph().nodeSeq(interruptionNode), "CAACAG") << extendFlanks;
        EXPECT_EQ(locusSpec.referenceProjectionOfNodes().at(interruptionNode), GenomicRegion(0, 2030, 2036))
            << extendFlanks;
    }
}
