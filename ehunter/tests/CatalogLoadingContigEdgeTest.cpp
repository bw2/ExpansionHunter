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

#include "io/CatalogLoading.hh"

#include <cstdio>
#include <fstream>
#include <string>

#include "gtest/gtest.h"

#include "io/LocusSpecDecoding.hh"

using namespace ehunter;

TEST(LoadingLocusDescriptions, LociWhoseFlanksExtendPastAContigEndAreSkipped)
{
    // The fixture's chr1 is 5,545 bp long, and the flanks are 1,000 bp
    const std::string catalogPath = "CatalogLoadingContigEdgeTest_tmp_catalog.json";
    {
        std::ofstream out(catalogPath);
        out << R"([
            {"LocusId": "PAST_START", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:999-1029", "VariantType": "Repeat"},
            {"LocusId": "AT_START", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:1000-1030", "VariantType": "Repeat"},
            {"LocusId": "AT_END", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:4515-4545", "VariantType": "Repeat"},
            {"LocusId": "PAST_END", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:4516-4546", "VariantType": "Repeat"}
        ])";
    }
    FastaReference reference(
        std::string(EH_TEST_DATA_DIR) + "/parallel_processing_fixtures/reference.fa",
        ReferenceContigInfo({ { "chr1", 5545 }, { "chr2", 5036 }, { "chr3", 4230 }, { "chr4", 4975 }, { "chr5", 5000 } }));
    const ProgramParameters params(
        InputPaths("reads.bam", "reference.fa", catalogPath, ""),
        SortCatalogBy::kPosition, OutputPaths("out.vcf", "out.json", "out.bam", "out.tsv", "out"),
        SampleParameters("sample", Sex::kFemale), HeuristicParameters(1000, 0.5, 20, false, graphtools::AlignerType::DAG_ALIGNER),
        AnalysisMode::kSeeking, "", "", 0, 0, false, false, false, LogLevel::kError, 1, false, false);

    const LocusDescriptionCatalog catalog = loadLocusDescriptions(params, reference);
    std::remove(catalogPath.c_str());

    ASSERT_EQ(catalog.size(), 2u);
    EXPECT_EQ(catalog[0].locusId(), "AT_START");
    EXPECT_EQ(catalog[1].locusId(), "AT_END");
    // and the reference has the full flanks the genotyper needs for the loci that are kept
    for (const LocusDescription& locus : catalog)
    {
        EXPECT_NO_THROW(decodeLocusSpecification(locus, reference, params.heuristics(), true)) << locus.locusId();
    }
}
