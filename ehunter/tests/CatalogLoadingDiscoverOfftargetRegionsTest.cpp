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
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "gtest/gtest.h"

#include "io/LocusSpecDecoding.hh"

using namespace ehunter;
using Json = nlohmann::json;

namespace
{

const std::vector<VariantTypeFromUser> kRepeat = { VariantTypeFromUser::kCommonRepeat };

Json makeRecordWithField(const Json& value)
{
    return Json { { "LocusId", "LOCUS" }, { "LocusStructure", "(CAG)*" }, { "ReferenceRegion", "chr1:2000-2030" },
        { "VariantType", "Repeat" }, { "DiscoverOfftargetRegions", value } };
}

// Loads a catalog with one locus of each kind into a fixture reference, under the given command-line options
LocusDescriptionCatalog loadCatalog(bool discoverOfftargetRegions, bool disableOfftargetDiscovery)
{
    const std::string catalogPath = "CatalogLoadingDiscoverOfftargetRegionsTest_tmp_catalog.json";
    {
        std::ofstream out(catalogPath);
        out << R"([
            {"LocusId": "FLAGGED", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:2000-2030", "VariantType": "Repeat",
             "DiscoverOfftargetRegions": true},
            {"LocusId": "NOT_FLAGGED", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:3000-3030", "VariantType": "Repeat"},
            {"LocusId": "RARE_REPEAT", "LocusStructure": "(GGCCCC)*", "ReferenceRegion": "chr2:2000-2030",
             "VariantType": "RareRepeat", "OfftargetRegions": ["chr3:1000-1500"]},
            {"LocusId": "TWO_REPEATS", "LocusStructure": "(CAG)*(CCG)*", "ReferenceRegion": ["chr2:3000-3030", "chr2:3030-3060"],
             "VariantType": ["Repeat", "Repeat"]}
        ])";
    }
    FastaReference reference(
        std::string(EH_TEST_DATA_DIR) + "/parallel_processing_fixtures/reference.fa",
        ReferenceContigInfo({ { "chr1", 5545 }, { "chr2", 5036 }, { "chr3", 4230 }, { "chr4", 4975 }, { "chr5", 5000 } }));
    const ProgramParameters params(
        InputPaths("reads.bam", "reference.fa", catalogPath, ""), SortCatalogBy::kLocusId,
        OutputPaths("out.vcf", "out.json", "out.bam", "out.tsv", "out"), SampleParameters("sample", Sex::kFemale),
        HeuristicParameters(1000, 0.5, 20, false, graphtools::AlignerType::DAG_ALIGNER), AnalysisMode::kSeeking, "", "",
        0, 0, false, false, false, LogLevel::kError, 1, false, false, true, false, false, false,
        OptimizedStreamingGenotypingApproach::kAuto, true, 150, false, false, 0, MotifCompositionMode::kOff, false, true,
        discoverOfftargetRegions, disableOfftargetDiscovery);

    LocusDescriptionCatalog catalog = loadLocusDescriptions(params, reference);
    std::remove(catalogPath.c_str());
    // The flag reaches the locus specification the genotyper uses
    for (const LocusDescription& locus : catalog)
    {
        EXPECT_EQ(
            decodeLocusSpecification(locus, reference, params.heuristics(), true).discoverOfftargetRegions(),
            locus.discoverOfftargetRegions())
            << locus.locusId();
    }
    return catalog;
}

// LocusId -> discoverOfftargetRegions()
std::map<std::string, bool> discoveryByLocusId(const LocusDescriptionCatalog& catalog)
{
    std::map<std::string, bool> discovery;
    for (const LocusDescription& locus : catalog)
    {
        discovery[locus.locusId()] = locus.discoverOfftargetRegions();
    }
    return discovery;
}

}

TEST(DecodeDiscoverOfftargetRegions, AbsentFieldMeansFalse)
{
    Json record = makeRecordWithField(true);
    record.erase("DiscoverOfftargetRegions");
    EXPECT_FALSE(decodeDiscoverOfftargetRegions(record, "LOCUS", kRepeat));
}

TEST(DecodeDiscoverOfftargetRegions, TrueAndFalseAreAcceptedAtASingleRepeat)
{
    EXPECT_TRUE(decodeDiscoverOfftargetRegions(makeRecordWithField(true), "LOCUS", kRepeat));
    EXPECT_FALSE(decodeDiscoverOfftargetRegions(makeRecordWithField(false), "LOCUS", kRepeat));
}

TEST(DecodeDiscoverOfftargetRegions, ValuesOtherThanTrueOrFalseAreAnError)
{
    for (const Json& value : { Json("true"), Json(1), Json(nullptr), Json::array({ true }) })
    {
        EXPECT_THROW(decodeDiscoverOfftargetRegions(makeRecordWithField(value), "LOCUS", kRepeat), std::runtime_error)
            << value;
    }
}

TEST(DecodeDiscoverOfftargetRegions, TrueAtALocusThatIsNotASingleRepeatIsAnError)
{
    const std::vector<std::vector<VariantTypeFromUser>> variantTypesThatCannotHaveIt
        = { { VariantTypeFromUser::kRareRepeat },
            { VariantTypeFromUser::kSmallVariant },
            { VariantTypeFromUser::kCommonRepeat, VariantTypeFromUser::kCommonRepeat } };
    for (const auto& variantTypes : variantTypesThatCannotHaveIt)
    {
        EXPECT_THROW(
            decodeDiscoverOfftargetRegions(makeRecordWithField(true), "LOCUS", variantTypes), std::runtime_error);
        EXPECT_FALSE(decodeDiscoverOfftargetRegions(makeRecordWithField(false), "LOCUS", variantTypes));
    }
}

TEST(DecodeDiscoverOfftargetRegions, TrueAtALocusWithOfftargetRegionsIsAnError)
{
    Json record = makeRecordWithField(true);
    record["OfftargetRegions"] = Json::array({ "chr2:1000-1500" });
    EXPECT_THROW(decodeDiscoverOfftargetRegions(record, "LOCUS", kRepeat), std::runtime_error);
}

TEST(LoadingLocusDescriptions, DiscoveryFollowsTheCatalogFieldByDefault)
{
    const std::map<std::string, bool> expected
        = { { "FLAGGED", true }, { "NOT_FLAGGED", false }, { "RARE_REPEAT", false }, { "TWO_REPEATS", false } };
    EXPECT_EQ(discoveryByLocusId(loadCatalog(false, false)), expected);
}

TEST(LoadingLocusDescriptions, DiscoverOfftargetRegionsOptionTurnsDiscoveryOnAtEverySingleRepeat)
{
    // A RareRepeat with OfftargetRegions and a locus with two repeats can't have discovery, so the option skips them
    const std::map<std::string, bool> expected
        = { { "FLAGGED", true }, { "NOT_FLAGGED", true }, { "RARE_REPEAT", false }, { "TWO_REPEATS", false } };
    EXPECT_EQ(discoveryByLocusId(loadCatalog(true, false)), expected);
}

TEST(LoadingLocusDescriptions, DisableOfftargetDiscoveryOptionOverridesTheCatalogField)
{
    const std::map<std::string, bool> expected
        = { { "FLAGGED", false }, { "NOT_FLAGGED", false }, { "RARE_REPEAT", false }, { "TWO_REPEATS", false } };
    EXPECT_EQ(discoveryByLocusId(loadCatalog(false, true)), expected);
}
