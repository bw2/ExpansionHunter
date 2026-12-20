//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Egor Dolzhenko <edolzhenko@illumina.com>
// Concept: Michael Eberle <meberle@illumina.com>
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

#include "io/CatalogLoading.hh"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <fstream>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/predicate.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_streambuf.hpp>
#include <boost/iostreams/copy.hpp>

#include "core/Common.hh"
#include "core/Reference.hh"
#include "graphcore/GraphReferenceMapping.hh"
#include "io/CatalogLoading.hh"
#include "io/LocusSpecDecoding.hh"
#include "io/StringUtils.hh"
#include "locus/LocusSpecification.hh"
#include "spdlog/spdlog.h"
#include "thirdparty/json/json.hpp"

using graphtools::NodeId;
using std::map;
using std::ostream;
using std::string;
using std::to_string;
using std::vector;

using Json = nlohmann::json;

namespace spd = spdlog;

namespace ehunter
{

static bool checkIfFieldExists(const Json& record, const string& fieldName)
{
    return record.find(fieldName) != record.end();
}

static void assertFieldExists(const Json& record, const string& fieldName)
{
    if (!checkIfFieldExists(record, fieldName))
    {
        std::stringstream out;
        out << record;
        throw std::logic_error("Field " + fieldName + " must be present in " + out.str());
    }
}

static void assertRecordIsArray(const Json& record)
{
    if (!record.is_array())
    {
        std::stringstream out;
        out << record;
        throw std::logic_error("Expected array but got this instead " + out.str());
    }
}

static void makeArray(Json& record)
{
    if (record.type() != Json::value_t::array)
    {
        record = Json::array({ record });
    }
}

static VariantTypeFromUser decodeVariantTypeFromUser(const string& encoding)
{
    if (encoding == "RareRepeat")
    {
        return VariantTypeFromUser::kRareRepeat;
    }
    if (encoding == "Repeat")
    {
        return VariantTypeFromUser::kCommonRepeat;
    }
    if (encoding == "SmallVariant")
    {
        return VariantTypeFromUser::kSmallVariant;
    }
    if (encoding == "SMN")
    {
        return VariantTypeFromUser::kSMN;
    }
    else
    {
        throw std::logic_error("Encountered invalid variant type: " + encoding);
    }
}

PlotThresholdAppliedTo decodePlotThresholdAppliedTo(const string& encoding)
{
    if (encoding == "ShortAllele")
    {
        return PlotThresholdAppliedTo::kShortAllele;
    }
    if (encoding == "LongAllele")
    {
        return PlotThresholdAppliedTo::kLongAllele;
    }
    throw std::logic_error("PlotReadVisualization 'If' field must be 'ShortAllele' or 'LongAllele', got: " + encoding);
}

PlotThresholdComparisonOp decodePlotThresholdComparisonOp(const string& encoding)
{
    if (encoding == "<")
    {
        return PlotThresholdComparisonOp::kLessThan;
    }
    if (encoding == "<=")
    {
        return PlotThresholdComparisonOp::kLessThanOrEqual;
    }
    if (encoding == "=" || encoding == "==")
    {
        return PlotThresholdComparisonOp::kEqual;
    }
    if (encoding == "!=" || encoding == "<>")
    {
        return PlotThresholdComparisonOp::kNotEqual;
    }
    if (encoding == ">=")
    {
        return PlotThresholdComparisonOp::kGreaterThanOrEqual;
    }
    if (encoding == ">")
    {
        return PlotThresholdComparisonOp::kGreaterThan;
    }
    throw std::logic_error("PlotReadVisualization 'Is' field must be '<', '<=', '=', '==', '!=', '<>', '>=', or '>', got: " + encoding);
}

std::vector<PlotReadVisualization> decodePlotReadVisualization(const Json& locusJson)
{
    std::vector<PlotReadVisualization> plotConditions;
    static const std::string plotReadVisualizationKey("PlotReadVisualization");
    if (checkIfFieldExists(locusJson, plotReadVisualizationKey))
    {
        const Json& record(locusJson[plotReadVisualizationKey]);
        if (!record.is_array())
        {
            std::stringstream out;
            out << record;
            throw std::logic_error(
                "Key '" + plotReadVisualizationKey + "' must be an array, observed value is '" + out.str() + "'");
        }
        plotConditions.reserve(record.size());
        for (const auto& conditionJson : record)
        {
            if (!conditionJson.is_object())
            {
                std::stringstream out;
                out << conditionJson;
                throw std::logic_error(
                    "Each element in '" + plotReadVisualizationKey + "' must be an object with 'If', 'Is', and 'Threshold' fields, got: " + out.str());
            }
            if (!checkIfFieldExists(conditionJson, "If") ||
                !checkIfFieldExists(conditionJson, "Is") ||
                !checkIfFieldExists(conditionJson, "Threshold"))
            {
                std::stringstream out;
                out << conditionJson;
                throw std::logic_error(
                    "Each element in '" + plotReadVisualizationKey + "' must have 'If', 'Is', and 'Threshold' fields, got: " + out.str());
            }
            PlotReadVisualization condition;
            condition.appliedTo = decodePlotThresholdAppliedTo(conditionJson["If"].get<string>());
            condition.op = decodePlotThresholdComparisonOp(conditionJson["Is"].get<string>());
            condition.threshold = conditionJson["Threshold"].get<int>();
            plotConditions.push_back(condition);
        }
    }
    return plotConditions;
}

static vector<string> generateIds(const std::string& locusId, const Json& variantRegionEncodings)
{
    if (variantRegionEncodings.size() == 1)
    {
        return { locusId };
    }

    vector<string> variantIds;
    for (const auto& regionEncoding : variantRegionEncodings)
    {
        variantIds.push_back(locusId + "_" + regionEncoding.get<string>());
    }

    return variantIds;
}

std::vector<std::string> decodeKnownMotifs(const Json& locusJson, const std::string& locusId)
{
    std::vector<std::string> knownMotifs;
    static const std::string knownMotifsKey("KnownMotifs");
    if (checkIfFieldExists(locusJson, knownMotifsKey))
    {
        const Json& record(locusJson[knownMotifsKey]);
        if (!record.is_array()
            || !std::all_of(record.begin(), record.end(), [](const Json& motif) { return motif.is_string(); }))
        {
            std::stringstream out;
            out << record;
            throw std::logic_error(
                "Key '" + knownMotifsKey + "' of locus " + locusId + " must be an array of strings, observed value is '"
                + out.str() + "'");
        }
        knownMotifs.reserve(record.size());
        for (const auto& motif : record)
        {
            knownMotifs.push_back(motif.get<string>());
        }
    }
    return knownMotifs;
}

// The repeat region of the RFC1 locus in Illumina's hg38 catalog, and its liftover (UCSC chain files) to hg19 and
// CHM13 v2.0, each with and without the "chr" prefix.
static const std::set<std::string> kRFC1ReferenceRegions = {
    "chr4:39348424-39348479", "4:39348424-39348479", // hg38, GRCh38
    "chr4:39350044-39350099", "4:39350044-39350099", // hg19, GRCh37
    "chr4:39318077-39318132", "4:39318077-39318132", // CHM13 v2.0
};

// Returns the value of a field that holds one string, either on its own or as the only element of an array, or ""
// if the field is missing or holds anything else.
static std::string getSingleString(const Json& locusJson, const string& fieldName)
{
    if (!checkIfFieldExists(locusJson, fieldName))
    {
        return "";
    }
    const Json& value = locusJson[fieldName];
    if (value.is_string())
    {
        return value.get<string>();
    }
    if (value.is_array() && value.size() == 1 && value[0].is_string())
    {
        return value[0].get<string>();
    }
    return "";
}

bool decodeUseRFC1MotifAnalysis(const Json& locusJson)
{
    const bool isRFC1Locus = getSingleString(locusJson, "LocusStructure") == "(AARRG)*"
        && getSingleString(locusJson, "VariantType") == "Repeat"
        && kRFC1ReferenceRegions.count(getSingleString(locusJson, "ReferenceRegion")) > 0;
    const auto rfc1MotifAnalysisField = locusJson.find("RFC1MotifAnalysis");
    const bool isTurnedOff = rfc1MotifAnalysisField != locusJson.end() && rfc1MotifAnalysisField->is_boolean()
        && !rfc1MotifAnalysisField->get<bool>();
    return isRFC1Locus && !isTurnedOff;
}

bool decodeIsInsidePseudoautosomalRegion(const Json& locusJson, const string& locusId, ChromType contigChromType)
{
    const auto field = locusJson.find("IsInsidePseudoautosomalRegion");
    if (field == locusJson.end())
    {
        return false;
    }
    if (!field->is_boolean())
    {
        throw std::runtime_error(
            "IsInsidePseudoautosomalRegion of locus " + locusId + " must be true or false, not " + field->dump());
    }
    // Only chrX loci can be marked. A reference whose chrY PARs are masked has no loci there, and in one whose chrY
    // PARs are not masked, marking the chrY copy would only add a second call of the same repeat from part of its reads.
    if (field->get<bool>() && contigChromType != ChromType::kX)
    {
        throw std::runtime_error(
            "Locus " + locusId + " has \"IsInsidePseudoautosomalRegion\": true, but is not on chrX");
    }
    return field->get<bool>();
}

// Off-target region discovery adds a second genotype for one Repeat variant of a locus. A locus with a RareRepeat or
// that lists OfftargetRegions is left out so the two kinds of off-target regions don't mix: at a RareRepeat, the fixed
// regions already count toward the regular genotype.
static bool canDiscoverOfftargetRegions(
    const Json& locusJson, const std::vector<VariantTypeFromUser>& variantTypes, size_t variantIndex)
{
    return variantTypes[variantIndex] == VariantTypeFromUser::kCommonRepeat
        && std::find(variantTypes.begin(), variantTypes.end(), VariantTypeFromUser::kRareRepeat) == variantTypes.end()
        && !checkIfFieldExists(locusJson, "OfftargetRegions");
}

std::optional<size_t> decodeDiscoverOfftargetRegions(
    const Json& locusJson, const string& locusId, const std::vector<VariantTypeFromUser>& variantTypes)
{
    const auto field = locusJson.find("DiscoverOfftargetRegions");
    if (field == locusJson.end() || (field->is_boolean() && !field->get<bool>()))
    {
        return std::nullopt;
    }
    if (field->is_boolean())
    {
        if (variantTypes.size() != 1 || !canDiscoverOfftargetRegions(locusJson, variantTypes, 0))
        {
            throw std::runtime_error("Locus " + locusId + " has \"DiscoverOfftargetRegions\": true, but only a locus "
                "with a single variant of type Repeat and no OfftargetRegions can have it. A locus with several "
                "variants can list one true or false per variant instead");
        }
        return 0;
    }
    if (!field->is_array() || field->size() != variantTypes.size()
        || !std::all_of(field->begin(), field->end(), [](const Json& value) { return value.is_boolean(); }))
    {
        throw std::runtime_error("DiscoverOfftargetRegions of locus " + locusId
            + " must be true, false, or a list of one true or false per variant, not " + field->dump());
    }
    std::optional<size_t> variantIndex;
    for (size_t index = 0; index != field->size(); ++index)
    {
        if (!(*field)[index].get<bool>())
        {
            continue;
        }
        if (variantIndex)
        {
            throw std::runtime_error(
                "DiscoverOfftargetRegions of locus " + locusId + " can be true for only one variant");
        }
        // LocusDescription keeps the index in one byte
        if (!canDiscoverOfftargetRegions(locusJson, variantTypes, index) || index > UINT8_MAX)
        {
            throw std::runtime_error("DiscoverOfftargetRegions of locus " + locusId + " is true for variant "
                + std::to_string(index + 1) + ", but only a Repeat variant (one of the first 256) at a locus with no "
                "RareRepeat and no OfftargetRegions can have it");
        }
        variantIndex = index;
    }
    return variantIndex;
}

/// \brief Translate a single locus from the catalog file json structure into an intermediate locus configuration
///
static LocusDescription loadLocusDescription(
    Json& locusJson, const ReferenceContigInfo& contigInfo, const ProgramParameters& params)
{
    assertFieldExists(locusJson, "LocusId");
    std::string locusId = locusJson["LocusId"].get<string>();

    std::vector<GenomicRegion> referenceRegions;
    assertFieldExists(locusJson, "ReferenceRegion");
    makeArray(locusJson["ReferenceRegion"]);
    referenceRegions.reserve(locusJson["ReferenceRegion"].size());
    for (const auto& encoding : locusJson["ReferenceRegion"])
    {
        GenomicRegion region = decode(contigInfo, encoding.get<string>());
        referenceRegions.push_back(region);
    }

    if (referenceRegions.empty()) {
        throw std::runtime_error("No ReferenceRegion specified for locus " + locusId);
    }

    assertFieldExists(locusJson, "LocusStructure");
    std::string locusStructure = locusJson["LocusStructure"].get<string>();

    std::vector<VariantTypeFromUser> variantTypesFromUser;
    assertFieldExists(locusJson, "VariantType");
    makeArray(locusJson["VariantType"]);
    variantTypesFromUser.reserve(locusJson["VariantType"].size());
    for (const auto& encoding : locusJson["VariantType"])
    {
        variantTypesFromUser.push_back(decodeVariantTypeFromUser(encoding.get<string>()));
    }

    std::vector<GenomicRegion> targetRegions;
    if (checkIfFieldExists(locusJson, "TargetRegion"))
    {
        makeArray(locusJson["TargetRegion"]);
        targetRegions.reserve(locusJson["TargetRegion"].size());
        for (const auto& locusEncoding : locusJson["TargetRegion"])
        {
            GenomicRegion region = decode(contigInfo, locusEncoding.get<string>());
            targetRegions.push_back(region);
        }
    }

    std::vector<std::string> variantIds;
    if (checkIfFieldExists(locusJson, "VariantId"))
    {
        makeArray(locusJson["VariantId"]);
        variantIds.reserve(locusJson["VariantId"].size());
        for (const auto& variantId : locusJson["VariantId"])
        {
            variantIds.push_back(variantId.get<string>());
        }
    }
    else
    {
        variantIds = generateIds(locusId, locusJson["ReferenceRegion"]);
    }

    std::vector<GenomicRegion> offtargetRegions;
    if (checkIfFieldExists(locusJson, "OfftargetRegions"))
    {
        offtargetRegions.reserve(locusJson["OfftargetRegions"].size());
        assertRecordIsArray(locusJson["OfftargetRegions"]);
        // A region on a contig the reads file lacks (e.g. a decoy contig) can hold no reads, so it is dropped rather
        // than skipping the whole locus the way a missing ReferenceRegion contig does
        std::vector<std::string> droppedRegions;
        for (const auto& locusEncoding : locusJson["OfftargetRegions"])
        {
            try
            {
                offtargetRegions.push_back(decode(contigInfo, locusEncoding.get<string>()));
            }
            catch (const MissingContigError&)
            {
                droppedRegions.push_back(locusEncoding.get<string>());
            }
        }
        if (!droppedRegions.empty())
        {
            spdlog::warn(
                "Locus {}: ignoring {} of {} OfftargetRegions on contigs missing from the reads file: {}", locusId,
                droppedRegions.size(), locusJson["OfftargetRegions"].size(), boost::algorithm::join(droppedRegions, ", "));
        }
    }

    std::optional<double> errorRate;
    if (checkIfFieldExists(locusJson, "ErrorRate"))
    {
        errorRate = locusJson["ErrorRate"].get<double>();
    }

    std::optional<double> likelihoodRatioThreshold;
    if (checkIfFieldExists(locusJson, "LikelihoodRatioThreshold"))
    {
        likelihoodRatioThreshold = locusJson["LikelihoodRatioThreshold"].get<double>();
    }

    std::optional<double> minimalLocusCoverage;
    if (checkIfFieldExists(locusJson, "MinimalLocusCoverage"))
    {
        minimalLocusCoverage = locusJson["MinimalLocusCoverage"].get<double>();
    }

    const bool useRFC1MotifAnalysis = decodeUseRFC1MotifAnalysis(locusJson);

    std::vector<PlotReadVisualization> plotConditions = decodePlotReadVisualization(locusJson);

    std::vector<std::string> knownMotifs = decodeKnownMotifs(locusJson, locusId);

    // The catalog field is validated even when --disable-offtarget-discovery overrides it. --discover-offtarget-regions
    // adds discovery only at loci with a single variant: at a locus with several, a catalog list picks the repeat.
    std::optional<size_t> offtargetDiscoveryVariantIndex
        = decodeDiscoverOfftargetRegions(locusJson, locusId, variantTypesFromUser);
    if (params.disableOfftargetDiscovery())
    {
        offtargetDiscoveryVariantIndex.reset();
    }
    else if (!offtargetDiscoveryVariantIndex && params.discoverOfftargetRegions() && variantTypesFromUser.size() == 1
        && canDiscoverOfftargetRegions(locusJson, variantTypesFromUser, 0))
    {
        offtargetDiscoveryVariantIndex = 0;
    }

    // Define known fields that ExpansionHunter processes
    static const std::set<std::string> knownFields = {
        "LocusId", "ReferenceRegion", "LocusStructure", "VariantType",
        "TargetRegion", "VariantId", "OfftargetRegions", "ErrorRate",
        "LikelihoodRatioThreshold", "MinimalLocusCoverage",
        "RFC1MotifAnalysis", "PlotReadVisualization", "KnownMotifs", "IsInsidePseudoautosomalRegion",
        "DiscoverOfftargetRegions"
    };

    // Capture any extra fields not in the known set. Only needed when --copy-catalog-fields is set;
    // otherwise these are never written to the output, so walking every field of every parsed locus
    // (the whole catalog, before region filtering) just to discard the result is wasted work.
    Json extraFields;
    if (params.copyCatalogFields()) {
        for (auto it = locusJson.begin(); it != locusJson.end(); ++it) {
            if (knownFields.find(it.key()) == knownFields.end()) {
                extraFields[it.key()] = it.value();
            }
        }
    }

    const int64_t kExtensionLength = params.heuristics().regionExtensionLength();
    const auto firstReferenceRegion = referenceRegions.front();
    const auto lastReferenceRegion = referenceRegions.back();

    const ChromType contigChromType = contigInfo.getChromType(firstReferenceRegion.contigIndex());
    const ChromType chromType = decodeIsInsidePseudoautosomalRegion(locusJson, locusId, contigChromType)
        ? ChromType::kPseudoautosomalRegion
        : contigChromType;
    const int32_t locusContigIndex = firstReferenceRegion.contigIndex();
    const int64_t locusAndFlanksStart = firstReferenceRegion.start() - kExtensionLength;
    const int64_t locusAndFlanksEnd = lastReferenceRegion.end() + kExtensionLength;
    const int64_t locusWithoutFlanksStart = firstReferenceRegion.start();
    const int64_t locusWithoutFlanksEnd = lastReferenceRegion.end();


    return LocusDescription(
        locusId,
        chromType,
        locusStructure,
        locusContigIndex,
        locusAndFlanksStart,
        locusAndFlanksEnd,
        locusWithoutFlanksStart,
        locusWithoutFlanksEnd,
        useRFC1MotifAnalysis,
        variantIds,
        referenceRegions,
        targetRegions,
        offtargetRegions,
        variantTypesFromUser,
        errorRate,
        likelihoodRatioThreshold,
        minimalLocusCoverage,
        plotConditions,
        extraFields,
        knownMotifs,
        offtargetDiscoveryVariantIndex
    );
}


/// \brief Extract the next JSON object from a stream, handling nested braces
///
/// Returns true if an object was found, false if end of array/stream reached
static bool extractNextJsonObject(std::istream& stream, std::string& objectStr)
{
    objectStr.clear();

    // Read through the streambuf directly (sbumpc) rather than std::istream::get(), which constructs
    // a formatting sentry on every single call. For a multi-million-locus catalog this char-by-char
    // sentry overhead dominates catalog-load time; sbumpc reads the exact same bytes with no sentry.
    std::streambuf* const sb = stream.rdbuf();
    std::streambuf::int_type ci;
    const std::streambuf::int_type eof = std::char_traits<char>::eof();

    // Skip whitespace and commas to find the start of next object or end of array
    while ((ci = sb->sbumpc()) != eof) {
        const char c = static_cast<char>(ci);
        if (c == '{') {
            break;  // Found start of object
        }
        if (c == ']') {
            return false;  // End of array
        }
        // Skip whitespace, commas, and array start bracket
        if (c == '[' || c == ',' || std::isspace(static_cast<unsigned char>(c))) {
            continue;
        }
        // Unexpected character
        throw std::runtime_error("Unexpected character in JSON array: " + std::string(1, c));
    }

    if (ci == eof) {
        // Reached EOF without finding either the start of the next object or the closing ']' of the array
        // — the file is truncated.
        throw std::runtime_error("Unexpected end of input in catalog JSON: stream ended before closing ']'");
    }

    // Now parse the complete object, tracking brace depth
    objectStr = "{";
    int braceDepth = 1;
    bool inString = false;
    bool escape = false;

    // NOTE: braceDepth must be tested BEFORE stream.get(c). Otherwise get() runs once more after the
    // closing '}' drops braceDepth to 0, consuming (and discarding) the next character. For a minified
    // array such as `[{...},{...}]` (the default json.dump output) that extra character is the closing
    // ']', so the next call hits EOF and throws even though the catalog is well-formed.
    while (braceDepth > 0 && (ci = sb->sbumpc()) != eof) {
        const char c = static_cast<char>(ci);
        objectStr += c;

        if (escape) {
            escape = false;
            continue;
        }

        if (c == '\\' && inString) {
            escape = true;
            continue;
        }

        if (c == '"') {
            inString = !inString;
            continue;
        }

        if (!inString) {
            if (c == '{') {
                braceDepth++;
            } else if (c == '}') {
                braceDepth--;
            }
        }
    }

    if (braceDepth != 0) {
        throw std::runtime_error(
            "Unexpected end of input in catalog JSON: stream ended mid-object (braceDepth="
            + std::to_string(braceDepth) + ")");
    }

    return true;
}


void printMessageIfLocusArgNotFullyProcessed(
	vector<std::string>& locusIdsFromArg, vector<std::string>& processedLocusIds, const std::string& locusArg) {

    if (!locusIdsFromArg.empty() && processedLocusIds.size() < locusIdsFromArg.size()) {
        if (processedLocusIds.size() == 0) {
            if (locusIdsFromArg.size() > 1) {
                spdlog::error("ERROR: --locus arg: none of the locus ids {} were found in the catalog", locusArg);
            } else {
                spdlog::error("ERROR: --locus arg: {} not found in the catalog", locusArg);
            }
        } else {
            std::string message = "";
            int i = 0;
            for (const auto& locusId : locusIdsFromArg) {
                if (std::find(processedLocusIds.begin(), processedLocusIds.end(), locusId) == processedLocusIds.end()) {
                    if (i > 0) {
                        message += ", ";
                    }
                    message += locusId;
                    i += 1;
                }
            }
            if (i > 1) {
                spdlog::warn("WARNING: --locus arg: {} locus ids were not found in the catalog: {}", i, message);
            } else {
                spdlog::warn("WARNING: --locus arg: 1 locus id was not found in the catalog: {}", message);
            }
        }
    }
}


RegionCatalog convertLocusDescriptionsToLocusSpecs(
    LocusDescriptionCatalog& locusDescriptionCatalog, const HeuristicParameters& heuristicParams,
    Reference& reference)
{
    RegionCatalog catalog;
    catalog.reserve(locusDescriptionCatalog.size());
    for (auto& locusDescription : locusDescriptionCatalog)
    {
        try {
            LocusSpecification locusSpec = decodeLocusSpecification(locusDescription, reference, heuristicParams, true);
            catalog.emplace_back(std::move(locusSpec));
        }
        catch (const std::exception& e)
        {
            std::cout << "Error on locus spec " + locusDescription.locusId() + ": " + e.what() << std::endl;
        }
    }

    return catalog;
}


void sortAndFilterCatalog(
	LocusDescriptionCatalog& locusDescriptionCatalog, const ProgramParameters& programParams, const Reference& reference)

{
	switch (programParams.sortCatalogBy()) {
		case SortCatalogBy::kPosition: {
			spdlog::info("Sorting catalog by genomic coordinates");
			auto sortComparator = [](const LocusDescription& a, const LocusDescription& b) {
				return std::make_tuple(a.locusContigIndex(), a.locusAndFlanksStart(), a.locusAndFlanksEnd())
					< std::make_tuple(b.locusContigIndex(), b.locusAndFlanksStart(), b.locusAndFlanksEnd());
			};
			std::sort(locusDescriptionCatalog.begin(), locusDescriptionCatalog.end(), sortComparator);
			break;
		}
		case SortCatalogBy::kLocusId: {
			spdlog::info("Sorting catalog alphabetically by LocusId");
			auto sortComparator = [](
				const LocusDescription& a, const LocusDescription& b
			) {
				return a.locusId() < b.locusId();
			};
			std::sort(locusDescriptionCatalog.begin(), locusDescriptionCatalog.end(), sortComparator);
			break;
		}
		case SortCatalogBy::kNone:
			// No sorting needed
			break;
	}

    //if specified, apply the program.interval (which is a string like "chr1:1241251-64542152" or just "chr1" or "1") to the locusDescriptionCatalog
    if (programParams.region().size() > 0) {
        const std::string& regionStr = programParams.region();

        // Check if region contains a colon (full region string) or is just a chromosome name
        if (regionStr.find(':') != std::string::npos) {
            // Full region string: chr:start-end
            const graphtools::ReferenceInterval interval = graphtools::ReferenceInterval::parseRegion(regionStr);
            int32_t intervalContigIndex;
            try {
                intervalContigIndex = reference.contigInfo().getContigId(interval.contig);
            } catch (const MissingContigError&) {
                throw std::invalid_argument(interval.contig + " is not a valid contig name in the reference");
            }

            // Region filter on locusAndFlanks (flank-extended) coordinates. Note loadLocusDescriptions already
            // applied a stricter locusWithoutFlanks (core) region filter before calling this, so for the region
            // case this broader pass is effectively redundant for any locus that survived the early filter.
            locusDescriptionCatalog.erase(
                std::remove_if(
                    locusDescriptionCatalog.begin(), locusDescriptionCatalog.end(),
                    [&interval, &intervalContigIndex](const LocusDescription& locusDescription) {
                        return locusDescription.locusContigIndex() != intervalContigIndex ||
                            locusDescription.locusAndFlanksEnd() <= interval.start ||
                            locusDescription.locusAndFlanksStart() >= interval.end;
                    }),
                locusDescriptionCatalog.end());
        } else {
            // Chromosome-only: filter to just that chromosome
            int32_t chromContigIndex;
            try {
                chromContigIndex = reference.contigInfo().getContigId(regionStr);
            } catch (const MissingContigError&) {
                throw std::invalid_argument(regionStr + " is not a valid contig name in the reference");
            }

            locusDescriptionCatalog.erase(
                std::remove_if(
                    locusDescriptionCatalog.begin(), locusDescriptionCatalog.end(),
                    [&chromContigIndex](const LocusDescription& locusDescription) {
                        return locusDescription.locusContigIndex() != chromContigIndex;
                    }),
                locusDescriptionCatalog.end());
        }
    }

    // discard the first userParams.startWith() loci
    if (programParams.startWith() > 0 ) {
        if (programParams.startWith() >= locusDescriptionCatalog.size()) {
            spdlog::warn("startWith value " + add_commas_at_thousands(programParams.startWith()) +
                " is greater than the number of loci (" + add_commas_at_thousands(locusDescriptionCatalog.size()) +
                "). Nothing to analyze.");
            locusDescriptionCatalog.clear();
            return;
        }
        locusDescriptionCatalog.erase(locusDescriptionCatalog.begin(), locusDescriptionCatalog.begin() + programParams.startWith());
    }

    if (programParams.nLoci() > 0 && programParams.nLoci() < locusDescriptionCatalog.size()) {
        locusDescriptionCatalog.erase(locusDescriptionCatalog.begin() + programParams.nLoci(), locusDescriptionCatalog.end());
    }

    if (programParams.startWith() > 0 || programParams.nLoci() > 0) {
		spdlog::info("Kept {} loci after applying --start-with {} and -n {}",
		add_commas_at_thousands(locusDescriptionCatalog.size()), programParams.startWith(), programParams.nLoci());
	}
}


LocusDescriptionCatalog loadLocusDescriptions(const ProgramParameters& params, const Reference& reference)
{
    const std::string catalogPath = params.inputPaths().catalog();

    vector<std::string> locusIdsFromArg;
    if (!params.locus().empty()) {
        boost::split(locusIdsFromArg, params.locus(), boost::is_any_of(","));
    }

    // Set up early filtering by region if specified (to avoid allocating memory for filtered loci)
    std::optional<int32_t> filterContigIndex;
    std::optional<int64_t> filterStart;
    std::optional<int64_t> filterEnd;
    if (!params.region().empty()) {
        const std::string& regionStr = params.region();
        if (regionStr.find(':') != std::string::npos) {
            // Full region string: chr:start-end
            const graphtools::ReferenceInterval interval = graphtools::ReferenceInterval::parseRegion(regionStr);
            try {
                filterContigIndex = reference.contigInfo().getContigId(interval.contig);
            } catch (const MissingContigError&) {
                throw std::invalid_argument(interval.contig + " is not a valid contig name in the reference");
            }
            filterStart = interval.start;
            filterEnd = interval.end;
        } else {
            // Just chromosome name. getContigId internally retries with the alternative chr/non-chr form.
            try {
                filterContigIndex = reference.contigInfo().getContigId(regionStr);
            } catch (const std::logic_error&) {
                throw std::invalid_argument(regionStr + " is not a valid contig name in the reference");
            }
        }
    }

    LocusDescriptionCatalog catalog;
    vector<std::string> processedLocusIds;
    const auto& contigInfo = reference.contigInfo();
    std::string objectStr;
    size_t totalParsed = 0;
    size_t keptAfterFilter = 0;

    auto parseLociFromStream = [&](std::istream& stream) {
        while (extractNextJsonObject(stream, objectStr)) {
            totalParsed++;
            Json locusJson = Json::parse(objectStr);

            // Early filter by locus ID if specified
            if (!locusIdsFromArg.empty()) {
                assertFieldExists(locusJson, "LocusId");
                std::string currentLocusId = locusJson["LocusId"].get<string>();
                if (std::find(locusIdsFromArg.begin(), locusIdsFromArg.end(), currentLocusId) == locusIdsFromArg.end()) {
                    continue;
                }
                processedLocusIds.push_back(currentLocusId);
            }

            std::optional<LocusDescription> maybeLocusDescription;
            try
            {
                maybeLocusDescription.emplace(loadLocusDescription(locusJson, contigInfo, params));
            }
            catch (const MissingContigError& e)
            {
                // A locus referencing a contig that is absent from the reference is skipped with a warning
                // rather than aborting the whole run (e.g. catalog entries on alt contigs like chr1_KQ031383v1_fix).
                spdlog::warn("Skipping locus: {}", e.what());
                continue;
            }
            LocusDescription locusDescription = std::move(*maybeLocusDescription);

            // Early filter by region if specified
            if (filterContigIndex.has_value()) {
                if (locusDescription.locusContigIndex() != *filterContigIndex) {
                    continue;
                }
                if (filterStart.has_value() && filterEnd.has_value()) {
                    // Authoritative region filter: uses locusWithoutFlanks (core, non-extended) coordinates.
                    // sortAndFilterCatalog later applies a second, broader locusAndFlanks-based region filter,
                    // but since this core filter is stricter and runs first, it governs which loci are kept.
                    if (locusDescription.locusWithoutFlanksEnd() <= *filterStart ||
                        locusDescription.locusWithoutFlanksStart() >= *filterEnd) {
                        continue;
                    }
                }
            }

            // The full genotyper builds its locus graph from regionExtensionLength bases of reference on each side of
            // the locus, so a locus closer than that to either end of its contig can't be genotyped in any mode
            const int32_t contigIndex = locusDescription.locusContigIndex();
            if (locusDescription.locusAndFlanksStart() < 0
                || locusDescription.locusAndFlanksEnd() > contigInfo.getContigSize(contigIndex)) {
                spdlog::warn(
                    "Skipping locus {}: it is less than {} bp (--region-extension-length) from the end of {}",
                    locusDescription.locusId(), params.heuristics().regionExtensionLength(),
                    contigInfo.getContigName(contigIndex));
                continue;
            }

            keptAfterFilter++;
            catalog.emplace_back(std::move(locusDescription));
        }
    };

    if (boost::algorithm::ends_with(catalogPath, "gz"))
    {
        // For gzipped files, we need to decompress to a stream first
        std::ifstream binaryInputStream(catalogPath.c_str(), std::ios::binary);
        if (!binaryInputStream.is_open()) {
            throw std::runtime_error("Failed to open catalog file " + catalogPath);
        }
        boost::iostreams::filtering_istreambuf bufferedInputStream;
        bufferedInputStream.push(boost::iostreams::gzip_decompressor());
        bufferedInputStream.push(binaryInputStream);
        std::istream decompressedStream(&bufferedInputStream);

        parseLociFromStream(decompressedStream);
    }
    else
    {
        std::ifstream inputStream(catalogPath.c_str());
        if (!inputStream.is_open()) {
            throw std::runtime_error("Failed to open catalog file " + catalogPath);
        }

        parseLociFromStream(inputStream);
    }

    if (filterContigIndex.has_value()) {
        spdlog::info("Parsed {} loci, kept {} after region filter", add_commas_at_thousands(totalParsed), add_commas_at_thousands(keptAfterFilter));
    } else {
        spdlog::info("Parsed {} loci", add_commas_at_thousands(totalParsed));
    }

    printMessageIfLocusArgNotFullyProcessed(locusIdsFromArg, processedLocusIds, params.locus());

    sortAndFilterCatalog(catalog, params, reference);

    // Duplicate LocusIds break JSON object keys, BamletWriter's per-locus GraphReferenceMapping table,
    // --resume checkpoint tracking, and downstream multisample merges. Checking via sorted string_views
    // uses one contiguous temporary buffer (no per-entry hash nodes) and frees it immediately.
    if (catalog.size() > 1)
    {
        std::vector<std::string_view> locusIds;
        locusIds.reserve(catalog.size());
        for (const auto& locus : catalog)
        {
            locusIds.emplace_back(locus.locusId());
        }
        std::sort(locusIds.begin(), locusIds.end());
        const auto duplicateIt = std::adjacent_find(locusIds.begin(), locusIds.end());
        if (duplicateIt != locusIds.end())
        {
            throw std::runtime_error(
                "Duplicate LocusId '" + std::string(*duplicateIt) + "' in variant catalog " + catalogPath);
        }
    }

    return catalog;
}

}
