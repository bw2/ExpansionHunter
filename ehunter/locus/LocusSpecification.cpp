//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Egor Dolzhenko <edolzhenko@illumina.com>,
//         Mitch Bekritsky <mbekritsky@illumina.com>, Richard Shaw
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

#include "locus/LocusSpecification.hh"

#include <algorithm>
#include <cassert>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "spdlog/spdlog.h"
#include "thirdparty/json/json.hpp"

#include "core/Common.hh"
#include "core/Reference.hh"

using boost::optional;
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
LocusSpecification::LocusSpecification(
    RegionId locusId, ChromType typeOfChromLocusLocatedOn, std::vector<GenomicRegion> targetReadExtractionRegions,
    graphtools::Graph regionGraph, NodeToRegionAssociation referenceRegions, GenotyperParameters genotyperParams,
    const bool useRFC1MotifAnalysis,
    std::vector<PlotReadVisualization> plotConditions,
    std::optional<nlohmann::json> extraFields,
    std::vector<std::string> knownMotifs)
    : locusId_(std::move(locusId))
    , typeOfChromLocusLocatedOn_(typeOfChromLocusLocatedOn)
    , targetReadExtractionRegions_(std::move(targetReadExtractionRegions))
    , regionGraph_(std::move(regionGraph))
    , referenceRegions_(std::move(referenceRegions))
    , parameters_(std::move(genotyperParams))
    , useRFC1MotifAnalysis_(useRFC1MotifAnalysis)
    , plotConditions_(std::move(plotConditions))
    , extraFields_(std::move(extraFields))
    , knownMotifs_(std::move(knownMotifs))
{
}

void LocusSpecification::addVariantSpecification(
    std::string id, VariantClassification classification, GenomicRegion referenceLocus, vector<NodeId> nodes,
    optional<NodeId> refNode, double referenceRepeatPurity)
{
    variantSpecs_.emplace_back(
        std::move(id), classification, std::move(referenceLocus), std::move(nodes), refNode, referenceRepeatPurity);
}

const VariantSpecification& LocusSpecification::getVariantSpecById(const std::string& variantSpecId) const
{
    for (const auto& variantSpec : variantSpecs_)
    {
        if (variantSpec.id() == variantSpecId)
        {
            return variantSpec;
        }
    }

    throw std::logic_error("There is no variant " + variantSpecId + " in locus " + locusId_);
}

bool LocusSpecification::requiresGenomeWideDepth() const
{
    for (const auto& variantSpec : variantSpecs_)
    {
        if (variantSpec.classification().subtype == VariantSubtype::kSMN)
        {
            return true;
        }
    }

    return false;
}

bool LocusSpecification::usesOfftargetRegions() const
{
    return !offtargetReadExtractionRegions_.empty()
        && std::any_of(variantSpecs_.begin(), variantSpecs_.end(), [](const VariantSpecification& variantSpec) {
               return variantSpec.classification().subtype == VariantSubtype::kRareRepeat;
           });
}

std::ostream& operator<<(std::ostream& out, const LocusDescription& locusDescription)
{
	out << "[" << locusDescription.locusId() << ": " << (locusDescription.locusContigIndex()+1) << ":" << locusDescription.locusAndFlanksStart() << "-" << locusDescription.locusAndFlanksEnd() << "]";

	return out;
}

// Two strings plus 48 bytes of coordinates, packed small fields and the extended-fields pointer: 96 bytes with
// libc++ (24-byte std::string), 112 bytes with libstdc++ (32-byte std::string).
static_assert(
    sizeof(LocusDescription) <= 2 * sizeof(std::string) + 48, "LocusDescription should remain compact");

LocusDescription::LocusDescription(
    std::string locusId, ChromType chromType, std::string locusStructure,
    int32_t locusContigIndex,
    int64_t locusAndFlanksStart, int64_t locusAndFlanksEnd,
    int64_t locusWithoutFlanksStart, int64_t locusWithoutFlanksEnd,
    bool useRFC1MotifAnalysis,
    std::vector<std::string> variantIds, std::vector<GenomicRegion> referenceRegions,
    std::vector<GenomicRegion> targetRegions, std::vector<GenomicRegion> offtargetRegions,
    std::vector<VariantTypeFromUser> variantTypesFromUser,
    std::optional<double> errorRate, std::optional<double> likelihoodRatioThreshold,
    std::optional<double> minLocusCoverage,
    std::vector<PlotReadVisualization> plotConditions,
    std::optional<nlohmann::json> extraFields,
    std::vector<std::string> knownMotifs,
    std::optional<size_t> offtargetDiscoveryVariantIndex)
    : locusId_(std::move(locusId))
    , locusStructure_(std::move(locusStructure))
    , locusAndFlanksStart_(locusAndFlanksStart)
    , locusAndFlanksEnd_(locusAndFlanksEnd)
    , locusWithoutFlanksStart_(locusWithoutFlanksStart)
    , locusWithoutFlanksEnd_(locusWithoutFlanksEnd)
    , locusContigIndex_(locusContigIndex)
    , chromType_(static_cast<uint8_t>(chromType))
    , singleVariantType_(0)
    , flags_((useRFC1MotifAnalysis ? kUseRFC1MotifAnalysis : 0)
          | (offtargetDiscoveryVariantIndex ? kDiscoverOfftargetRegions : 0))
    , offtargetDiscoveryVariantIndex_(static_cast<uint8_t>(offtargetDiscoveryVariantIndex.value_or(0)))
{
    auto ensureExtended = [&]() -> ExtendedFields& {
        if (!extended_)
        {
            extended_ = std::make_unique<ExtendedFields>();
        }
        return *extended_;
    };

    if (variantIds.size() == 1 && variantIds[0] == locusId_)
    {
        flags_ |= kHasSingleDefaultVariantId;
    }
    else if (!variantIds.empty())
    {
        ensureExtended().variantIds = std::move(variantIds);
    }

    if (referenceRegions.size() == 1
        && referenceRegions[0].contigIndex() == locusContigIndex_
        && referenceRegions[0].start() == locusWithoutFlanksStart_
        && referenceRegions[0].end() == locusWithoutFlanksEnd_)
    {
        flags_ |= kHasSingleDefaultRefRegion;
    }
    else if (!referenceRegions.empty())
    {
        ensureExtended().referenceRegions = std::move(referenceRegions);
    }

    if (!targetRegions.empty())
    {
        ensureExtended().targetRegions = std::move(targetRegions);
    }

    if (variantTypesFromUser.size() == 1)
    {
        flags_ |= kHasSingleVariantType;
        singleVariantType_ = static_cast<uint8_t>(variantTypesFromUser[0]);
    }
    else if (variantTypesFromUser.size() > 1)
    {
        ensureExtended().variantTypesFromUser = std::move(variantTypesFromUser);
    }

    if (!offtargetRegions.empty())
    {
        ensureExtended().offtargetRegions = std::move(offtargetRegions);
    }
    if (errorRate.has_value())
    {
        ensureExtended().errorRate = errorRate;
    }
    if (likelihoodRatioThreshold.has_value())
    {
        ensureExtended().likelihoodRatioThreshold = likelihoodRatioThreshold;
    }
    if (minLocusCoverage.has_value())
    {
        ensureExtended().minLocusCoverage = minLocusCoverage;
    }
    if (!plotConditions.empty())
    {
        ensureExtended().plotConditions = std::move(plotConditions);
    }
    // The catalog loader passes a null value when there are no extra fields to copy.
    if (extraFields.has_value() && !extraFields->empty())
    {
        ensureExtended().extraFields = std::move(extraFields);
    }
    if (!knownMotifs.empty())
    {
        ensureExtended().knownMotifs = std::move(knownMotifs);
    }
}

LocusDescription::LocusDescription(const LocusDescription& other)
    : locusId_(other.locusId_)
    , locusStructure_(other.locusStructure_)
    , locusAndFlanksStart_(other.locusAndFlanksStart_)
    , locusAndFlanksEnd_(other.locusAndFlanksEnd_)
    , locusWithoutFlanksStart_(other.locusWithoutFlanksStart_)
    , locusWithoutFlanksEnd_(other.locusWithoutFlanksEnd_)
    , locusContigIndex_(other.locusContigIndex_)
    , chromType_(other.chromType_)
    , singleVariantType_(other.singleVariantType_)
    , flags_(other.flags_)
    , offtargetDiscoveryVariantIndex_(other.offtargetDiscoveryVariantIndex_)
    , extended_(other.extended_ ? std::make_unique<ExtendedFields>(*other.extended_) : nullptr)
{
}

LocusDescription& LocusDescription::operator=(const LocusDescription& other)
{
    if (this != &other)
    {
        *this = LocusDescription(other);
    }
    return *this;
}

size_t LocusDescription::numReferenceRegions() const
{
    if (flags_ & kHasSingleDefaultRefRegion)
    {
        return 1;
    }
    return extended_ ? extended_->referenceRegions.size() : 0;
}

GenomicRegion LocusDescription::referenceRegion(size_t index) const
{
    if (flags_ & kHasSingleDefaultRefRegion)
    {
        if (index == 0)
        {
            return GenomicRegion(locusContigIndex_, locusWithoutFlanksStart_, locusWithoutFlanksEnd_);
        }
        throw std::out_of_range("LocusDescription::referenceRegion index out of range");
    }
    if (extended_)
    {
        return extended_->referenceRegions.at(index);
    }
    throw std::out_of_range("LocusDescription::referenceRegion index out of range");
}

const std::string& LocusDescription::variantId(size_t index) const
{
    if (flags_ & kHasSingleDefaultVariantId)
    {
        if (index == 0)
        {
            return locusId_;
        }
        throw std::out_of_range("LocusDescription::variantId index out of range");
    }
    if (extended_)
    {
        return extended_->variantIds.at(index);
    }
    throw std::out_of_range("LocusDescription::variantId index out of range");
}

std::vector<GenomicRegion> LocusDescription::referenceRegions() const
{
    if (flags_ & kHasSingleDefaultRefRegion)
    {
        return { GenomicRegion(locusContigIndex_, locusWithoutFlanksStart_, locusWithoutFlanksEnd_) };
    }
    return extended_ ? extended_->referenceRegions : std::vector<GenomicRegion>();
}

const std::vector<GenomicRegion>& LocusDescription::targetRegions() const
{
    static const std::vector<GenomicRegion> kEmpty;
    return extended_ ? extended_->targetRegions : kEmpty;
}

const std::vector<GenomicRegion>& LocusDescription::offtargetRegions() const
{
    static const std::vector<GenomicRegion> kEmpty;
    return extended_ ? extended_->offtargetRegions : kEmpty;
}

const std::vector<VariantTypeFromUser>& LocusDescription::variantTypesFromUser() const
{
    if (flags_ & kHasSingleVariantType)
    {
        static const std::vector<VariantTypeFromUser> kRare = { VariantTypeFromUser::kRareRepeat };
        static const std::vector<VariantTypeFromUser> kCommon = { VariantTypeFromUser::kCommonRepeat };
        static const std::vector<VariantTypeFromUser> kSmall = { VariantTypeFromUser::kSmallVariant };
        static const std::vector<VariantTypeFromUser> kSMN = { VariantTypeFromUser::kSMN };
        switch (static_cast<VariantTypeFromUser>(singleVariantType_))
        {
        case VariantTypeFromUser::kRareRepeat:
            return kRare;
        case VariantTypeFromUser::kCommonRepeat:
            return kCommon;
        case VariantTypeFromUser::kSmallVariant:
            return kSmall;
        case VariantTypeFromUser::kSMN:
            return kSMN;
        }
    }
    static const std::vector<VariantTypeFromUser> kEmpty;
    return extended_ ? extended_->variantTypesFromUser : kEmpty;
}

const std::optional<double>& LocusDescription::errorRate() const
{
    static const std::optional<double> kEmpty = std::nullopt;
    return extended_ ? extended_->errorRate : kEmpty;
}

const std::optional<double>& LocusDescription::likelihoodRatioThreshold() const
{
    static const std::optional<double> kEmpty = std::nullopt;
    return extended_ ? extended_->likelihoodRatioThreshold : kEmpty;
}

const std::optional<double>& LocusDescription::minLocusCoverage() const
{
    static const std::optional<double> kEmpty = std::nullopt;
    return extended_ ? extended_->minLocusCoverage : kEmpty;
}

const std::vector<PlotReadVisualization>& LocusDescription::plotConditions() const
{
    static const std::vector<PlotReadVisualization> kEmpty;
    return extended_ ? extended_->plotConditions : kEmpty;
}

const std::optional<nlohmann::json>& LocusDescription::extraFields() const
{
    static const std::optional<nlohmann::json> kEmpty = std::nullopt;
    return extended_ ? extended_->extraFields : kEmpty;
}

const std::vector<std::string>& LocusDescription::knownMotifs() const
{
    static const std::vector<std::string> kEmpty;
    return extended_ ? extended_->knownMotifs : kEmpty;
}

}
