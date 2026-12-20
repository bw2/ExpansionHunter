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

#pragma once

#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include <optional>

#include <boost/optional.hpp>

#include "graphcore/Graph.hh"
#include "thirdparty/json/json.hpp"

#include "core/Common.hh"
#include "core/GenomicRegion.hh"
#include "core/Reference.hh"
#include "locus/VariantSpecification.hh"

namespace ehunter
{

// Plot policy determines whether read visualizations are generated for a locus
enum class PlotPolicy {
    kAll,           // Generate read visualizations for all loci (--plot-all)
    kNone,          // Don't generate any read visualizations (--disable-all-plots)
    kConditional    // Generate based on plotConditions_ (default)
};

// Enums for plot conditions
enum class PlotThresholdAppliedTo { kShortAllele, kLongAllele };
enum class PlotThresholdComparisonOp {
    kLessThan,
    kLessThanOrEqual,
    kEqual,
    kNotEqual,
    kGreaterThanOrEqual,
    kGreaterThan
};

// Single plot condition for conditional image generation
struct PlotReadVisualization {
    PlotThresholdAppliedTo appliedTo;    // Which allele to compare
    PlotThresholdComparisonOp op;        // Comparison operator
    int threshold;                        // Value to compare against
};

using RegionId = std::string;
using NodeToRegionAssociation = std::unordered_map<graphtools::NodeId, GenomicRegion>;

class LocusSpecification
{
public:
    LocusSpecification(
        RegionId locusId, ChromType typeOfChromLocusLocatedOn, std::vector<GenomicRegion> targetReadExtractionRegions,
        graphtools::Graph regionGraph, NodeToRegionAssociation referenceRegions, GenotyperParameters genotyperParams,
        bool useRFC1MotifAnalysis,
        std::vector<PlotReadVisualization> plotConditions = {},
        std::optional<nlohmann::json> extraFields = std::nullopt,
        std::vector<std::string> knownMotifs = {});

    const RegionId& locusId() const { return locusId_; }
    ChromType typeOfChromLocusLocatedOn() const { return typeOfChromLocusLocatedOn_; }
    /*
     * List of all regions in the reference this graph describes
     * i.e. where we expect relevant reads to align
     */
    const std::vector<GenomicRegion>& targetReadExtractionRegions() const { return targetReadExtractionRegions_; }
    /*
     * List of regions that additional relevant reads might be found
     * Require filtering or special considerations
     */
    const std::vector<GenomicRegion>& offtargetReadExtractionRegions() const { return offtargetReadExtractionRegions_; }
    void setOfftargetReadExtractionRegions(const std::vector<GenomicRegion>& offtargetReadExtractionRegions)
    {
        offtargetReadExtractionRegions_ = offtargetReadExtractionRegions;
    }

    const graphtools::Graph& regionGraph() const { return regionGraph_; }
    const GenotyperParameters& genotyperParameters() const { return parameters_; }
    const std::vector<VariantSpecification>& variantSpecs() const { return variantSpecs_; }

    void addVariantSpecification(
        std::string id, VariantClassification classification, GenomicRegion referenceLocus,
        std::vector<graphtools::NodeId> nodes, boost::optional<graphtools::NodeId> optionalRefNode,
        double referenceRepeatPurity = -1.0);

    const VariantSpecification& getVariantSpecById(const std::string& variantSpecId) const;

    const NodeToRegionAssociation& referenceProjectionOfNodes() const { return referenceRegions_; }

    // The reference bases just after the left flank (the first base of the locus) and just before the right flank
    // (the last base of the locus), used by --output-flanking-variants: the latter is the VCF anchor base of an indel
    // at the very start of the right flank, and both show which indels at the edge of a flank could equally well be
    // placed in the repeat. 'N' when the flanks were not added from the reference.
    char referenceBaseAfterLeftFlank() const { return referenceBaseAfterLeftFlank_; }
    char referenceBaseBeforeRightFlank() const { return referenceBaseBeforeRightFlank_; }
    void setReferenceBasesNextToFlanks(char baseAfterLeftFlank, char baseBeforeRightFlank)
    {
        referenceBaseAfterLeftFlank_ = baseAfterLeftFlank;
        referenceBaseBeforeRightFlank_ = baseBeforeRightFlank;
    }

    // True for SMN loci, whose copy-number test needs sample-level depth rather than the local flank
    // estimate. NOTE: this only takes effect if a caller supplies a depth to LocusAnalyzer::analyze, and
    // no analysis mode computes one -- every call site passes boost::none, exactly as upstream v5.0.0
    // shipped it. Until a caller estimates genome-wide depth, SMN loci are genotyped against flank depth
    // like every other locus and this predicate has no observable effect.
    bool requiresGenomeWideDepth() const;

    // True for a locus that lists OfftargetRegions and has a RareRepeat variant: the only kind of locus whose
    // genotype counts the in-repeat read pairs found in those regions (LocusAnalyzer::processOfftargetMates).
    // REViewer draws such a locus's haplotype paths at the genotyped repeat size and shows those read pairs.
    bool usesOfftargetRegions() const;

    // Whether off-target regions are found for each sample and a second genotype is computed with the in-repeat read
    // pairs found there, and for which repeat: the index of that variant in variantSpecs() (see
    // LocusDescription::offtargetDiscoveryVariantIndex)
    bool discoverOfftargetRegions() const { return offtargetDiscoveryVariantIndex_.has_value(); }
    const std::optional<size_t>& offtargetDiscoveryVariantIndex() const { return offtargetDiscoveryVariantIndex_; }
    void setOfftargetDiscoveryVariantIndex(std::optional<size_t> variantIndex)
    {
        offtargetDiscoveryVariantIndex_ = variantIndex;
    }

    bool useRFC1MotifAnalysis() const { return useRFC1MotifAnalysis_; }

    const std::vector<PlotReadVisualization>& plotConditions() const { return plotConditions_; }
    bool hasPlotConditions() const { return !plotConditions_.empty(); }
    const std::optional<nlohmann::json>& extraFields() const { return extraFields_; }
    // Catalog "KnownMotifs", as written; used by --output-motif-composition (see locus/MotifComposition.hh).
    const std::vector<std::string>& knownMotifs() const { return knownMotifs_; }

    PlotPolicy plotPolicy() const { return plotPolicy_; }
    void setPlotPolicy(PlotPolicy policy) { plotPolicy_ = policy; }

    /// Returns true if this locus requires an alignment buffer for post-genotyping analysis
    /// (RFC1 motif analysis, plot-all policy, or conditional image generation)
    bool requiresAlignmentBuffer() const {
        return useRFC1MotifAnalysis_ || plotPolicy_ == PlotPolicy::kAll || hasPlotConditions();
    }

private:
    std::string locusId_;
    ChromType typeOfChromLocusLocatedOn_;
    std::vector<GenomicRegion> targetReadExtractionRegions_;
    std::vector<GenomicRegion> offtargetReadExtractionRegions_;
    graphtools::Graph regionGraph_;
    std::vector<VariantSpecification> variantSpecs_;
    NodeToRegionAssociation referenceRegions_;
    char referenceBaseAfterLeftFlank_ = 'N';
    char referenceBaseBeforeRightFlank_ = 'N';
    GenotyperParameters parameters_;
    bool useRFC1MotifAnalysis_;
    std::optional<size_t> offtargetDiscoveryVariantIndex_;
    std::vector<PlotReadVisualization> plotConditions_;
    PlotPolicy plotPolicy_ = PlotPolicy::kConditional;
    std::optional<nlohmann::json> extraFields_;
    std::vector<std::string> knownMotifs_;
};

enum class VariantTypeFromUser
{
    kRareRepeat,
    kCommonRepeat,
    kSmallVariant,
    kSMN
};

class LocusDescription
{
public:
    LocusDescription(
        std::string locusId, ChromType chromType, std::string locusStructure,
        int32_t locusContigIndex,
        int64_t locusAndFlanksStart, int64_t locusAndFlanksEnd,
        int64_t locusWithoutFlanksStart, int64_t locusWithoutFlanksEnd,
        bool useRFC1MotifAnalysis = false,
        std::vector<std::string> variantIds = {},
        std::vector<GenomicRegion> referenceRegions = {},
        std::vector<GenomicRegion> targetRegions = {},
        std::vector<GenomicRegion> offtargetRegions = {},
        std::vector<VariantTypeFromUser> variantTypesFromUser = {},
        std::optional<double> errorRate = std::nullopt,
        std::optional<double> likelihoodRatioThreshold = std::nullopt,
        std::optional<double> minLocusCoverage = std::nullopt,
        std::vector<PlotReadVisualization> plotConditions = {},
        std::optional<nlohmann::json> extraFields = std::nullopt,
        std::vector<std::string> knownMotifs = {},
        std::optional<size_t> offtargetDiscoveryVariantIndex = std::nullopt
    );

    LocusDescription(const LocusDescription& other);
    LocusDescription& operator=(const LocusDescription& other);
    LocusDescription(LocusDescription&& other) noexcept = default;
    LocusDescription& operator=(LocusDescription&& other) noexcept = default;
    ~LocusDescription() = default;

    // Getters
    const std::string& locusId() const { return locusId_; }
    ChromType chromType() const { return static_cast<ChromType>(chromType_); }
    const std::string& locusStructure() const { return locusStructure_; }
    int32_t locusContigIndex() const { return locusContigIndex_; }
    int64_t locusAndFlanksStart() const { return locusAndFlanksStart_; }
    int64_t locusAndFlanksEnd() const { return locusAndFlanksEnd_; }
    int64_t locusWithoutFlanksStart() const { return locusWithoutFlanksStart_; }
    int64_t locusWithoutFlanksEnd() const { return locusWithoutFlanksEnd_; }
    bool useRFC1MotifAnalysis() const { return (flags_ & kUseRFC1MotifAnalysis) != 0; }
    // The catalog's "DiscoverOfftargetRegions" field, after --discover-offtarget-regions and
    // --disable-offtarget-discovery are applied (see io/CatalogLoading.hh): the index, among the locus's variants, of the
    // repeat that off-target region discovery runs for, if it runs at the locus
    bool discoverOfftargetRegions() const { return (flags_ & kDiscoverOfftargetRegions) != 0; }
    std::optional<size_t> offtargetDiscoveryVariantIndex() const
    {
        return discoverOfftargetRegions() ? std::optional<size_t>(offtargetDiscoveryVariantIndex_) : std::nullopt;
    }

    size_t numReferenceRegions() const;
    GenomicRegion referenceRegion(size_t index) const;
    const std::string& variantId(size_t index) const;

    std::vector<GenomicRegion> referenceRegions() const;
    const std::vector<GenomicRegion>& targetRegions() const;
    const std::vector<GenomicRegion>& offtargetRegions() const;
    const std::vector<VariantTypeFromUser>& variantTypesFromUser() const;
    const std::optional<double>& errorRate() const;
    const std::optional<double>& likelihoodRatioThreshold() const;
    const std::optional<double>& minLocusCoverage() const;
    const std::vector<PlotReadVisualization>& plotConditions() const;
    const std::optional<nlohmann::json>& extraFields() const;
    const std::vector<std::string>& knownMotifs() const;

private:
    struct ExtendedFields
    {
        std::vector<std::string> variantIds;
        std::vector<GenomicRegion> referenceRegions;
        std::vector<GenomicRegion> targetRegions;
        std::vector<GenomicRegion> offtargetRegions;
        std::vector<VariantTypeFromUser> variantTypesFromUser;
        std::optional<double> errorRate;
        std::optional<double> likelihoodRatioThreshold;
        std::optional<double> minLocusCoverage;
        std::vector<PlotReadVisualization> plotConditions;
        std::optional<nlohmann::json> extraFields;
        std::vector<std::string> knownMotifs;
    };

    enum Flags : uint8_t
    {
        kUseRFC1MotifAnalysis = 1 << 0,
        kHasSingleDefaultVariantId = 1 << 1,
        kHasSingleDefaultRefRegion = 1 << 2,
        kHasSingleVariantType = 1 << 3,
        kDiscoverOfftargetRegions = 1 << 4,
    };

    std::string locusId_;
    std::string locusStructure_;
    int64_t locusAndFlanksStart_;
    int64_t locusAndFlanksEnd_;
    int64_t locusWithoutFlanksStart_;
    int64_t locusWithoutFlanksEnd_;
    int32_t locusContigIndex_;
    uint8_t chromType_;
    uint8_t singleVariantType_;
    uint8_t flags_;
    // Set only with kDiscoverOfftargetRegions; one byte fits in the padding before extended_ (catalog loading allows
    // discovery only for one of a locus's first 256 variants)
    uint8_t offtargetDiscoveryVariantIndex_;
    std::unique_ptr<ExtendedFields> extended_;
};

std::ostream& operator<<(std::ostream& out, const LocusDescription& locusDescription);

using RegionCatalog = std::vector<LocusSpecification>;

using LocusDescriptionCatalog = std::vector<LocusDescription>;

}
