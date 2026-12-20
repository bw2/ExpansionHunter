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

#pragma once

#include <optional>
#include <string>
#include <vector>

#include "thirdparty/json/json.hpp"

#include "core/Common.hh"
#include "core/Parameters.hh"
#include "core/Reference.hh"
#include "locus/LocusSpecification.hh"

namespace ehunter
{

LocusDescriptionCatalog loadLocusDescriptions(
	const ProgramParameters& params, const Reference& reference);
RegionCatalog convertLocusDescriptionsToLocusSpecs(
    LocusDescriptionCatalog& locusDescriptionCatalog, const HeuristicParameters& heuristicParams, Reference& reference);

// The optional "KnownMotifs" field of a catalog locus record: motifs to treat as known at this locus in
// --output-motif-composition, as written in the catalog (empty if the field is absent). Entries the motif composition
// calculation cannot use are skipped there, with a warning (see validateKnownMotifs). Throws if the field is
// not an array of strings.
std::vector<std::string> decodeKnownMotifs(const nlohmann::json& locusJson, const std::string& locusId);

// The optional "PlotReadVisualization" field of a catalog locus record: the allele-size conditions for drawing the
// locus's REViewer plot (empty if the field is absent). Throws if the field is not an array of objects with "If", "Is"
// and "Threshold" fields, or if an "If" or "Is" value is invalid.
std::vector<PlotReadVisualization> decodePlotReadVisualization(const nlohmann::json& locusJson);

// Decode the "If" ("ShortAllele" or "LongAllele") and "Is" ("<", "<=", "=", "==", "!=", "<>", ">=" or ">") values of
// a PlotReadVisualization condition. Throw std::logic_error on any other value.
PlotThresholdAppliedTo decodePlotThresholdAppliedTo(const std::string& encoding);
PlotThresholdComparisonOp decodePlotThresholdComparisonOp(const std::string& encoding);

// Whether to run the RFC1 motif analysis at a catalog locus: true for the RFC1 locus as defined in Illumina's catalog
// (a single "Repeat" variant with LocusStructure "(AARRG)*" at its hg38 coordinates, or their liftover to hg19 or
// CHM13 v2.0, with or without the "chr" prefix), unless the record sets "RFC1MotifAnalysis": false. Other values of
// that older field are ignored, so it can no longer turn the analysis on at other loci.
bool decodeUseRFC1MotifAnalysis(const nlohmann::json& locusJson);

// The optional "IsInsidePseudoautosomalRegion" field of a catalog locus record (false if absent). A locus with
// "IsInsidePseudoautosomalRegion": true gets ChromType::kPseudoautosomalRegion, so it is genotyped with two alleles
// in every sample. `contigChromType` is the chromosome type of the locus's contig. Throws if the value is not a
// boolean, or is true for a locus that is not on chrX.
bool decodeIsInsidePseudoautosomalRegion(
    const nlohmann::json& locusJson, const std::string& locusId, ChromType contigChromType);

// The optional "DiscoverOfftargetRegions" field of a catalog locus record, as the index of the variant whose repeat
// off-target region discovery runs for (none if absent or false). The field is true or false (true only at a locus with
// a single variant), or a list of one true or false per variant with at most one true. Throws if the value is anything
// else, or if it is true for a variant that is not a Repeat, or at a locus with a RareRepeat or that lists
// OfftargetRegions.
// loadLocusDescriptions applies --discover-offtarget-regions (which turns discovery on at every locus with a single
// variant that could have the field) and --disable-offtarget-discovery (which turns it off everywhere) on top of this
// value.
std::optional<size_t> decodeDiscoverOfftargetRegions(
    const nlohmann::json& locusJson, const std::string& locusId, const std::vector<VariantTypeFromUser>& variantTypes);

}
