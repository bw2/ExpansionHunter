//
// ExpansionHunter
// Copyright 2016-2021 Illumina, Inc.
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

#include "reviewer/Metrics.hh"

#include <memory>
#include <string>
#include <vector>

#include "gtest/gtest.h"

#include "graphalign/GraphAlignmentOperations.hh"
#include "io/GraphBlueprint.hh"
#include "io/RegionGraph.hh"
#include "locus/LocusSpecification.hh"

using graphtools::decodeGraphAlignment;
using graphtools::Graph;
using graphtools::Path;
using namespace ehunter;
using namespace ehunter::reviewer;

namespace
{

ReadWithAlign makeReadWithAlign(
    const std::string& fragId, MateNumber mate, const std::string& bases, const std::string& alignStr,
    const Graph& graph)
{
    return ReadWithAlign(Read(ReadId(fragId, mate), bases, false), decodeGraphAlignment(0, alignStr, &graph));
}

// The frag's read and mate, projected onto both haplotype paths: the fragment aligns equally well to either one
std::vector<FragPathAlign> alignToBothPaths(
    const Frag& frag, const GraphPaths& paths, const std::vector<int>& readStartIndexByPath,
    const std::vector<int>& mateStartIndexByPath)
{
    const auto readAlign = std::make_shared<graphtools::GraphAlignment>(frag.read.align);
    const auto mateAlign = std::make_shared<graphtools::GraphAlignment>(frag.mate.align);
    std::vector<FragPathAlign> fragPathAligns;
    for (int pathIndex = 0; pathIndex != static_cast<int>(paths.size()); ++pathIndex)
    {
        fragPathAligns.emplace_back(
            ReadPathAlign(paths[pathIndex], pathIndex, readStartIndexByPath[pathIndex], readAlign),
            ReadPathAlign(paths[pathIndex], pathIndex, mateStartIndexByPath[pathIndex], mateAlign));
    }
    return fragPathAligns;
}

const Metrics& metricsOf(const MetricsByVariant& metricsByVariant, const std::string& variantId)
{
    for (const auto& metrics : metricsByVariant)
    {
        if (metrics.variantId == variantId)
        {
            return metrics;
        }
    }
    throw std::logic_error("no metrics for " + variantId);
}

}  // namespace

// Two-repeat locus ATTCGA(C)*TT(G)*ATGTCG (nodes 0-4) with a heterozygous C repeat (2/3) and a homozygous G repeat
// (2/2), so the two haplotype paths differ. Each fragment below aligns equally well to both paths, so neither is
// unambiguous as a fragment. Both haplotypes carry the same G allele, though, so the reads of the fragment covering
// only the G repeat are unambiguous evidence for it. The fragment covering the C repeat stays ambiguous, since there
// the two alleles differ.
TEST(ReviewerMetrics, ReadsOfAHomozygousRepeatNextToAHeterozygousOneAreUnambiguous)
{
    LocusSpecification spec(
        "TWO_REPEAT_LOCUS", ChromType::kAutosome, { GenomicRegion(0, 100, 200) },
        makeRegionGraph(decodeFeaturesFromRegex("ATTCGA(C)*TT(G)*ATGTCG")), {}, GenotyperParameters(10), false, {});
    const VariantClassification repeatClassification(VariantType::kRepeat, VariantSubtype::kCommonRepeat);
    spec.addVariantSpecification("C_REPEAT", repeatClassification, GenomicRegion(0, 106, 107), { 1 }, boost::none);
    spec.addVariantSpecification("G_REPEAT", repeatClassification, GenomicRegion(0, 109, 110), { 3 }, boost::none);
    const Graph& graph = spec.regionGraph();

    const GraphPaths paths
        = { Path(&graph, 0, { 0, 1, 1, 2, 3, 3, 4 }, 6), Path(&graph, 0, { 0, 1, 1, 1, 2, 3, 3, 4 }, 6) };

    FragById fragById;
    fragById.emplace(
        "g_frag",
        Frag(
            makeReadWithAlign("g_frag", MateNumber::kFirstMate, "TTGGATG", "2[2M]3[1M]3[1M]4[3M]", graph),
            makeReadWithAlign("g_frag", MateNumber::kSecondMate, "GGATGTCG", "3[1M]3[1M]4[6M]", graph)));
    fragById.emplace(
        "c_frag",
        Frag(
            makeReadWithAlign("c_frag", MateNumber::kFirstMate, "ATTCGACC", "0[6M]1[1M]1[1M]", graph),
            makeReadWithAlign("c_frag", MateNumber::kSecondMate, "ATTCGAC", "0[6M]1[1M]", graph)));

    // Path indexes where each read's first node sits: node 2 is at index 3 on the 2-C path and 4 on the 3-C path
    FragPathAlignsById fragPathAlignsById;
    fragPathAlignsById.emplace("g_frag", alignToBothPaths(fragById.at("g_frag"), paths, { 3, 4 }, { 4, 5 }));
    fragPathAlignsById.emplace("c_frag", alignToBothPaths(fragById.at("c_frag"), paths, { 0, 0 }, { 0, 0 }));

    // Both fragments are assigned to the first haplotype
    const FragAssignment fragAssignment({ "c_frag", "g_frag" }, { 0, 0 });

    const auto metricsByVariant = getMetrics(spec, paths, fragById, fragAssignment, fragPathAlignsById);

    const Metrics gMetrics = metricsOf(metricsByVariant, "G_REPEAT");
    EXPECT_EQ((std::vector<int>{ 2, 2 }), gMetrics.genotype);
    EXPECT_EQ((std::vector<int>{ 2, 0 }), gMetrics.highQualityUnambiguousReads);

    const Metrics cMetrics = metricsOf(metricsByVariant, "C_REPEAT");
    EXPECT_EQ((std::vector<int>{ 2, 3 }), cMetrics.genotype);
    EXPECT_EQ((std::vector<int>{ 0, 0 }), cMetrics.highQualityUnambiguousReads);
}
