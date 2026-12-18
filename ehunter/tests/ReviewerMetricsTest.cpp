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

// Findings with the given called allele sizes of each repeat
LocusFindings makeFindings(const std::vector<std::pair<std::string, std::vector<int>>>& alleleSizesByVariantId)
{
    LocusFindings findings;
    for (const auto& variantIdAndAlleleSizes : alleleSizesByVariantId)
    {
        findings.findingsForEachVariant[variantIdAndAlleleSizes.first] = std::make_unique<RepeatFindings>(
            CountTable(), CountTable(), CountTable(), AlleleCount::kTwo,
            RepeatGenotype(1, variantIdAndAlleleSizes.second), static_cast<GenotypeFilter>(0));
    }
    return findings;
}

// Locus ATTCGA(C)*ATGTCG (nodes 0-2) whose two haplotype paths both hold 3 C's, as when both alleles are capped to
// the same path length, with two fragments that align equally well to either path and are assigned to the first. All
// 9 bases of each mate match, while each read has 9 matching bases and 5 more: soft-clipped in one fragment, inserted
// in the other.
struct OneRepeatLocusWithIdenticalPaths
{
    OneRepeatLocusWithIdenticalPaths()
        : spec(
            "ONE_REPEAT_LOCUS", ChromType::kAutosome, { GenomicRegion(0, 100, 200) },
            makeRegionGraph(decodeFeaturesFromRegex("ATTCGA(C)*ATGTCG")), {}, GenotyperParameters(10), false, {})
    {
        spec.addVariantSpecification(
            "C_REPEAT", VariantClassification(VariantType::kRepeat, VariantSubtype::kCommonRepeat),
            GenomicRegion(0, 106, 107), { 1 }, boost::none);
        const Path path(&spec.regionGraph(), 0, { 0, 1, 1, 1, 2 }, 6);
        paths = { path, path };
        addFragment("clipped", "GGGGG" "ATTCGACCC", "0[5S6M]1[1M]1[1M]1[1M]");
        addFragment("inserted", "ATTCGA" "GGGGG" "CCC", "0[6M5I]1[1M]1[1M]1[1M]");
    }

    void addFragment(const std::string& fragId, const std::string& readBases, const std::string& readAlign)
    {
        const Graph& graph = spec.regionGraph();
        fragById.emplace(
            fragId,
            Frag(
                makeReadWithAlign(fragId, MateNumber::kFirstMate, readBases, readAlign, graph),
                makeReadWithAlign(fragId, MateNumber::kSecondMate, "CCCATGTCG", "1[1M]1[1M]1[1M]2[6M]", graph)));
        fragPathAlignsById.emplace(fragId, alignToBothPaths(fragById.at(fragId), paths, { 0, 0 }, { 1, 1 }));
    }

    LocusSpecification spec;
    GraphPaths paths;
    FragById fragById;
    FragPathAlignsById fragPathAlignsById;
    const FragAssignment fragAssignment { { "clipped", "inserted" }, { 0, 0 } };
};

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

    const auto metricsByVariant = getMetrics(
        spec, makeFindings({ { "C_REPEAT", { 2, 3 } }, { "G_REPEAT", { 2, 2 } } }), paths, fragById, fragAssignment,
        fragPathAlignsById);

    const Metrics gMetrics = metricsOf(metricsByVariant, "G_REPEAT");
    EXPECT_EQ((std::vector<int>{ 2, 2 }), gMetrics.genotype);
    EXPECT_EQ((std::vector<int>{ 2, 0 }), gMetrics.highQualityUnambiguousReads);

    const Metrics cMetrics = metricsOf(metricsByVariant, "C_REPEAT");
    EXPECT_EQ((std::vector<int>{ 2, 3 }), cMetrics.genotype);
    EXPECT_EQ((std::vector<int>{ 0, 0 }), cMetrics.highQualityUnambiguousReads);
}

// With a homozygous genotype every read is unambiguous, but only the mates are high quality: the soft-clipped and
// inserted bases of the reads, which have no reference base, count against their match rate (9 / 14)
TEST(ReviewerMetrics, SoftClippedAndInsertedBasesCountAgainstTheMatchRate)
{
    const OneRepeatLocusWithIdenticalPaths locus;
    const auto metricsByVariant = getMetrics(
        locus.spec, makeFindings({ { "C_REPEAT", { 400, 400 } } }), locus.paths, locus.fragById, locus.fragAssignment,
        locus.fragPathAlignsById);

    EXPECT_EQ((std::vector<int>{ 2, 0 }), metricsOf(metricsByVariant, "C_REPEAT").highQualityUnambiguousReads);
}

// Two different alleles that both exceed the path length cap get identical haplotype paths, but the genotype is still
// heterozygous: reads that fit both paths equally well can't tell the alleles apart, so none are unambiguous
TEST(ReviewerMetrics, ReadsOfDifferentAllelesCappedToTheSamePathAreAmbiguous)
{
    const OneRepeatLocusWithIdenticalPaths locus;
    const auto metricsByVariant = getMetrics(
        locus.spec, makeFindings({ { "C_REPEAT", { 400, 500 } } }), locus.paths, locus.fragById, locus.fragAssignment,
        locus.fragPathAlignsById);

    const Metrics metrics = metricsOf(metricsByVariant, "C_REPEAT");
    EXPECT_EQ((std::vector<int>{ 3, 3 }), metrics.genotype);
    EXPECT_EQ((std::vector<int>{ 0, 0 }), metrics.highQualityUnambiguousReads);
}
