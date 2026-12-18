//
// Expansion Hunter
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

#include "reviewer/CompressedReadViz.hh"

#include <algorithm>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include "gtest/gtest.h"

#include "graphalign/GraphAlignment.hh"
#include "graphalign/GraphAlignmentOperations.hh"
#include "graphcore/Graph.hh"
#include "graphcore/Path.hh"

#include "core/Read.hh"
#include "reviewer/Aligns.hh"
#include "reviewer/LanePlot.hh"

using graphtools::Graph;
using graphtools::GraphAlignment;
using graphtools::Path;
using std::make_shared;
using std::string;
using std::vector;

using namespace ehunter;
using namespace ehunter::reviewer;

namespace
{

struct FlattenedBase
{
    FeatureType type;
    string fill;
    string stroke;
    char label;

    bool operator==(const FlattenedBase& other) const
    {
        return type == other.type && fill == other.fill && stroke == other.stroke && label == other.label;
    }
};

struct FlattenedSegment
{
    int start = 0;
    int end = 0;
    double opacity = 1.0;
    vector<FlattenedBase> bases;
    vector<int> insertionPositions;

    bool operator==(const FlattenedSegment& other) const
    {
        return start == other.start && end == other.end && opacity == other.opacity && bases == other.bases
            && insertionPositions == other.insertionPositions;
    }
};

FlattenedSegment flattenReadSegment(const Segment& seg)
{
    FlattenedSegment out;
    out.start = seg.start;
    out.end = seg.end;
    out.opacity = seg.opacity;
    int pos = seg.start;
    for (const auto& f : seg.features)
    {
        if (f.type == FeatureType::kVerticalLine)
        {
            out.insertionPositions.push_back(pos);
            continue;
        }
        for (int i = 0; i < f.length; ++i)
        {
            char ch = ' ';
            if (f.label && static_cast<size_t>(i) < f.label->size())
            {
                ch = (*f.label)[static_cast<size_t>(i)];
            }
            out.bases.push_back(FlattenedBase{ f.type, f.fill, f.stroke, ch });
        }
        pos += f.length;
    }
    return out;
}

void assertLanePlotsVisuallyIdentical(const LanePlot& expected, const LanePlot& actual)
{
    ASSERT_EQ(expected.size(), actual.size());
    for (size_t laneIdx = 0; laneIdx < expected.size(); ++laneIdx)
    {
        EXPECT_EQ(expected[laneIdx].height, actual[laneIdx].height) << "lane " << laneIdx;
        ASSERT_EQ(expected[laneIdx].segments.size(), actual[laneIdx].segments.size()) << "lane " << laneIdx;
        if (laneIdx < 2)
        {
            // Label lane (0) and haplotype path lane (1) must match feature-for-feature
            for (size_t s = 0; s < expected[laneIdx].segments.size(); ++s)
            {
                const auto& es = expected[laneIdx].segments[s];
                const auto& as = actual[laneIdx].segments[s];
                EXPECT_EQ(es.start, as.start);
                EXPECT_EQ(es.end, as.end);
                EXPECT_DOUBLE_EQ(es.opacity, as.opacity);
                ASSERT_EQ(es.features.size(), as.features.size());
                for (size_t f = 0; f < es.features.size(); ++f)
                {
                    EXPECT_EQ(es.features[f].type, as.features[f].type);
                    EXPECT_EQ(es.features[f].length, as.features[f].length);
                    EXPECT_EQ(es.features[f].fill, as.features[f].fill);
                    EXPECT_EQ(es.features[f].stroke, as.features[f].stroke);
                    EXPECT_EQ(es.features[f].label.is_initialized(), as.features[f].label.is_initialized());
                    if (es.features[f].label && as.features[f].label)
                    {
                        EXPECT_EQ(*es.features[f].label, *as.features[f].label);
                    }
                }
            }
        }
        else
        {
            for (size_t s = 0; s < expected[laneIdx].segments.size(); ++s)
            {
                const auto ef = flattenReadSegment(expected[laneIdx].segments[s]);
                const auto af = flattenReadSegment(actual[laneIdx].segments[s]);
                EXPECT_EQ(ef.start, af.start) << "lane " << laneIdx << " seg " << s;
                EXPECT_EQ(ef.end, af.end) << "lane " << laneIdx << " seg " << s;
                EXPECT_DOUBLE_EQ(ef.opacity, af.opacity) << "lane " << laneIdx << " seg " << s;
                EXPECT_EQ(ef.insertionPositions, af.insertionPositions) << "lane " << laneIdx << " seg " << s;
                ASSERT_EQ(ef.bases.size(), af.bases.size()) << "lane " << laneIdx << " seg " << s;
                for (size_t b = 0; b < ef.bases.size(); ++b)
                {
                    EXPECT_EQ(ef.bases[b].type, af.bases[b].type) << "lane " << laneIdx << " seg " << s << " base " << b;
                    EXPECT_EQ(ef.bases[b].fill, af.bases[b].fill) << "lane " << laneIdx << " seg " << s << " base " << b;
                    EXPECT_EQ(ef.bases[b].stroke, af.bases[b].stroke) << "lane " << laneIdx << " seg " << s << " base " << b;
                    EXPECT_EQ(ef.bases[b].label, af.bases[b].label) << "lane " << laneIdx << " seg " << s << " base " << b;
                }
            }
        }
    }
}

string makeFlank(size_t len, const string& pattern)
{
    string out;
    out.reserve(len);
    for (size_t i = 0; i < len; ++i)
    {
        out.push_back(pattern[i % pattern.size()]);
    }
    return out;
}

class SimpleRepeatVizTest : public ::testing::Test
{
protected:
    void SetUp() override
    {
        leftFlank_ = makeFlank(100, "ACGTACGTTA");
        rightFlank_ = makeFlank(100, "TTGCATGCGA");
        graph_ = std::make_unique<Graph>(3);
        graph_->setNodeSeq(0, leftFlank_);
        graph_->setNodeSeq(1, "CAG");
        graph_->setNodeSeq(2, rightFlank_);
        graph_->addEdge(0, 1);
        graph_->addEdge(1, 1);
        graph_->addEdge(1, 2);
    }

    string leftFlank_;
    string rightFlank_;
    std::unique_ptr<Graph> graph_;
};

}  // namespace

TEST(CompressedReadVizBase64Test, RoundTripAllRemainderLengths)
{
    for (size_t len : { 0u, 1u, 2u, 3u, 4u, 5u, 17u, 256u })
    {
        vector<uint8_t> data(len);
        for (size_t i = 0; i < len; ++i)
        {
            data[i] = static_cast<uint8_t>((i * 37 + 13) & 0xFFu);
        }
        const string enc = base64UrlEncode(data);
        EXPECT_EQ(enc.find('='), string::npos);
        EXPECT_EQ(enc.find('+'), string::npos);
        EXPECT_EQ(enc.find('/'), string::npos);
        EXPECT_EQ(data, base64UrlDecode(enc));
    }
    EXPECT_THROW(base64UrlDecode("A"), std::runtime_error);
    EXPECT_THROW(base64UrlDecode("AB!D"), std::runtime_error);
}

TEST_F(SimpleRepeatVizTest, EmptyReadsReturnsNullopt)
{
    const Path path(graph_.get(), 0, { 0, 1, 1, 2 }, 100);
    FragById fragById;
    FragAssignment fragAssignment({}, {});
    FragPathAlignsById fragPathAlignsById;

    EXPECT_FALSE(encodeCompressedReadViz({ path }, fragById, fragAssignment, fragPathAlignsById).has_value());
}

TEST_F(SimpleRepeatVizTest, HeterozygousLocusExactParityAndStrandPreservation)
{
    const Path hap0(graph_.get(), 0, { 0, 1, 1, 2 }, 100);                 // 2 units
    const Path hap1(graph_.get(), 0, { 0, 1, 1, 1, 1, 1, 2 }, 100);        // 5 units
    const vector<Path> paths = { hap0, hap1 };

    // frag1: unambiguous spanning read on hap0 (forward), mate in right flank (filtered out)
    const string r1Seq = leftFlank_.substr(70, 30) + "CAGCAG" + rightFlank_.substr(0, 30);
    auto r1Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(70, "0[30M]1[3M]1[3M]2[30M]", graph_.get()));
    auto m1Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(50, "2[30M]", graph_.get()));

    // frag2: unambiguous spanning read on hap1 (reverse strand), mate flanking on hap1 (forward)
    const string r2Seq = leftFlank_.substr(80, 20) + "CAGCAGCAGCAGCAG" + rightFlank_.substr(0, 25);
    auto r2Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(80, "0[20M]1[3M]1[3M]1[3M]1[3M]1[3M]2[25M]", graph_.get()));
    const string m2Seq = "CAGCAG" + rightFlank_.substr(0, 40);
    auto m2Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(0, "1[3M]1[3M]2[40M]", graph_.get()));

    // frag3: ambiguous read (fits both hap0 and hap1), assigned to hap0, reverse strand
    const string r3Seq = leftFlank_.substr(60, 40) + "CAGCAG";
    auto r3Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(60, "0[40M]1[3M]1[3M]", graph_.get()));
    auto m3Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(10, "0[30M]", graph_.get()));

    FragById fragById;
    fragById.emplace(
        "frag1",
        Frag(
            ReadWithAlign(Read(ReadId("frag1", MateNumber::kFirstMate), r1Seq, false), *r1Align),
            ReadWithAlign(Read(ReadId("frag1", MateNumber::kSecondMate), rightFlank_.substr(50, 30), true), *m1Align)));
    fragById.emplace(
        "frag2",
        Frag(
            ReadWithAlign(Read(ReadId("frag2", MateNumber::kFirstMate), r2Seq, true), *r2Align),
            ReadWithAlign(Read(ReadId("frag2", MateNumber::kSecondMate), m2Seq, false), *m2Align)));
    fragById.emplace(
        "frag3",
        Frag(
            ReadWithAlign(Read(ReadId("frag3", MateNumber::kFirstMate), r3Seq, true), *r3Align),
            ReadWithAlign(Read(ReadId("frag3", MateNumber::kSecondMate), leftFlank_.substr(10, 30), false), *m3Align)));

    FragPathAlignsById fragPathAlignsById;
    fragPathAlignsById["frag1"].emplace_back(ReadPathAlign(hap0, 0, 0, r1Align), ReadPathAlign(hap0, 0, 3, m1Align));
    fragPathAlignsById["frag2"].emplace_back(ReadPathAlign(hap1, 1, 0, r2Align), ReadPathAlign(hap1, 1, 4, m2Align));
    fragPathAlignsById["frag3"].emplace_back(ReadPathAlign(hap0, 0, 0, r3Align), ReadPathAlign(hap0, 0, 0, m3Align));
    fragPathAlignsById["frag3"].emplace_back(ReadPathAlign(hap1, 1, 0, r3Align), ReadPathAlign(hap1, 1, 0, m3Align));

    const FragAssignment fragAssignment({ "frag1", "frag2", "frag3" }, { 0, 0, 0 });

    const auto encoded = encodeCompressedReadViz(paths, fragById, fragAssignment, fragPathAlignsById);
    ASSERT_TRUE(encoded.has_value());

    const DecodedReadViz decoded = decodeCompressedReadViz(*encoded);
    EXPECT_EQ(kCompressedReadVizVersion, decoded.version);
    EXPECT_TRUE(decoded.hasStrand());
    EXPECT_FALSE(decoded.isCollapsedIdenticalPaths());
    ASSERT_EQ(2u, decoded.panels.size());
    ASSERT_EQ(2u, decoded.panels[0].reads.size());
    ASSERT_EQ(2u, decoded.panels[1].reads.size());

    // Panel 0: frag3 starts at 10 (reverse, ambiguous), frag1 starts at 20 (forward, unambiguous)
    EXPECT_EQ(10, decoded.panels[0].reads[0].start);
    EXPECT_TRUE(decoded.panels[0].reads[0].isReversed);
    EXPECT_TRUE(decoded.panels[0].reads[0].isAmbiguous);
    EXPECT_EQ(20, decoded.panels[0].reads[1].start);
    EXPECT_FALSE(decoded.panels[0].reads[1].isReversed);
    EXPECT_FALSE(decoded.panels[0].reads[1].isAmbiguous);

    // Panel 1: r2 starts at 30 (reverse), m2 starts at 59 (forward)
    EXPECT_EQ(30, decoded.panels[1].reads[0].start);
    EXPECT_TRUE(decoded.panels[1].reads[0].isReversed);
    EXPECT_EQ(59, decoded.panels[1].reads[1].start);
    EXPECT_FALSE(decoded.panels[1].reads[1].isReversed);

    // Verify exact 1:1 visual parity with generateBlueprint()
    const auto expectedPlots = generateBlueprint(paths, fragById, fragAssignment, fragPathAlignsById);
    const auto actualPlots = decodeCompressedReadVizToLanePlots(*encoded);
    ASSERT_EQ(expectedPlots.size(), actualPlots.size());
    for (size_t i = 0; i < expectedPlots.size(); ++i)
    {
        assertLanePlotsVisuallyIdentical(expectedPlots[i], actualPlots[i]);
    }
}

TEST_F(SimpleRepeatVizTest, HomozygousIdenticalPathsCollapseToOneCombinedPanel)
{
    const Path hap(graph_.get(), 0, { 0, 1, 1, 1, 2 }, 100);  // 3 units
    const vector<Path> paths = { hap, hap };

    const string r1Seq = leftFlank_.substr(70, 30) + "CAGCAGCAG" + rightFlank_.substr(0, 20);
    auto r1Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(70, "0[30M]1[3M]1[3M]1[3M]2[20M]", graph_.get()));
    auto m1Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(60, "2[20M]", graph_.get()));

    const string r2Seq = leftFlank_.substr(65, 35) + "CAGCAGCAG" + rightFlank_.substr(0, 25);
    auto r2Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(65, "0[35M]1[3M]1[3M]1[3M]2[25M]", graph_.get()));
    auto m2Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(60, "2[20M]", graph_.get()));

    FragById fragById;
    fragById.emplace(
        "frag1",
        Frag(
            ReadWithAlign(Read(ReadId("frag1", MateNumber::kFirstMate), r1Seq, false), *r1Align),
            ReadWithAlign(Read(ReadId("frag1", MateNumber::kSecondMate), rightFlank_.substr(60, 20), true), *m1Align)));
    fragById.emplace(
        "frag2",
        Frag(
            ReadWithAlign(Read(ReadId("frag2", MateNumber::kFirstMate), r2Seq, true), *r2Align),
            ReadWithAlign(Read(ReadId("frag2", MateNumber::kSecondMate), rightFlank_.substr(60, 20), false), *m2Align)));

    FragPathAlignsById fragPathAlignsById;
    // frag1 assigned to path 0, frag2 assigned to path 1 (simulating REViewer's random split)
    fragPathAlignsById["frag1"].emplace_back(ReadPathAlign(hap, 0, 0, r1Align), ReadPathAlign(hap, 0, 4, m1Align));
    fragPathAlignsById["frag1"].emplace_back(ReadPathAlign(hap, 1, 0, r1Align), ReadPathAlign(hap, 1, 4, m1Align));
    fragPathAlignsById["frag2"].emplace_back(ReadPathAlign(hap, 0, 0, r2Align), ReadPathAlign(hap, 0, 4, m2Align));
    fragPathAlignsById["frag2"].emplace_back(ReadPathAlign(hap, 1, 0, r2Align), ReadPathAlign(hap, 1, 4, m2Align));

    const FragAssignment fragAssignment({ "frag1", "frag2" }, { 0, 1 });

    const auto encoded = encodeCompressedReadViz(paths, fragById, fragAssignment, fragPathAlignsById);
    ASSERT_TRUE(encoded.has_value());

    const DecodedReadViz decoded = decodeCompressedReadViz(*encoded);
    EXPECT_TRUE(decoded.isCollapsedIdenticalPaths());
    ASSERT_EQ(1u, decoded.panels.size());
    ASSERT_EQ(2u, decoded.panels[0].reads.size());
    // Both reads combined with full opacity (not ambiguous) and strands preserved
    EXPECT_EQ(15, decoded.panels[0].reads[0].start);
    EXPECT_TRUE(decoded.panels[0].reads[0].isReversed);
    EXPECT_FALSE(decoded.panels[0].reads[0].isAmbiguous);
    EXPECT_EQ(20, decoded.panels[0].reads[1].start);
    EXPECT_FALSE(decoded.panels[0].reads[1].isReversed);
    EXPECT_FALSE(decoded.panels[0].reads[1].isAmbiguous);

    // Compare union of read visuals with generateBlueprint() across both panels
    const auto bp = generateBlueprint(paths, fragById, fragAssignment, fragPathAlignsById);
    const auto decodedPlots = decodeCompressedReadVizToLanePlots(*encoded);
    ASSERT_EQ(1u, decodedPlots.size());

    vector<FlattenedSegment> expectedReads;
    for (const auto& panelPlot : bp)
    {
        for (size_t l = 2; l < panelPlot.size(); ++l)
        {
            for (const auto& seg : panelPlot[l].segments)
            {
                auto flat = flattenReadSegment(seg);
                flat.opacity = 1.0;  // collapsed panel uses full opacity
                expectedReads.push_back(std::move(flat));
            }
        }
    }
    vector<FlattenedSegment> actualReads;
    for (size_t l = 2; l < decodedPlots[0].size(); ++l)
    {
        for (const auto& seg : decodedPlots[0][l].segments)
        {
            actualReads.push_back(flattenReadSegment(seg));
        }
    }
    auto sortKey = [](const FlattenedSegment& a, const FlattenedSegment& b)
    { return std::tie(a.start, a.end) < std::tie(b.start, b.end); };
    std::sort(expectedReads.begin(), expectedReads.end(), sortKey);
    std::sort(actualReads.begin(), actualReads.end(), sortKey);
    EXPECT_EQ(expectedReads, actualReads);
}

TEST_F(SimpleRepeatVizTest, OfftargetReadsRoundTripAndKeepTheirColor)
{
    const Path hap(graph_.get(), 0, { 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2 }, 100);  // 10 units
    const vector<Path> paths = { hap };

    // frag1: read from the left flank into the repeat, mate in the right flank (outside the drawn window)
    const string r1Seq = leftFlank_.substr(70, 30) + "CAGCAG";
    auto r1Align = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(70, "0[30M]1[3M]1[3M]", graph_.get()));
    auto m1Align = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(60, "2[20M]", graph_.get()));

    // frag2: off-target in-repeat read pair
    auto r2Align = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(0, "1[3M]1[3M]1[3M]", graph_.get()));
    auto m2Align
        = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(1, "1[2M]1[3M]1[3M]1[1M]", graph_.get()));

    FragById fragById;
    fragById.emplace(
        "frag1",
        Frag(
            ReadWithAlign(Read(ReadId("frag1", MateNumber::kFirstMate), r1Seq, false), *r1Align),
            ReadWithAlign(Read(ReadId("frag1", MateNumber::kSecondMate), rightFlank_.substr(60, 20), true), *m1Align)));
    fragById.emplace(
        "frag2",
        Frag(
            ReadWithAlign(Read(ReadId("frag2", MateNumber::kFirstMate), "CAGCAGCAG", false), *r2Align),
            ReadWithAlign(Read(ReadId("frag2", MateNumber::kSecondMate), "AGCAGCAGC", true), *m2Align), true));

    FragPathAlignsById fragPathAlignsById;
    fragPathAlignsById["frag1"].emplace_back(ReadPathAlign(hap, 0, 0, r1Align), ReadPathAlign(hap, 0, 11, m1Align));
    fragPathAlignsById["frag2"].emplace_back(ReadPathAlign(hap, 0, 3, r2Align), ReadPathAlign(hap, 0, 6, m2Align));
    const FragAssignment fragAssignment({ "frag1", "frag2" }, { 0, 0 });

    const auto encoded = encodeCompressedReadViz(paths, fragById, fragAssignment, fragPathAlignsById);
    ASSERT_TRUE(encoded.has_value());

    const DecodedReadViz decoded = decodeCompressedReadViz(*encoded);
    ASSERT_EQ(1u, decoded.panels.size());
    ASSERT_EQ(3u, decoded.panels[0].reads.size());
    int numOfftargetReads = 0;
    for (const auto& read : decoded.panels[0].reads)
    {
        EXPECT_TRUE(read.ops.empty());
        numOfftargetReads += read.isOfftarget;
        EXPECT_EQ(read.start >= 56, read.isOfftarget) << "read at " << read.start;
    }
    EXPECT_EQ(2, numOfftargetReads);

    // Off-target reads are drawn in kOfftargetReadColor by both generateBlueprint() and the decoder
    const auto expectedPlots = generateBlueprint(paths, fragById, fragAssignment, fragPathAlignsById);
    const auto actualPlots = decodeCompressedReadVizToLanePlots(*encoded);
    ASSERT_EQ(expectedPlots.size(), actualPlots.size());
    assertLanePlotsVisuallyIdentical(expectedPlots[0], actualPlots[0]);
    int numOfftargetColoredFeatures = 0;
    for (size_t lane = 2; lane < actualPlots[0].size(); ++lane)
    {
        for (const auto& segment : actualPlots[0][lane].segments)
        {
            for (const auto& feature : segment.features)
            {
                numOfftargetColoredFeatures += feature.fill == kOfftargetReadColor;
            }
        }
    }
    EXPECT_EQ(2, numOfftargetColoredFeatures);
}

TEST_F(SimpleRepeatVizTest, AllEditTypesOverhangingSoftclipsLongOpsAndNonAcgtBases)
{
    const Path hap(graph_.get(), 0, { 0, 1, 1, 1, 1, 2 }, 100);  // 4 units -> clipped hapLen = 112
    const vector<Path> paths = { hap };

    // Read 1: overhanging left softclip (20S at offset 60 -> -10), 1bp mismatch + 'N' mismatch, 2bp insertion,
    // 1bp deletion, 35bp long mismatch (>30 to test kInlineLenEscape), overhanging right softclip (10S)
    string r1Bases;
    r1Bases += string(20, 'G');                        // 20S (10bp trimmed off left, 10bp kept at [0..10))
    r1Bases += leftFlank_.substr(60, 10);              // 10M
    r1Bases += "TN";                                   // 2X (includes non-ACGT 'N')
    r1Bases += leftFlank_.substr(72, 28);              // 28M
    r1Bases += "CAG";                                  // node 1: 3M
    r1Bases += "CA";                                   // node 1: 2M
    r1Bases += "TT";                                   // node 1: 2I (insertion)
    r1Bases += "G";                                    // node 1: 1M
    r1Bases += "C";                                    // node 1: 1M (followed by 1D) + 1M
    r1Bases += "G";
    r1Bases += "CAG";                                  // node 1: 3M
    r1Bases += string(35, 'A');                        // node 2: 35X (>30 bp op!)
    r1Bases += rightFlank_.substr(35, 15);             // node 2: 15M
    r1Bases += "NNNNNGGGGG";                           // node 2: 10S (trimmed off past hapLen)

    auto r1Align = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(
        60, "0[20S10M2X28M]1[3M]1[2M2I1M]1[1M1D1M]1[3M]2[35X15M10S]", graph_.get()));

    // Read 2: trailing softclip visible inside plot (with 'N') and insertion right between two mismatches
    string r2Bases = leftFlank_.substr(85, 15) + "CAGCAGCAGCAG" + rightFlank_.substr(0, 5) + "G" + "AA" + "T" + "NCGTN";
    auto r2Align = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(
        85, "0[15M]1[3M]1[3M]1[3M]1[3M]2[5M1X2I1X5S]", graph_.get()));

    auto flankMate = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(60, "2[20M]", graph_.get()));

    FragById fragById;
    fragById.emplace(
        "f1",
        Frag(
            ReadWithAlign(Read(ReadId("f1", MateNumber::kFirstMate), r1Bases, false), *r1Align),
            ReadWithAlign(Read(ReadId("f1", MateNumber::kSecondMate), rightFlank_.substr(60, 20), true), *flankMate)));
    fragById.emplace(
        "f2",
        Frag(
            ReadWithAlign(Read(ReadId("f2", MateNumber::kFirstMate), r2Bases, true), *r2Align),
            ReadWithAlign(Read(ReadId("f2", MateNumber::kSecondMate), rightFlank_.substr(60, 20), false), *flankMate)));

    FragPathAlignsById fragPathAlignsById;
    fragPathAlignsById["f1"].emplace_back(ReadPathAlign(hap, 0, 0, r1Align), ReadPathAlign(hap, 0, 5, flankMate));
    fragPathAlignsById["f2"].emplace_back(ReadPathAlign(hap, 0, 0, r2Align), ReadPathAlign(hap, 0, 5, flankMate));

    const FragAssignment fragAssignment({ "f1", "f2" }, { 0, 0 });

    const auto encoded = encodeCompressedReadViz(paths, fragById, fragAssignment, fragPathAlignsById);
    ASSERT_TRUE(encoded.has_value());

    const DecodedReadViz decoded = decodeCompressedReadViz(*encoded);
    ASSERT_EQ(1u, decoded.panels.size());
    ASSERT_EQ(2u, decoded.panels[0].reads.size());

    const auto expectedPlots = generateBlueprint(paths, fragById, fragAssignment, fragPathAlignsById);
    const auto actualPlots = decodeCompressedReadVizToLanePlots(*encoded);
    ASSERT_EQ(expectedPlots.size(), actualPlots.size());
    assertLanePlotsVisuallyIdentical(expectedPlots[0], actualPlots[0]);
}

TEST_F(SimpleRepeatVizTest, MajorityConsensusDedupWithRevertOverrideAndDeletion)
{
    const Path hap(graph_.get(), 0, { 0, 1, 1, 1, 1, 2 }, 100);  // 4 copies of CAG -> clipped repeat at [50..62)
    const vector<Path> paths = { hap };
    auto flankMate = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(60, "2[20M]", graph_.get()));

    FragById fragById;
    FragPathAlignsById fragPathAlignsById;
    vector<string> fragIds;
    vector<int> assignIdx;

    // 4 reads with clonal C->G mismatch at first base of 2nd repeat unit (clipped hap pos 53)
    for (int i = 0; i < 4; ++i)
    {
        const string fid = "clonal_" + std::to_string(i);
        const int offset = 60 + i * 2;
        const string seq = leftFlank_.substr(offset, 100 - offset) + "CAGGAGCAGCAG" + rightFlank_.substr(0, 20);
        const string cigar = "0[" + std::to_string(100 - offset) + "M]1[3M]1[1X2M]1[3M]1[3M]2[20M]";
        auto aln = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(offset, cigar, graph_.get()));
        fragById.emplace(
            fid,
            Frag(
                ReadWithAlign(Read(ReadId(fid, MateNumber::kFirstMate), seq, (i % 2) == 1), *aln),
                ReadWithAlign(Read(ReadId(fid, MateNumber::kSecondMate), rightFlank_.substr(60, 20), false), *flankMate)));
        fragPathAlignsById[fid].emplace_back(ReadPathAlign(hap, 0, 0, aln), ReadPathAlign(hap, 0, 5, flankMate));
        fragIds.push_back(fid);
        assignIdx.push_back(0);
    }

    // 1 read that matches reference at pos 53 (must trigger Revert op 'R')
    {
        const string fid = "revert";
        const string seq = leftFlank_.substr(70, 30) + "CAGCAGCAGCAG" + rightFlank_.substr(0, 20);
        auto aln = make_shared<GraphAlignment>(
            graphtools::decodeGraphAlignment(70, "0[30M]1[3M]1[3M]1[3M]1[3M]2[20M]", graph_.get()));
        fragById.emplace(
            fid,
            Frag(
                ReadWithAlign(Read(ReadId(fid, MateNumber::kFirstMate), seq, false), *aln),
                ReadWithAlign(Read(ReadId(fid, MateNumber::kSecondMate), rightFlank_.substr(60, 20), false), *flankMate)));
        fragPathAlignsById[fid].emplace_back(ReadPathAlign(hap, 0, 0, aln), ReadPathAlign(hap, 0, 5, flankMate));
        fragIds.push_back(fid);
        assignIdx.push_back(0);
    }

    // 1 read with a DIFFERENT mismatch 'T' at pos 53 (overrides consensus 'G')
    {
        const string fid = "override";
        const string seq = leftFlank_.substr(72, 28) + "CAGTAGCAGCAG" + rightFlank_.substr(0, 20);
        auto aln = make_shared<GraphAlignment>(
            graphtools::decodeGraphAlignment(72, "0[28M]1[3M]1[1X2M]1[3M]1[3M]2[20M]", graph_.get()));
        fragById.emplace(
            fid,
            Frag(
                ReadWithAlign(Read(ReadId(fid, MateNumber::kFirstMate), seq, true), *aln),
                ReadWithAlign(Read(ReadId(fid, MateNumber::kSecondMate), rightFlank_.substr(60, 20), false), *flankMate)));
        fragPathAlignsById[fid].emplace_back(ReadPathAlign(hap, 0, 0, aln), ReadPathAlign(hap, 0, 5, flankMate));
        fragIds.push_back(fid);
        assignIdx.push_back(0);
    }

    // 1 read with a deletion at pos 53 (must override consensus 'G' with Deletion)
    {
        const string fid = "del";
        const string seq = leftFlank_.substr(74, 26) + "CAGAGCAGCAG" + rightFlank_.substr(0, 20);
        auto aln = make_shared<GraphAlignment>(
            graphtools::decodeGraphAlignment(74, "0[26M]1[3M]1[1D2M]1[3M]1[3M]2[20M]", graph_.get()));
        fragById.emplace(
            fid,
            Frag(
                ReadWithAlign(Read(ReadId(fid, MateNumber::kFirstMate), seq, false), *aln),
                ReadWithAlign(Read(ReadId(fid, MateNumber::kSecondMate), rightFlank_.substr(60, 20), false), *flankMate)));
        fragPathAlignsById[fid].emplace_back(ReadPathAlign(hap, 0, 0, aln), ReadPathAlign(hap, 0, 5, flankMate));
        fragIds.push_back(fid);
        assignIdx.push_back(0);
    }

    const FragAssignment fragAssignment(fragIds, assignIdx);
    const auto encoded = encodeCompressedReadViz(paths, fragById, fragAssignment, fragPathAlignsById);
    ASSERT_TRUE(encoded.has_value());

    const DecodedReadViz decoded = decodeCompressedReadViz(*encoded);
    EXPECT_TRUE(decoded.hasConsensusEdits());
    ASSERT_EQ(1u, decoded.panels[0].consensusMismatches.size());
    EXPECT_EQ(53, decoded.panels[0].consensusMismatches[0].pos);
    EXPECT_EQ('G', decoded.panels[0].consensusMismatches[0].base);

    // The 4 clonal reads should have zero residual ops!
    int zeroOpReads = 0;
    int revertOpReads = 0;
    for (const auto& r : decoded.panels[0].reads)
    {
        if (r.ops.empty())
        {
            ++zeroOpReads;
        }
        for (const auto& op : r.ops)
        {
            if (op.type == kCompressedReadVizOpRevert)
            {
                ++revertOpReads;
            }
        }
    }
    EXPECT_EQ(4, zeroOpReads);
    EXPECT_EQ(1, revertOpReads);

    const auto expectedPlots = generateBlueprint(paths, fragById, fragAssignment, fragPathAlignsById);
    const auto actualPlots = decodeCompressedReadVizToLanePlots(*encoded);
    ASSERT_EQ(expectedPlots.size(), actualPlots.size());
    assertLanePlotsVisuallyIdentical(expectedPlots[0], actualPlots[0]);
}

TEST(CompressedReadVizComplexLociTest, CompoundMultiRepeatLocusExactParity)
{
    // HTT-like 5-node graph: leftFlank -> (CAG)* -> CAACAG -> (CCG)* -> rightFlank
    const string leftFlank = makeFlank(80, "GCTAGCTAGG");
    const string rightFlank = makeFlank(80, "TAGCTAGCTT");
    Graph graph(5);
    graph.setNodeSeq(0, leftFlank);
    graph.setNodeSeq(1, "CAG");
    graph.setNodeSeq(2, "CAACAG");
    graph.setNodeSeq(3, "CCG");
    graph.setNodeSeq(4, rightFlank);
    graph.addEdge(0, 1);
    graph.addEdge(1, 1);
    graph.addEdge(1, 2);
    graph.addEdge(2, 3);
    graph.addEdge(3, 3);
    graph.addEdge(3, 4);

    const Path hap0(&graph, 0, { 0, 1, 1, 2, 3, 3, 4 }, 80);          // 2 CAG, 2 CCG
    const Path hap1(&graph, 0, { 0, 1, 1, 1, 2, 3, 3, 3, 4 }, 80);    // 3 CAG, 3 CCG
    const vector<Path> paths = { hap0, hap1 };

    const string r0Seq = leftFlank.substr(50, 30) + "CAGCAGCAACAGCCGCCG" + rightFlank.substr(0, 20);
    auto r0Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(50, "0[30M]1[3M]1[3M]2[6M]3[3M]3[3M]4[20M]", &graph));
    const string r1Seq = leftFlank.substr(55, 25) + "CAGCAGCAGCAACAGCCGCCGCCG" + rightFlank.substr(0, 25);
    auto r1Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(55, "0[25M]1[3M]1[3M]1[3M]2[6M]3[3M]3[3M]3[3M]4[25M]", &graph));
    auto flankMate = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(55, "4[20M]", &graph));

    FragById fragById;
    fragById.emplace(
        "f0",
        Frag(
            ReadWithAlign(Read(ReadId("f0", MateNumber::kFirstMate), r0Seq, false), *r0Align),
            ReadWithAlign(Read(ReadId("f0", MateNumber::kSecondMate), rightFlank.substr(55, 20), true), *flankMate)));
    fragById.emplace(
        "f1",
        Frag(
            ReadWithAlign(Read(ReadId("f1", MateNumber::kFirstMate), r1Seq, true), *r1Align),
            ReadWithAlign(Read(ReadId("f1", MateNumber::kSecondMate), rightFlank.substr(55, 20), false), *flankMate)));

    FragPathAlignsById fragPathAlignsById;
    fragPathAlignsById["f0"].emplace_back(ReadPathAlign(hap0, 0, 0, r0Align), ReadPathAlign(hap0, 0, 6, flankMate));
    fragPathAlignsById["f1"].emplace_back(ReadPathAlign(hap1, 1, 0, r1Align), ReadPathAlign(hap1, 1, 8, flankMate));

    const FragAssignment fragAssignment({ "f0", "f1" }, { 0, 0 });
    const auto encoded = encodeCompressedReadViz(paths, fragById, fragAssignment, fragPathAlignsById);
    ASSERT_TRUE(encoded.has_value());

    const auto expectedPlots = generateBlueprint(paths, fragById, fragAssignment, fragPathAlignsById);
    const auto actualPlots = decodeCompressedReadVizToLanePlots(*encoded);
    ASSERT_EQ(2u, actualPlots.size());
    assertLanePlotsVisuallyIdentical(expectedPlots[0], actualPlots[0]);
    assertLanePlotsVisuallyIdentical(expectedPlots[1], actualPlots[1]);
}

TEST(CompressedReadVizComplexLociTest, IupacMotifAndFlankNBasesExactParity)
{
    // RFC1-like IUPAC repeat (AARRG)* + 'N' in left flank
    string leftFlank = makeFlank(80, "ACGTACGTAC");
    leftFlank[75] = 'N';  // inside kept 50 bp left flank (clipped pos 45)
    const string rightFlank = makeFlank(80, "TGCATGCATG");

    Graph graph(3);
    graph.setNodeSeq(0, leftFlank);
    graph.setNodeSeq(1, "AARRG");
    graph.setNodeSeq(2, rightFlank);
    graph.addEdge(0, 1);
    graph.addEdge(1, 1);
    graph.addEdge(1, 2);

    const Path hap(&graph, 0, { 0, 1, 1, 1, 2 }, 80);  // 3 copies of AARRG
    const vector<Path> paths = { hap };

    // Read 1: matches 'G' at flank N, matches 'AAAGG', 'AAGAG', 'AAAAG' across AARRG copies
    string r1Left = leftFlank.substr(60, 20);
    r1Left[15] = 'G';  // aligns as kMatch against N in flank (or test explicit kMatch)
    const string r1Seq = r1Left + "AAAGG" + "AAGAG" + "AAAAG" + rightFlank.substr(0, 20);
    auto r1Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(60, "0[20M]1[5M]1[5M]1[5M]2[20M]", &graph));

    // Read 2: has a deletion over an 'R' IUPAC base and a mismatch over another 'R' base
    const string r2Seq = leftFlank.substr(70, 10) + "AARG" + "AACGG" + "AAGGG" + rightFlank.substr(0, 15);
    auto r2Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(70, "0[10M]1[2M1D2M]1[2M1X2M]1[5M]2[15M]", &graph));

    auto flankMate = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(55, "2[20M]", &graph));

    FragById fragById;
    fragById.emplace(
        "f1",
        Frag(
            ReadWithAlign(Read(ReadId("f1", MateNumber::kFirstMate), r1Seq, false), *r1Align),
            ReadWithAlign(Read(ReadId("f1", MateNumber::kSecondMate), rightFlank.substr(55, 20), true), *flankMate)));
    fragById.emplace(
        "f2",
        Frag(
            ReadWithAlign(Read(ReadId("f2", MateNumber::kFirstMate), r2Seq, true), *r2Align),
            ReadWithAlign(Read(ReadId("f2", MateNumber::kSecondMate), rightFlank.substr(55, 20), false), *flankMate)));

    FragPathAlignsById fragPathAlignsById;
    fragPathAlignsById["f1"].emplace_back(ReadPathAlign(hap, 0, 0, r1Align), ReadPathAlign(hap, 0, 4, flankMate));
    fragPathAlignsById["f2"].emplace_back(ReadPathAlign(hap, 0, 0, r2Align), ReadPathAlign(hap, 0, 4, flankMate));

    const FragAssignment fragAssignment({ "f1", "f2" }, { 0, 0 });
    const auto encoded = encodeCompressedReadViz(paths, fragById, fragAssignment, fragPathAlignsById);
    ASSERT_TRUE(encoded.has_value());

    const auto expectedPlots = generateBlueprint(paths, fragById, fragAssignment, fragPathAlignsById);
    const auto actualPlots = decodeCompressedReadVizToLanePlots(*encoded);
    ASSERT_EQ(1u, actualPlots.size());
    assertLanePlotsVisuallyIdentical(expectedPlots[0], actualPlots[0]);
}

TEST(CompressedReadVizComplexLociTest, ShortFlanksZeroCopyRepeatAndEmptySecondPanel)
{
    // Flanks shorter than 50 bp (20 bp each) + heterozygous 0/2 copies with all reads on panel 0
    const string leftFlank = makeFlank(20, "ACGT");
    const string rightFlank = makeFlank(20, "TGCA");
    Graph graph(3);
    graph.setNodeSeq(0, leftFlank);
    graph.setNodeSeq(1, "CAG");
    graph.setNodeSeq(2, rightFlank);
    graph.addEdge(0, 1);
    graph.addEdge(1, 1);
    graph.addEdge(0, 2);
    graph.addEdge(1, 2);

    const Path hap0(&graph, 0, { 0, 2 }, 20);          // 0 repeat units
    const Path hap1(&graph, 0, { 0, 1, 1, 2 }, 20);    // 2 repeat units
    const vector<Path> paths = { hap0, hap1 };

    const string r0Seq = leftFlank.substr(5, 15) + rightFlank.substr(0, 15);
    auto r0Align = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(5, "0[15M]2[15M]", &graph));
    auto flankMate = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(0, "2[10M]", &graph));

    FragById fragById;
    fragById.emplace(
        "f0",
        Frag(
            ReadWithAlign(Read(ReadId("f0", MateNumber::kFirstMate), r0Seq, false), *r0Align),
            ReadWithAlign(Read(ReadId("f0", MateNumber::kSecondMate), rightFlank.substr(0, 10), true), *flankMate)));

    FragPathAlignsById fragPathAlignsById;
    fragPathAlignsById["f0"].emplace_back(ReadPathAlign(hap0, 0, 0, r0Align), ReadPathAlign(hap0, 0, 1, flankMate));

    const FragAssignment fragAssignment({ "f0" }, { 0 });
    const auto encoded = encodeCompressedReadViz(paths, fragById, fragAssignment, fragPathAlignsById);
    ASSERT_TRUE(encoded.has_value());

    const DecodedReadViz decoded = decodeCompressedReadViz(*encoded);
    ASSERT_EQ(2u, decoded.panels.size());
    EXPECT_EQ(1u, decoded.panels[0].reads.size());
    EXPECT_EQ(0u, decoded.panels[1].reads.size());

    const auto expectedPlots = generateBlueprint(paths, fragById, fragAssignment, fragPathAlignsById);
    const auto actualPlots = decodeCompressedReadVizToLanePlots(*encoded);
    ASSERT_EQ(2u, actualPlots.size());
    assertLanePlotsVisuallyIdentical(expectedPlots[0], actualPlots[0]);
    assertLanePlotsVisuallyIdentical(expectedPlots[1], actualPlots[1]);
}

TEST_F(SimpleRepeatVizTest, MalformedPayloadsThrowCleanly)
{
    const Path hap(graph_.get(), 0, { 0, 1, 1, 2 }, 100);
    const string seq = leftFlank_.substr(70, 30) + "CAGCAG" + rightFlank_.substr(0, 30);
    auto aln = make_shared<GraphAlignment>(
        graphtools::decodeGraphAlignment(70, "0[30M]1[3M]1[3M]2[30M]", graph_.get()));
    auto mate = make_shared<GraphAlignment>(graphtools::decodeGraphAlignment(60, "2[20M]", graph_.get()));

    FragById fragById;
    fragById.emplace(
        "f1",
        Frag(
            ReadWithAlign(Read(ReadId("f1", MateNumber::kFirstMate), seq, false), *aln),
            ReadWithAlign(Read(ReadId("f1", MateNumber::kSecondMate), rightFlank_.substr(60, 20), true), *mate)));
    FragPathAlignsById aligns;
    aligns["f1"].emplace_back(ReadPathAlign(hap, 0, 0, aln), ReadPathAlign(hap, 0, 3, mate));
    const auto valid = encodeCompressedReadViz({ hap }, fragById, FragAssignment({ "f1" }, { 0 }), aligns);
    ASSERT_TRUE(valid.has_value());

    const vector<uint8_t> validBytes = base64UrlDecode(*valid);

    // Empty payload
    EXPECT_THROW(decodeCompressedReadViz(""), std::runtime_error);

    // Unsupported version (v2)
    {
        auto bytes = validBytes;
        bytes[0] = static_cast<uint8_t>((2u << 4) | (bytes[0] & 0x0Fu));
        EXPECT_THROW(decodeCompressedReadViz(base64UrlEncode(bytes)), std::runtime_error);
    }

    // Unsupported deflated flag
    {
        auto bytes = validBytes;
        bytes[0] |= kCompressedReadVizFlagDeflated;
        EXPECT_THROW(decodeCompressedReadViz(base64UrlEncode(bytes)), std::runtime_error);
    }

    // Trailing garbage byte
    {
        auto bytes = validBytes;
        bytes.push_back(0x00);
        EXPECT_THROW(decodeCompressedReadViz(base64UrlEncode(bytes)), std::runtime_error);
    }

    // Truncated at every prefix length
    for (size_t cut = 0; cut < validBytes.size(); ++cut)
    {
        vector<uint8_t> truncated(validBytes.begin(), validBytes.begin() + static_cast<ptrdiff_t>(cut));
        EXPECT_THROW(decodeCompressedReadViz(base64UrlEncode(truncated)), std::runtime_error) << "cut=" << cut;
    }
}
