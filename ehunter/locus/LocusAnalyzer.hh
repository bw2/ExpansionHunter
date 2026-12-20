//
// ExpansionHunter
// Copyright 2016-2021 Illumina, Inc.
// All rights reserved.
//
// Author: Egor Dolzhenko <edolzhenko@illumina.com>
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

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <boost/optional.hpp>

#include "graphalign/GappedAligner.hh"
#include "io/BamletWriter.hh"

#include "core/GenomicRegion.hh"
#include "core/LocusStats.hh"
#include "core/Read.hh"
#include "locus/AlignmentBuffer.hh"
#include "locus/IrrPairFinder.hh"
#include "locus/LocusAligner.hh"
#include "locus/LocusFindings.hh"
#include "locus/LocusSpecification.hh"
#include "locus/VariantAnalyzer.hh"

namespace ehunter
{
class RepeatAnalyzer;

namespace locus
{

// Regions of the reference genome that can contain reads that originated in a given locus are partitioned into target
// and offtarget regions. Target regions typically consist of the reference region of the locus and possibly other
// highly-similar regions where reads typically misalign. Offtarget regions are regions where certain kinds of
// relevant reads might occasionally misalign and that require special handling (usually for efficiency reasons).
enum class RegionType
{
    kTarget,
    kOfftarget
};

class LocusAnalyzer
{
public:
    using Align = graphtools::GraphAlignment;
    using Node = graphtools::NodeId;

    LocusAnalyzer(LocusSpecification locusSpec, const HeuristicParameters& params, BamletWriterPtr writer,
                  bool enableAlleleQualityMetrics = true, bool enableConsensusSequences = true,
                  bool enableFlankingVariants = false, bool enableCompressedReadViz = true);
    ~LocusAnalyzer();

    const std::string& locusId() const { return locusSpec_.locusId(); }
    const LocusSpecification& locusSpec() const { return locusSpec_; }

    void processMates(Read& read, Read* mate, RegionType regionType, graphtools::AlignerSelector& alignerSelector);
    LocusFindings analyze(
        Sex sampleSex, boost::optional<double> genomeWideDepth,
        const std::string& outputPrefix = "");

    const boost::optional<IrrPairFinder>& irrPairFinder() const { return irrPairFinder_; }
    void addIrrPairFinder(std::string motif);

    // For a locus with off-target region discovery, the in-repeat read test for the repeat discovery runs for
    // (LocusSpecification::offtargetDiscoveryVariantIndex). It is kept apart from irrPairFinder(), whose presence would
    // make the regular genotype count in-repeat pairs that do not align to the locus.
    const boost::optional<IrrPairFinder>& offtargetDiscoveryIrrPairFinder() const
    {
        return offtargetDiscoveryIrrPairFinder_;
    }
    // At a locus with off-target region discovery, gives the analyzer of the repeat discovery runs for the number of
    // in-repeat read pairs found in the discovered off-target regions (see
    // RepeatAnalyzer::setCountOfDiscoveredOfftargetReadPairs), and keeps the pairs for the read visualizations of the
    // genotype with off-target reads (see analyze)
    void setDiscoveredOfftargetReadPairs(std::vector<std::pair<Read, Read>> readPairs);

    void addRepeatAnalyzer(std::string variantId, Node nodeId);
    void addSmallVariantAnalyzer(
        std::string variantId, VariantSubtype subtype, std::vector<Node> nodes, boost::optional<Node> refNode);

private:
    void processOntargetMates(Read& read, Read* mate, graphtools::AlignerSelector& alignerSelector);
    void processOfftargetMates(const Read& read, const Read& mate);
    void runVariantAnalysis(const Read& read, const Align& readAlign, const Read& mate, const Align& mateAlign);
    // At a locus with off-target region discovery whose genotype with off-target reads (GenotypeWithOfftargetReads)
    // differs from its regular genotype, runs REViewer a second time, with that genotype for the repeat discovery runs
    // for and the regular genotypes of any other repeats, on the buffered reads plus offtargetReadPairs_, drawn as
    // off-target reads. Sets the findings' compressedReadVizWithOfftargetReads, and
    // writes <outputPrefix>.<LocusId>.with_offtarget_reads.svg when the plot policy calls for an image with either
    // genotype of the repeat discovery runs for. The regular outputs stay as they are.
    void addReadVisualizationsWithOfftargetReads(LocusFindings& locusFindings, const std::string& outputPrefix) const;

    LocusSpecification locusSpec_;

    // Whether to compute allele quality metrics (controlled by --dont-output-quality-metrics flag)
    bool enableAlleleQualityMetrics_;

    // Whether to build consensus allele sequences (controlled by --dont-output-consensus-sequences flag)
    bool enableConsensusSequences_;

    // Whether to find variants in the locus flanks (controlled by --output-flanking-variants flag)
    bool enableFlankingVariants_;

    // Whether to emit CompressedReadViz in JSON output (disabled by --disable-compressed-readviz-output)
    bool enableCompressedReadViz_;

    // Read alignments are optionally buffered for custom additional analysis at certain loci
    std::shared_ptr<locus::AlignmentBuffer> alignmentBuffer_;

    LocusAligner aligner_;
    LocusStatsCalculator statsCalc_;
    boost::optional<IrrPairFinder> irrPairFinder_;
    boost::optional<IrrPairFinder> offtargetDiscoveryIrrPairFinder_;
    // The analyzer of the repeat off-target region discovery runs for, owned by variantAnalyzers_ (null without
    // discovery)
    RepeatAnalyzer* offtargetDiscoveryRepeatAnalyzer_ = nullptr;
    // At a locus with off-target region discovery, the in-repeat read pairs the genotype with off-target reads adds:
    // those found in the discovered regions, and those placed at the locus whose reads didn't align to it. Kept only
    // when there is an alignment buffer, for addReadVisualizationsWithOfftargetReads.
    std::vector<std::pair<Read, Read>> offtargetReadPairs_;
    std::vector<std::unique_ptr<VariantAnalyzer>> variantAnalyzers_;
};

}
}
