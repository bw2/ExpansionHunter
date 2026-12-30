// Differential harness for the Rust port (self-contained locus helpers and REViewer helpers): generates pseudo-random
// inputs from a seed (splitmix64, mirrored draw for draw by crates/ehunter/examples/locus_helpers_parity.rs) and prints
// the oracle's outputs, one line per case. Built and run by run_locus_helpers_parity.sh.
// Usage: harness <component> <seed> <num_cases>
//   components: strand, consensus, plot, tract, irr, discovery, buffer
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <htslib/sam.h>

#include "graphalign/GraphAlignment.hh"
#include "graphalign/GraphAlignmentOperations.hh"
#include "graphcore/Graph.hh"
#include "graphcore/GraphBuilders.hh"
#include "graphutils/SequenceOperations.hh"

#include "core/CountTable.hh"
#include "core/GenomicRegion.hh"
#include "core/Parameters.hh"
#include "genotyping/AlleleChecker.hh"
#include "genotyping/RepeatGenotype.hh"
#include "locus/AlignmentBuffer.hh"
#include "locus/IrrPairFinder.hh"
#include "locus/LocusFindings.hh"
#include "locus/LocusSpecification.hh"
#include "locus/OfftargetRegionDiscovery.hh"
#include "locus/RepeatTractEdges.hh"
#include "locus/VariantFindings.hh"
#include "reviewer/ConsensusSequence.hh"
#include "reviewer/Metrics.hh"
#include "reviewer/ReviewerWorkflow.hh"

#include "parity_common.hh"
#include "plot_conditions.hh"

using namespace ehunter;
using graphtools::Graph;
using std::string;
using std::vector;

// strand: every (forward, reverse) pair with both counts in [0, 2000], then num_cases random pairs
static void runStrand(uint64_t seed, uint64_t numCases)
{
    for (int forward = 0; forward <= 2000; ++forward)
    {
        for (int reverse = 0; reverse <= 2000; ++reverse)
        {
            std::printf("g %d %d %s\n", forward, reverse,
                        hexBits(reviewer::computeStrandBiasBinomialPhred(forward, reverse)).c_str());
        }
    }
    for (uint64_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        int forward = 0;
        int reverse = 0;
        switch (rng.int32(0, 3))
        {
        case 0:
            forward = rng.int32(0, 1000000);
            reverse = rng.int32(0, 1000000);
            break;
        case 1:
        {
            const int n = rng.int32(0, 1000000);
            forward = rng.int32(0, n);
            reverse = n - forward;
            break;
        }
        case 2:
        {
            const int half = rng.int32(0, 1000000);
            forward = half;
            reverse = half + rng.int32(0, 4000);
            break;
        }
        default:
            forward = rng.int32(0, 1 << 30);
            reverse = rng.int32(0, 50);
            break;
        }
        if (rng.int32(0, 1) == 1)
        {
            std::swap(forward, reverse);
        }
        std::printf("r %d %d %s\n", forward, reverse,
                    hexBits(reviewer::computeStrandBiasBinomialPhred(forward, reverse)).c_str());
    }
}

static string votesString(const reviewer::PositionVotes& votes)
{
    std::ostringstream out;
    for (int i = 0; i != 4; ++i)
    {
        out << hexBits(votes.weights[i]) << ",";
    }
    for (int i = 0; i != 4; ++i)
    {
        out << votes.counts[i] << ",";
    }
    out << votes.coverage << "," << votes.consensusBase() << "," << votes.consensusBaseCount() << ","
        << hexBits(votes.totalWeight()) << "," << votes.hasVotes();
    return out.str();
}

static void runConsensus(uint64_t seed, uint64_t numCases)
{
    for (uint64_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        reviewer::PositionVotes votes;
        const int numVotes = rng.int32(0, 25);
        const int weightMode = rng.int32(0, 3);
        for (int vote = 0; vote != numVotes; ++vote)
        {
            const char base = rng.pick("ACGTacgtNX-n");
            double weight = 0.99;
            if (weightMode == 1)
            {
                weight = rng.unif();
            }
            else if (weightMode == 2)
            {
                weight = rng.int32(0, 3) * 0.5;
            }
            else if (weightMode == 3)
            {
                weight = rng.unif() * 4 - 2;
            }
            votes.addVote(base, weight);
        }

        reviewer::AlleleConsensus consensus;
        consensus.alleleIndex = 0;
        consensus.repeatLength = rng.int32(0, 30);
        consensus.positions.resize(consensus.repeatLength);
        for (auto& position : consensus.positions)
        {
            const int kind = rng.int32(0, 3);
            if (kind == 0)
            {
                continue;
            }
            position = reviewer::PositionVotes();
            if (kind == 1)
            {
                continue;
            }
            const int numPositionVotes = rng.int32(1, 12);
            for (int vote = 0; vote != numPositionVotes; ++vote)
            {
                const char base = rng.pick("ACGTacgtN");
                const double weight = rng.int32(0, 1) == 0 ? 0.99 : rng.int32(1, 4) * 0.25;
                position->addVote(base, weight);
            }
        }
        const int numReads = rng.int32(0, 8);
        for (int read = 0; read != numReads; ++read)
        {
            reviewer::AlleleConsensus::ReadExtent extent;
            extent.firstPos = rng.int32(0, 25);
            extent.lastPos = rng.int32(extent.firstPos - 2, extent.firstPos + 30);
            const int numIndels = rng.int32(0, 3);
            for (int i = 0; i != numIndels; ++i)
            {
                InterruptingIndel indel;
                indel.deletedLength = rng.int32(0, 2);
                indel.leftmostPos = rng.int32(1, 12);
                indel.rightmostPos = rng.int32(0, 9) == 0 ? rng.int32(indel.leftmostPos, indel.leftmostPos + 3)
                                                          : indel.leftmostPos + indel.deletedLength + rng.int32(0, 4);
                extent.interruptingIndels.push_back(indel);
            }
            consensus.readExtents.push_back(extent);
        }
        const int minReads = rng.int32(0, 4);

        std::ostringstream indels;
        for (const InterruptingIndel& indel : consensus.findInterruptingIndels(minReads))
        {
            indels << indel.leftmostPos << "," << indel.rightmostPos << "," << indel.deletedLength << ";";
        }
        std::printf("%llu v=%s s=%s rs=%s k=%d i=%s\n", static_cast<unsigned long long>(caseIndex),
                    votesString(votes).c_str(), consensus.toString().c_str(), consensus.toReadSupportString().c_str(),
                    consensus.knownPositions(), indels.str().c_str());
    }
}

static const PlotThresholdComparisonOp kComparisonOps[] = { PlotThresholdComparisonOp::kLessThan,
    PlotThresholdComparisonOp::kLessThanOrEqual, PlotThresholdComparisonOp::kEqual,
    PlotThresholdComparisonOp::kNotEqual, PlotThresholdComparisonOp::kGreaterThanOrEqual,
    PlotThresholdComparisonOp::kGreaterThan };

// The result is -1 where there are conditions but no repeat of the specification has a genotype (see plot_conditions.hh)
static void runPlot(uint64_t seed, uint64_t numCases)
{
    for (uint64_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        const int policyDraw = rng.int32(0, 5);
        const PlotPolicy policy
            = policyDraw == 0 ? PlotPolicy::kAll : (policyDraw == 1 ? PlotPolicy::kNone : PlotPolicy::kConditional);
        vector<PlotReadVisualization> conditions;
        const int numConditions = rng.int32(0, 3);
        for (int i = 0; i != numConditions; ++i)
        {
            PlotReadVisualization condition;
            condition.appliedTo
                = rng.int32(0, 1) == 0 ? PlotThresholdAppliedTo::kShortAllele : PlotThresholdAppliedTo::kLongAllele;
            condition.op = kComparisonOps[rng.int32(0, 5)];
            condition.threshold = rng.int32(-2, 40);
            conditions.push_back(condition);
        }
        Graph graph(3);
        graph.setNodeSeq(0, "ATTCGA");
        graph.setNodeSeq(1, "CAG");
        graph.setNodeSeq(2, "ATGTCG");
        LocusSpecification spec("LOCUS", ChromType::kAutosome, { GenomicRegion(0, 100, 200) }, graph, {},
                                GenotyperParameters(10), false, conditions);
        spec.setPlotPolicy(policy);
        const int numVariants = rng.int32(0, 3);
        for (int i = 0; i != numVariants; ++i)
        {
            const string id = "V" + std::to_string(rng.int32(0, 4));
            const int type = rng.int32(0, 2);
            if (type == 2)
            {
                spec.addVariantSpecification(
                    id, VariantClassification(VariantType::kSmallVariant, VariantSubtype::kInsertion),
                    GenomicRegion(0, 100, 101), { 1 }, boost::none);
            }
            else
            {
                spec.addVariantSpecification(
                    id,
                    VariantClassification(
                        VariantType::kRepeat, type == 0 ? VariantSubtype::kCommonRepeat : VariantSubtype::kRareRepeat),
                    GenomicRegion(0, 100, 130), { 1 }, boost::none);
            }
        }
        LocusFindings findings;
        for (int idIndex = 0; idIndex != 5; ++idIndex)
        {
            const string id = "V" + std::to_string(idIndex);
            const int kind = rng.int32(0, 4);
            if (kind == 1)
            {
                findings.findingsForEachVariant[id] = std::make_unique<RepeatFindings>(
                    CountTable(), CountTable(), CountTable(), AlleleCount::kTwo, boost::none,
                    static_cast<GenotypeFilter>(0));
            }
            else if (kind == 2 || kind == 3)
            {
                vector<int32_t> sizes;
                const int numAlleles = rng.int32(1, 2);
                sizes.push_back(rng.int32(0, 40));
                if (numAlleles == 2)
                {
                    const int other = rng.int32(0, 40);
                    sizes.push_back(std::max(sizes[0], other));
                    sizes[0] = std::min(sizes[0], other);
                }
                findings.findingsForEachVariant[id] = std::make_unique<RepeatFindings>(
                    CountTable(), CountTable(), CountTable(), AlleleCount::kTwo, RepeatGenotype(3, sizes),
                    static_cast<GenotypeFilter>(0));
            }
            else if (kind == 4)
            {
                findings.findingsForEachVariant[id] = std::make_unique<SmallVariantFindings>(
                    0, 0, AlleleCheckSummary(AlleleStatus::kUncertain, 0), AlleleCheckSummary(AlleleStatus::kUncertain, 0),
                    AlleleCount::kTwo, boost::none, static_cast<GenotypeFilter>(0));
            }
        }
        const bool isCompared
            = policy != PlotPolicy::kConditional || conditions.empty() || anyRepeatHasGenotype(spec, findings);
        std::printf("%llu %d\n", static_cast<unsigned long long>(caseIndex),
                    isCompared ? static_cast<int>(reviewer::shouldPlotReadVisualization(spec, findings)) : -1);
    }
}

// BAM operation codes drawn for the tract component, weighted toward matches
static int drawOperation(Rng& rng)
{
    const int draw = rng.int32(0, 19);
    if (draw < 8)
    {
        return BAM_CMATCH;
    }
    if (draw < 11)
    {
        return BAM_CINS;
    }
    if (draw < 13)
    {
        return BAM_CDEL;
    }
    return draw - 10; // N S H P = X B
}

static void runTract(uint64_t seed, uint64_t numCases)
{
    for (uint64_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        const int64_t locusStart = rng.integer(0, 200);
        const int64_t locusEnd = locusStart + rng.integer(0, 60);
        const int motifSize = rng.int32(1, 6);
        RepeatTractEdges edges(locusStart, locusEnd, motifSize);
        int64_t referencePosition = locusStart - rng.integer(0, 60);
        int readPosition = rng.int32(0, 5);
        const int numOperations = rng.int32(1, 12);
        for (int i = 0; i != numOperations; ++i)
        {
            const int operation = drawOperation(rng);
            int length = 0;
            if (operation == BAM_CINS)
            {
                length = rng.int32(0, 1) == 0 ? motifSize * rng.int32(0, 5) : rng.int32(1, 20);
            }
            else
            {
                length = rng.int32(0, 40);
            }
            edges.addOperation(operation, length, referencePosition, readPosition);
            if (operation == BAM_CMATCH || operation == BAM_CDEL || operation == BAM_CREF_SKIP
                || operation == BAM_CEQUAL || operation == BAM_CDIFF)
            {
                referencePosition += length;
            }
            if (operation == BAM_CMATCH || operation == BAM_CINS || operation == BAM_CSOFT_CLIP
                || operation == BAM_CEQUAL || operation == BAM_CDIFF)
            {
                readPosition += length;
            }
        }
        std::printf("%llu %d %lld %d %d %d %d %d %d\n", static_cast<unsigned long long>(caseIndex), edges.start,
                    static_cast<long long>(edges.referencePositionAtStart), edges.end, edges.startsWithEdgeInsertion,
                    edges.endsWithEdgeInsertion, edges.alleleLength, edges.wholeMotifInsertedBasesLeftOfTract,
                    edges.wholeMotifInsertedBasesRightOfTract);
    }
}

// A read of the repeat (with errors, lowercase bases and either strand), or occasionally a random sequence
static string drawRead(Rng& rng, const string& motif)
{
    const int length = rng.int32(1, 150);
    string read;
    if (rng.int32(0, 19) == 0)
    {
        for (int i = 0; i != length; ++i)
        {
            read += rng.pick("ACGTN");
        }
        return read;
    }
    const int motifLength = static_cast<int>(motif.size());
    const int rotation = rng.int32(0, motifLength - 1);
    for (int i = 0; i != length; ++i)
    {
        char base = motif[(rotation + i) % motifLength];
        if (string("ACGT").find(base) == string::npos)
        {
            base = rng.pick("ACGT");
        }
        const int error = rng.int32(0, 99);
        if (error < 5)
        {
            base = rng.pick("ACGTN");
        }
        else if (error < 10)
        {
            base = static_cast<char>(std::tolower(static_cast<unsigned char>(base)));
        }
        read += base;
    }
    return rng.int32(0, 1) == 0 ? read : graphtools::reverseComplement(read);
}

static string repeatNodeAlignmentString(const locus::RepeatNodeAlignment& alignment)
{
    return std::to_string(alignment.isReverseComplemented) + "," + alignment.align.path().encode() + ","
        + alignment.align.generateCigar();
}

static void runIrr(uint64_t seed, uint64_t numCases)
{
    for (uint64_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        const int motifLength = rng.int32(1, 8);
        string motif;
        for (int i = 0; i != motifLength; ++i)
        {
            motif += rng.pick("ACGTACGTACGTACGTRYNW");
        }
        const Graph graph = graphtools::makeStrGraph("ATTCGA", motif, "ATGTCG");
        const string read = drawRead(rng, motif);
        const string mate = drawRead(rng, motif);
        string targetMotif = motif;
        if (rng.int32(0, 3) == 0)
        {
            targetMotif.clear();
            const int targetLength = rng.int32(1, 6);
            for (int i = 0; i != targetLength; ++i)
            {
                targetMotif += rng.pick("ACGT");
            }
        }
        const locus::IrrPairFinder finder(targetMotif);
        std::printf("%llu r=%s m=%s i=%d%d%d\n", static_cast<unsigned long long>(caseIndex),
                    repeatNodeAlignmentString(locus::alignToRepeatNode(graph, 1, read)).c_str(),
                    repeatNodeAlignmentString(locus::alignToRepeatNode(graph, 1, mate)).c_str(),
                    finder.isInrepeatRead(read), finder.isInrepeatRead(mate), finder.check(read, mate));
    }
}

static double drawRate(Rng& rng)
{
    switch (rng.int32(0, 5))
    {
    case 0:
        return 0.0;
    case 1:
        return rng.unif() * 0.5;
    case 2:
        return rng.unif() * 1e-4;
    case 3:
    {
        const double scale = powerOfTen(rng.integer(-8, 3));
        return scale * rng.unif();
    }
    case 4:
    {
        const double specials[] = { std::nan(""), INFINITY, -1.0, 1e300 };
        return specials[rng.int32(0, 3)];
    }
    default:
        return rng.unif() * 5;
    }
}

static void runDiscovery(uint64_t seed, uint64_t numCases)
{
    for (uint64_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        vector<GenomicRegion> seeds;
        const int numSeeds = rng.int32(0, 40);
        for (int i = 0; i != numSeeds; ++i)
        {
            const int32_t contig = rng.int32(0, 3);
            const int64_t start = rng.int32(0, 1) == 0 ? rng.integer(0, 1000) : rng.integer(0, 20000);
            seeds.emplace_back(contig, start, start + rng.integer(1, 300));
        }
        vector<GenomicRegion> locusRegions;
        const int numLocusRegions = rng.int32(0, 3);
        for (int i = 0; i != numLocusRegions; ++i)
        {
            const int32_t contig = rng.int32(0, 3);
            const int64_t start = rng.integer(0, 20000);
            locusRegions.emplace_back(contig, start, start + rng.integer(0, 3000));
        }
        std::ostringstream out;
        for (const DiscoveredRegion& region : buildDiscoveredRegions(seeds, locusRegions))
        {
            out << region.region.contigIndex() << "," << region.region.start() << "," << region.region.end() << ","
                << region.numSeeds << ";";
        }
        const double rate = drawRate(rng);
        const int64_t regionStart = rng.integer(0, 1000000);
        const GenomicRegion region(0, regionStart, regionStart + rng.integer(0, 100000));
        const int readLength = rng.int32(0, 300);
        std::printf("%llu %s %lld\n", static_cast<unsigned long long>(caseIndex), out.str().c_str(),
                    static_cast<long long>(maxReadsInDiscoveredRegion(rate, region, readLength)));
    }
}

static const char* kBufferCigars[] = { "0[4M]1[3M]", "1[3M]2[4M]", "0[4M]1[3M]1[3M]2[4M]", "1[2M1X]",
                                       "0[1M1I3M]1[3M]" };

static string drawBases(Rng& rng)
{
    string bases;
    const int length = rng.int32(0, 10);
    for (int i = 0; i != length; ++i)
    {
        bases += rng.pick("ACGT");
    }
    return bases;
}

static void runBuffer(uint64_t seed, uint64_t numCases)
{
    const Graph graph = graphtools::makeStrGraph("ATAT", "CCG", "ATTT");
    for (uint64_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        locus::AlignmentBuffer buffer;
        const int numInserts = rng.int32(0, 12);
        for (int i = 0; i != numInserts; ++i)
        {
            const string fragmentId = "f" + std::to_string(rng.int32(0, 6));
            const string readBases = drawBases(rng);
            const char* readCigar = kBufferCigars[rng.int32(0, 4)];
            const bool readIsForwardStrand = rng.int32(0, 1) == 1;
            const string mateBases = drawBases(rng);
            const char* mateCigar = kBufferCigars[rng.int32(0, 4)];
            const bool mateIsForwardStrand = rng.int32(0, 1) == 1;
            const bool isOfftargetIrrPair = rng.int32(0, 1) == 1;
            buffer.tryInsertFragment(locus::AlignedFragment{ fragmentId, readBases,
                graphtools::decodeGraphAlignment(0, readCigar, &graph), readIsForwardStrand, mateBases,
                graphtools::decodeGraphAlignment(0, mateCigar, &graph), mateIsForwardStrand, isOfftargetIrrPair });
        }
        std::ostringstream out;
        for (const auto& [fragmentId, fragment] : buffer.getBuffer())
        {
            out << fragmentId << "," << fragment.fragmentId << "," << fragment.readBases << ","
                << fragment.readAlignment.generateCigar() << "," << fragment.readIsForwardStrand << ","
                << fragment.mateBases << "," << fragment.mateAlignment.generateCigar() << ","
                << fragment.mateIsForwardStrand << "," << fragment.isOfftargetIrrPair << ";";
        }
        std::printf("%llu %zu %d %s\n", static_cast<unsigned long long>(caseIndex), buffer.size(), buffer.empty(),
                    out.str().c_str());
    }
}

int main(int argc, char** argv)
{
    if (argc < 4)
    {
        std::cerr << "Usage: " << argv[0] << " <strand|consensus|plot|tract|irr|discovery|buffer> <seed> <num_cases>\n";
        return 2;
    }
    const string component = argv[1];
    const uint64_t seed = std::strtoull(argv[2], nullptr, 10);
    const uint64_t numCases = std::strtoull(argv[3], nullptr, 10);
    if (component == "strand")
    {
        runStrand(seed, numCases);
    }
    else if (component == "consensus")
    {
        runConsensus(seed, numCases);
    }
    else if (component == "plot")
    {
        runPlot(seed, numCases);
    }
    else if (component == "tract")
    {
        runTract(seed, numCases);
    }
    else if (component == "irr")
    {
        runIrr(seed, numCases);
    }
    else if (component == "discovery")
    {
        runDiscovery(seed, numCases);
    }
    else if (component == "buffer")
    {
        runBuffer(seed, numCases);
    }
    else
    {
        std::cerr << "Unknown component " << component << "\n";
        return 2;
    }
    return 0;
}
