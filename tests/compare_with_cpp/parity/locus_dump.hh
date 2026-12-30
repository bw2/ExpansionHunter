// Code shared by the locus harnesses locus/locus_harness.cpp and reviewer_locus/reviewer_locus_harness.cpp: the dumped
// locus and its fragments, the records both dump formats have, the specification and the reads an analyzer is given for
// a dumped locus, the text form of its core findings, the dump of the reads seeking mode gives each locus, and the
// pseudo-random loci. The reviewer_locus dump format adds the fields only REViewer reads (the node regions, the bases
// next to the flanks and the plot conditions), of which the locus one keeps only the number of plot conditions; each
// harness writes and reads the fields that only its own format has.
#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <boost/optional.hpp>

#include "graphcore/Graph.hh"
#include "graphutils/SequenceOperations.hh"

#include "core/Common.hh"
#include "core/Parameters.hh"
#include "core/ReadPairs.hh"
#include "genotyping/RepeatGenotype.hh"
#include "io/GraphBlueprint.hh"
#include "io/LocusSpecDecoding.hh"
#include "io/RegionGraph.hh"
#include "locus/LocusAnalyzer.hh"
#include "locus/LocusFindings.hh"
#include "locus/LocusSpecification.hh"
#include "locus/VariantFindings.hh"
#include "sample/AnalyzerFinder.hh"

#include "parity_dump.hh"
#include "random_locus.hh"
#include "seeking_collection.hh"

// ----------------------------------------------------------------------------------------------------------------
// Dump records
// ----------------------------------------------------------------------------------------------------------------

struct DumpFragment
{
    std::string id;
    std::vector<DumpRead> reads; // 1 or 2
};

struct DumpVariant
{
    std::string id;
    char type; // 'R' or 'S'
    std::string subtype;
    std::vector<graphtools::NodeId> nodes;
    boost::optional<graphtools::NodeId> refNode;
};

struct DumpLocus
{
    std::string id;
    char chromType;
    double minLocusCoverage;
    double errorRate;
    double likelihoodRatioThreshold;
    int minBreakpointSpanningReads;
    std::optional<size_t> discoveryVariantIndex;
    bool rfc1;
    char baseAfterLeftFlank = 'N';
    char baseBeforeRightFlank = 'N';
    std::vector<std::string> nodeSeqs;
    std::vector<std::pair<graphtools::NodeId, graphtools::NodeId>> edges;
    std::vector<ehunter::GenomicRegion> nodeRegions;
    std::vector<ehunter::PlotReadVisualization> plotConditions;
    std::vector<DumpVariant> variants;
    std::vector<DumpFragment> fragments;
    boost::optional<std::vector<DumpFragment>> discoveredPairs;
    std::vector<DumpFragment> syntheticPairs;
};

// What each plot condition of a locus dump, which keeps only their number, stands for
const ehunter::PlotReadVisualization kPlaceholderPlotCondition{ ehunter::PlotThresholdAppliedTo::kLongAllele,
    ehunter::PlotThresholdComparisonOp::kGreaterThan, 0 };

inline char encodeChromType(ehunter::ChromType chromType)
{
    switch (chromType)
    {
    case ehunter::ChromType::kX:
        return 'X';
    case ehunter::ChromType::kY:
        return 'Y';
    case ehunter::ChromType::kAutosome:
        return 'A';
    default:
        return 'P';
    }
}

inline ehunter::ChromType decodeChromType(char code)
{
    switch (code)
    {
    case 'X':
        return ehunter::ChromType::kX;
    case 'Y':
        return ehunter::ChromType::kY;
    case 'A':
        return ehunter::ChromType::kAutosome;
    default:
        return ehunter::ChromType::kPseudoautosomalRegion;
    }
}

inline std::string encodeSubtype(ehunter::VariantSubtype subtype)
{
    std::ostringstream encoding;
    encoding << subtype;
    return encoding.str();
}

inline ehunter::VariantSubtype decodeSubtype(const std::string& subtype)
{
    using ehunter::VariantSubtype;
    for (const auto candidate : { VariantSubtype::kCommonRepeat, VariantSubtype::kInsertion, VariantSubtype::kDeletion,
             VariantSubtype::kSwap, VariantSubtype::kSMN })
    {
        if (encodeSubtype(candidate) == subtype)
        {
            return candidate;
        }
    }
    throw std::runtime_error("bad subtype " + subtype);
}

// ----------------------------------------------------------------------------------------------------------------
// The records both dump formats have
// ----------------------------------------------------------------------------------------------------------------

// An F line, or the P line of a pair
inline void writeFragment(std::ostream& out, char kind, const DumpFragment& fragment)
{
    out << kind << "\t" << fragment.id;
    for (const auto& read : fragment.reads)
    {
        writeRead(out, read);
    }
    out << "\n";
}

// A D or Y line with the number of pairs, then their P lines
inline void writePairs(std::ostream& out, char kind, const std::vector<DumpFragment>& pairs)
{
    out << kind << "\t" << pairs.size() << "\n";
    for (const auto& pair : pairs)
    {
        writeFragment(out, 'P', pair);
    }
}

// The fields that the L lines of both formats start with, up to the RFC1 flag; the harness writes the rest of the line
inline void writeLocusFields(std::ostream& out, const DumpLocus& locus)
{
    out << "L\t" << locus.id << "\t" << locus.chromType << "\t" << hexBits(locus.minLocusCoverage) << "\t"
        << hexBits(locus.errorRate) << "\t" << hexBits(locus.likelihoodRatioThreshold) << "\t"
        << locus.minBreakpointSpanningReads << "\t"
        << (locus.discoveryVariantIndex ? std::to_string(*locus.discoveryVariantIndex) : "-") << "\t" << locus.rfc1;
}

inline void writeGraph(std::ostream& out, const DumpLocus& locus)
{
    for (const auto& seq : locus.nodeSeqs)
    {
        out << "N\t" << seq << "\n";
    }
    for (const auto& edge : locus.edges)
    {
        out << "E\t" << edge.first << "\t" << edge.second << "\n";
    }
}

inline void writeVariantsAndReads(std::ostream& out, const DumpLocus& locus)
{
    for (const auto& variant : locus.variants)
    {
        out << "V\t" << variant.id << "\t" << variant.type << "\t" << variant.subtype << "\t"
            << joinNumbers(variant.nodes) << "\t" << (variant.refNode ? std::to_string(*variant.refNode) : "-") << "\n";
    }
    for (const auto& fragment : locus.fragments)
    {
        writeFragment(out, 'F', fragment);
    }
    if (locus.discoveredPairs)
    {
        writePairs(out, 'D', *locus.discoveredPairs);
    }
    writePairs(out, 'Y', locus.syntheticPairs);
}

// The loci of a dump. readHarnessFields(fields, locus) sets the locus's fields that only the harness's own format has:
// it is called for each L line, after the fields of writeLocusFields (0-8) are set, and for each line of a kind that is
// not handled here, for which it returns whether its format has it.
template <typename ReadHarnessFields>
std::vector<DumpLocus> readLocusDump(const std::string& path, ReadHarnessFields readHarnessFields)
{
    std::ifstream in(path);
    if (!in)
    {
        throw std::runtime_error("cannot open " + path);
    }
    std::vector<DumpLocus> loci;
    std::vector<DumpFragment>* pairsBeingRead = nullptr;
    std::string line;
    while (std::getline(in, line))
    {
        const auto fields = splitTabs(line);
        if (fields.empty())
        {
            continue;
        }
        const std::string& kind = fields[0];
        if (kind == "L")
        {
            DumpLocus locus;
            locus.id = fields.at(1);
            locus.chromType = fields.at(2).at(0);
            locus.minLocusCoverage = fromHexBits(fields.at(3));
            locus.errorRate = fromHexBits(fields.at(4));
            locus.likelihoodRatioThreshold = fromHexBits(fields.at(5));
            locus.minBreakpointSpanningReads = std::stoi(fields.at(6));
            if (fields.at(7) != "-")
            {
                locus.discoveryVariantIndex = std::stoul(fields[7]);
            }
            locus.rfc1 = fields.at(8) == "1";
            readHarnessFields(fields, locus);
            loci.push_back(locus);
        }
        else if (kind == "N")
        {
            loci.back().nodeSeqs.push_back(fields.size() > 1 ? fields[1] : "");
        }
        else if (kind == "E")
        {
            loci.back().edges.emplace_back(std::stoul(fields.at(1)), std::stoul(fields.at(2)));
        }
        else if (kind == "V")
        {
            DumpVariant variant{ fields.at(1), fields.at(2).at(0), fields.at(3), {}, boost::none };
            std::stringstream nodes(fields.at(4));
            std::string node;
            while (std::getline(nodes, node, ','))
            {
                variant.nodes.push_back(std::stoul(node));
            }
            if (fields.at(5) != "-")
            {
                variant.refNode = std::stoul(fields.at(5));
            }
            loci.back().variants.push_back(variant);
        }
        else if (kind == "F")
        {
            loci.back().fragments.push_back({ fields.at(1), readsFrom(fields, 2) });
        }
        else if (kind == "D")
        {
            loci.back().discoveredPairs = std::vector<DumpFragment>();
            pairsBeingRead = &*loci.back().discoveredPairs;
        }
        else if (kind == "Y")
        {
            pairsBeingRead = &loci.back().syntheticPairs;
        }
        else if (kind == "P")
        {
            pairsBeingRead->push_back({ fields.at(1), readsFrom(fields, 2) });
        }
        else if (!readHarnessFields(fields, loci.back()))
        {
            throw std::runtime_error("bad dump line: " + line);
        }
    }
    return loci;
}

// ----------------------------------------------------------------------------------------------------------------
// The analyzer's inputs from a dumped locus
// ----------------------------------------------------------------------------------------------------------------

// The index of the locus's first repeat variant, which forced discovery runs for (none at a locus without a repeat)
inline std::optional<size_t> firstRepeatVariantIndex(const DumpLocus& locus)
{
    for (size_t index = 0; index != locus.variants.size(); ++index)
    {
        if (locus.variants[index].type == 'R')
        {
            return index;
        }
    }
    return std::nullopt;
}

// The specification of a dumped locus from the fields both formats have, with the given node regions and with
// off-target region discovery as the configuration's `discovery` says: asis, none or forced
inline ehunter::LocusSpecification buildLocusSpecification(
    const DumpLocus& locus, const ehunter::NodeToRegionAssociation& nodeRegions, const std::string& discovery,
    bool isOptimizedStreaming)
{
    using namespace ehunter;
    graphtools::Graph graph(locus.nodeSeqs.size(), locus.id);
    for (graphtools::NodeId node = 0; node != locus.nodeSeqs.size(); ++node)
    {
        graph.setNodeSeq(node, locus.nodeSeqs[node]);
    }
    for (const auto& edge : locus.edges)
    {
        graph.addEdge(edge.first, edge.second);
    }
    GenotyperParameters params(locus.minLocusCoverage);
    params.errorRate = locus.errorRate;
    params.likelihoodRatioThreshold = locus.likelihoodRatioThreshold;
    params.minBreakpointSpanningReads = locus.minBreakpointSpanningReads;
    params.isOptimizedStreamingMode = isOptimizedStreaming;
    LocusSpecification spec(locus.id, decodeChromType(locus.chromType), {}, graph, nodeRegions, params, locus.rfc1,
        locus.plotConditions);
    for (const auto& variant : locus.variants)
    {
        const VariantClassification classification(
            variant.type == 'R' ? VariantType::kRepeat : VariantType::kSmallVariant, decodeSubtype(variant.subtype));
        spec.addVariantSpecification(
            variant.id, classification, GenomicRegion(0, 0, 1), variant.nodes, variant.refNode);
    }
    if (discovery != "none")
    {
        spec.setOfftargetDiscoveryVariantIndex(
            discovery == "forced" ? firstRepeatVariantIndex(locus) : locus.discoveryVariantIndex);
    }
    return spec;
}

// Gives the analyzer the dumped locus's reads as seeking mode does: the pairs that discovery found (the synthetic ones
// if it is forced), then the fragments in order
inline void processDumpedReads(
    ehunter::locus::LocusAnalyzer& analyzer, const DumpLocus& locus, const std::string& discovery,
    graphtools::AlignerSelector& alignerSelector)
{
    using namespace ehunter;
    if (discovery == "asis" && locus.discoveredPairs)
    {
        analyzer.setDiscoveredOfftargetReadPairs(makePairs(*locus.discoveredPairs));
    }
    else if (discovery == "forced" && analyzer.offtargetDiscoveryIrrPairFinder())
    {
        analyzer.setDiscoveredOfftargetReadPairs(makePairs(locus.syntheticPairs));
    }
    for (const auto& fragment : locus.fragments)
    {
        Read read = makeRead(fragment.id, fragment.reads.at(0));
        boost::optional<Read> mate;
        if (fragment.reads.size() == 2)
        {
            mate = makeRead(fragment.id, fragment.reads[1]);
        }
        analyzer.processMates(read, mate ? &*mate : nullptr, locus::RegionType::kTarget, alignerSelector);
    }
}

// ----------------------------------------------------------------------------------------------------------------
// The text form of the core findings (the Rust examples print the same)
// ----------------------------------------------------------------------------------------------------------------

inline std::string encodeGenotype(const boost::optional<ehunter::RepeatGenotype>& genotype)
{
    if (!genotype)
    {
        return "-";
    }
    const auto allele = [](int size, ehunter::NumericInterval ci) {
        return std::to_string(size) + "(" + std::to_string(ci.start()) + "-" + std::to_string(ci.end()) + ")";
    };
    std::string encoding = std::to_string(genotype->repeatUnitLen()) + ":" + std::to_string(genotype->numAlleles())
        + ":" + allele(genotype->shortAlleleSizeInUnits(), genotype->shortAlleleSizeInUnitsCi());
    if (genotype->numAlleles() == 2)
    {
        encoding += "/" + allele(genotype->longAlleleSizeInUnits(), genotype->longAlleleSizeInUnitsCi());
    }
    return encoding;
}

inline std::string encodeGenotype(const boost::optional<ehunter::SmallVariantGenotype>& genotype)
{
    if (!genotype)
    {
        return "-";
    }
    const auto allele = [](ehunter::AlleleType type) { return type == ehunter::AlleleType::kRef ? "R" : "A"; };
    const std::string firstAllele = allele(genotype->firstAlleleType());
    return genotype->numAlleles() == 1 ? firstAllele : firstAllele + allele(genotype->secondAlleleType());
}

inline std::string encodeStatus(const ehunter::AlleleCheckSummary& summary)
{
    std::ostringstream encoding;
    encoding << summary.status << "\t" << hexBits(summary.logLikelihoodRatio);
    return encoding.str();
}

// The core of the findings: locus statistics, then each variant in specification order
inline void
printFindings(std::ostream& out, const ehunter::LocusSpecification& spec, const ehunter::LocusFindings& findings)
{
    using namespace ehunter;
    const auto& stats = findings.stats;
    out << "S\t" << static_cast<int>(stats.alleleCount()) << "\t" << stats.meanReadLength() << "\t"
        << stats.meanFragLength() << "\t" << hexBits(stats.depth()) << "\n";
    for (const auto& variantSpec : spec.variantSpecs())
    {
        const auto findingsIt = findings.findingsForEachVariant.find(variantSpec.id());
        if (findingsIt == findings.findingsForEachVariant.end())
        {
            out << "M\t" << variantSpec.id() << "\n";
            continue;
        }
        if (const auto* repeat = dynamic_cast<const RepeatFindings*>(findingsIt->second.get()))
        {
            out << "R\t" << variantSpec.id() << "\t" << static_cast<int>(repeat->alleleCount()) << "\t"
                << static_cast<unsigned>(repeat->genotypeFilter()) << "\t"
                << encodeCounts(repeat->countsOfSpanningReads()) << "\t"
                << encodeCounts(repeat->countsOfFlankingReads()) << "\t"
                << encodeCounts(repeat->countsOfInrepeatReads()) << "\t" << encodeGenotype(repeat->optionalGenotype())
                << "\t"
                << (repeat->countOfDiscoveredOfftargetReadPairs()
                        ? std::to_string(*repeat->countOfDiscoveredOfftargetReadPairs())
                        : "-")
                << "\t" << encodeGenotype(repeat->genotypeWithOfftargetReads()) << "\n";
        }
        else if (const auto* small = dynamic_cast<const SmallVariantFindings*>(findingsIt->second.get()))
        {
            out << "V\t" << variantSpec.id() << "\t" << static_cast<int>(small->alleleCount()) << "\t"
                << static_cast<unsigned>(small->genotypeFilter()) << "\t" << small->numRefReads() << "\t"
                << small->numAltReads() << "\t" << encodeStatus(small->refAllelePresenceStatus()) << "\t"
                << encodeStatus(small->altAllelePresenceStatus()) << "\t" << encodeGenotype(small->optionalGenotype())
                << "\n";
        }
    }
}

// ----------------------------------------------------------------------------------------------------------------
// dump mode: the reads seeking mode gives each locus
// ----------------------------------------------------------------------------------------------------------------

// The fragments processReads gives the locus's analyzer, in its order (analyzeReadPair, analyzeRead and
// processAnalyzerBundleReadPair)
inline std::vector<DumpFragment>
routeFragments(const ehunter::FullReadPairs& readPairs, const ehunter::AnalyzerFinder& analyzerFinder)
{
    std::vector<DumpFragment> fragments;
    for (const auto& fragmentIdAndReadPair : readPairs)
    {
        const ehunter::FullReadPair& readPair = fragmentIdAndReadPair.second;
        std::vector<ehunter::AnalyzerBundle> analyzers;
        const ehunter::FullRead* read;
        const ehunter::FullRead* mate = nullptr;
        if (readPair.numMatesSet() == 2)
        {
            read = &*readPair.firstMate;
            mate = &*readPair.secondMate;
            analyzers = analyzerFinder.query(read->s.chromId, read->s.pos, read->s.pos + read->r.sequence().length(),
                mate->s.chromId, mate->s.pos, mate->s.pos + mate->r.sequence().length());
        }
        else
        {
            read = readPair.firstMate ? &*readPair.firstMate : &*readPair.secondMate;
            analyzers = analyzerFinder.query(read->s.chromId, read->s.pos, read->s.pos + read->r.sequence().length());
        }
        if (analyzers.empty())
        {
            continue;
        }
        if (analyzers.size() != 1)
        {
            throw std::logic_error("more than one analyzer bundle");
        }
        const ehunter::AnalyzerBundle& bundle = analyzers.front();
        DumpFragment fragment{ read->r.fragmentId(), {} };
        if (!mate || bundle.inputType == ehunter::AnalyzerInputType::kReadOnly)
        {
            fragment.reads = { toDumpRead(read->r) };
        }
        else if (bundle.inputType == ehunter::AnalyzerInputType::kMateOnly)
        {
            fragment.reads = { toDumpRead(mate->r) };
        }
        else
        {
            fragment.reads = { toDumpRead(read->r), toDumpRead(mate->r) };
        }
        fragments.push_back(fragment);
    }
    return fragments;
}

inline std::vector<DumpFragment> toDumpPairs(const std::vector<std::pair<ehunter::Read, ehunter::Read>>& readPairs)
{
    std::vector<DumpFragment> pairs;
    for (const auto& [read, mate] : readPairs)
    {
        pairs.push_back({ read.fragmentId(), { toDumpRead(read), toDumpRead(mate) } });
    }
    return pairs;
}

// Synthetic in-repeat pairs of the locus's first repeat: 0, 3 or 20 of them, by the locus's ordinal
inline std::vector<DumpFragment> syntheticPairs(const ehunter::LocusSpecification& spec, size_t locusOrdinal)
{
    std::string motif = "CAG";
    for (const auto& variantSpec : spec.variantSpecs())
    {
        if (variantSpec.classification().type == ehunter::VariantType::kRepeat)
        {
            motif = spec.regionGraph().nodeSeq(variantSpec.nodes().front());
            break;
        }
    }
    std::string inrepeat;
    while (inrepeat.size() < 100)
    {
        inrepeat += motif;
    }
    const size_t numPairs = std::vector<size_t> { 0, 3, 20 }[locusOrdinal % 3];
    std::vector<DumpFragment> pairs;
    for (size_t index = 0; index != numPairs; ++index)
    {
        pairs.push_back({ "synthetic" + std::to_string(index),
            { { 1, false, inrepeat }, { 2, true, graphtools::reverseComplement(inrepeat) } } });
    }
    return pairs;
}

// The specification fields the analyzers read, without the fragments and pairs
inline DumpLocus describeLocus(const ehunter::LocusSpecification& spec)
{
    DumpLocus locus;
    locus.id = spec.locusId();
    locus.chromType = encodeChromType(spec.typeOfChromLocusLocatedOn());
    const auto& params = spec.genotyperParameters();
    locus.minLocusCoverage = params.minLocusCoverage;
    locus.errorRate = params.errorRate;
    locus.likelihoodRatioThreshold = params.likelihoodRatioThreshold;
    locus.minBreakpointSpanningReads = params.minBreakpointSpanningReads;
    locus.discoveryVariantIndex = spec.offtargetDiscoveryVariantIndex();
    locus.rfc1 = spec.useRFC1MotifAnalysis();
    locus.baseAfterLeftFlank = spec.referenceBaseAfterLeftFlank();
    locus.baseBeforeRightFlank = spec.referenceBaseBeforeRightFlank();
    locus.plotConditions = spec.plotConditions();
    const auto& graph = spec.regionGraph();
    const auto& nodeRegions = spec.referenceProjectionOfNodes();
    for (graphtools::NodeId node = 0; node != graph.numNodes() && nodeRegions.size() == graph.numNodes(); ++node)
    {
        locus.nodeRegions.push_back(nodeRegions.at(node));
    }
    for (graphtools::NodeId node = 0; node != graph.numNodes(); ++node)
    {
        locus.nodeSeqs.push_back(graph.nodeSeq(node));
        for (const graphtools::NodeId successor : graph.successors(node))
        {
            locus.edges.emplace_back(node, successor);
        }
    }
    for (const auto& variantSpec : spec.variantSpecs())
    {
        locus.variants.push_back({ variantSpec.id(),
            variantSpec.classification().type == ehunter::VariantType::kRepeat ? 'R' : 'S',
            encodeSubtype(variantSpec.classification().subtype), variantSpec.nodes(), variantSpec.optionalRefNode() });
    }
    return locus;
}

// Dumps every locus of the catalog that decodes and has no RareRepeat, with the fragments seeking mode gives its
// analyzer, the pairs that off-target region discovery finds and synthetic pairs, and checks that the dumped fragments
// give the oracle's own seeking-mode findings; returns the exit status. addHarnessFields(locus, locusOrdinal) sets the
// fields only the harness's format has, where describeLocus's are not enough, writeLocus(out, locus) writes the locus,
// and analyzeCore(locus, alignerSelector) gives "OK", or "ERR" with the message, and the core findings of the dumped
// locus.
template <typename AddHarnessFields, typename WriteLocus, typename AnalyzeCore>
int dumpSeekingLoci(
    const std::string& catalogPath, const std::string& referencePath, const std::string& readsPath, bool discover,
    AddHarnessFields addHarnessFields, WriteLocus writeLocus, AnalyzeCore analyzeCore)
{
    using namespace ehunter;
    SeekingInput input(
        catalogPath, referencePath, readsPath, heuristics(), MotifCompositionMode::kOff, false, discover);
    size_t numLoci = 0, numFragments = 0, numDiscoveryLoci = 0, numDiscoveredPairs = 0, numMismatches = 0;
    for (size_t locusOrdinal = 0; locusOrdinal != input.catalog.size(); ++locusOrdinal)
    {
        boost::optional<LocusSpecification> spec
            = decodeLocusToGenotype(input.catalog[locusOrdinal], input.reference, heuristics());
        if (!spec)
        {
            continue;
        }

        // The oracle's own seeking-mode genotyping, for the check below
        std::string expected;
        try
        {
            std::ostringstream lines;
            printFindings(lines, *spec, input.genotype(makeSeekingAnalyzers(*spec, heuristics())));
            expected = "OK\n" + lines.str();
        }
        catch (const std::exception& e)
        {
            expected = std::string("ERR\t") + e.what() + "\n";
        }

        auto analyzers = makeSeekingAnalyzers(*spec, heuristics());
        const AnalyzerFinder analyzerFinder(analyzers);
        const FullReadPairs readPairs = input.collectReads(analyzers, analyzerFinder);
        DumpLocus locus = describeLocus(*spec);
        addHarnessFields(locus, locusOrdinal);
        if (analyzers.front()->offtargetDiscoveryIrrPairFinder())
        {
            locus.discoveredPairs = toDumpPairs(input.discoverReadPairs(*analyzers.front(), readPairs));
            ++numDiscoveryLoci;
            numDiscoveredPairs += locus.discoveredPairs->size();
        }
        locus.fragments = routeFragments(readPairs, analyzerFinder);
        locus.syntheticPairs = syntheticPairs(*spec, locusOrdinal);
        writeLocus(std::cout, locus);
        ++numLoci;
        numFragments += locus.fragments.size();

        graphtools::AlignerSelector checkSelector(heuristics().alignerType());
        const std::string analyzed = analyzeCore(locus, checkSelector);
        if (analyzed != expected)
        {
            ++numMismatches;
            std::fprintf(
                stderr, "check mismatch at %s:\n%s---\n%s", locus.id.c_str(), expected.c_str(), analyzed.c_str());
        }
    }
    std::fprintf(stderr,
        "dump: %zu loci, %zu fragments, %zu loci with discovery (%zu discovered pairs); check: %zu loci, %zu "
        "mismatches\n",
        numLoci, numFragments, numDiscoveryLoci, numDiscoveredPairs, numLoci, numMismatches);
    return numMismatches == 0 ? 0 : 3;
}

// ----------------------------------------------------------------------------------------------------------------
// random mode
// ----------------------------------------------------------------------------------------------------------------

// A copy of the sequence with 1-3 SNVs or small indels, at random positions within 60 bp of the given end (the repeat
// side of a flank), so that flanking variants and the haplotype regions are exercised
inline std::string addFlankVariants(Rng& rng, std::string sequence, bool nearEnd)
{
    if (sequence.size() < 70)
    {
        return sequence;
    }
    const int64_t numVariants = rng.integer(1, 3);
    for (int64_t index = 0; index != numVariants; ++index)
    {
        const int64_t offset = rng.integer(1, 60);
        const size_t position = nearEnd ? sequence.size() - offset : offset;
        const int64_t kind = rng.integer(0, 2);
        if (kind == 0)
        {
            sequence[position] = "ACGT"[(std::string("ACGT").find(sequence[position]) + rng.integer(1, 3)) % 4];
        }
        else if (kind == 1)
        {
            sequence.erase(position, rng.integer(1, 4));
        }
        else
        {
            sequence.insert(position, rng.bases(rng.integer(1, 4)));
        }
    }
    return sequence;
}

// A copy of the repeat tract with an interruption whose length is not a whole number of units (when the motif is longer
// than 1 base): 1 to motif length - 1 bases deleted or inserted at an interior position
inline std::string addRepeatInterruption(Rng& rng, std::string tract, size_t motifLength)
{
    if (motifLength < 2 || tract.size() < 3 * motifLength)
    {
        return tract;
    }
    const int64_t position = rng.integer(motifLength, tract.size() - motifLength);
    const int64_t length = rng.integer(1, motifLength - 1);
    if (rng.chance(0.5))
    {
        tract.erase(position, length);
    }
    else
    {
        tract.insert(position, rng.bases(length));
    }
    return tract;
}

// A random haplotype through the features; withReviewerVariation adds variants to the flanks and interruptions to the
// repeats now and then
inline std::string
makeHaplotype(Rng& rng, const std::vector<Feature>& features, int readLength, bool expanded, bool withReviewerVariation)
{
    std::string haplotype;
    for (size_t featureIndex = 0; featureIndex != features.size(); ++featureIndex)
    {
        const auto& feature = features[featureIndex];
        if (withReviewerVariation && feature.isFlank)
        {
            const std::string flank = expandIupac(rng, feature.alleles[0]);
            haplotype += rng.chance(0.3) ? addFlankVariants(rng, flank, featureIndex == 0) : flank;
        }
        else if (feature.isRepeat)
        {
            const int64_t maxUnits = maxRepeatUnits(feature, readLength);
            const std::string tract
                = repeatTract(rng, feature, expanded ? rng.integer(maxUnits / 2, maxUnits) : rng.integer(0, 15));
            haplotype += withReviewerVariation && rng.chance(0.2)
                ? addRepeatInterruption(rng, tract, feature.motif.size())
                : tract;
        }
        else
        {
            haplotype += expandIupac(rng, feature.alleles[rng.integer(0, feature.alleles.size() - 1)]);
        }
    }
    return haplotype;
}

inline std::string mutateRead(Rng& rng, const std::string& read)
{
    const double substitutionRate = std::vector<double> { 0.0, 0.005, 0.02 }[rng.integer(0, 2)];
    std::string mutated = addReadErrors(rng, read, substitutionRate, 0.001);
    if (rng.chance(0.2))
    {
        lowerCaseReadEnd(rng, mutated, 40);
    }
    return mutated;
}

inline std::vector<Feature> randomFeatures(Rng& rng)
{
    const auto indel = [&]() {
        Feature feature = indelFeature(rng);
        feature.isInsertion = rng.chance(0.5);
        return feature;
    };
    const auto motifLength = [&]() { return rng.chance(0.9) ? rng.integer(1, 6) : rng.integer(7, 12); };

    const int64_t kind = rng.integer(0, 99);
    if (kind < 50)
        return { repeatFeature(rng.bases(motifLength()), true) };
    if (kind < 60)
        return { repeatFeature(rng.bases(motifLength()), true), repeatFeature(rng.bases(motifLength()), true) };
    if (kind < 68)
        return { repeatFeature(rng.bases(motifLength()), true), fixedFeature(rng.bases(rng.integer(1, 12))),
                 repeatFeature(rng.bases(motifLength()), true) };
    if (kind < 74)
        return { repeatFeature(rng.bases(motifLength()), false) };
    if (kind < 84)
    {
        std::vector<Feature> features = { swapFeature(rng), fixedFeature(rng.bases(rng.integer(1, 30))),
                                          repeatFeature(rng.bases(motifLength()), true) };
        if (rng.chance(0.5))
        {
            features.push_back(fixedFeature(rng.bases(rng.integer(1, 30))));
            features.push_back(indel());
        }
        return features;
    }
    if (kind < 94)
        return { rng.chance(0.5) ? swapFeature(rng) : indel() };
    const std::vector<std::string> motifs = { "GCN", "CAR", "GGN", "CNG", "AAY" };
    return { repeatFeature(motifs[rng.integer(0, motifs.size() - 1)], true) };
}

// Pseudo-random locus number `locusIndex` of a run with seed `seed` (splitmix64): a random structure between random
// flanks, genotyper parameters, simulated fragments of two random haplotypes, the pairs discovery found (at a locus
// with discovery, which runs for its first repeat) and synthetic in-repeat pairs; none if the structure does not decode
// (the reason goes to stderr). withReviewerInputs (reviewer_locus) adds what only REViewer reads: variants in the
// flanks, repeat interruptions, plot conditions, node regions and the bases next to the flanks; without it (locus), a
// locus has at most one plot condition, kPlaceholderPlotCondition.
inline std::optional<DumpLocus> randomLocus(uint64_t seed, int locusIndex, bool withReviewerInputs)
{
    using namespace ehunter;
    using graphtools::NodeId;
    using std::string;
    using std::vector;

    Rng rng(caseSeed(seed, locusIndex));
    const int readLength = static_cast<int>(rng.integer(0, 3) == 0 ? rng.integer(100, 250) : 150);
    // Flanks longer than half the longest read, so the flanks always leave read start positions and the locus depth is
    // an estimate rather than LocusStats's zero fallback
    const int64_t flankLength = vector<int64_t> { 150, 300, 1000 }[rng.integer(0, 2)];
    const auto flank = [&] {
        Feature feature = fixedFeature(rng.bases(flankLength));
        feature.isFlank = true;
        return feature;
    };
    vector<Feature> features;
    features.push_back(flank());
    for (const auto& feature : randomFeatures(rng))
    {
        features.push_back(feature);
    }
    features.push_back(flank());

    string structure;
    for (const auto& feature : features)
        structure += feature.token;
    const string locusId = "random" + std::to_string(locusIndex);
    DumpLocus locus;
    locus.id = locusId;
    locus.chromType = "AAAAXXYP"[rng.integer(0, 7)];
    const GenotyperParameters defaults(10);
    locus.minLocusCoverage = vector<double> { 10, 10, 10, 0, 3.5, 40 }[rng.integer(0, 5)];
    locus.errorRate = rng.chance(0.9) ? defaults.errorRate : vector<double> { 0.0, 0.1, 1.0 }[rng.integer(0, 2)];
    locus.likelihoodRatioThreshold = rng.chance(0.9) ? defaults.likelihoodRatioThreshold : 10.0;
    locus.minBreakpointSpanningReads = rng.chance(0.9) ? 5 : static_cast<int>(rng.integer(0, 3));
    const bool discover = rng.chance(0.3);
    locus.rfc1 = false;
    if (withReviewerInputs)
    {
        const int64_t numPlotConditions = rng.chance(0.5) ? 0 : rng.integer(1, 2);
        for (int64_t index = 0; index != numPlotConditions; ++index)
        {
            locus.plotConditions.push_back(
                { rng.chance(0.5) ? PlotThresholdAppliedTo::kShortAllele : PlotThresholdAppliedTo::kLongAllele,
                    static_cast<PlotThresholdComparisonOp>(rng.integer(0, 5)), static_cast<int>(rng.integer(0, 40)) });
        }
    }
    else if (rng.chance(0.2))
    {
        locus.plotConditions.push_back(kPlaceholderPlotCondition);
    }
    try
    {
        const GraphBlueprint blueprint = decodeFeaturesFromRegex(structure);
        const graphtools::Graph graph = makeRegionGraph(blueprint, locusId);
        for (NodeId node = 0; node != graph.numNodes(); ++node)
        {
            locus.nodeSeqs.push_back(graph.nodeSeq(node));
            for (const NodeId successor : graph.successors(node))
            {
                locus.edges.emplace_back(node, successor);
            }
        }
        if (withReviewerInputs)
        {
            // Reference regions laid out one after the other on contig 2 (a repeat node spans 0-10 units), mostly
            // with every node, sometimes with none (no flanking variants then)
            if (rng.chance(0.9))
            {
                int64_t position = 1000000;
                for (NodeId node = 0; node != graph.numNodes(); ++node)
                {
                    const int64_t length = static_cast<int64_t>(graph.nodeSeq(node).size())
                        * (graph.hasEdge(node, node) ? rng.integer(0, 10) : 1);
                    locus.nodeRegions.emplace_back(2, position, position + length);
                    position += length;
                }
            }
            // The reference bases next to the flanks: usually the repeat's own bases (so that flank indels can shift
            // into the repeat), sometimes random or unknown
            if (graph.numNodes() >= 3 && rng.chance(0.7))
            {
                locus.baseAfterLeftFlank = graph.nodeSeq(1).front();
                locus.baseBeforeRightFlank = graph.nodeSeq(graph.numNodes() - 2).back();
            }
            else
            {
                locus.baseAfterLeftFlank = "ACGTN"[rng.integer(0, 4)];
                locus.baseBeforeRightFlank = "ACGTN"[rng.integer(0, 4)];
            }
        }
        size_t featureIndex = 0;
        for (const auto& feature : blueprint)
        {
            const Feature* source = feature.type == GraphBlueprintFeatureType::kLeftFlank
                    || feature.type == GraphBlueprintFeatureType::kRightFlank
                ? nullptr
                : &features.at(featureIndex);
            ++featureIndex;
            if (!doesFeatureDefineVariant(feature.type))
            {
                continue;
            }
            DumpVariant variant;
            variant.id = "v" + std::to_string(locus.variants.size());
            variant.nodes = feature.nodeIds;
            if (feature.type == GraphBlueprintFeatureType::kSkippableRepeat
                || feature.type == GraphBlueprintFeatureType::kUnskippableRepeat)
            {
                variant.type = 'R';
                variant.subtype = encodeSubtype(VariantSubtype::kCommonRepeat);
                variant.refNode = feature.nodeIds.front();
            }
            else if (feature.type == GraphBlueprintFeatureType::kSwap)
            {
                variant.type = 'S';
                const bool smn = rng.chance(0.3);
                variant.subtype = encodeSubtype(smn ? VariantSubtype::kSMN : VariantSubtype::kSwap);
                variant.refNode = rng.chance(smn ? 0.9 : 0.5) ? feature.nodeIds.front() : feature.nodeIds.back();
            }
            else
            {
                variant.type = 'S';
                const bool insertion = source && source->isInsertion;
                variant.subtype = encodeSubtype(insertion ? VariantSubtype::kInsertion : VariantSubtype::kDeletion);
                if (!insertion)
                {
                    variant.refNode = feature.nodeIds.front();
                }
            }
            locus.variants.push_back(variant);
        }
    }
    catch (const std::exception& e)
    {
        std::fprintf(stderr, "random locus %d (%s) skipped: %s\n", locusIndex, structure.c_str(), e.what());
        return std::nullopt;
    }
    if (discover)
    {
        locus.discoveryVariantIndex = firstRepeatVariantIndex(locus);
    }

    const string outer = rng.bases(400);
    vector<string> haplotypes;
    for (int index = 0; index != 2; ++index)
    {
        haplotypes.push_back(outer.substr(0, 200)
            + makeHaplotype(rng, features, readLength, rng.chance(0.25), withReviewerInputs) + outer.substr(200));
    }
    // In-repeat reads of the first repeat, which discovery runs for (of CAG at a locus without a repeat)
    const auto repeatIndex = firstRepeatVariantIndex(locus);
    const string inrepeatMotif
        = repeatIndex ? locus.nodeSeqs.at(locus.variants[*repeatIndex].nodes.front()) : string("CAG");
    const auto inrepeatRead = [&](int64_t length) {
        string read;
        while (static_cast<int64_t>(read.size()) < length)
            read += expandIupac(rng, inrepeatMotif);
        read.resize(length);
        return read;
    };

    const int64_t numFragments = rng.integer(0, 3) == 0 ? rng.integer(0, 10) : rng.integer(20, 120);
    std::map<string, DumpFragment> fragmentsById;
    for (int64_t fragmentIndex = 0; fragmentIndex != numFragments; ++fragmentIndex)
    {
        const string fragmentId = "r" + std::to_string(rng.integer(0, 99999));
        const string& haplotype = haplotypes[rng.integer(0, 1)];
        // A few reads too long for the graph aligner's 16-bit scores, whose locus fails
        const int64_t length1
            = rng.chance(0.002) ? rng.integer(2800, 4500) : (rng.chance(0.05) ? rng.integer(15, 60) : readLength);
        const int64_t length2 = length1 > 30 && rng.chance(0.2) ? rng.integer(30, length1) : length1;
        const int64_t fragmentLength = std::max<int64_t>(length1, rng.integer(length1 - 20, length1 + 400));
        const int64_t start
            = rng.integer(-length1 / 2, std::max<int64_t>(0, static_cast<int64_t>(haplotype.size()) - length1 / 2));
        string forward = haplotypePiece(rng, haplotype, start, length1);
        string reverse
            = graphtools::reverseComplement(haplotypePiece(rng, haplotype, start + fragmentLength - length2, length2));
        const int64_t kind = rng.integer(0, 99);
        if (kind < 4)
        {
            forward = rng.bases(length1);
        }
        else if (kind < 14)
        {
            forward = inrepeatRead(length1);
            if (rng.chance(0.5))
            {
                reverse = graphtools::reverseComplement(inrepeatRead(length2));
            }
        }
        forward = mutateRead(rng, forward);
        reverse = mutateRead(rng, reverse);

        const bool forwardIsReadOne = rng.chance(0.5);
        DumpRead forwardRead{ forwardIsReadOne ? 1 : 2, false, forward };
        DumpRead reverseRead{ forwardIsReadOne ? 2 : 1, true, graphtools::reverseComplement(reverse) };
        DumpRead& read1 = forwardIsReadOne ? forwardRead : reverseRead;
        DumpRead& read2 = forwardIsReadOne ? reverseRead : forwardRead;
        DumpFragment fragment{ fragmentId, {} };
        const int64_t layout = rng.integer(0, 99);
        if (layout < 8)
            fragment.reads = { read1 };
        else if (layout < 16)
            fragment.reads = { read2 };
        else
            fragment.reads = { read1, read2 };
        fragmentsById.emplace(fragmentId, fragment);
    }
    for (const auto& idAndFragment : fragmentsById)
    {
        locus.fragments.push_back(idAndFragment.second);
    }

    const int64_t numDiscovered = rng.integer(0, 2) == 0 ? 0 : rng.integer(1, 30);
    if (locus.discoveryVariantIndex)
    {
        locus.discoveredPairs = vector<DumpFragment>();
        for (int64_t index = 0; index != numDiscovered; ++index)
        {
            const string read = mutateRead(rng, inrepeatRead(readLength));
            const string mate = mutateRead(rng, inrepeatRead(readLength));
            locus.discoveredPairs->push_back({ "d" + std::to_string(index),
                { { 1, rng.chance(0.5), read }, { 2, rng.chance(0.5), graphtools::reverseComplement(mate) } } });
        }
    }
    const int64_t numSynthetic = vector<int64_t> { 0, 3, 20 }[rng.integer(0, 2)];
    for (int64_t index = 0; index != numSynthetic; ++index)
    {
        locus.syntheticPairs.push_back({ "synthetic" + std::to_string(index),
            { { 1, false, inrepeatRead(100) }, { 2, true, graphtools::reverseComplement(inrepeatRead(100)) } } });
    }
    return locus;
}

// Writes numLoci pseudo-random loci (those that decode) with the harness's writeLocus
template <typename WriteLocus>
int dumpRandomLoci(uint64_t seed, int numLoci, bool withReviewerInputs, WriteLocus writeLocus)
{
    for (int locusIndex = 0; locusIndex != numLoci; ++locusIndex)
    {
        if (const auto locus = randomLocus(seed, locusIndex, withReviewerInputs))
        {
            writeLocus(std::cout, *locus);
        }
    }
    return 0;
}
