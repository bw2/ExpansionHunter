// Differential harness for the alignment port (orientation prediction, canonical alignment, greedy intersection,
// the locally-placed pair filter, LocusAligner, ClassifierOfAlignmentsToVariant, GraphVariantAlignmentStats).
//
// The C++ side writes the inputs once, as a text dump of loci (graph and variant nodes) and fragments (each read's
// mate number, orientation flag and bases with their case); the oracle (this program's "align" mode) and the Rust
// example crates/ehunter/examples/alignment_parity.rs both read the same dump and print the same canonical lines,
// which run_alignment_parity.sh compares byte for byte.
//
// Usage:
//   harness dump <catalog.json> <reference.fa> <reads.bam|cram> [region_extension_length]  > dump.txt
//       every locus of the catalog, with the primary reads overlapping its target read-extraction regions and their
//       mates (looked up at the mate position when outside those regions), decoded as EH decodes reads
//   harness random <seed> <num_loci>  > dump.txt
//       pseudo-random STR and small-variant loci (splitmix64) with simulated reads
//   harness align <dump.txt>  > out.txt
//
// Dump format (tab-separated): "L <locus id>" starts a locus, then "N <sequence>" per node in id order,
// "E <source> <sink>" per edge, "V <variant id> <comma-separated node ids>" per variant and
// "F <fragment id> <mate number> <is reversed> <bases> [<mate number> <is reversed> <bases>]" per fragment.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <boost/optional.hpp>

#include "spdlog/spdlog.h"

#include "graphalign/GappedAligner.hh"
#include "graphalign/GraphAlignment.hh"
#include "graphcore/Graph.hh"
#include "graphutils/SequenceOperations.hh"

#include "alignment/AlignmentFilters.hh"
#include "alignment/ClassifierOfAlignmentsToVariant.hh"
#include "alignment/GraphVariantAlignmentStats.hh"
#include "alignment/GreedyAlignmentIntersector.hh"
#include "alignment/OperationsOnAlignments.hh"
#include "alignment/OrientationPredictor.hh"
#include "core/CountTable.hh"
#include "core/Parameters.hh"
#include "core/Read.hh"
#include "io/BamletWriter.hh"
#include "io/GraphBlueprint.hh"
#include "io/LocusSpecDecoding.hh"
#include "io/RegionGraph.hh"
#include "locus/LocusAligner.hh"
#include "locus/LocusSpecification.hh"

#include "catalog_input.hh"
#include "hts_input.hh"
#include "parity_dump.hh"
#include "random_locus.hh"

using namespace ehunter;
using boost::optional;
using graphtools::GraphAlignment;
using graphtools::NodeId;
using std::string;
using std::vector;

namespace
{

// ----------------------------------------------------------------------------------------------------------------
// Dump records
// ----------------------------------------------------------------------------------------------------------------

struct DumpFragment
{
    string id;
    vector<DumpRead> reads; // 1 or 2
};

struct DumpVariant
{
    string id;
    vector<NodeId> nodes;
};

struct DumpLocus
{
    string id;
    vector<string> nodeSeqs;
    vector<std::pair<NodeId, NodeId>> edges;
    vector<DumpVariant> variants;
    vector<DumpFragment> fragments;
};

void writeLocusHeader(std::ostream& out, const string& id, const graphtools::Graph& graph, const vector<DumpVariant>& variants)
{
    out << "L\t" << id << "\n";
    for (NodeId node = 0; node != graph.numNodes(); ++node)
    {
        out << "N\t" << graph.nodeSeq(node) << "\n";
    }
    for (NodeId node = 0; node != graph.numNodes(); ++node)
    {
        for (const NodeId successor : graph.successors(node))
        {
            out << "E\t" << node << "\t" << successor << "\n";
        }
    }
    for (const auto& variant : variants)
    {
        out << "V\t" << variant.id << "\t" << joinNumbers(variant.nodes) << "\n";
    }
}

void writeFragment(std::ostream& out, const DumpFragment& fragment)
{
    out << "F\t" << fragment.id;
    for (const auto& read : fragment.reads)
    {
        writeRead(out, read);
    }
    out << "\n";
}

vector<DumpLocus> readDump(const string& path)
{
    std::ifstream in(path);
    if (!in)
    {
        throw std::runtime_error("cannot open " + path);
    }
    vector<DumpLocus> loci;
    string line;
    while (std::getline(in, line))
    {
        const auto fields = splitTabs(line);
        if (fields.empty())
        {
            continue;
        }
        const string& kind = fields[0];
        if (kind == "L")
        {
            loci.emplace_back();
            loci.back().id = fields.at(1);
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
            DumpVariant variant{ fields.at(1), {} };
            std::stringstream nodes(fields.size() > 2 ? fields[2] : "");
            string node;
            while (std::getline(nodes, node, ','))
            {
                variant.nodes.push_back(std::stoul(node));
            }
            loci.back().variants.push_back(variant);
        }
        else if (kind == "F")
        {
            loci.back().fragments.push_back({ fields.at(1), readsFrom(fields, 2) });
        }
        else
        {
            throw std::runtime_error("bad dump line: " + line);
        }
    }
    return loci;
}

// ----------------------------------------------------------------------------------------------------------------
// align mode
// ----------------------------------------------------------------------------------------------------------------

string encodeClassification(
    const ClassifierOfAlignmentsToVariant& classifier, const GraphVariantAlignmentStatsCalculator& statsCalculator)
{
    const auto stats = statsCalculator.getStats();
    return encodeCounts(classifier.countsOfReadsFlankingUpstream()) + "\t"
        + encodeCounts(classifier.countsOfReadsFlankingDownstream()) + "\t"
        + encodeCounts(classifier.countsOfSpanningReads()) + "\t" + std::to_string(classifier.numBypassingReads()) + "\t"
        + std::to_string(stats.numReadsSpanningLeftBreakpoint()) + "\t"
        + std::to_string(stats.numReadsSpanningRightBreakpoint());
}

// The per-read steps of LocusAligner::align(Read&), run one by one to print every intermediate result; returns the
// canonical alignment
optional<GraphAlignment> printReadSteps(
    std::ostream& out, int slot, const string& bases, const OrientationPredictor& orientationPredictor,
    const graphtools::GappedGraphAligner& aligner, graphtools::AlignerSelector& alignerSelector)
{
    const OrientationPrediction orientation = orientationPredictor.predict(bases);
    const string orientedBases = orientation == OrientationPrediction::kAlignsInReverseComplementOrientation
        ? graphtools::reverseComplement(bases)
        : bases;
    out << "R\t" << slot << "\t" << orientation << "\t" << orientedBases << "\n";
    if (orientation == OrientationPrediction::kDoesNotAlign)
    {
        return boost::none;
    }

    vector<GraphAlignment> alignments;
    try
    {
        const auto alignmentList = aligner.align(orientedBases, alignerSelector);
        alignments.assign(alignmentList.begin(), alignmentList.end());
    }
    catch (const std::exception& e)
    {
        out << "A\t" << slot << "\tERR\t" << e.what() << "\n";
        return boost::none;
    }
    out << "A\t" << slot << "\t" << alignments.size() << "\n";
    for (size_t index = 0; index != alignments.size(); ++index)
    {
        out << "A\t" << slot << "\t" << index << "\t" << encodeAlignment(alignments[index]) << "\n";
    }
    if (alignments.empty())
    {
        return boost::none;
    }

    const size_t numIntersected = std::min<size_t>(alignments.size(), 4);
    for (size_t first = 0; first != numIntersected; ++first)
    {
        for (size_t second = 0; second != numIntersected; ++second)
        {
            if (first == second)
            {
                continue;
            }
            out << "I\t" << slot << "\t" << first << "\t" << second << "\t";
            try
            {
                const auto intersection = GreedyAlignmentIntersector(alignments[first], alignments[second]).intersect();
                out << (intersection ? encodeAlignment(*intersection) : "-") << "\n";
            }
            catch (const std::exception& e)
            {
                out << "ERR\t" << e.what() << "\n";
            }
        }
    }

    try
    {
        const std::list<GraphAlignment> alignmentList(alignments.begin(), alignments.end());
        const GraphAlignment canonical = computeCanonicalAlignment(alignmentList);
        out << "C\t" << slot << "\t" << encodeAlignment(canonical) << "\t" << scoreAlignmentToNonloopNodes(canonical)
            << "\n";
        return canonical;
    }
    catch (const std::exception& e)
    {
        out << "C\t" << slot << "\tERR\t" << e.what() << "\n";
        return boost::none;
    }
}

void alignDumpLocus(std::ostream& out, const DumpLocus& locus)
{
    out << "L\t" << locus.id;
    graphtools::Graph graph(locus.nodeSeqs.size(), locus.id);
    std::unique_ptr<locus::LocusAligner> locusAligner;
    std::unique_ptr<OrientationPredictor> orientationPredictor;
    std::unique_ptr<graphtools::GappedGraphAligner> aligner;
    vector<ClassifierOfAlignmentsToVariant> classifiers;
    vector<GraphVariantAlignmentStatsCalculator> statsCalculators;
    try
    {
        for (NodeId node = 0; node != locus.nodeSeqs.size(); ++node)
        {
            graph.setNodeSeq(node, locus.nodeSeqs[node]);
        }
        for (const auto& edge : locus.edges)
        {
            graph.addEdge(edge.first, edge.second);
        }
        const HeuristicParameters params(1000, 10, 20, false, graphtools::AlignerType::DAG_ALIGNER);
        locusAligner = std::make_unique<locus::LocusAligner>(
            locus.id, &graph, params, std::make_shared<BamletWriter>(), nullptr);
        orientationPredictor = std::make_unique<OrientationPredictor>(
            &graph, params.orientationPredictorKmerLen(), params.orientationPredictorMinKmerCount());
        aligner = std::make_unique<graphtools::GappedGraphAligner>(
            &graph, params.kmerLenForAlignment(), params.paddingLength(), params.seedAffixTrimLength());
        for (const auto& variant : locus.variants)
        {
            classifiers.emplace_back(variant.nodes);
            statsCalculators.emplace_back(variant.nodes);
        }
    }
    catch (const std::exception& e)
    {
        out << "\tERR\t" << e.what() << "\n";
        return;
    }
    out << "\n";

    graphtools::AlignerSelector alignerSelector(graphtools::AlignerType::DAG_ALIGNER);
    for (size_t fragmentIndex = 0; fragmentIndex != locus.fragments.size(); ++fragmentIndex)
    {
        const auto& fragment = locus.fragments[fragmentIndex];
        out << "F\t" << fragmentIndex << "\t" << fragment.id << "\n";

        vector<optional<GraphAlignment>> canonicals;
        for (size_t slot = 0; slot != fragment.reads.size(); ++slot)
        {
            canonicals.push_back(printReadSteps(
                out, slot, fragment.reads[slot].bases, *orientationPredictor, *aligner, alignerSelector));
        }

        const bool hasMate = fragment.reads.size() == 2;
        if (hasMate && canonicals[0] && canonicals[1])
        {
            for (const auto& order : { std::make_pair(0, 1), std::make_pair(1, 0) })
            {
                out << "X\t" << order.first << "\t";
                try
                {
                    const auto intersection
                        = GreedyAlignmentIntersector(*canonicals[order.first], *canonicals[order.second]).intersect();
                    out << (intersection ? encodeAlignment(*intersection) : "-") << "\n";
                }
                catch (const std::exception& e)
                {
                    out << "ERR\t" << e.what() << "\n";
                }
            }
        }

        // The locally-placed decision on the canonical alignments, with LocusAligner's threshold
        const auto& readWhoseLengthSetsMinScore
            = (hasMate && fragment.reads[1].mateNumber == 1) ? fragment.reads[1] : fragment.reads[0];
        const int numMatchingBases
            = std::max(static_cast<int>(static_cast<double>(readWhoseLengthSetsMinScore.bases.length()) / 7.5), 10);
        out << "P\t"
            << checkIfLocallyPlacedReadPair(
                   canonicals[0], hasMate ? canonicals[1] : boost::none,
                   numMatchingBases * LinearAlignmentParameters().matchScore)
            << "\n";

        Read read = makeRead(fragment.id, fragment.reads[0]);
        optional<Read> mate;
        if (hasMate)
        {
            mate = makeRead(fragment.id, fragment.reads[1]);
        }
        locus::LocusAligner::AlignedPair alignedPair;
        try
        {
            alignedPair = locusAligner->align(read, mate ? &*mate : nullptr, alignerSelector);
        }
        catch (const std::exception& e)
        {
            out << "Q\tERR\t" << e.what() << "\n";
            continue;
        }

        const optional<GraphAlignment>* finalAlignments[2] = { &alignedPair.first, &alignedPair.second };
        const Read* finalReads[2] = { &read, mate ? &*mate : nullptr };
        for (size_t slot = 0; slot != fragment.reads.size(); ++slot)
        {
            const auto& finalAlignment = *finalAlignments[slot];
            out << "Q\t" << slot << "\t" << finalReads[slot]->sequence() << "\t" << finalReads[slot]->isReversed()
                << "\t" << (finalAlignment ? encodeAlignment(*finalAlignment) : "-") << "\n";
            if (!finalAlignment)
            {
                continue;
            }
            for (const auto& variant : locus.variants)
            {
                ClassifierOfAlignmentsToVariant classifier(variant.nodes);
                GraphVariantAlignmentStatsCalculator statsCalculator(variant.nodes);
                classifier.classify(*finalAlignment);
                statsCalculator.inspect(*finalAlignment);
                out << "K\t" << slot << "\t" << variant.id << "\t" << encodeClassification(classifier, statsCalculator)
                    << "\n";
            }
        }

        // As the variant analyzers see them: both mates of pairs where both aligned, read then mate
        if (alignedPair.first && alignedPair.second)
        {
            for (size_t index = 0; index != classifiers.size(); ++index)
            {
                for (const auto* alignment : { &*alignedPair.first, &*alignedPair.second })
                {
                    classifiers[index].classify(*alignment);
                    statsCalculators[index].inspect(*alignment);
                }
            }
        }
    }

    for (size_t index = 0; index != classifiers.size(); ++index)
    {
        out << "V\t" << locus.variants[index].id << "\t" << encodeClassification(classifiers[index], statsCalculators[index])
            << "\n";
    }
}

int alignMode(const string& dumpPath)
{
    const auto loci = readDump(dumpPath);
    std::ios::sync_with_stdio(false);
    for (const auto& locus : loci)
    {
        alignDumpLocus(std::cout, locus);
    }
    return 0;
}

// ----------------------------------------------------------------------------------------------------------------
// dump mode (real reads)
// ----------------------------------------------------------------------------------------------------------------

int dumpMode(const string& catalogPath, const string& referencePath, const string& readsPath, int regionExtensionLength)
{
    const HeuristicParameters heuristics(regionExtensionLength, 10, 20, false, graphtools::AlignerType::DAG_ALIGNER);
    CatalogInput catalogInput(catalogPath, referencePath, readsPath, heuristics);
    HtsInput input(readsPath, referencePath);

    std::ostream& out = std::cout;
    size_t numLoci = 0, numFragments = 0, numReads = 0;
    for (const auto& description : catalogInput.catalog)
    {
        optional<LocusSpecification> spec;
        try
        {
            spec = decodeLocusSpecification(description, catalogInput.reference, heuristics, true);
        }
        catch (const std::exception&)
        {
            continue;
        }

        vector<CollectedFragment> fragments = collectFragments(input, spec->targetReadExtractionRegions());
        if (fragments.empty())
        {
            continue;
        }
        vector<DumpVariant> variants;
        for (const auto& variant : spec->variantSpecs())
        {
            variants.push_back({ variant.id(), variant.nodes() });
        }
        writeLocusHeader(out, description.locusId(), spec->regionGraph(), variants);
        ++numLoci;
        for (CollectedFragment& collected : fragments)
        {
            DumpFragment fragment{ collected.id, {} };
            for (const FullRead* read : collected.readsInFileOrder())
            {
                fragment.reads.push_back(toDumpRead(read->r));
            }
            writeFragment(out, fragment);
            ++numFragments;
            numReads += fragment.reads.size();
        }
    }
    std::fprintf(stderr, "dump: %zu loci with reads, %zu fragments, %zu reads\n", numLoci, numFragments, numReads);
    return 0;
}

// ----------------------------------------------------------------------------------------------------------------
// random mode
// ----------------------------------------------------------------------------------------------------------------

string randomMotif(Rng& rng, int64_t length) { return rng.bases(length); }

// A haplotype through the features: repeat counts are drawn per haplotype
string makeHaplotype(Rng& rng, const vector<Feature>& features, int readLength)
{
    string haplotype;
    for (const auto& feature : features)
    {
        if (feature.isRepeat)
        {
            haplotype += randomRepeatTract(rng, feature, readLength);
        }
        else
        {
            haplotype += expandIupac(rng, feature.alleles[rng.integer(0, feature.alleles.size() - 1)]);
        }
    }
    return haplotype;
}

vector<Feature> randomFeatures(Rng& rng)
{
    const auto motifLength = [&]() { return rng.chance(0.9) ? rng.integer(1, 6) : rng.integer(7, 20); };

    vector<Feature> middle;
    const int64_t kind = rng.integer(0, 99);
    if (kind < 45)
    {
        middle = { repeatFeature(randomMotif(rng, motifLength()), true) };
    }
    else if (kind < 55)
    {
        string first = randomMotif(rng, motifLength());
        string second = randomMotif(rng, motifLength());
        middle = { repeatFeature(first, true), repeatFeature(second, true) };
    }
    else if (kind < 65)
    {
        middle = { repeatFeature(randomMotif(rng, motifLength()), true), fixedFeature(rng.bases(rng.integer(1, 12))),
                   repeatFeature(randomMotif(rng, motifLength()), true) };
    }
    else if (kind < 72)
    {
        middle = { repeatFeature(randomMotif(rng, motifLength()), false) };
    }
    else if (kind < 82)
    {
        middle = { swapFeature(rng), fixedFeature(rng.bases(rng.integer(1, 30))),
                   repeatFeature(randomMotif(rng, motifLength()), true) };
        if (rng.chance(0.5))
        {
            middle.push_back(fixedFeature(rng.bases(rng.integer(1, 30))));
            middle.push_back(indelFeature(rng));
        }
    }
    else if (kind < 90)
    {
        middle = { rng.chance(0.5) ? swapFeature(rng) : indelFeature(rng) };
    }
    else
    {
        // Degenerate motifs, as catalogs allow
        const vector<string> motifs = { "GCN", "CAR", "GGN", "CNG", "AAY" };
        middle = { repeatFeature(motifs[rng.integer(0, motifs.size() - 1)], true) };
    }
    return middle;
}

int randomMode(uint64_t seed, int numLoci)
{
    std::ostream& out = std::cout;
    for (int locusIndex = 0; locusIndex != numLoci; ++locusIndex)
    {
        Rng rng(caseSeed(seed, locusIndex));
        const int readLength = static_cast<int>(rng.integer(0, 3) == 0 ? rng.integer(100, 250) : 150);
        const vector<int64_t> flankLengths = { 30, 100, 300, 1000 };
        vector<Feature> features;
        features.push_back(fixedFeature(randomFlank(rng, flankLengths[rng.integer(0, 3)])));
        for (const auto& feature : randomFeatures(rng))
        {
            features.push_back(feature);
        }
        features.push_back(fixedFeature(randomFlank(rng, flankLengths[rng.integer(0, 3)])));
        if (features[1].isRepeat && rng.chance(0.3))
        {
            endLeftFlankWithMotifCopies(rng, features[0], features[1].motif);
        }

        string structure;
        for (const auto& feature : features)
            structure += feature.token;
        const string locusId = "random" + std::to_string(locusIndex);
        graphtools::Graph graph(0);
        vector<DumpVariant> variants;
        try
        {
            const GraphBlueprint blueprint = decodeFeaturesFromRegex(structure);
            graph = makeRegionGraph(blueprint, locusId);
            for (const auto& feature : blueprint)
            {
                if (doesFeatureDefineVariant(feature.type))
                {
                    variants.push_back({ "v" + std::to_string(variants.size()), feature.nodeIds });
                }
            }
        }
        catch (const std::exception& e)
        {
            std::fprintf(stderr, "random locus %d (%s) skipped: %s\n", locusIndex, structure.c_str(), e.what());
            continue;
        }
        writeLocusHeader(out, locusId, graph, variants);

        const string outer = rng.bases(400); // off-graph sequence around the locus
        vector<string> haplotypes;
        for (int index = 0; index != 2; ++index)
        {
            haplotypes.push_back(outer.substr(0, 200) + makeHaplotype(rng, features, readLength) + outer.substr(200));
        }

        const int64_t numFragments = rng.integer(20, 60);
        vector<DumpFragment> written;
        for (int64_t fragmentIndex = 0; fragmentIndex != numFragments; ++fragmentIndex)
        {
            const string fragmentId = "r" + std::to_string(locusIndex) + "_" + std::to_string(fragmentIndex);
            // Exact and reverse-complemented copies of earlier fragments exercise the alignment cache
            if (!written.empty() && rng.chance(0.08))
            {
                DumpFragment copy = written[rng.integer(0, written.size() - 1)];
                copy.id = fragmentId;
                if (rng.chance(0.4))
                {
                    for (auto& read : copy.reads)
                    {
                        read.bases = graphtools::reverseComplement(read.bases);
                        read.isReversed = !read.isReversed;
                    }
                }
                writeFragment(out, copy);
                written.push_back(copy);
                continue;
            }

            const string& haplotype = haplotypes[rng.integer(0, 1)];
            const auto drawReadLength = [&]() -> int64_t {
                if (rng.chance(0.01))
                    return rng.integer(2800, 4500); // past the DAG aligner's 16-bit range
                if (rng.chance(0.05))
                    return rng.integer(15, 60);
                return readLength;
            };
            int64_t length1 = drawReadLength();
            int64_t length2 = length1 > 30 && rng.chance(0.2) ? rng.integer(30, length1) : length1; // adapter trimming
            const int64_t fragmentLength = std::max<int64_t>(length1, rng.integer(length1 - 20, length1 + 400));
            const int64_t start = rng.integer(-length1 / 2, std::max<int64_t>(0, (int64_t)haplotype.size() - length1 / 2));
            string forward = haplotypePiece(rng, haplotype, start, length1);
            string reverse = graphtools::reverseComplement(
                haplotypePiece(rng, haplotype, start + fragmentLength - length2, length2));
            const int64_t kind = rng.integer(0, 99);
            if (kind < 5)
            {
                forward = rng.bases(length1); // unrelated sequence
            }
            else if (kind < 9)
            {
                const string motif = features[1].isRepeat ? expandIupac(rng, features[1].motif) : "CAG";
                forward.clear();
                while ((int64_t)forward.size() < length1)
                    forward += motif;
                forward.resize(length1); // in-repeat read
            }
            else if (kind < 11)
            {
                reverse = rng.bases(length2); // chimeric mate
            }
            forward = sequenceRead(rng, forward);
            reverse = sequenceRead(rng, reverse);

            // The forward-strand read is read 1 or read 2. The BAM stores both on the forward strand with the
            // reverse flag, except for a few reads kept as sequenced (like unmapped reads)
            const bool forwardIsReadOne = rng.chance(0.5);
            DumpRead forwardRead{ forwardIsReadOne ? 1 : 2, false, forward };
            DumpRead reverseRead{ forwardIsReadOne ? 2 : 1, true, graphtools::reverseComplement(reverse) };
            if (rng.chance(0.1))
            {
                reverseRead.bases = reverse;
                reverseRead.isReversed = false;
            }
            if (rng.chance(0.03))
            {
                reverseRead.mateNumber = forwardRead.mateNumber; // both reads with the same mate number
            }

            DumpFragment fragment{ fragmentId, {} };
            const int64_t layout = rng.integer(0, 99);
            if (layout < 8)
                fragment.reads = { forwardRead };
            else if (layout < 16)
                fragment.reads = { reverseRead };
            else if (layout < 58)
                fragment.reads = { forwardRead, reverseRead };
            else
                fragment.reads = { reverseRead, forwardRead };
            writeFragment(out, fragment);
            written.push_back(fragment);
        }
    }
    return 0;
}

} // namespace

int main(int argc, char** argv)
{
    spdlog::set_level(spdlog::level::off);
    try
    {
        const string mode = argc > 1 ? argv[1] : "";
        if (mode == "align" && argc == 3)
        {
            return alignMode(argv[2]);
        }
        if (mode == "dump" && (argc == 5 || argc == 6))
        {
            return dumpMode(argv[2], argv[3], argv[4], argc == 6 ? std::stoi(argv[5]) : 1000);
        }
        if (mode == "random" && argc == 4)
        {
            return randomMode(std::stoull(argv[2]), std::stoi(argv[3]));
        }
    }
    catch (const std::exception& e)
    {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    std::fprintf(stderr, "usage: harness align <dump> | dump <catalog> <reference> <reads> [ext] | random <seed> <n>\n");
    return 2;
}
