// Differential harness for the REViewer port (GenotypePaths, Projection, FragLenFilter, Origin, LanePlot,
// GenerateSvg, CompressedReadViz). The flanking variants, which the Rust version finds differently on purpose, are not
// compared.
//
// The C++ side writes the inputs once, as a text dump of "cases": a locus (graph and variants), the genotype of each repeat variant, the mean fragment length, the top
// diplotype that the oracle's scoreDiplotypes chose, and the alignment buffer (each fragment's reads, alignments,
// strands and in-repeat flag). The oracle (this program's "run" mode) and the Rust example
// crates/ehunter/examples/reviewer_parity.rs both read the dump, run the REViewer steps the way ReviewerWorkflow.cpp
// and LocusAnalyzer.cpp call them, and print the same canonical lines, which run_reviewer_parity.sh compares byte for
// byte.
//
// The alignment buffers come from the oracle's own LocusAnalyzer (processMates, then analyze), exactly as the oracle
// fills them. Each locus without a RareRepeat (see hasRareRepeat in catalog_input.hh) gives a case with the oracle's
// genotype calls and mean fragment length (its production CompressedReadViz is stored too, and both sides check that
// they reproduce it), a case with random genotypes and a random mean fragment length, and, at a locus with off-target
// in-repeat read pairs set aside for the visualization with off-target reads, a case with those pairs laid on the
// repeat node.
//
// Usage:
//   harness dump <catalog.json> <reference.fa> <reads.bam|cram> [region_extension_length]  > dump.txt
//   harness random <seed> <num_loci>  > dump.txt
//   harness run <dump.txt>  > out.txt
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <boost/optional.hpp>

#include "spdlog/spdlog.h"

#include "graphalign/GappedAligner.hh"
#include "graphalign/GraphAlignment.hh"
#include "graphalign/GraphAlignmentOperations.hh"
#include "graphcore/Graph.hh"
#include "graphcore/Path.hh"
#include "graphutils/SequenceOperations.hh"

#include "core/Common.hh"
#include "core/CountTable.hh"
#include "core/GenomicRegion.hh"
#include "core/LocusStats.hh"
#include "core/Parameters.hh"
#include "core/Read.hh"
#include "core/Reference.hh"
#include "genotyping/RepeatGenotype.hh"
#include "io/BamletWriter.hh"
#include "io/GraphBlueprint.hh"
#include "io/LocusSpecDecoding.hh"
#include "io/RegionGraph.hh"
#include "locus/AlignmentBuffer.hh"
// locus/IrrPairFinder.hh has no include guard; locus/LocusAnalyzer.hh includes it
#include "locus/LocusAligner.hh"
#include "locus/LocusFindings.hh"
#include "locus/LocusSpecification.hh"
#include "locus/VariantAnalyzer.hh"
#include "locus/VariantFindings.hh"
#include "reviewer/Aligns.hh"
#include "reviewer/CompressedReadViz.hh"
#include "reviewer/FragLenFilter.hh"
#include "reviewer/GenerateSvg.hh"
#include "reviewer/GenotypePaths.hh"
#include "reviewer/LanePlot.hh"
#include "reviewer/Origin.hh"
#include "reviewer/Phasing.hh"
#include "reviewer/Projection.hh"
#include "reviewer/ReviewerWorkflow.hh"

// The alignment buffer and the off-target read pairs of a LocusAnalyzer are private; every header it includes is
// already included above, so only its own class definition is affected
#define private public
#include "locus/LocusAnalyzer.hh"
#undef private

#include "catalog_input.hh"
#include "hts_input.hh"
#include "parity_common.hh"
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

struct DumpVariant
{
    string id;
    bool isRepeat;
    vector<NodeId> nodes;
};

// The genotype of a repeat variant: kind "gt" (with the repeat unit length and sizes), "nogt" (findings without a
// genotype) or "missing" (no findings)
struct DumpGenotype
{
    string variantId;
    string kind;
    int unitLen = 0;
    vector<int> sizes;
};

struct DumpCase
{
    string id;
    vector<string> nodeSeqs;
    vector<std::pair<NodeId, NodeId>> edges;
    vector<DumpVariant> variants;
    vector<DumpGenotype> genotypes;
    int meanFragLen = 0;
    int topIndex = -1;
    std::optional<string> productionCrv;  // "" when the production run had no CompressedReadViz
    vector<locus::AlignedFragment> fragments;
    // The graph that the fragments' alignments point to (run mode)
    std::shared_ptr<graphtools::Graph> graph;
};

vector<string> split(const string& text, char separator)
{
    vector<string> fields;
    std::stringstream in(text);
    string field;
    while (std::getline(in, field, separator))
    {
        fields.push_back(field);
    }
    return fields;
}

string encodeAlignment(const GraphAlignment& alignment)
{
    return std::to_string(alignment.path().startPosition()) + "\t" + alignment.generateCigar();
}

void writeCase(std::ostream& out, const DumpCase& dumpCase)
{
    out << "C\t" << dumpCase.id << "\n";
    for (const auto& seq : dumpCase.nodeSeqs)
    {
        out << "N\t" << seq << "\n";
    }
    for (const auto& edge : dumpCase.edges)
    {
        out << "E\t" << edge.first << "\t" << edge.second << "\n";
    }
    for (const auto& variant : dumpCase.variants)
    {
        out << "V\t" << variant.id << "\t" << (variant.isRepeat ? "R" : "S") << "\t" << joinNumbers(variant.nodes)
            << "\n";
    }
    for (const auto& genotype : dumpCase.genotypes)
    {
        out << "G\t" << genotype.variantId << "\t" << genotype.kind;
        if (genotype.kind == "gt")
        {
            out << "\t" << genotype.unitLen << "\t" << joinNumbers(genotype.sizes);
        }
        out << "\n";
    }
    out << "M\t" << dumpCase.meanFragLen << "\n";
    out << "T\t" << dumpCase.topIndex << "\n";
    if (dumpCase.productionCrv)
    {
        out << "Y\t" << (dumpCase.productionCrv->empty() ? "-" : *dumpCase.productionCrv) << "\n";
    }
    for (const auto& fragment : dumpCase.fragments)
    {
        out << "F\t" << fragment.fragmentId << "\t" << fragment.readBases << "\t" << encodeAlignment(fragment.readAlignment)
            << "\t" << (fragment.readIsForwardStrand ? 1 : 0) << "\t" << fragment.mateBases << "\t"
            << encodeAlignment(fragment.mateAlignment) << "\t" << (fragment.mateIsForwardStrand ? 1 : 0) << "\t"
            << (fragment.isOfftargetIrrPair ? 1 : 0) << "\n";
    }
}

// ----------------------------------------------------------------------------------------------------------------
// Building the C++ objects of a case
// ----------------------------------------------------------------------------------------------------------------

graphtools::Graph makeGraph(const DumpCase& dumpCase)
{
    graphtools::Graph graph(dumpCase.nodeSeqs.size(), dumpCase.id);
    for (size_t node = 0; node != dumpCase.nodeSeqs.size(); ++node)
    {
        graph.setNodeSeq(node, dumpCase.nodeSeqs[node]);
    }
    for (const auto& edge : dumpCase.edges)
    {
        graph.addEdge(edge.first, edge.second);
    }
    return graph;
}

LocusSpecification makeSpec(const DumpCase& dumpCase)
{
    LocusSpecification spec(
        dumpCase.id, ChromType::kAutosome, { GenomicRegion(0, 0, 1) }, makeGraph(dumpCase), {},
        GenotyperParameters(10), false);
    for (const auto& variant : dumpCase.variants)
    {
        const VariantClassification classification = variant.isRepeat
            ? VariantClassification(VariantType::kRepeat, VariantSubtype::kCommonRepeat)
            : VariantClassification(VariantType::kSmallVariant, VariantSubtype::kInsertion);
        spec.addVariantSpecification(variant.id, classification, GenomicRegion(0, 0, 0), variant.nodes, boost::none);
    }
    return spec;
}

LocusFindings makeFindings(const DumpCase& dumpCase)
{
    LocusFindings findings(LocusStats(AlleleCount::kTwo, 150, dumpCase.meanFragLen, 30));
    for (const auto& genotype : dumpCase.genotypes)
    {
        if (genotype.kind == "missing")
        {
            continue;
        }
        boost::optional<RepeatGenotype> optionalGenotype;
        if (genotype.kind == "gt")
        {
            optionalGenotype = RepeatGenotype(genotype.unitLen, genotype.sizes);
        }
        auto repeatFindings = std::make_unique<RepeatFindings>(
            CountTable(), CountTable(), CountTable(), genotype.sizes.size() == 1 ? AlleleCount::kOne : AlleleCount::kTwo,
            optionalGenotype, static_cast<GenotypeFilter>(0));
        // The oracle's workflow draws the off-target in-repeat pairs only if they were counted
        repeatFindings->setOfftargetIrrPairsWereCounted(true);
        findings.findingsForEachVariant.emplace(genotype.variantId, std::move(repeatFindings));
    }
    return findings;
}

// ReviewerWorkflow.cpp's convertToFragById
reviewer::FragById convertToFragById(const vector<locus::AlignedFragment>& fragments)
{
    reviewer::FragById fragById;
    for (const auto& fragment : fragments)
    {
        reviewer::ReadWithAlign read(
            Read(ReadId(fragment.fragmentId, MateNumber::kFirstMate), fragment.readBases, !fragment.readIsForwardStrand),
            fragment.readAlignment);
        reviewer::ReadWithAlign mate(
            Read(ReadId(fragment.fragmentId, MateNumber::kSecondMate), fragment.mateBases, !fragment.mateIsForwardStrand),
            fragment.mateAlignment);
        fragById.emplace(fragment.fragmentId, reviewer::Frag(std::move(read), std::move(mate), fragment.isOfftargetIrrPair));
    }
    return fragById;
}

// The index of the diplotype the oracle's workflow puts first (scoreDiplotypes, unless there is one candidate), or -1
// when building or scoring the candidates fails
int findTopDiplotypeIndex(const DumpCase& dumpCase)
{
    try
    {
        const LocusSpecification spec = makeSpec(dumpCase);
        const LocusFindings findings = makeFindings(dumpCase);
        const auto candidates = reviewer::getCandidateDiplotypes(spec, findings);
        if (candidates.empty())
        {
            return -1;
        }
        if (candidates.size() == 1)
        {
            return 0;
        }
        reviewer::FragById fragById = convertToFragById(dumpCase.fragments);
        for (auto it = fragById.begin(); it != fragById.end();)
        {
            it = it->second.isOfftargetIrrPair ? fragById.erase(it) : std::next(it);
        }
        const auto scored = reviewer::scoreDiplotypes(fragById, candidates);
        const auto top = std::find(candidates.begin(), candidates.end(), scored.front().first);
        return static_cast<int>(top - candidates.begin());
    }
    catch (const std::exception&)
    {
        return -1;
    }
}

// ----------------------------------------------------------------------------------------------------------------
// Cases from an analyzed locus
// ----------------------------------------------------------------------------------------------------------------

DumpCase caseHeader(const string& id, const LocusSpecification& spec)
{
    DumpCase dumpCase;
    dumpCase.id = id;
    const auto& graph = spec.regionGraph();
    for (NodeId node = 0; node != graph.numNodes(); ++node)
    {
        dumpCase.nodeSeqs.push_back(graph.nodeSeq(node));
        for (const NodeId successor : graph.successors(node))
        {
            dumpCase.edges.emplace_back(node, successor);
        }
    }
    for (const auto& variant : spec.variantSpecs())
    {
        dumpCase.variants.push_back(
            { variant.id(), variant.classification().type == VariantType::kRepeat, variant.nodes() });
    }
    return dumpCase;
}

DumpGenotype genotypeOf(const string& variantId, const boost::optional<RepeatGenotype>& genotype)
{
    if (!genotype)
    {
        return { variantId, "nogt", 0, {} };
    }
    vector<int> sizes = { genotype->shortAlleleSizeInUnits() };
    if (genotype->numAlleles() == 2)
    {
        sizes.push_back(genotype->longAlleleSizeInUnits());
    }
    return { variantId, "gt", genotype->repeatUnitLen(), sizes };
}

// LocusAnalyzer.cpp's layInrepeatPairOnRepeatNode
locus::AlignedFragment layInrepeatPairOnRepeatNode(const graphtools::Graph& graph, NodeId repeatNode, const Read& read, const Read& mate)
{
    const bool isMateRead1 = mate.isFirstMate() && !read.isFirstMate();
    const Read& read1 = isMateRead1 ? mate : read;
    const Read& read2 = isMateRead1 ? read : mate;
    locus::RepeatNodeAlignment align1 = locus::alignToRepeatNode(graph, repeatNode, read1.sequence());
    locus::RepeatNodeAlignment align2 = locus::alignToRepeatNode(graph, repeatNode, read2.sequence());
    return { read1.fragmentId(),
             align1.isReverseComplemented ? graphtools::reverseComplement(read1.sequence()) : read1.sequence(),
             std::move(align1.align), read1.isReversed() == align1.isReverseComplemented,
             align2.isReverseComplemented ? graphtools::reverseComplement(read2.sequence()) : read2.sequence(),
             std::move(align2.align), read2.isReversed() == align2.isReverseComplemented, true };
}

size_t gNumCases = 0;

void finishAndWrite(std::ostream& out, DumpCase dumpCase)
{
    dumpCase.topIndex = findTopDiplotypeIndex(dumpCase);
    writeCase(out, dumpCase);
    ++gNumCases;
}

// Writes the cases of a locus whose reads the analyzer has processed; `rng` draws the random genotypes
void writeAnalyzedLocusCases(std::ostream& out, locus::LocusAnalyzer& analyzer, Sex sex, Rng& rng)
{
    LocusFindings findings;
    try
    {
        findings = analyzer.analyze(sex, boost::none, "/nonexistent-dir/svg");
    }
    catch (const std::exception& e)
    {
        std::fprintf(stderr, "locus %s skipped: %s\n", analyzer.locusId().c_str(), e.what());
        return;
    }
    const LocusSpecification& spec = analyzer.locusSpec();
    if (!analyzer.alignmentBuffer_ || analyzer.alignmentBuffer_->getBuffer().empty())
    {
        return;
    }
    vector<locus::AlignedFragment> fragments;
    for (const auto& idAndFragment : analyzer.alignmentBuffer_->getBuffer())
    {
        fragments.push_back(idAndFragment.second);
    }

    // The oracle's own genotypes and mean fragment length, with its production CompressedReadViz
    DumpCase oracleCase = caseHeader(spec.locusId() + "/oracle", spec);
    oracleCase.meanFragLen = findings.stats.meanFragLength();
    int numAlleles = 2;
    const RepeatFindings* onlyRepeatFindings = nullptr;
    int numRepeatVariants = 0;
    for (const auto& variant : spec.variantSpecs())
    {
        if (variant.classification().type != VariantType::kRepeat)
        {
            continue;
        }
        ++numRepeatVariants;
        const auto it = findings.findingsForEachVariant.find(variant.id());
        const auto* repeatFindings = it == findings.findingsForEachVariant.end()
            ? nullptr
            : dynamic_cast<const RepeatFindings*>(it->second.get());
        if (!repeatFindings)
        {
            oracleCase.genotypes.push_back({ variant.id(), "missing", 0, {} });
            continue;
        }
        onlyRepeatFindings = repeatFindings;
        oracleCase.genotypes.push_back(genotypeOf(variant.id(), repeatFindings->optionalGenotype()));
        numAlleles = static_cast<int>(repeatFindings->alleleCount());
    }
    oracleCase.productionCrv = findings.compressedReadViz ? *findings.compressedReadViz : string();
    oracleCase.fragments = fragments;
    finishAndWrite(out, oracleCase);

    // Random genotypes and mean fragment length
    DumpCase randomCase = caseHeader(spec.locusId() + "/random", spec);
    randomCase.fragments = fragments;
    const vector<int> meanFragLens = { 0, -5, findings.stats.meanFragLength(), static_cast<int>(rng.integer(50, 800)) };
    randomCase.meanFragLen = meanFragLens[rng.integer(0, 3)];
    const auto& graph = spec.regionGraph();
    for (const auto& variant : spec.variantSpecs())
    {
        if (variant.classification().type != VariantType::kRepeat)
        {
            continue;
        }
        const NodeId repeatNode = variant.nodes().front();
        const int unitLen = static_cast<int>(graph.nodeSeq(repeatNode).length());
        const bool unskippable = !graph.hasEdge(repeatNode - 1, repeatNode + 1);
        if (rng.chance(0.02))
        {
            randomCase.genotypes.push_back({ variant.id(), "missing", 0, {} });
            continue;
        }
        if (rng.chance(0.03))
        {
            randomCase.genotypes.push_back({ variant.id(), "nogt", 0, {} });
            continue;
        }
        const auto drawSize = [&]() -> int {
            const int64_t maxSize = rng.chance(0.8) ? 40 : 400;
            return static_cast<int>(rng.integer(unskippable ? 1 : 0, maxSize));
        };
        vector<int> sizes = { drawSize() };
        if (numAlleles == 2)
        {
            sizes.push_back(rng.chance(0.2) ? sizes.front() : drawSize());
        }
        std::sort(sizes.begin(), sizes.end());
        randomCase.genotypes.push_back({ variant.id(), "gt", unitLen, sizes });
    }
    finishAndWrite(out, randomCase);

    // The visualization with off-target reads (LocusAnalyzer::addReadVisualizationsWithOfftargetReads): the buffer plus
    // the in-repeat pairs set aside, laid on the repeat node, drawn with the genotype with off-target reads
    if (numRepeatVariants == 1 && onlyRepeatFindings && !analyzer.offtargetReadPairs_.empty())
    {
        const VariantSpecification* repeatSpec = nullptr;
        for (const auto& variant : spec.variantSpecs())
        {
            if (variant.classification().type == VariantType::kRepeat)
            {
                repeatSpec = &variant;
            }
        }
        locus::AlignmentBuffer buffer = *analyzer.alignmentBuffer_;
        for (const auto& [read, mate] : analyzer.offtargetReadPairs_)
        {
            buffer.tryInsertFragment(layInrepeatPairOnRepeatNode(graph, repeatSpec->nodes().front(), read, mate));
        }
        DumpCase offtargetCase = caseHeader(spec.locusId() + "/offtarget", spec);
        offtargetCase.meanFragLen = findings.stats.meanFragLength();
        const auto& genotype = onlyRepeatFindings->genotypeWithOfftargetReads()
            ? onlyRepeatFindings->genotypeWithOfftargetReads()
            : onlyRepeatFindings->optionalGenotype();
        offtargetCase.genotypes.push_back(genotypeOf(repeatSpec->id(), genotype));
        if (findings.compressedReadVizWithOfftargetReads && onlyRepeatFindings->genotypeWithOfftargetReads())
        {
            offtargetCase.productionCrv = *findings.compressedReadVizWithOfftargetReads;
        }
        for (const auto& idAndFragment : buffer.getBuffer())
        {
            offtargetCase.fragments.push_back(idAndFragment.second);
        }
        finishAndWrite(out, offtargetCase);
    }
}

// ----------------------------------------------------------------------------------------------------------------
// dump mode (real reads)
// ----------------------------------------------------------------------------------------------------------------

int dumpMode(const string& catalogPath, const string& referencePath, const string& readsPath, int regionExtensionLength)
{
    const HeuristicParameters heuristics(regionExtensionLength, 10, 20, false, graphtools::AlignerType::DAG_ALIGNER);
    CatalogInput catalogInput(catalogPath, referencePath, readsPath, heuristics);
    HtsInput input(readsPath, referencePath);
    graphtools::AlignerSelector alignerSelector(heuristics.alignerType());

    std::ostream& out = std::cout;
    Rng rng(20261220);
    size_t numLoci = 0, numFragments = 0, locusIndex = 0;
    for (const auto& description : catalogInput.catalog)
    {
        optional<LocusSpecification> spec = decodeLocusToGenotype(description, catalogInput.reference, heuristics);
        if (!spec)
        {
            continue;
        }
        const Sex sex = (locusIndex++ % 3 == 0) ? Sex::kMale : Sex::kFemale;

        locus::LocusAnalyzer analyzer(*spec, heuristics, std::make_shared<BamletWriter>(), true, true, true, true);
        vector<CollectedFragment> fragments = collectFragments(input, spec->targetReadExtractionRegions());
        if (fragments.empty())
        {
            continue;
        }
        for (CollectedFragment& fragment : fragments)
        {
            const vector<FullRead*> reads = fragment.readsInFileOrder();
            analyzer.processMates(
                reads[0]->r, reads.size() == 2 ? &reads[1]->r : nullptr, locus::RegionType::kTarget, alignerSelector);
            ++numFragments;
        }
        ++numLoci;
        writeAnalyzedLocusCases(out, analyzer, sex, rng);
    }
    std::fprintf(stderr, "dump: %zu loci with reads, %zu fragments, %zu cases\n", numLoci, numFragments, gNumCases);
    return 0;
}

// ----------------------------------------------------------------------------------------------------------------
// random mode
// ----------------------------------------------------------------------------------------------------------------

// A haplotype's copy of a flank, with up to 3 SNVs or short indels, often next to the repeat
string mutateFlank(Rng& rng, string flank, bool isLeftFlank)
{
    if (flank.size() < 10 || !rng.chance(0.5))
    {
        return flank;
    }
    const int64_t numVariants = rng.integer(1, 3);
    for (int64_t variant = 0; variant != numVariants; ++variant)
    {
        const int64_t length = static_cast<int64_t>(flank.size());
        const int64_t nearRepeat = std::min<int64_t>(length - 4, 20);
        const int64_t position = rng.chance(0.5)
            ? (isLeftFlank ? rng.integer(length - nearRepeat, length - 4) : rng.integer(0, nearRepeat))
            : rng.integer(0, length - 4);
        const int64_t kind = rng.integer(0, 99);
        if (kind < 65)
        {
            flank[position] = rng.base();
        }
        else if (kind < 82)
        {
            flank.erase(position, rng.integer(1, 3));
        }
        else
        {
            flank.insert(position, rng.bases(rng.integer(1, 3)));
        }
    }
    return flank;
}

string makeHaplotype(Rng& rng, const vector<Feature>& features, int readLength)
{
    string haplotype;
    for (const auto& feature : features)
    {
        if (!feature.isRepeat)
        {
            const bool isFlank = &feature == &features.front() || &feature == &features.back();
            const string sequence = expandIupac(rng, feature.alleles[0]);
            haplotype += isFlank ? mutateFlank(rng, sequence, &feature == &features.front()) : sequence;
            continue;
        }
        haplotype += randomRepeatTract(rng, feature, readLength);
    }
    return haplotype;
}

// The repeats (and interruptions) between the flanks of a random locus
vector<Feature> randomRepeatFeatures(Rng& rng)
{
    const auto motifLength = [&]() { return rng.chance(0.9) ? rng.integer(1, 6) : rng.integer(7, 20); };
    const int64_t kind = rng.integer(0, 99);
    if (kind < 55)
    {
        return { repeatFeature(rng.bases(motifLength()), true) };
    }
    if (kind < 65)
    {
        return { repeatFeature(rng.bases(motifLength()), true), repeatFeature(rng.bases(motifLength()), true) };
    }
    if (kind < 77)
    {
        return { repeatFeature(rng.bases(motifLength()), true), fixedFeature(rng.bases(rng.integer(1, 12))),
                 repeatFeature(rng.bases(motifLength()), true) };
    }
    if (kind < 85)
    {
        return { repeatFeature(rng.bases(motifLength()), false) };
    }
    if (kind < 90)
    {
        // A small variant, which REViewer rejects
        Feature swap;
        swap.token = "(A|T)";
        swap.alleles = { "A" };
        return { swap, fixedFeature(rng.bases(rng.integer(1, 10))), repeatFeature(rng.bases(motifLength()), true) };
    }
    const vector<string> motifs = { "GCN", "CAR", "GGN", "CNG", "AAY", "AARRG" };
    return { repeatFeature(motifs[rng.integer(0, motifs.size() - 1)], true) };
}

int randomMode(uint64_t seed, int numLoci)
{
    std::ostream& out = std::cout;
    HeuristicParameters heuristics(1000, 10, 20, false, graphtools::AlignerType::DAG_ALIGNER);
    graphtools::AlignerSelector alignerSelector(heuristics.alignerType());
    for (int locusIndex = 0; locusIndex != numLoci; ++locusIndex)
    {
        Rng rng(caseSeed(seed, locusIndex));
        const int readLength = static_cast<int>(rng.integer(0, 3) == 0 ? rng.integer(100, 250) : 150);
        const vector<int64_t> flankLengths = { 30, 60, 100, 300, 1000 };
        vector<Feature> features;
        features.push_back(fixedFeature(randomFlank(rng, flankLengths[rng.integer(0, 4)])));
        for (const auto& feature : randomRepeatFeatures(rng))
        {
            features.push_back(feature);
        }
        features.push_back(fixedFeature(randomFlank(rng, flankLengths[rng.integer(0, 4)])));
        if (features[1].isRepeat && rng.chance(0.3))
        {
            endLeftFlankWithMotifCopies(rng, features[0], features[1].motif);
        }

        string structure;
        for (const auto& feature : features)
            structure += feature.token;
        const string locusId = "random" + std::to_string(seed) + "_" + std::to_string(locusIndex);
        GraphBlueprint blueprint;
        graphtools::Graph graph(0);
        try
        {
            blueprint = decodeFeaturesFromRegex(structure);
            graph = makeRegionGraph(blueprint, locusId);
        }
        catch (const std::exception& e)
        {
            std::fprintf(stderr, "random locus %d (%s) skipped: %s\n", locusIndex, structure.c_str(), e.what());
            continue;
        }

        // Reference regions laid out one feature after another, each repeat with a few reference units
        NodeToRegionAssociation regions;
        int64_t position = rng.integer(10000, 1000000);
        for (const auto& feature : blueprint)
        {
            const int64_t length = static_cast<int64_t>(graph.nodeSeq(feature.nodeIds.front()).length())
                * (feature.type == GraphBlueprintFeatureType::kSkippableRepeat
                           || feature.type == GraphBlueprintFeatureType::kUnskippableRepeat
                       ? rng.integer(0, 5)
                       : 1);
            for (const NodeId node : feature.nodeIds)
            {
                regions.emplace(node, GenomicRegion(0, position, position + static_cast<int64_t>(graph.nodeSeq(node).length())));
            }
            position += length;
        }

        const bool isOnX = rng.chance(0.15);
        const Sex sex = rng.chance(0.5) ? Sex::kMale : Sex::kFemale;
        LocusSpecification spec(
            locusId, isOnX ? ChromType::kX : ChromType::kAutosome, { GenomicRegion(0, 0, position) }, graph, regions,
            GenotyperParameters(rng.chance(0.1) ? 50 : 10), false);
        int numRepeats = 0;
        for (const auto& feature : blueprint)
        {
            if (feature.type == GraphBlueprintFeatureType::kSkippableRepeat
                || feature.type == GraphBlueprintFeatureType::kUnskippableRepeat)
            {
                ++numRepeats;
            }
        }
        const bool discovery = numRepeats == 1 && rng.chance(0.5);
        int variantIndex = 0;
        // The variant index of the repeat, which discovery runs for
        std::optional<size_t> repeatVariantIndex;
        for (const auto& feature : blueprint)
        {
            const string variantId = "v" + std::to_string(variantIndex);
            if (feature.type == GraphBlueprintFeatureType::kSkippableRepeat
                || feature.type == GraphBlueprintFeatureType::kUnskippableRepeat)
            {
                spec.addVariantSpecification(
                    variantId, VariantClassification(VariantType::kRepeat, VariantSubtype::kCommonRepeat),
                    regions.at(feature.nodeIds.front()), feature.nodeIds, boost::none);
                repeatVariantIndex = variantIndex;
                ++variantIndex;
            }
            else if (feature.type == GraphBlueprintFeatureType::kSwap)
            {
                spec.addVariantSpecification(
                    variantId, VariantClassification(VariantType::kSmallVariant, VariantSubtype::kSwap),
                    regions.at(feature.nodeIds.front()), feature.nodeIds, feature.nodeIds.front());
                ++variantIndex;
            }
        }
        spec.setOfftargetDiscoveryVariantIndex(discovery ? repeatVariantIndex : std::nullopt);
        spec.setPlotPolicy(PlotPolicy::kNone);

        locus::LocusAnalyzer analyzer(spec, heuristics, std::make_shared<BamletWriter>(), true, true, true, true);

        const string outer = rng.bases(400);
        vector<string> haplotypes;
        for (int index = 0; index != 2; ++index)
        {
            haplotypes.push_back(outer.substr(0, 200) + makeHaplotype(rng, features, readLength) + outer.substr(200));
        }
        // The motif of the first repeat; in-repeat read pairs are made only when there is one
        string firstMotif;
        for (const auto& feature : features)
        {
            if (feature.isRepeat && firstMotif.empty())
            {
                firstMotif = feature.motif;
            }
        }
        const int64_t numFragments = rng.integer(rng.chance(0.1) ? 1 : 30, 160);
        for (int64_t fragmentIndex = 0; fragmentIndex != numFragments; ++fragmentIndex)
        {
            const string fragmentId = "r" + std::to_string(locusIndex) + "_" + std::to_string(fragmentIndex);
            const string& haplotype = haplotypes[rng.integer(0, 1)];
            const int64_t length1 = rng.chance(0.05) ? rng.integer(30, 80) : readLength;
            const int64_t length2 = length1 > 40 && rng.chance(0.15) ? rng.integer(40, length1) : length1;
            const int64_t fragmentLength = std::max<int64_t>(length1, rng.integer(length1 + 50, length1 + 450));
            const int64_t start = rng.integer(-length1 / 2, std::max<int64_t>(0, (int64_t)haplotype.size() - length1 / 2));
            string forward = haplotypePiece(rng, haplotype, start, length1);
            string reverse = graphtools::reverseComplement(
                haplotypePiece(rng, haplotype, start + fragmentLength - length2, length2));
            const bool inrepeatPair = discovery && !firstMotif.empty() && rng.chance(0.15);
            if (inrepeatPair)
            {
                const auto inrepeatRead = [&](int64_t length) {
                    string read;
                    while ((int64_t)read.size() < length + 20)
                        read += expandIupac(rng, firstMotif);
                    return read.substr(rng.integer(0, 19), length);
                };
                forward = inrepeatRead(length1);
                reverse = inrepeatRead(length2);
            }
            forward = sequenceRead(rng, forward);
            reverse = sequenceRead(rng, reverse);

            const bool forwardIsReadOne = rng.chance(0.5);
            Read forwardRead(ReadId(fragmentId, forwardIsReadOne ? MateNumber::kFirstMate : MateNumber::kSecondMate), forward, false);
            Read reverseRead(
                ReadId(fragmentId, forwardIsReadOne ? MateNumber::kSecondMate : MateNumber::kFirstMate),
                graphtools::reverseComplement(reverse), true);
            const int64_t layout = rng.integer(0, 99);
            if (layout < 5)
            {
                analyzer.processMates(forwardRead, nullptr, locus::RegionType::kTarget, alignerSelector);
            }
            else if (layout < 50)
            {
                analyzer.processMates(forwardRead, &reverseRead, locus::RegionType::kTarget, alignerSelector);
            }
            else
            {
                analyzer.processMates(reverseRead, &forwardRead, locus::RegionType::kTarget, alignerSelector);
            }
        }
        writeAnalyzedLocusCases(out, analyzer, sex, rng);
    }
    std::fprintf(stderr, "random: %zu cases\n", gNumCases);
    return 0;
}

// ----------------------------------------------------------------------------------------------------------------
// run mode
// ----------------------------------------------------------------------------------------------------------------

// Calls `process` on each case of the dump, in order
template <typename Process> void forEachCase(const string& path, Process process)
{
    std::ifstream in(path);
    if (!in)
    {
        throw std::runtime_error("cannot open " + path);
    }
    std::optional<DumpCase> current;
    string line;
    while (std::getline(in, line))
    {
        const auto fields = split(line, '\t');
        if (fields.empty())
        {
            continue;
        }
        const string& kind = fields[0];
        if (kind == "C")
        {
            if (current)
            {
                process(*current);
            }
            current.emplace();
            current->id = fields.at(1);
            continue;
        }
        DumpCase& dumpCase = *current;
        if (kind == "N")
        {
            dumpCase.nodeSeqs.push_back(fields.size() > 1 ? fields[1] : "");
        }
        else if (kind == "E")
        {
            dumpCase.edges.emplace_back(std::stoul(fields.at(1)), std::stoul(fields.at(2)));
        }
        else if (kind == "V")
        {
            DumpVariant variant{ fields.at(1), fields.at(2) == "R", {} };
            for (const auto& node : split(fields.size() > 3 ? fields[3] : "", ','))
            {
                variant.nodes.push_back(std::stoul(node));
            }
            dumpCase.variants.push_back(variant);
        }
        else if (kind == "G")
        {
            DumpGenotype genotype{ fields.at(1), fields.at(2), 0, {} };
            if (genotype.kind == "gt")
            {
                genotype.unitLen = std::stoi(fields.at(3));
                for (const auto& size : split(fields.at(4), ','))
                {
                    genotype.sizes.push_back(std::stoi(size));
                }
            }
            dumpCase.genotypes.push_back(genotype);
        }
        else if (kind == "M")
        {
            dumpCase.meanFragLen = std::stoi(fields.at(1));
        }
        else if (kind == "T")
        {
            dumpCase.topIndex = std::stoi(fields.at(1));
        }
        else if (kind == "Y")
        {
            dumpCase.productionCrv = fields.at(1) == "-" ? string() : fields.at(1);
        }
        else if (kind == "F")
        {
            if (!dumpCase.graph)
            {
                dumpCase.graph = std::make_shared<graphtools::Graph>(makeGraph(dumpCase));
            }
            const graphtools::Graph* graph = dumpCase.graph.get();
            locus::AlignedFragment fragment{
                fields.at(1),
                fields.at(2),
                graphtools::decodeGraphAlignment(std::stoi(fields.at(3)), fields.at(4), graph),
                fields.at(5) == "1",
                fields.at(6),
                graphtools::decodeGraphAlignment(std::stoi(fields.at(7)), fields.at(8), graph),
                fields.at(9) == "1",
                fields.at(10) == "1" };
            dumpCase.fragments.push_back(std::move(fragment));
        }
        else
        {
            throw std::runtime_error("bad dump line: " + line);
        }
    }
    if (current)
    {
        process(*current);
    }
}

string encodeReadPathAlign(const reviewer::ReadPathAlign& align)
{
    return std::to_string(align.pathIndex) + ":" + std::to_string(align.startIndexOnPath) + ":"
        + std::to_string(align.begin) + ":" + std::to_string(align.end) + ":"
        + std::to_string(align.align->path().startPosition()) + ":" + align.align->generateCigar();
}

string encodeReadPathAligns(const vector<reviewer::ReadPathAlign>& aligns)
{
    string encoding;
    for (const auto& align : aligns)
    {
        encoding += (encoding.empty() ? "" : ",") + encodeReadPathAlign(align);
    }
    return encoding;
}

string encodeFragPathAligns(const vector<reviewer::FragPathAlign>& aligns)
{
    string encoding;
    for (const auto& align : aligns)
    {
        encoding += (encoding.empty() ? "" : ";") + encodeReadPathAlign(align.readAlign) + "/"
            + encodeReadPathAlign(align.mateAlign);
    }
    return encoding;
}

string renderSvg(const vector<reviewer::LanePlot>& lanePlots, const string& scratchPath)
{
    reviewer::generateSvg(lanePlots, scratchPath);
    std::ifstream in(scratchPath, std::ios::binary);
    return string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

// Runs the REViewer steps on one case, as ReviewerWorkflow.cpp and LocusAnalyzer.cpp call them; returns whether the
// steps up to the fragment assignment succeeded, with the CompressedReadViz the case gave
bool runCase(std::ostream& out, const DumpCase& dumpCase, const string& scratchPath, std::optional<string>& crv,
    reviewer::FragAssignment& finalAssignment)
{
    const LocusSpecification spec = makeSpec(dumpCase);
    const LocusFindings findings = makeFindings(dumpCase);

    vector<reviewer::Diplotype> diplotypes;
    try
    {
        diplotypes = reviewer::getCandidateDiplotypes(spec, findings);
        out << "D\t" << diplotypes.size() << "\n";
        for (const auto& diplotype : diplotypes)
        {
            using reviewer::operator<<;
            std::ostringstream summary;
            summary << diplotype;
            out << "DP\t" << summary.str();
            for (const auto& path : diplotype)
            {
                out << "\t" << path.encode();
            }
            out << "\n";
        }
    }
    catch (const std::exception& e)
    {
        out << "D\tERR\t" << e.what() << "\n";
    }

    reviewer::FragById fragById = convertToFragById(dumpCase.fragments);
    try
    {
        const int meanFragLen = reviewer::getMeanFragLen(fragById);
        out << "ML\t" << meanFragLen << "\n";
    }
    catch (const std::exception& e)
    {
        out << "ML\tERR\t" << e.what() << "\n";
    }
    if (fragById.empty())
    {
        out << "EMPTY\n";
        return false;
    }
    if (diplotypes.empty())
    {
        return false;
    }

    int effectiveMeanFragLen = dumpCase.meanFragLen;
    if (effectiveMeanFragLen <= 0)
    {
        try
        {
            effectiveMeanFragLen = reviewer::getMeanFragLen(fragById);
        }
        catch (const std::exception&)
        {
            effectiveMeanFragLen = 350;
        }
    }
    out << "EML\t" << effectiveMeanFragLen << "\n";

    reviewer::FragById inrepeatFragById;
    for (auto it = fragById.begin(); it != fragById.end();)
    {
        if (it->second.isOfftargetIrrPair)
        {
            inrepeatFragById.insert(fragById.extract(it++));
        }
        else
        {
            ++it;
        }
    }

    if (dumpCase.topIndex < 0 || dumpCase.topIndex >= static_cast<int>(diplotypes.size()))
    {
        out << "TOP\tERR\n";
        return false;
    }
    out << "TOP\t" << dumpCase.topIndex << "\n";
    const reviewer::Diplotype& topDiplotype = diplotypes[dumpCase.topIndex];

    const auto pairPathAlignById = reviewer::project(topDiplotype, fragById);
    for (const auto& [fragId, pairPathAlign] : pairPathAlignById)
    {
        out << "PJ\t" << fragId << "\t" << encodeReadPathAligns(pairPathAlign.readAligns) << "\t"
            << encodeReadPathAligns(pairPathAlign.mateAligns) << "\n";
    }

    auto fragPathAlignsById = reviewer::resolveByFragLen(effectiveMeanFragLen, topDiplotype, pairPathAlignById);
    for (const auto& [fragId, aligns] : fragPathAlignsById)
    {
        out << "RF\t" << fragId << "\t" << encodeFragPathAligns(aligns) << "\n";
    }

    std::mt19937 rng(14345);
    auto fragAssignment = reviewer::getBestFragAssignment(topDiplotype, fragPathAlignsById, rng);
    for (size_t index = 0; index != fragAssignment.fragIds.size(); ++index)
    {
        out << "AS\t" << fragAssignment.fragIds[index] << "\t" << fragAssignment.alignIndexByFrag[index] << "\n";
    }

    std::mt19937 inrepeatRng(14345);
    auto inrepeatFragPathAlignsById
        = reviewer::placeInrepeatPairsByFragLen(effectiveMeanFragLen, topDiplotype, inrepeatFragById, inrepeatRng);
    for (const auto& [fragId, aligns] : inrepeatFragPathAlignsById)
    {
        out << "IR\t" << fragId << "\t" << encodeFragPathAligns(aligns) << "\n";
    }
    for (const auto& fragIdAndPlacements : inrepeatFragPathAlignsById)
    {
        fragAssignment.fragIds.push_back(fragIdAndPlacements.first);
        fragAssignment.alignIndexByFrag.push_back(0);
    }
    fragPathAlignsById.merge(inrepeatFragPathAlignsById);
    fragById.merge(inrepeatFragById);
    finalAssignment = fragAssignment;

    try
    {
        const string svg = renderSvg(
            reviewer::generateBlueprint(topDiplotype, fragById, fragAssignment, fragPathAlignsById), scratchPath);
        out << "SVG\t" << svg.size() << "\n" << svg;
    }
    catch (const std::exception& e)
    {
        out << "SVG\tERR\t" << e.what() << "\n";
    }

    try
    {
        crv = reviewer::encodeCompressedReadViz(topDiplotype, fragById, fragAssignment, fragPathAlignsById);
        out << "CRV\t" << (crv ? *crv : "none") << "\n";
    }
    catch (const std::exception& e)
    {
        out << "CRV\tERR\t" << e.what() << "\n";
    }
    if (dumpCase.productionCrv)
    {
        out << "YCRV\t" << ((crv ? *crv : string()) == *dumpCase.productionCrv ? "same" : "differs") << "\n";
    }
    return true;
}

int runMode(const string& dumpPath, const string& scratchPath)
{
    std::ostream& out = std::cout;
    forEachCase(dumpPath, [&](const DumpCase& dumpCase) {
        out << "C\t" << dumpCase.id << "\n";
        std::optional<string> crv;
        reviewer::FragAssignment assignment({}, {});
        bool reachedAssignment = false;
        try
        {
            reachedAssignment = runCase(out, dumpCase, scratchPath, crv, assignment);
        }
        catch (const std::exception& e)
        {
            out << "ERR\t" << e.what() << "\n";
        }

        // The oracle's own workflow must agree with the steps above (this line never appears in the Rust output)
        // The context points to the specification's graph, which must outlive it
        const LocusSpecification workflowSpec = makeSpec(dumpCase);
        std::optional<reviewer::ReviewerContext> context;
        try
        {
            locus::AlignmentBuffer buffer;
            for (const auto& fragment : dumpCase.fragments)
            {
                buffer.tryInsertFragment(fragment);
            }
            context = reviewer::runReviewerWorkflow(workflowSpec, buffer, makeFindings(dumpCase), dumpCase.meanFragLen, false);
        }
        catch (const std::exception&)
        {
        }
        if (context.has_value() != reachedAssignment)
        {
            out << "WORKFLOW_MISMATCH\tcontext " << context.has_value() << "\n";
        }
        else if (context)
        {
            std::optional<string> workflowCrv;
            try
            {
                workflowCrv = reviewer::encodeCompressedReadViz(
                    context->paths, context->fragById, context->fragAssignment, context->fragPathAlignsById);
            }
            catch (const std::exception&)
            {
            }
            if (context->fragAssignment.fragIds != assignment.fragIds
                || context->fragAssignment.alignIndexByFrag != assignment.alignIndexByFrag || workflowCrv != crv)
            {
                out << "WORKFLOW_MISMATCH\tassignment or CompressedReadViz\n";
            }
        }
    });
    return 0;
}

} // namespace

int main(int argc, char** argv)
{
    spdlog::set_level(spdlog::level::off);
    try
    {
        const string mode = argc > 1 ? argv[1] : "";
        if (mode == "run" && (argc == 3 || argc == 4))
        {
            return runMode(argv[2], argc == 4 ? argv[3] : "/tmp/reviewer_parity/scratch.svg");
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
    std::fprintf(stderr, "usage: harness run <dump> [scratch.svg] | dump <catalog> <reference> <reads> [ext] | random <seed> <n>\n");
    return 2;
}
