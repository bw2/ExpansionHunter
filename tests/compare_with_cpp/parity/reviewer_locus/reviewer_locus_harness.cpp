// Differential harness for the Rust port: the REViewer step of the locus analyzer (LocusAnalyzer.cpp:335-769) with
// Metrics, Phasing, ConsensusSequence and ReviewerWorkflow, on top of the locus genotyping that locus/locus_harness.cpp
// checks.
//
// Derived from tests/compare_with_cpp/parity/locus/locus_harness.cpp, with which it shares the dump records, the
// fragment routing and the pseudo-random loci (locus_dump.hh). The C++ side writes the inputs once, as a text dump of
// loci (the specification fields the analyzers and REViewer read) with the fragments each locus's analyzer is given and
// the off-target read pairs that discovery found; the oracle (this program's "analyze" mode) and the Rust example
// crates/ehunter/examples/reviewer_locus_parity.rs both genotype every locus of the same dump with the REViewer outputs
// of the configuration enabled, and print the same canonical lines: the locus findings, every REViewer-derived field
// but the consensus sequences and the flanking variants (doubles as bit patterns) and the text of every SVG file the
// analyzer wrote. run_reviewer_locus_parity.sh compares them byte for byte, except the log messages about the consensus
// sequences and the flanking variants.
//
// Usage:
//   harness dump <catalog.json> <reference.fa> <reads.bam|cram> [--discover]  > dump.txt
//       every locus of the catalog that decodes and has no RareRepeat, with the fragments seeking mode gives its
//       analyzer (as in locus/locus_harness.cpp), the reference regions of its nodes, the reference bases next to its
//       flanks and its plot conditions; a locus without plot conditions gets synthetic ones by its ordinal (none of the
//       catalogs has any). Each locus is also genotyped by the oracle's own genotypeLocusWithSeekingModeReads, and the
//       core findings must agree.
//   harness random <seed> <num_loci>  > dump.txt
//       pseudo-random loci (splitmix64) with simulated fragments, node regions, flank bases and plot conditions; a
//       locus with discovery has it for its first repeat
//   harness analyze <dump.txt> <config> <svg_dir>  > out.txt
//       config: comma-separated sex (female|male), discovery (asis|none|forced, which runs it for the locus's first
//       repeat), plot policy (catalog: the dumped conditions; all: --plot-all; noplots: --disable-all-plots) and the
//       REViewer outputs as o<AQM><consensus><flanking variants><CompressedReadViz> bits (e.g. o1111)
//
// Dump format (tab-separated):
//   L <id> <chrom type X|Y|A|P> <min locus coverage> <error rate> <likelihood-ratio threshold> (doubles as 16 hex
//     digits of their bits) <min breakpoint spanning reads> <index of the variant discovery runs for, or -> <RFC1 0|1>
//     <base after left flank> <base before right flank>
//   N <sequence>                     per node, in id order
//   E <source> <sink>                per edge
//   G <contig> <start> <end>         the reference region of each node, in id order (all nodes or none)
//   C <S|L> <lt|le|eq|ne|ge|gt> <threshold>   per plot condition
//   V <id> <R|S> <subtype> <comma-separated nodes> <reference node or ->
//   F <fragment id> <mate number> <is reversed> <bases> [<mate number> <is reversed> <bases>]
//   D <n>, then n P lines            the pairs off-target region discovery found (only where it ran)
//   Y <n>, then n P lines            synthetic in-repeat pairs, for the forced-discovery configuration
//   P <fragment id> <mate number> <is reversed> <bases> <mate number> <is reversed> <bases>
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <boost/optional.hpp>

#include "spdlog/sinks/ostream_sink.h"
#include "spdlog/spdlog.h"

#include "graphalign/GappedAligner.hh"
#include "graphcore/Graph.hh"

#include "core/Parameters.hh"
#include "io/BamletWriter.hh"
#include "locus/LocusAnalyzer.hh"
#include "locus/LocusFindings.hh"
#include "locus/LocusSpecification.hh"
#include "locus/VariantFindings.hh"

#include "locus_dump.hh"
#include "plot_conditions.hh"

using namespace ehunter;
using locus::LocusAnalyzer;
using std::string;
using std::vector;

namespace
{

// ----------------------------------------------------------------------------------------------------------------
// The dump format (the records it shares with locus_harness.cpp's are in locus_dump.hh)
// ----------------------------------------------------------------------------------------------------------------

const char* const kOpCodes[] = { "lt", "le", "eq", "ne", "ge", "gt" };

string encodeCondition(const PlotReadVisualization& condition)
{
    return string(condition.appliedTo == PlotThresholdAppliedTo::kShortAllele ? "S" : "L") + "\t"
        + kOpCodes[static_cast<int>(condition.op)] + "\t" + std::to_string(condition.threshold);
}

PlotReadVisualization decodeCondition(const string& appliedTo, const string& op, const string& threshold)
{
    for (int index = 0; index != 6; ++index)
    {
        if (op == kOpCodes[index])
        {
            return { appliedTo == "S" ? PlotThresholdAppliedTo::kShortAllele : PlotThresholdAppliedTo::kLongAllele,
                     static_cast<PlotThresholdComparisonOp>(index), std::stoi(threshold) };
        }
    }
    throw std::runtime_error("bad plot condition operator " + op);
}

void writeLocus(std::ostream& out, const DumpLocus& locus)
{
    writeLocusFields(out, locus);
    out << "\t" << locus.baseAfterLeftFlank << "\t" << locus.baseBeforeRightFlank << "\n";
    writeGraph(out, locus);
    for (const auto& region : locus.nodeRegions)
    {
        out << "G\t" << region.contigIndex() << "\t" << region.start() << "\t" << region.end() << "\n";
    }
    for (const auto& condition : locus.plotConditions)
    {
        out << "C\t" << encodeCondition(condition) << "\n";
    }
    writeVariantsAndReads(out, locus);
}

// Sets the fields that only this dump format has from an L, G or C line; false for another line
bool readReviewerFields(const vector<string>& fields, DumpLocus& locus)
{
    const string& kind = fields[0];
    if (kind == "L")
    {
        locus.baseAfterLeftFlank = fields.at(9).at(0);
        locus.baseBeforeRightFlank = fields.at(10).at(0);
    }
    else if (kind == "G")
    {
        locus.nodeRegions.emplace_back(std::stoi(fields.at(1)), std::stoll(fields.at(2)), std::stoll(fields.at(3)));
    }
    else if (kind == "C")
    {
        locus.plotConditions.push_back(decodeCondition(fields.at(1), fields.at(2), fields.at(3)));
    }
    else
    {
        return false;
    }
    return true;
}

// ----------------------------------------------------------------------------------------------------------------
// The text form of the REViewer-derived findings (the Rust example prints the same)
// ----------------------------------------------------------------------------------------------------------------

// Every REViewer-derived field of the findings: per repeat variant in specification order the allele quality
// metrics (Q, q) and the high-quality unambiguous read counts (H); then the repeat allele phasing (P) and the two
// compact read visualizations (Z, Z2). The consensus sequences and the flanking variants are not printed, as the Rust
// version finds them differently on purpose.
void printReviewerFindings(std::ostream& out, const LocusSpecification& spec, const LocusFindings& findings)
{
    for (const auto& variantSpec : spec.variantSpecs())
    {
        const auto findingsIt = findings.findingsForEachVariant.find(variantSpec.id());
        if (findingsIt == findings.findingsForEachVariant.end())
        {
            continue;
        }
        const auto* repeat = dynamic_cast<const RepeatFindings*>(findingsIt->second.get());
        if (!repeat)
        {
            continue;
        }
        const string& id = variantSpec.id();
        const auto metrics = repeat->alleleQualityMetrics();
        if (metrics)
        {
            out << "Q\t" << id << "\t" << metrics->hasMetrics << "\t"
                << metrics->alleles.size() << "\n";
            // The Rust version lists the short allele first, C++ the allele of the first haplotype
            auto alleles = metrics->alleles;
            std::stable_sort(alleles.begin(), alleles.end(), [](const auto& first, const auto& second) {
                return first.alleleNumber < second.alleleNumber;
            });
            for (const auto& allele : alleles)
            {
                out << "q\t" << allele.alleleNumber << "\t" << allele.alleleSize << "\t" << hexBits(allele.depth) << "\t"
                    << hexBits(allele.qd) << "\t" << hexBits(allele.meanInsertedBasesWithinRepeats) << "\t"
                    << hexBits(allele.meanDeletedBasesWithinRepeats) << "\t" << hexBits(allele.readRepeatPurity)
                    << "\t" << hexBits(allele.strandBiasBinomialPhred) << "\t"
                    << hexBits(allele.leftFlankNormalizedDepth) << "\t" << hexBits(allele.rightFlankNormalizedDepth)
                    << "\t" << allele.highQualityUnambiguousReads << "\n";
            }
        }
        else
        {
            out << "Q\t" << id << "\t-\n";
        }
        out << "H\t" << id << "\t" << encodeCounts(repeat->countsOfHighQualityUnambiguousReads()) << "\n";
    }
    if (findings.repeatAllelePhasing)
    {
        const auto& phasing = *findings.repeatAllelePhasing;
        out << "P\t";
        for (size_t index = 0; index != phasing.repeatSizeByVariantIdOnEachHaplotype.size(); ++index)
        {
            out << (index ? "|" : "");
            bool first = true;
            for (const auto& [variantId, size] : phasing.repeatSizeByVariantIdOnEachHaplotype[index])
            {
                out << (first ? "" : ",") << variantId << "=" << size;
                first = false;
            }
        }
        out << "\t" << phasing.numberOfPossiblePairings << "\t" << phasing.fragmentsSupportingChosenPairingOverNextBest
            << "\t" << phasing.fragmentsSupportingNextBestPairingOverChosen << "\n";
    }
    else
    {
        out << "P\t-\n";
    }
    out << "Z\t" << (findings.compressedReadViz ? *findings.compressedReadViz : "-") << "\n";
    out << "Z2\t" << (findings.compressedReadVizWithOfftargetReads ? *findings.compressedReadVizWithOfftargetReads : "-")
        << "\n";
}

// The messages that the REViewer step logs start with one of these
const char* const kReviewerLogPrefixes[]
    = { "REViewer", "Failed to", "Skipping reviewer workflow", "Consensus", "Skipping flanking variants" };

// Prints the REViewer step's messages logged since the last call as "W <level> <message>" lines, and forgets the log
void printReviewerLogLines(std::ostream& out, std::ostringstream* logStream)
{
    if (!logStream)
    {
        return;
    }
    std::istringstream lines(logStream->str());
    string line;
    while (std::getline(lines, line))
    {
        const string message = line.substr(line.find('\t') + 1);
        for (const char* prefix : kReviewerLogPrefixes)
        {
            if (message.rfind(prefix, 0) == 0)
            {
                out << "W\t" << line << "\n";
                break;
            }
        }
    }
    logStream->str("");
    logStream->clear();
}

// Prints and removes the SVG files the analyzer wrote for the locus: "SVG <suffix> <bytes>" and the file's text
void printAndRemoveSvgs(std::ostream& out, const string& svgPrefix, const string& locusId)
{
    for (const string suffix : { ".svg", ".with_offtarget_reads.svg" })
    {
        const string path = svgPrefix + "." + locusId + suffix;
        std::ifstream in(path, std::ios::binary);
        if (!in)
        {
            continue;
        }
        const string svg((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        out << "SVG\t" << suffix << "\t" << svg.size() << "\n" << svg;
        in.close();
        std::remove(path.c_str());
    }
}

// ----------------------------------------------------------------------------------------------------------------
// analyze mode
// ----------------------------------------------------------------------------------------------------------------

struct Config
{
    Sex sex = Sex::kFemale;
    string discovery = "asis";
    string plot = "none";
    bool alleleQualityMetrics = false;
    bool consensusSequences = false;
    bool flankingVariants = false;
    bool compressedReadViz = false;
};

Config parseConfig(const string& text)
{
    Config config;
    std::stringstream in(text);
    string item;
    while (std::getline(in, item, ','))
    {
        if (item == "female" || item == "male")
            config.sex = item == "male" ? Sex::kMale : Sex::kFemale;
        else if (item == "asis" || item == "none" || item == "forced")
            config.discovery = item;
        else if (item == "catalog" || item == "all" || item == "noplots")
            config.plot = item;
        else if (item.size() == 5 && item[0] == 'o')
        {
            config.alleleQualityMetrics = item[1] == '1';
            config.consensusSequences = item[2] == '1';
            config.flankingVariants = item[3] == '1';
            config.compressedReadViz = item[4] == '1';
        }
        else
            throw std::runtime_error("bad config item " + item);
    }
    return config;
}

LocusSpecification buildSpec(const DumpLocus& locus, const Config& config)
{
    NodeToRegionAssociation nodeRegions;
    for (graphtools::NodeId node = 0; node != locus.nodeRegions.size(); ++node)
    {
        nodeRegions.emplace(node, locus.nodeRegions[node]);
    }
    LocusSpecification spec = buildLocusSpecification(locus, nodeRegions, config.discovery, false);
    spec.setReferenceBasesNextToFlanks(locus.baseAfterLeftFlank, locus.baseBeforeRightFlank);
    spec.setPlotPolicy(
        config.plot == "all" ? PlotPolicy::kAll : (config.plot == "catalog" ? PlotPolicy::kConditional : PlotPolicy::kNone));
    return spec;
}

// Genotypes the locus as seeking mode does, with the discovered pairs set before the reads are given, and the REViewer
// outputs of the configuration on; prints the findings, the REViewer-derived fields and the SVG files written under
// svgPrefix, or the error the analyzer threw, and the messages the REViewer step logged
void analyzeLocus(std::ostream& out, const DumpLocus& locus, const Config& config,
    graphtools::AlignerSelector& alignerSelector, const string& svgPrefix, bool printReviewerOutputs = true,
    std::ostringstream* logStream = nullptr)
{
    out << "L\t" << locus.id;
    try
    {
        LocusSpecification spec = buildSpec(locus, config);
        const auto analyze = [&]()
        {
            LocusAnalyzer analyzer(spec, heuristics(), std::make_shared<BamletWriter>(), config.alleleQualityMetrics,
                config.consensusSequences, config.flankingVariants, config.compressedReadViz);
            processDumpedReads(analyzer, locus, config.discovery, alignerSelector);
            return analyzer.analyze(config.sex, boost::none, svgPrefix);
        };
        LocusFindings findings = analyze();
        // The port then meets no plot condition (see plot_conditions.hh)
        if (config.plot == "catalog" && !anyRepeatHasGenotype(spec, findings))
        {
            if (logStream)
            {
                logStream->str("");
            }
            spec.setPlotPolicy(PlotPolicy::kNone);
            findings = analyze();
        }
        std::ostringstream lines;
        printFindings(lines, spec, findings);
        if (printReviewerOutputs)
        {
            printReviewerFindings(lines, spec, findings);
        }
        out << "\tOK\n" << lines.str();
    }
    catch (const std::exception& e)
    {
        out << "\tERR\t" << e.what() << "\n";
    }
    printReviewerLogLines(out, logStream);
    printAndRemoveSvgs(out, svgPrefix, locus.id);
}

int analyzeMode(const string& dumpPath, const string& configText, const string& svgDir)
{
    const Config config = parseConfig(configText);
    const auto loci = readLocusDump(dumpPath, readReviewerFields);
    std::ios::sync_with_stdio(false);
    // Every message at debug level and above goes to logStream as "<level>\t<message>"
    std::ostringstream logStream;
    auto logger = std::make_shared<spdlog::logger>(
        "reviewer_locus", std::make_shared<spdlog::sinks::ostream_sink_st>(logStream));
    logger->set_pattern("%l\t%v");
    logger->set_level(spdlog::level::debug);
    spdlog::set_default_logger(logger);
    spdlog::set_level(spdlog::level::debug);
    graphtools::AlignerSelector alignerSelector(graphtools::AlignerType::DAG_ALIGNER);
    for (const auto& locus : loci)
    {
        analyzeLocus(std::cout, locus, config, alignerSelector, svgDir + "/locus", true, &logStream);
    }
    return 0;
}

// ----------------------------------------------------------------------------------------------------------------
// dump mode (dumpSeekingLoci in locus_dump.hh): the plot conditions and the check of the dumped reads
// ----------------------------------------------------------------------------------------------------------------

// Plot conditions for a locus without any (no catalog has them), by the locus's ordinal: none, the long allele above 30
// units, the short allele at most 12 units, or a never-true condition with one that holds unless the short allele is 0
vector<PlotReadVisualization> syntheticPlotConditions(size_t locusOrdinal)
{
    switch (locusOrdinal % 4)
    {
    case 1:
        return { { PlotThresholdAppliedTo::kLongAllele, PlotThresholdComparisonOp::kGreaterThan, 30 } };
    case 2:
        return { { PlotThresholdAppliedTo::kShortAllele, PlotThresholdComparisonOp::kLessThanOrEqual, 12 } };
    case 3:
        return { { PlotThresholdAppliedTo::kLongAllele, PlotThresholdComparisonOp::kEqual, 9999 },
                 { PlotThresholdAppliedTo::kShortAllele, PlotThresholdComparisonOp::kNotEqual, 0 } };
    default:
        return {};
    }
}

void addSyntheticPlotConditions(DumpLocus& locus, size_t locusOrdinal)
{
    if (locus.plotConditions.empty())
    {
        locus.plotConditions = syntheticPlotConditions(locusOrdinal);
    }
}

// The "OK" or "ERR" line and the core findings of analyzeLocus with the REViewer outputs off. analyzeLocus rebuilds
// the specification from the dump, as the Rust side does.
string analyzeCore(const DumpLocus& locus, graphtools::AlignerSelector& alignerSelector)
{
    std::ostringstream out;
    analyzeLocus(out, locus, Config(), alignerSelector, "/nonexistent/dump_check", false);
    const string text = out.str();
    return text.substr(text.find('\t', 2) + 1);
}

} // namespace

int main(int argc, char** argv)
{
    spdlog::set_level(spdlog::level::off);
    try
    {
        const string mode = argc > 1 ? argv[1] : "";
        if (mode == "analyze" && argc == 5)
        {
            return analyzeMode(argv[2], argv[3], argv[4]);
        }
        if (mode == "dump" && (argc == 5 || (argc == 6 && string(argv[5]) == "--discover")))
        {
            return dumpSeekingLoci(
                argv[2], argv[3], argv[4], argc == 6, addSyntheticPlotConditions, writeLocus, analyzeCore);
        }
        if (mode == "random" && argc == 4)
        {
            return dumpRandomLoci(std::stoull(argv[2]), std::stoi(argv[3]), true, writeLocus);
        }
    }
    catch (const std::exception& e)
    {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    std::fprintf(stderr,
        "usage: harness analyze <dump> <config> <svg_dir> | dump <catalog> <reference> <reads> [--discover] | random <seed> <n>\n");
    return 2;
}
