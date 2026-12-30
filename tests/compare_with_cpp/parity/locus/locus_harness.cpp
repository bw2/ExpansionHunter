// Differential harness for the Rust port of the locus analyzers (LocusAnalyzer up to the REViewer step, RepeatAnalyzer,
// SmallVariantAnalyzer, VariantFindings, LocusFindings).
//
// The C++ side writes the inputs once, as a text dump of loci (the specification fields the analyzers read) with the
// fragments each locus's analyzer is given and the off-target read pairs that discovery found; the oracle (this
// program's "analyze" mode) and the Rust example crates/ehunter/examples/locus_parity.rs both genotype every locus of
// the same dump under the same configuration and print the same canonical lines, which run_locus_parity.sh compares
// byte for byte.
//
// Usage:
//   harness dump <catalog.json> <reference.fa> <reads.bam|cram> [--discover]  > dump.txt
//       every locus of the catalog that decodes and has no RareRepeat, with the fragments seeking mode gives its
//       analyzer: the candidate reads of its target regions, the far-away mates it recovers, routed by AnalyzerFinder,
//       in fragment-id order (the oracle's P1 order); at a locus with off-target region discovery (all eligible loci
//       with --discover, as --discover-offtarget-regions does) the pairs discovery finds. Each locus is also genotyped
//       by the oracle's own genotypeLocusWithSeekingModeReads and from the dumped fragments, and the two findings must
//       agree (a check of the dump; the counts go to stderr).
//   harness random <seed> <num_loci>  > dump.txt
//       pseudo-random loci (splitmix64) with simulated fragments; a locus with discovery has it for its first repeat
//   harness analyze <dump.txt> <config>  > out.txt
//       config: comma-separated sex (female|male), streaming cap (os0|os1), discovery (asis|none|forced, which runs
//       it for the locus's first repeat) and compressed read visualization (crv0|crv1, which makes the analyzer keep
//       its alignment buffer at every locus)
//
// Dump format (tab-separated):
//   L <id> <chrom type X|Y|A|P> <min locus coverage> <error rate> <likelihood-ratio threshold> (doubles as 16 hex
//     digits of their bits) <min breakpoint spanning reads> <index of the variant discovery runs for, or ->
//     <RFC1 0|1> <number of plot conditions>
//   N <sequence>                     per node, in id order
//   E <source> <sink>                per edge
//   V <id> <R|S> <subtype> <comma-separated nodes> <reference node or ->
//   F <fragment id> <mate number> <is reversed> <bases> [<mate number> <is reversed> <bases>]
//   D <n>, then n P lines            the pairs off-target region discovery found (only where it ran)
//   Y <n>, then n P lines            synthetic in-repeat pairs, for the forced-discovery configuration
//   P <fragment id> <mate number> <is reversed> <bases> <mate number> <is reversed> <bases>
#include <cstdio>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <boost/optional.hpp>

#include "spdlog/spdlog.h"

#include "graphalign/GappedAligner.hh"

#include "core/Parameters.hh"
#include "core/Read.hh"
#include "io/BamletWriter.hh"
#include "locus/LocusAnalyzer.hh"
#include "locus/LocusSpecification.hh"

#include "locus_dump.hh"

using namespace ehunter;
using locus::LocusAnalyzer;
using std::string;
using std::vector;

// Read access to two private members of LocusAnalyzer (the alignment buffer and the off-target read pairs kept for
// REViewer), through the explicit-instantiation rule that lets a template argument name a private member
template <typename Tag, typename Tag::type Member>
struct PrivateMemberAccess
{
    friend typename Tag::type get(Tag) { return Member; }
};
struct AlignmentBufferTag
{
    using type = std::shared_ptr<locus::AlignmentBuffer> LocusAnalyzer::*;
    friend type get(AlignmentBufferTag);
};
struct OfftargetReadPairsTag
{
    using type = vector<std::pair<Read, Read>> LocusAnalyzer::*;
    friend type get(OfftargetReadPairsTag);
};
template struct PrivateMemberAccess<AlignmentBufferTag, &LocusAnalyzer::alignmentBuffer_>;
template struct PrivateMemberAccess<OfftargetReadPairsTag, &LocusAnalyzer::offtargetReadPairs_>;

namespace
{

// ----------------------------------------------------------------------------------------------------------------
// The dump format (the records it shares with reviewer_locus_harness.cpp's are in locus_dump.hh)
// ----------------------------------------------------------------------------------------------------------------

void writeLocus(std::ostream& out, const DumpLocus& locus)
{
    writeLocusFields(out, locus);
    out << "\t" << locus.plotConditions.size() << "\n";
    writeGraph(out, locus);
    writeVariantsAndReads(out, locus);
}

vector<DumpLocus> readDump(const string& path)
{
    return readLocusDump(path, [](const vector<string>& fields, DumpLocus& locus) {
        if (fields[0] != "L")
        {
            return false;
        }
        locus.plotConditions.assign(std::stoul(fields.at(9)), kPlaceholderPlotCondition);
        return true;
    });
}

// The fragments kept for REViewer and the off-target pairs kept for the visualization with off-target reads
void printBuffers(std::ostream& out, const LocusAnalyzer& analyzer)
{
    const auto& buffer = analyzer.*get(AlignmentBufferTag());
    if (!buffer)
    {
        out << "B\t-\n";
    }
    else
    {
        out << "B\t" << buffer->getBuffer().size() << "\n";
        for (const auto& idAndFragment : buffer->getBuffer())
        {
            const auto& fragment = idAndFragment.second;
            out << "b\t" << fragment.fragmentId << "\t" << fragment.readBases << "\t"
                << encodeAlignment(fragment.readAlignment) << "\t" << fragment.readIsForwardStrand << "\t"
                << fragment.mateBases << "\t" << encodeAlignment(fragment.mateAlignment) << "\t"
                << fragment.mateIsForwardStrand << "\t" << fragment.isOfftargetIrrPair << "\n";
        }
    }
    const auto& offtargetReadPairs = analyzer.*get(OfftargetReadPairsTag());
    out << "T\t" << offtargetReadPairs.size() << "\n";
    for (const auto& [read, mate] : offtargetReadPairs)
    {
        out << "t\t" << read.fragmentId() << "\t" << (read.isFirstMate() ? 1 : 2) << "\t" << read.isReversed() << "\t"
            << read.sequence() << "\t" << mate.fragmentId() << "\t" << (mate.isFirstMate() ? 1 : 2) << "\t"
            << mate.isReversed() << "\t" << mate.sequence() << "\n";
    }
}

// ----------------------------------------------------------------------------------------------------------------
// analyze mode
// ----------------------------------------------------------------------------------------------------------------

struct Config
{
    Sex sex = Sex::kFemale;
    bool isOptimizedStreaming = false;
    string discovery = "asis";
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
        else if (item == "os0" || item == "os1")
            config.isOptimizedStreaming = item == "os1";
        else if (item == "asis" || item == "none" || item == "forced")
            config.discovery = item;
        else if (item == "crv0" || item == "crv1")
            config.compressedReadViz = item == "crv1";
        else
            throw std::runtime_error("bad config item " + item);
    }
    return config;
}

// Genotypes the locus as seeking mode does, with the discovered pairs set before the reads are given; prints the
// findings, or the error the analyzer threw
void analyzeLocus(std::ostream& out, const DumpLocus& locus, const Config& config,
    graphtools::AlignerSelector& alignerSelector)
{
    out << "L\t" << locus.id;
    try
    {
        // Under --disable-all-plots the plot conditions decide only whether the analyzer keeps an alignment buffer
        LocusSpecification spec = buildLocusSpecification(locus, {}, config.discovery, config.isOptimizedStreaming);
        spec.setPlotPolicy(PlotPolicy::kNone);
        LocusAnalyzer analyzer(spec, heuristics(), std::make_shared<BamletWriter>(), false, false, false,
            config.compressedReadViz);
        processDumpedReads(analyzer, locus, config.discovery, alignerSelector);
        const LocusFindings findings = analyzer.analyze(config.sex, boost::none, "");
        std::ostringstream lines;
        printFindings(lines, spec, findings);
        printBuffers(lines, analyzer);
        out << "\tOK\n" << lines.str();
    }
    catch (const std::exception& e)
    {
        out << "\tERR\t" << e.what() << "\n";
    }
}

int analyzeMode(const string& dumpPath, const string& configText)
{
    const Config config = parseConfig(configText);
    const auto loci = readDump(dumpPath);
    std::ios::sync_with_stdio(false);
    graphtools::AlignerSelector alignerSelector(graphtools::AlignerType::DAG_ALIGNER);
    for (const auto& locus : loci)
    {
        analyzeLocus(std::cout, locus, config, alignerSelector);
    }
    return 0;
}

// ----------------------------------------------------------------------------------------------------------------
// dump mode (dumpSeekingLoci in locus_dump.hh): the check of the dumped reads
// ----------------------------------------------------------------------------------------------------------------

// The "OK" or "ERR" line and the core findings of analyzeLocus, without the buffer lines, which the seeking-mode
// findings do not have. analyzeLocus rebuilds the specification from the dump, as the Rust side does.
string analyzeCore(const DumpLocus& locus, graphtools::AlignerSelector& alignerSelector)
{
    std::ostringstream out;
    analyzeLocus(out, locus, Config(), alignerSelector);
    const string text = out.str();
    const string body = text.substr(text.find('\t', 2) + 1);
    const auto bufferStart = body.find("\nB\t");
    return bufferStart == string::npos ? body : body.substr(0, bufferStart + 1);
}

} // namespace

int main(int argc, char** argv)
{
    spdlog::set_level(spdlog::level::off);
    try
    {
        const string mode = argc > 1 ? argv[1] : "";
        if (mode == "analyze" && argc == 4)
        {
            return analyzeMode(argv[2], argv[3]);
        }
        if (mode == "dump" && (argc == 5 || (argc == 6 && string(argv[5]) == "--discover")))
        {
            return dumpSeekingLoci(
                argv[2], argv[3], argv[4], argc == 6, [](DumpLocus&, size_t) {}, writeLocus, analyzeCore);
        }
        if (mode == "random" && argc == 4)
        {
            return dumpRandomLoci(std::stoull(argv[2]), std::stoi(argv[3]), false, writeLocus);
        }
    }
    catch (const std::exception& e)
    {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    std::fprintf(stderr,
        "usage: harness analyze <dump> <config> | dump <catalog> <reference> <reads> [--discover] | random <seed> <n>\n");
    return 2;
}
