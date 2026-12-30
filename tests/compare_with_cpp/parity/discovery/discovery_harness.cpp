// Off-target region discovery as seeking mode runs it, from the oracle library, for the differential check
// (parity/discovery/run_discovery_parity.sh; the Rust side is crates/ehunter/examples/discovery_parity.rs).
//
//   discovery_harness <catalog.json> <reference.fa> <reads.bam|cram> [--discover]
//
// For every locus of the catalog whose analyzer has off-target region discovery (every eligible locus with --discover,
// as --discover-offtarget-regions gives it), collects the locus's candidate read pairs as seeking mode does and runs
// findReadPairsInDiscoveredOfftargetRegions on them. Prints, per locus:
//   L <LocusId> <number of candidate read pairs>
//   G <log line>                     each discovery log line (the summary, and the decision about each discovered region,
//                                    with its seed count and read and pair counts), in order
//   P <fragment id> <read> <mate>    each in-repeat read pair counted, in order
//   N <number of pairs>
// The harness includes the oracle's HtsSeekingSampleAnalysis.cpp, through seeking_collection.hh, so it runs the
// oracle's own (patched) collection and discovery code, including the functions of its anonymous namespace.

#include <iostream>
#include <iterator>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "spdlog/sinks/ostream_sink.h"
#include "spdlog/spdlog.h"

#include "core/Parameters.hh"
#include "io/LocusSpecDecoding.hh"

#include "seeking_collection.hh"

using namespace ehunter;

int main(int argc, char** argv)
{
    if (argc != 4 && argc != 5)
    {
        std::cerr << "usage: discovery_harness <catalog.json> <reference.fa> <reads> [--discover]\n";
        return 2;
    }
    const std::string catalogPath = argv[1];
    const std::string referencePath = argv[2];
    const std::string readsPath = argv[3];
    const bool discover = argc == 5 && std::string(argv[4]) == "--discover";

    // Every log message, as its text alone, into `captured`
    std::ostringstream captured;
    auto sink = std::make_shared<spdlog::sinks::ostream_sink_mt>(captured);
    auto logger = std::make_shared<spdlog::logger>("harness", sink);
    logger->set_pattern("%v");
    logger->set_level(spdlog::level::debug);
    spdlog::set_default_logger(logger);

    const HeuristicParameters heuristicParams(1000, 10, 20, false, graphtools::AlignerType::DAG_ALIGNER);
    SeekingInput input(
        catalogPath, referencePath, readsPath, heuristicParams, MotifCompositionMode::kOff, false, discover);

    for (const LocusDescription& locusDescription : input.catalog)
    {
        std::unique_ptr<LocusSpecification> spec;
        try
        {
            spec = std::make_unique<LocusSpecification>(
                decodeLocusSpecification(locusDescription, input.reference, heuristicParams, true));
        }
        catch (const std::exception&)
        {
            continue;
        }
        spec->setPlotPolicy(PlotPolicy::kNone);
        auto locusAnalyzers = makeSeekingAnalyzers(*spec, heuristicParams);
        const LocusAnalyzer& analyzer = *locusAnalyzers.front();
        if (!analyzer.offtargetDiscoveryIrrPairFinder())
        {
            continue;
        }
        const AnalyzerFinder analyzerFinder(locusAnalyzers);
        const FullReadPairs readPairs = input.collectReads(locusAnalyzers, analyzerFinder);

        std::cout << "L\t" << spec->locusId() << "\t" << std::distance(readPairs.begin(), readPairs.end()) << "\n";
        captured.str("");
        const vector<std::pair<Read, Read>> pairs = input.discoverReadPairs(analyzer, readPairs);
        logger->flush();
        std::istringstream lines(captured.str());
        for (std::string line; std::getline(lines, line);)
        {
            if (line.find("off-target region discovery found") != std::string::npos
                || line.find(": discovered region ") != std::string::npos)
            {
                std::cout << "G\t" << line << "\n";
            }
        }
        for (const auto& pair : pairs)
        {
            std::cout << "P\t" << pair.first.fragmentId() << "\t" << pair.first.sequence() << "\t"
                      << pair.second.sequence() << "\n";
        }
        std::cout << "N\t" << pairs.size() << "\n";
    }
    return 0;
}
