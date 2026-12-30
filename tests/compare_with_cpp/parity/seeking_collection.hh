// The seeking-mode read collection of the parity harnesses that need the reads seeking mode gives each locus (locus,
// reviewer_locus, motif, lps and discovery), with the inputs and the parameters it runs with. The collection
// (collectCandidateReads, with its mate recovery, and findRegionTypeGivenToAnalyzer) is in the anonymous namespace of
// the oracle's HtsSeekingSampleAnalysis.cpp, so a harness compiles that file itself by including this header.
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "io/BamletWriter.hh"
#include "sample/HtsLowMemStreamingSampleAnalysis.hh"

#include "sample/HtsSeekingSampleAnalysis.cpp"

#include "catalog_input.hh"

// The heuristics locus, reviewer_locus, motif and lps genotype with
inline const ehunter::HeuristicParameters& heuristics()
{
    static const ehunter::HeuristicParameters params(1000, 10, 20, true, graphtools::AlignerType::DAG_ALIGNER);
    return params;
}

// The analyzer of one locus, with only the consensus sequences of the REViewer outputs on, if any, in the vector that
// the seeking-mode functions take
inline std::vector<std::unique_ptr<ehunter::locus::LocusAnalyzer>> makeSeekingAnalyzers(
    const ehunter::LocusSpecification& spec, const ehunter::HeuristicParameters& heuristicParams,
    bool enableConsensusSequences = false)
{
    std::vector<std::unique_ptr<ehunter::locus::LocusAnalyzer>> analyzers;
    analyzers.push_back(std::make_unique<ehunter::locus::LocusAnalyzer>(
        spec, heuristicParams, std::make_shared<ehunter::BamletWriter>(), false, enableConsensusSequences, false,
        false));
    return analyzers;
}

// A catalog with everything that seeking mode opens to genotype its loci, and what it does with one locus
struct SeekingInput : CatalogInput
{
    const int typicalReadLength;
    ehunter::htshelpers::HtsFileSeeker htsFileSeeker;
    ehunter::htshelpers::MateExtractor mateExtractor;
    graphtools::AlignerSelector alignerSelector;

    SeekingInput(
        const std::string& catalogPath, const std::string& referencePath, const std::string& readsPath,
        const ehunter::HeuristicParameters& heuristicParams, ehunter::MotifCompositionMode motifCompositionMode,
        bool enableConsensusSequences, bool discoverOfftargetRegions)
        : CatalogInput(
              catalogPath, referencePath, readsPath, heuristicParams, motifCompositionMode, enableConsensusSequences,
              discoverOfftargetRegions)
        , typicalReadLength(ehunter::probeTypicalReadLength(params.inputPaths()))
        , htsFileSeeker(readsPath, "", referencePath)
        , mateExtractor(readsPath, "", referencePath, false)
        , alignerSelector(heuristicParams.alignerType())
    {
    }

    // The findings of the locus of makeSeekingAnalyzers' analyzer
    ehunter::LocusFindings genotype(std::vector<std::unique_ptr<ehunter::locus::LocusAnalyzer>> analyzers)
    {
        return ehunter::genotypeLocusWithSeekingModeReads(
            params, analyzers, htsFileSeeker, mateExtractor, alignerSelector, reference, typicalReadLength);
    }

    // The candidate reads of the locus's target and off-target regions, with their mates
    ehunter::FullReadPairs collectReads(
        const std::vector<std::unique_ptr<ehunter::locus::LocusAnalyzer>>& analyzers,
        const ehunter::AnalyzerFinder& analyzerFinder)
    {
        const ehunter::LocusSpecification& spec = analyzers.front()->locusSpec();
        return ehunter::collectCandidateReads(
            spec.targetReadExtractionRegions(), spec.offtargetReadExtractionRegions(), htsFileSeeker, mateExtractor,
            analyzers, analyzerFinder);
    }

    // The in-repeat read pairs that off-target region discovery finds from the locus's candidate reads
    std::vector<std::pair<ehunter::Read, ehunter::Read>>
    discoverReadPairs(const ehunter::locus::LocusAnalyzer& analyzer, const ehunter::FullReadPairs& readPairs)
    {
        std::vector<const ehunter::FullReadPair*> locusReadPairs;
        for (const auto& fragmentIdAndReadPair : readPairs)
        {
            locusReadPairs.push_back(&fragmentIdAndReadPair.second);
        }
        return ehunter::findReadPairsInDiscoveredOfftargetRegions(
            analyzer, locusReadPairs, params.heuristics().regionExtensionLength(), typicalReadLength, contigInfo,
            htsFileSeeker, mateExtractor);
    }
};
