// The catalog a parity harness reads, loaded as a seeking-mode run loads it, for the harnesses that go through a
// catalog's loci (alignment, hts and reviewer, and through seeking_collection.hh locus, reviewer_locus, motif, lps and
// discovery).
#pragma once

#include <algorithm>
#include <string>

#include <boost/optional.hpp>

#include "graphalign/GappedAligner.hh"

#include "core/Parameters.hh"
#include "core/Reference.hh"
#include "core/ReferenceContigInfo.hh"
#include "io/CatalogLoading.hh"
#include "io/LocusSpecDecoding.hh"
#include "io/SampleStats.hh"
#include "locus/LocusSpecification.hh"

// Whether the locus has a RareRepeat. The harnesses that genotype loci leave these out: the oracle counts off-target
// reads in a RareRepeat's regular genotype, and Rust only in its second one. compare_eh_outputs.py covers these loci.
inline bool hasRareRepeat(const ehunter::LocusSpecification& spec)
{
    return std::any_of(spec.variantSpecs().begin(), spec.variantSpecs().end(), [](const auto& variantSpec) {
        return variantSpec.classification().subtype == ehunter::VariantSubtype::kRareRepeat;
    });
}

// The specification of a locus for the harnesses that genotype loci, without plots. Not set if the locus doesn't decode or
// has a RareRepeat.
inline boost::optional<ehunter::LocusSpecification> decodeLocusToGenotype(
    const ehunter::LocusDescription& description, ehunter::Reference& reference,
    const ehunter::HeuristicParameters& heuristics)
{
    boost::optional<ehunter::LocusSpecification> spec;
    try
    {
        spec = ehunter::decodeLocusSpecification(description, reference, heuristics, true);
    }
    catch (const std::exception&)
    {
        return boost::none;
    }
    if (hasRareRepeat(*spec))
    {
        return boost::none;
    }
    spec->setPlotPolicy(ehunter::PlotPolicy::kNone);
    return spec;
}

// The parameters of a seeking-mode run on the inputs, with every REViewer output off except the consensus sequences
// where they are asked for
inline ehunter::ProgramParameters seekingParameters(
    const ehunter::InputPaths& inputPaths, const ehunter::HeuristicParameters& heuristics,
    ehunter::MotifCompositionMode motifCompositionMode, bool enableConsensusSequences, bool discoverOfftargetRegions)
{
    using namespace ehunter;
    return ProgramParameters(
        inputPaths, SortCatalogBy::kPosition, OutputPaths("out.vcf", "out.json", "out.bam", "out.tsv", "out"),
        SampleParameters("sample", Sex::kFemale), heuristics, AnalysisMode::kSeeking, /* locus */ "", /* region */ "",
        /* startWith */ 0, /* nLoci */ 0, /* compressOutputFiles */ false, /* plotAll */ false,
        /* disableAllPlots */ true, LogLevel::kError, /* threadCount */ 1, /* enableBamletOutput */ false,
        /* cacheMates */ false, /* enableAlleleQualityMetrics */ false, /* copyCatalogFields */ false,
        /* skipHomRef */ false, /* skipMissingGenotypes */ false, OptimizedStreamingGenotypingApproach::kAuto,
        enableConsensusSequences, /* maxDepth */ 150, /* outputGenotypeTiming */ false, /* resume */ false,
        /* abortAfterLoci */ 0, motifCompositionMode, /* enableFlankingVariants */ false,
        /* enableCompressedReadViz */ false, discoverOfftargetRegions, /* disableOfftargetDiscovery */ false);
}

struct CatalogInput
{
    const ehunter::ReferenceContigInfo contigInfo;
    const ehunter::ProgramParameters params;
    ehunter::FastaReference reference;
    const ehunter::LocusDescriptionCatalog catalog;

    CatalogInput(
        const std::string& catalogPath, const std::string& referencePath, const std::string& readsPath,
        const ehunter::HeuristicParameters& heuristics,
        ehunter::MotifCompositionMode motifCompositionMode = ehunter::MotifCompositionMode::kOff,
        bool enableConsensusSequences = false, bool discoverOfftargetRegions = false)
        : contigInfo(ehunter::extractReferenceContigInfo(readsPath))
        , params(seekingParameters(
              ehunter::InputPaths(readsPath, referencePath, catalogPath, ""), heuristics, motifCompositionMode,
              enableConsensusSequences, discoverOfftargetRegions))
        , reference(referencePath, contigInfo)
        , catalog(ehunter::loadLocusDescriptions(params, reference))
    {
    }
};
