//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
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

#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

#include <boost/optional.hpp>

#include "alignment/SoftclippingAligner.hh"
#include "core/Common.hh"
#include "core/GenomicRegion.hh"
#include "core/ReferenceContigInfo.hh"

namespace ehunter
{

namespace gq
{
struct GenotypeQualityModel;
}

enum class AnalysisMode
{
    kSeeking,
    kStreaming,
    kOptimizedStreaming
};

// Encodes an AnalysisMode the same way --analysis-mode spells it on the command line
// ("seeking" / "streaming" / "optimized-streaming"). Used for both
// logging and the "AnalysisMode" field in the output JSON's RunInfo record.
std::string analysisModeToString(AnalysisMode mode);

// --genotyping-approach: which genotyper(s) optimized-streaming mode runs on each locus.
enum class OptimizedStreamingGenotypingApproach
{
    kAuto, // the quick spanning-read heuristic where it resolves the locus, the full graph-based genotyper elsewhere
    kOnlyQuick, // the quick heuristic only; loci whose only variant is a repeat get a LowDepth no-call below the
                // minimum locus coverage, and other loci with reads that it cannot resolve get a skipped record
    kOnlyFull // the full genotyper on every locus (the former low-mem-streaming analysis mode)
};

// Encodes an OptimizedStreamingGenotypingApproach the way --genotyping-approach spells it
// ("auto" / "only-quick" / "only-full").
std::string optimizedStreamingGenotypingApproachToString(OptimizedStreamingGenotypingApproach approach);

enum class LogLevel
{
    kTrace,
    kDebug,
    kInfo,
    kWarn,
    kError
};

enum class SortCatalogBy
{
    kPosition,
    kLocusId,
    kNone
};

// --output-motif-composition: which loci get a MotifComposition record in the JSON output.
enum class MotifCompositionMode
{
    kOff,
    kAllLoci,
    kLociWithNonRefMotifs,
    kLociWithKnownMotifs // only loci whose catalog record has a non-empty KnownMotifs list
};

// Encodes a MotifCompositionMode the way --output-motif-composition spells it ("off" when the flag is not set).
std::string motifCompositionModeToString(MotifCompositionMode mode);

class InputPaths
{
public:
    InputPaths(std::string htsFile, std::string reference, std::string catalog, std::string htsIndexFile = "")
        : htsFile_(std::move(htsFile))
        , reference_(std::move(reference))
        , catalog_(std::move(catalog))
        , htsIndexFile_(std::move(htsIndexFile))
    {
    }

    const std::string& htsFile() const { return htsFile_; }
    const std::string& reference() const { return reference_; }
    const std::string& catalog() const { return catalog_; }
    const std::string& htsIndexFile() const { return htsIndexFile_; }

private:
    std::string htsFile_;
    std::string reference_;
    std::string catalog_;
    std::string htsIndexFile_;
};

class OutputPaths
{
public:
    OutputPaths(std::string vcf, std::string json, std::string bamlet, std::string timing, std::string outputPrefix = "")
        : vcf_(vcf)
        , json_(json)
        , bamlet_(bamlet)
        , timing_(timing)
        , outputPrefix_(outputPrefix)
    {
    }

    const std::string& vcf() const { return vcf_; }
    const std::string& json() const { return json_; }
    const std::string& bamlet() const { return bamlet_; }
    const std::string& timing() const { return timing_; }
    const std::string& outputPrefix() const { return outputPrefix_; }

private:
    std::string vcf_;
    std::string json_;
    std::string bamlet_;
    std::string timing_;
    std::string outputPrefix_;
};

class SampleParameters
{
public:
    SampleParameters(std::string id, Sex sex)
        : id_(std::move(id))
        , sex_(sex)
    {
    }

    const std::string& id() const { return id_; }
    const Sex& sex() const { return sex_; }

private:
    std::string id_;
    Sex sex_;
};

class HeuristicParameters
{
public:
    HeuristicParameters(
        int regionExtensionLength, double minLocusCoverage, int qualityCutoffForGoodBaseCall, bool skipUnaligned,
        const graphtools::AlignerType alignerType, int kmerLenForAlignment = 14, int paddingLength = 10,
        int seedAffixTrimLength = 14, int orientationPredictorKmerLen = 10, int orientationPredictorMinKmerCount = 3)
        : regionExtensionLength_(regionExtensionLength)
        , minLocusCoverage_(minLocusCoverage)
        , qualityCutoffForGoodBaseCall_(qualityCutoffForGoodBaseCall)
        , skipUnaligned_(skipUnaligned)
        , alignerType_(std::move(alignerType))
        , kmerLenForAlignment_(kmerLenForAlignment)
        , paddingLength_(paddingLength)
        , seedAffixTrimLength_(seedAffixTrimLength)
        , orientationPredictorKmerLen_(orientationPredictorKmerLen)
        , orientationPredictorMinKmerCount_(orientationPredictorMinKmerCount)
    {
    }

    int regionExtensionLength() const { return regionExtensionLength_; }
    double minLocusCoverage() const { return minLocusCoverage_; }
    int qualityCutoffForGoodBaseCall() const { return qualityCutoffForGoodBaseCall_; }
    bool skipUnaligned() const { return skipUnaligned_; }
    graphtools::AlignerType alignerType() const { return alignerType_; }
    int kmerLenForAlignment() const { return kmerLenForAlignment_; }
    int paddingLength() const { return paddingLength_; }
    int seedAffixTrimLength() const { return seedAffixTrimLength_; }
    int orientationPredictorKmerLen() const { return orientationPredictorKmerLen_; }
    int orientationPredictorMinKmerCount() const { return orientationPredictorMinKmerCount_; }

    bool isOptimizedStreamingMode() const { return isOptimizedStreamingMode_; }
    void setIsOptimizedStreamingMode(bool value) { isOptimizedStreamingMode_ = value; }

private:
    int regionExtensionLength_;
    double minLocusCoverage_;
    int qualityCutoffForGoodBaseCall_;
    bool skipUnaligned_;
    graphtools::AlignerType alignerType_;
    int kmerLenForAlignment_;
    int paddingLength_;
    int seedAffixTrimLength_;
    int orientationPredictorKmerLen_;
    int orientationPredictorMinKmerCount_;
    bool isOptimizedStreamingMode_ = false;
};

// Per-locus parameters (settable from variant catalog) controlling genotyping
struct GenotyperParameters
{
    GenotyperParameters(double minLocusCoverage)
        : minLocusCoverage(minLocusCoverage)
    {
    }
    // Base error rate assumed in SNV key-allele genotyping model
    double errorRate = 0.02;
    // Threshold to call SNV key-allele confidently present / absent
    double likelihoodRatioThreshold = 10000;
    // Minimal estimated locus coverage (depth) to attempt genotyping
    double minLocusCoverage;
    // Minimal number of reads spanning a variant breakpoint
    int minBreakpointSpanningReads = 5;
    // Cap the repeat tract at one read length in the per-allele read-yield mixing weight (enabled in optimized-streaming mode)
    bool isOptimizedStreamingMode = false;
};

class ProgramParameters
{
public:
    ProgramParameters(
        InputPaths inputPaths, SortCatalogBy sortCatalogBy, OutputPaths outputPaths, SampleParameters sample,
        HeuristicParameters heuristics, AnalysisMode analysisMode, const std::string locus, const std::string region,
        size_t startWith, size_t nLoci, bool compressOutputFiles, bool plotAll, bool disableAllPlots, LogLevel logLevel,
        const int initThreadCount, const bool initEnableBamletOutput, bool cacheMates,
        bool initEnableAlleleQualityMetrics = true, bool initCopyCatalogFields = false, bool initSkipHomRef = false,
        bool initSkipMissingGenotypes = false, OptimizedStreamingGenotypingApproach initOptimizedStreamingGenotypingApproach = OptimizedStreamingGenotypingApproach::kAuto,
        bool initEnableConsensusSequences = true, int initMaxDepth = 150, bool initOutputGenotypeTiming = false,
        bool initResume = false, size_t initAbortAfterLoci = 0,
        MotifCompositionMode initMotifCompositionMode = MotifCompositionMode::kOff,
        bool initEnableFlankingVariants = false,
        bool initEnableCompressedReadViz = true, bool initDiscoverOfftargetRegions = false,
        bool initDisableOfftargetDiscovery = false)
        : threadCount(initThreadCount)
        , enableBamletOutput(initEnableBamletOutput)
        , enableAlleleQualityMetrics_(initEnableAlleleQualityMetrics)
        , enableConsensusSequences_(initEnableConsensusSequences)
        , copyCatalogFields_(initCopyCatalogFields)
        , skipHomRef_(initSkipHomRef)
        , skipMissingGenotypes_(initSkipMissingGenotypes)
        , genotypingApproach_(initOptimizedStreamingGenotypingApproach)
        , maxDepth_(initMaxDepth)
        , outputGenotypeTiming_(initOutputGenotypeTiming)
        , resume_(initResume)
        , abortAfterLoci_(initAbortAfterLoci)
        , motifCompositionMode_(initMotifCompositionMode)
        , enableFlankingVariants_(initEnableFlankingVariants)
        , enableCompressedReadViz_(initEnableCompressedReadViz)
        , discoverOfftargetRegions_(initDiscoverOfftargetRegions)
        , disableOfftargetDiscovery_(initDisableOfftargetDiscovery)
        , inputPaths_(std::move(inputPaths))
        , sortCatalogBy_(sortCatalogBy)
        , outputPaths_(std::move(outputPaths))
        , sample_(std::move(sample))
        , heuristics_(std::move(heuristics))
        , analysisMode_(analysisMode)
        , locus_(locus)
        , region_(region)
        , startWith_(startWith)
        , nLoci_(nLoci)
        , compressOutputFiles_(compressOutputFiles)
        , plotAll_(plotAll)
        , disableAllPlots_(disableAllPlots)
        , logLevel_(logLevel)
        , cacheMates_(cacheMates)
    {
    }

    const InputPaths& inputPaths() const { return inputPaths_; }
    SortCatalogBy sortCatalogBy() const { return sortCatalogBy_; }
    const OutputPaths& outputPaths() const { return outputPaths_; }
    const SampleParameters& sample() const { return sample_; }
    const HeuristicParameters& heuristics() const { return heuristics_; }
    AnalysisMode analysisMode() const { return analysisMode_; }
    std::string locus() const { return locus_; }
    std::string region() const { return region_; }
    size_t startWith() const { return startWith_; }
    size_t nLoci() const { return nLoci_; }
    bool compressOutputFiles() const { return compressOutputFiles_; }
    bool plotAll() const { return plotAll_; }
    bool disableAllPlots() const { return disableAllPlots_; }
    LogLevel logLevel() const { return logLevel_; }
    bool cacheMates() const { return cacheMates_; }
    bool copyCatalogFields() const { return copyCatalogFields_; }
    bool enableAlleleQualityMetrics() const { return enableAlleleQualityMetrics_; }
    bool enableConsensusSequences() const { return enableConsensusSequences_; }
    bool skipHomRef() const { return skipHomRef_; }
    bool skipMissingGenotypes() const { return skipMissingGenotypes_; }
    // --genotyping-approach: which genotyper(s) optimized-streaming mode runs on each locus. Ignored by the
    // other analysis modes, which always run the full genotyper.
    OptimizedStreamingGenotypingApproach genotypingApproach() const { return genotypingApproach_; }
    // Target max average base-level depth over the locus window in optimized-streaming mode. Each locus's
    // reservoir cap is derived from this depth and the window width (reference repeat regions + flanks), so the
    // per-locus read cap scales with locus size; 0 = unlimited. See LocusCache in HtsLowMemStreamingHelpers.hh.
    int maxDepth() const { return maxDepth_; }
    // When true (--output-genotype-timing), record each locus's thread-CPU genotyping time (milliseconds) in
    // the JSON as GenotypingTimeMillis, on both the full-genotyper and optimized-streaming fast paths.
    // Off by default since timing makes output non-deterministic.
    bool outputGenotypeTiming() const { return outputGenotypeTiming_; }
    // When true (--resume), the per-contig temp files are kept up to date together with a list of finished
    // loci as they are genotyped, and a later run with --resume picks up where the interrupted one left
    // off. See io/ResumeCheckpoint.hh.
    bool resume() const { return resume_; }
    // Test-only hook (--internal-abort-after-loci): abort the process, without unwinding, once this many
    // loci have been checkpointed. 0 disables it. Used to produce a deterministically interrupted run.
    size_t abortAfterLoci() const { return abortAfterLoci_; }
    // --output-motif-composition: write motif and motif-pair counts for eligible repeat loci to the JSON output.
    MotifCompositionMode motifCompositionMode() const { return motifCompositionMode_; }
    // --output-flanking-variants: write the small variants in each locus's flanks, with REF and ALT read-pair counts
    // for each repeat allele, to the JSON output (see reviewer/FlankingVariantsByAllele.hh).
    bool enableFlankingVariants() const { return enableFlankingVariants_; }
    // --disable-compressed-readviz-output: omit the compact CompressedReadViz read-pileup string from JSON output.
    bool enableCompressedReadViz() const { return enableCompressedReadViz_; }
    // --discover-offtarget-regions: turn on discovery at every catalog locus whose only variant is a Repeat and that
    // has no OfftargetRegions (a locus with several variants gets it only from a DiscoverOfftargetRegions list).
    // --disable-offtarget-discovery: turn it off at every locus, overriding the catalog. They are mutually exclusive,
    // and are applied when the catalog is loaded (see io/CatalogLoading.hh).
    bool discoverOfftargetRegions() const { return discoverOfftargetRegions_; }
    bool disableOfftargetDiscovery() const { return disableOfftargetDiscovery_; }

    // The genotype-quality model used to annotate output (embedded by default, or loaded
    // from --genotype-quality-model). Null when no model is available, in which case no
    // quality fields are emitted.
    const std::shared_ptr<const gq::GenotypeQualityModel>& genotypeQualityModel() const
    {
        return genotypeQualityModel_;
    }
    void setGenotypeQualityModel(std::shared_ptr<const gq::GenotypeQualityModel> model)
    {
        genotypeQualityModel_ = std::move(model);
    }

    int threadCount;
    bool enableBamletOutput;

private:
    bool enableAlleleQualityMetrics_;
    bool enableConsensusSequences_;
    bool copyCatalogFields_;
    bool skipHomRef_;
    bool skipMissingGenotypes_;
    OptimizedStreamingGenotypingApproach genotypingApproach_;
    int maxDepth_;
    bool outputGenotypeTiming_;
    bool resume_;
    size_t abortAfterLoci_;
    MotifCompositionMode motifCompositionMode_;
    bool enableFlankingVariants_;
    bool enableCompressedReadViz_;
    bool discoverOfftargetRegions_;
    bool disableOfftargetDiscovery_;
    InputPaths inputPaths_;
    SortCatalogBy sortCatalogBy_;
    OutputPaths outputPaths_;
    SampleParameters sample_;
    HeuristicParameters heuristics_;
    AnalysisMode analysisMode_;
    std::string locus_;
    std::string region_;
    size_t startWith_;
    size_t nLoci_;
    bool compressOutputFiles_;
    bool plotAll_;
    bool disableAllPlots_;
    LogLevel logLevel_;
    bool cacheMates_;
    std::shared_ptr<const gq::GenotypeQualityModel> genotypeQualityModel_;
};

}
