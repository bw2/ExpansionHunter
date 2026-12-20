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

#include "io/ParameterLoading.hh"

#include <iostream>
#include <vector>

#include <boost/filesystem.hpp>
#include <boost/optional.hpp>
#include <boost/program_options.hpp>

#include "app/Version.hh"
#include "genotype_quality/GenotypeQualityModel.hh"
#include "graphcore/GraphReferenceMapping.hh"
#include "io/SampleStats.hh"

namespace po = boost::program_options;
namespace fs = boost::filesystem;

using boost::optional;
using std::string;
using std::to_string;
using std::vector;

namespace ehunter
{

struct UserParameters
{
    // Input file paths
    string htsFilePath;
    string htsIndexPath;
    string referencePath;
    string catalogPath;
    string sortCatalogBy;

    // Output prefix
    string outputPrefix;

    // Sample parameters
    string sampleId;
    string sampleSexEncoding;

    // Heuristic parameters
    string alignerType;
    int regionExtensionLength;
    double minLocusCoverage = 10.0;
    int qualityCutoffForGoodBaseCall = 20;
    bool skipUnaligned = false;

    string analysisMode;
    string locus;
    string region;
    size_t startWith;
    size_t nLoci;
    bool compressOutputFiles = false;
    bool plotAll = false;
    bool disableAllPlots = false;
    bool discoverOfftargetRegions = false;
    bool disableOfftargetDiscovery = false;
    string logLevel = "info";
    int threadCount = 1;
    bool enableBamletOutput = false;
    bool cacheMates = false;
    bool disableQualityMetrics = false;
    bool disableConsensusSequences = false;
    bool disableCompressedReadViz = false;
    bool copyCatalogFields = false;
    bool skipHomRef = false;
    bool skipMissingGenotypes = false;
    string genotypingApproach;
    int maxDepth = 150;
    bool outputGenotypeTiming = false;
    std::string genotypeQualityModelPath;
    bool resume = false;
    size_t abortAfterLoci = 0;
    string motifCompositionMode;
    bool outputFlankingVariants = false;
};

boost::optional<UserParameters> tryParsingUserParameters(int argc, char** argv)
{
    UserParameters params;

    // clang-format off
    po::options_description basicOptions("Basic options");
    basicOptions.add_options()
        ("help,h", "Print help message")
        ("version,v", "Print version number")
        ("reads", po::value<string>(&params.htsFilePath)->required(), "aligned reads BAM/CRAM file/URL")
        ("reads-index", po::value<string>(&params.htsIndexPath), "BAM/CRAM index file/URL (default: auto-detected from --reads path)")
        ("reference", po::value<string>(&params.referencePath)->required(), "reference genome FASTA file")
        ("catalog", po::value<string>(&params.catalogPath), "JSON file with variants to genotype")
        ("sort-catalog-by,b", po::value<string>(&params.sortCatalogBy)->default_value("position"), "sort the catalog by 'position' (to sort loci by their genomic coordinates), 'id' (to sort by LocusId), or 'none' (meaning don't sort). The sorting will happen before applying --start-with or --n-loci filters if specified.")
        ("output-prefix", po::value<string>(&params.outputPrefix)->required(), "prefix for the output files")
        ("sample-id", po::value<string>(&params.sampleId), "sample id to use in the output VCF and JSON (default: the --reads filename prefix)")
        ("sex", po::value<string>(&params.sampleSexEncoding)->default_value("female"), "sample sex; must be either 'male' or 'female'")
        ("locus,l", po::value<string>(&params.locus), "filter the input catalog by LocusId (or a list of comma-separated LocusIds)")
        ("region,L", po::value<string>(&params.region), "filter the input catalog to this genomic region (e.g. chr1:1000-2000)")
        ("start-with,s", po::value<size_t>(&params.startWith)->default_value(0), "after sorting the catalog, skip this many loci")
        ("n-loci,n", po::value<size_t>(&params.nLoci)->default_value(0), "after sorting the catalog, process only this many loci after applying --start-with")
        ("compress-output-files,z", po::bool_switch(&params.compressOutputFiles), "compress the vcf and json output files, adding .gz to their filenames")
        ("plot-all", po::bool_switch(&params.plotAll), "Generate REViewer images for all loci")
        ("disable-all-plots", po::bool_switch(&params.disableAllPlots), "Disable read visualization output (overrides any PlotReadVisualization conditions specified in the catalog)")
        ("discover-offtarget-regions", po::bool_switch(&params.discoverOfftargetRegions), "Find off-target regions for each sample and output GenotypeWithOfftargetReads at loci whose only variant is a Repeat and that have no OfftargetRegions, as if their catalog record had \"DiscoverOfftargetRegions\": true. A locus with several variants gets discovery only from a DiscoverOfftargetRegions list in its catalog record. Not supported in streaming mode. In optimized-streaming mode, discovery runs only at loci genotyped by the full genotyper (see --genotyping-approach) whose reads were not reservoir-sampled (see --max-depth)")
        ("disable-offtarget-discovery", po::bool_switch(&params.disableOfftargetDiscovery), "Turn off off-target region discovery at every locus (overrides any \"DiscoverOfftargetRegions\": true in the catalog)")
        ("copy-catalog-fields", po::bool_switch(&params.copyCatalogFields), "Copy any extra fields from the input catalog (e.g., Gene, Diseases) to the output JSON")
        ("skip-hom-ref", po::bool_switch(&params.skipHomRef), "Exclude loci with homozygous reference genotypes from the VCF and JSON outputs")
        ("skip-missing-genotypes", po::bool_switch(&params.skipMissingGenotypes), "Exclude loci with missing genotypes (eg. due to low coverage) from the VCF and JSON outputs")
        ("output-motif-composition", po::value<string>(&params.motifCompositionMode), "Add a MotifComposition record (counts of each motif and of each pair of adjacent motifs in the repeat sequence of the reads, per locus and, where the alleles differ enough in length, per allele) to the JSON output for repeat loci whose motif is 2 bp or longer and at most a third of the read length. 'all-loci' adds it to every such locus; 'loci-with-non-ref-motifs' adds it only where the reads contain a motif that the reference repeat sequence does not (a catalog motif made only of A, C, G and T always counts as present); 'loci-with-known-motifs' adds it only to loci whose catalog record has a non-empty KnownMotifs list. Only works in seeking and optimized-streaming modes, and only for loci with a single repeat.")
        ("output-flanking-variants", po::bool_switch(&params.outputFlankingVariants), "Add a FlankingVariants section to the JSON output, containing the SNVs and indels in the flanks of each locus, along with the number of read pairs that support each variant allele. Read pairs are assigned to alleles by their alignment to each allele's sequence, so the variants are phased with the repeat alleles. Only for loci with a single repeat that the full genotyper genotypes; in optimized-streaming mode, add --genotyping-approach only-full to genotype every locus that way.")
    ;
    // clang-format on

    // clang-format off
    po::options_description advancedOptions("Advanced options");
    advancedOptions.add_options()
        ("region-extension-length", po::value<int>(&params.regionExtensionLength)->default_value(1000), "How far from on/off-target regions to search for informative reads")
        ("min-locus-coverage", po::value<double>(&params.minLocusCoverage)->default_value(10.0), "Minimum read coverage depth for diploid loci (set to half for loci on haploid chromosomes)")
        ("aligner", po::value<string>(&params.alignerType)->default_value("dag-aligner"), "Graph aligner to use (dag-aligner or path-aligner)")
        ("analysis-mode", po::value<string>(&params.analysisMode)->default_value("seeking"), "Analysis workflow to use ('seeking', 'streaming', or 'optimized-streaming')")
        ("cache-mates", po::bool_switch(&params.cacheMates), "In seeking mode, cache reads across loci to speed up execution. Also applies to RareRepeat loci that list OfftargetRegions in optimized-streaming mode, since they are genotyped as in seeking mode, and to off-target region discovery")
        ("threads", po::value(&params.threadCount)->default_value(1), "Number of threads to use")
        ("log-level", po::value<string>(&params.logLevel)->default_value("info"), "'trace', 'debug', 'info', 'warn', or 'error'")
        ("dont-output-quality-metrics", po::bool_switch(&params.disableQualityMetrics), "Disable per-allele quality metrics in JSON output")
        ("dont-output-consensus-sequences", po::bool_switch(&params.disableConsensusSequences), "Disable consensus allele sequences (ConsensusSequences and ConsensusSequencesReadSupport) in JSON output")
        ("disable-compressed-readviz-output", po::bool_switch(&params.disableCompressedReadViz), "Disable compact read visualization strings (CompressedReadViz) in JSON output")
        ("enable-bamlet-output", po::bool_switch(&params.enableBamletOutput), "Enable bamlet output (BAM file of realigned reads)")
        ("genotyping-approach", po::value<string>(&params.genotypingApproach)->default_value("auto"), "In optimized-streaming mode, this selects which genotyper(s) run on each locus. 'auto': evaluates the read data at a locus and automatically decides whether to use the fast spanning-read heuristics to genotype the locus, or, if there's evidence of a larger expansion, whether to fall back on the original computationally-heavy ExpansionHunter genotyper which realigns reads to a graph. 'only-quick': tries to use fast heuristics for all loci, skipping those that cannot be genotyped using spanning reads. Mainly for benchmarking and debugging. 'only-full': disables the fast heuristic genotyper and uses the original ExpansionHunter genotyper on all loci (this mode was previously available as a separate --analysis-mode called 'low-mem-streaming'). RareRepeat loci that list OfftargetRegions are always genotyped using the same steps as in seeking mode.")
        ("max-depth", po::value<int>(&params.maxDepth)->default_value(150), "In optimized-streaming mode, cap the average base-level depth processed per locus (reads * read length / locus-window width) using reservoir sampling, to bound memory and runtime at pathological high-coverage loci (e.g. centromeric/satellite repeats). Not applied to RareRepeat loci that list OfftargetRegions, which are genotyped as in seeking mode. 0 disables the cap")
        ("output-genotype-timing", po::bool_switch(&params.outputGenotypeTiming), "Record each locus's thread-CPU genotyping time, in milliseconds, in the output JSON as GenotypingTimeMillis. Applies only to optimized-streaming mode.")
        ("genotype-quality-model", po::value<string>(&params.genotypeQualityModelPath), "Path to a genotype-quality model (.json or .json.gz) used to add per-allele PredictedLengthCorrectionFactor / pOk / pTooShort / pTooLong fields. Overrides the model compiled into the binary.")
        ("resume", po::bool_switch(&params.resume), "Make an interrupted run restartable: keep the per-contig temp output files (<output-prefix>.contig<N>.{json,vcf}) and a list of finished loci (<output-prefix>.processed_loci.txt) up to date as the run proceeds, and, if they are already present from an interrupted run, skip the loci the list names and continue from there. These files are deleted once the final output files have been written. Only works in optimized-streaming mode.")
    ;
    // clang-format on

    // Internal options are added for development and debug activities, these are suppressed from the commandline
    // because they may be removed or changed without deprecation.

    // clang-format off
    po::options_description internalOptions("Internal options (not stable in future releases)");
    internalOptions.add_options()
    ("variant-catalog", po::value<string>(), "Alias for --catalog (deprecated)")
    ("internal-abort-after-loci", po::value<size_t>(&params.abortAfterLoci)->default_value(0), "Test hook: abort the process (without unwinding) once this many loci have been checkpointed, to produce a deterministically interrupted --resume run")
    ;
    // clang-format on

    po::options_description visibleOptions;
    visibleOptions.add(basicOptions).add(advancedOptions);

    po::options_description cmdlineOptions(visibleOptions);
    cmdlineOptions.add(internalOptions);

    po::variables_map argumentMap;
    po::store(po::command_line_parser(argc, argv).options(cmdlineOptions).run(), argumentMap);

    if ((argc == 1) or argumentMap.count("help"))
    {
        std::cerr << visibleOptions << std::endl;
        return {};
    }

    if (argumentMap.count("version"))
    {
        std::cerr << "Starting " << kProgramVersion << std::endl;
        return {};
    }

    // Handle --catalog and --variant-catalog (the latter is a hidden alias)
    bool hasCatalog = argumentMap.count("catalog") && !argumentMap["catalog"].defaulted();
    bool hasVariantCatalog = argumentMap.count("variant-catalog");

    if (hasCatalog && hasVariantCatalog)
    {
        throw std::invalid_argument("Cannot specify both --catalog and --variant-catalog");
    }

    if (hasVariantCatalog)
    {
        params.catalogPath = argumentMap["variant-catalog"].as<string>();
    }
    else if (hasCatalog)
    {
        params.catalogPath = argumentMap["catalog"].as<string>();
    }
    else
    {
        throw std::invalid_argument("--catalog is required");
    }

    po::notify(argumentMap);

    return params;
}

static void assertWritablePath(const string& pathEncoding)
{
    const fs::path path(pathEncoding);
    const fs::path pathToDirectory = path.parent_path();

    const bool thereIsNoDirectory = pathToDirectory.empty();
    const bool pathLeadsToExistingDirectory = fs::is_directory(pathToDirectory);
    const bool filenameIsValid = fs::portable_posix_name(path.filename().string());

    if (!filenameIsValid || (!thereIsNoDirectory && !pathLeadsToExistingDirectory))
    {
        throw std::invalid_argument(pathEncoding + " is not a valid output path");
    }
}

static void assertPathToExistingFile(const string& pathEncoding)
{
    const fs::path path(pathEncoding);
    const bool isPathToExistingFile = fs::exists(path) && fs::is_regular_file(path);

    if (!isPathToExistingFile)
    {
        throw std::invalid_argument(pathEncoding + " is not a path to an existing file");
    }
}

static void assertIndexExists(const string& htsFilePath)
{
    const vector<string> kPossibleIndexExtensions = { ".bai", ".csi", ".crai" };

    // Layout 1: index path is the data path with an index extension appended
    // (e.g. sample.bam.bai, sample.cram.crai).
    for (const string& indexExtension : kPossibleIndexExtensions)
    {
        if (fs::exists(htsFilePath + indexExtension))
        {
            return;
        }
    }

    // Layout 2: index path replaces the .bam/.cram extension (e.g. sample.bai, sample.crai). htslib's
    // auto-detection (openHtsIndex) accepts this sibling layout, so this precheck must accept it too.
    const vector<string> kDataExtensions = { ".bam", ".cram" };
    for (const string& dataExtension : kDataExtensions)
    {
        if (htsFilePath.size() >= dataExtension.size()
            && htsFilePath.compare(htsFilePath.size() - dataExtension.size(), dataExtension.size(), dataExtension) == 0)
        {
            const string stem = htsFilePath.substr(0, htsFilePath.size() - dataExtension.size());
            for (const string& indexExtension : kPossibleIndexExtensions)
            {
                if (fs::exists(stem + indexExtension))
                {
                    return;
                }
            }
        }
    }

    throw std::invalid_argument("Could not find index of " + htsFilePath);
}

void assertValidity(const UserParameters& userParameters)
{
    // Validate plot options are mutually exclusive (check early to catch before file validation)
    if (userParameters.plotAll && userParameters.disableAllPlots)
    {
        throw std::invalid_argument("--plot-all and --disable-all-plots are mutually exclusive");
    }
    if (userParameters.discoverOfftargetRegions && userParameters.disableOfftargetDiscovery)
    {
        throw std::invalid_argument("--discover-offtarget-regions and --disable-offtarget-discovery are mutually exclusive");
    }

    // Validate analysis Mode:
    if (userParameters.analysisMode == "low-mem-streaming")
    {
        throw std::invalid_argument(
            "low-mem-streaming is no longer a separate analysis mode: use '--analysis-mode optimized-streaming "
            "--genotyping-approach only-full' instead");
    }
    if ((userParameters.analysisMode != "seeking")
        and (userParameters.analysisMode != "optimized-streaming")
        and (userParameters.analysisMode != "streaming"))
    {
        throw std::invalid_argument(userParameters.analysisMode + " is not a valid analysis mode");
    }

    if (userParameters.genotypingApproach != "auto" && userParameters.genotypingApproach != "only-quick"
        && userParameters.genotypingApproach != "only-full")
    {
        throw std::invalid_argument(
            "--genotyping-approach must be set to auto, only-quick or only-full, not '"
            + userParameters.genotypingApproach + "'");
    }
    // The other analysis modes have no quick heuristic path: they always run the full genotyper.
    if (userParameters.genotypingApproach != "auto" && userParameters.analysisMode != "optimized-streaming")
    {
        throw std::invalid_argument(
            "--genotyping-approach only applies to optimized-streaming mode, not to " + userParameters.analysisMode
            + " mode");
    }

    // seeking and streaming modes keep every result in memory and write the output only once all loci
    // have been genotyped, so an interrupted run leaves nothing to resume from.
    if (userParameters.resume && userParameters.analysisMode != "optimized-streaming")
    {
        throw std::invalid_argument(
            "--resume only works in optimized-streaming mode, not in "
            + userParameters.analysisMode + " mode, which writes its output only once all loci have been genotyped");
    }

    // The bamlet is opened for writing from scratch on every run and holds no record of which loci it
    // already covers, so a resumed run would silently replace it with one holding only the loci that run
    // genotyped. Rejecting the combination is better than handing back a bamlet that looks complete.
    if (userParameters.resume && userParameters.enableBamletOutput)
    {
        throw std::invalid_argument(
            "--resume and --enable-bamlet-output cannot be used together: the bamlet is rewritten from "
            "scratch on each run, so a resumed run would produce one covering only the loci it genotyped");
    }

    if (!userParameters.motifCompositionMode.empty())
    {
        if (userParameters.motifCompositionMode != "all-loci"
            && userParameters.motifCompositionMode != "loci-with-non-ref-motifs"
            && userParameters.motifCompositionMode != "loci-with-known-motifs")
        {
            throw std::invalid_argument(
                "--output-motif-composition must be set to all-loci, loci-with-non-ref-motifs or "
                "loci-with-known-motifs, not '"
                + userParameters.motifCompositionMode + "'");
        }
        // Motif composition is counted from each read's original alignment (its CIGAR string). Streaming mode does
        // not keep it.
        if (userParameters.analysisMode != "optimized-streaming" && userParameters.analysisMode != "seeking")
        {
            throw std::invalid_argument(
                "--output-motif-composition only works in seeking and optimized-streaming modes, not in "
                + userParameters.analysisMode + " mode");
        }
    }

    // Validate input file paths
    if (not isURL(userParameters.htsFilePath))
    {
        assertPathToExistingFile(userParameters.htsFilePath);
        if (userParameters.analysisMode != "streaming" && userParameters.htsIndexPath.empty())
        {
            assertIndexExists(userParameters.htsFilePath);
        }
    }

    if (!userParameters.htsIndexPath.empty() && !isURL(userParameters.htsIndexPath))
    {
        assertPathToExistingFile(userParameters.htsIndexPath);
    }

    if (userParameters.analysisMode == "optimized-streaming" and userParameters.sortCatalogBy != "position")
    {
        throw std::invalid_argument("--sort-catalog-by position must be specified when --analysis-mode is set to '" + userParameters.analysisMode + "'");
    }

    if (not isURL(userParameters.referencePath))
    {
        assertPathToExistingFile(userParameters.referencePath);
    }
    assertPathToExistingFile(userParameters.catalogPath);

    // Validate output prefix
    assertWritablePath(userParameters.outputPrefix);

    // Validate sample parameters
    const size_t kMaxSampleIdLength = 10000;
    if (userParameters.sampleId.size() > kMaxSampleIdLength)
    {
        throw std::invalid_argument(
            "--sample-id is " + std::to_string(userParameters.sampleId.size()) + " characters long, more than the "
            + std::to_string(kMaxSampleIdLength) + " allowed");
    }
    if (userParameters.sampleId.find_first_of(" \t\r\n") != string::npos)
    {
        throw std::invalid_argument("--sample-id '" + userParameters.sampleId + "' must not contain whitespace");
    }

    if (userParameters.sampleSexEncoding != "female" && userParameters.sampleSexEncoding != "male")
    {
        throw std::invalid_argument(userParameters.sampleSexEncoding + " is not a valid sex encoding");
    }

    // Heuristic parameters
    if (userParameters.alignerType != "dag-aligner" && userParameters.alignerType != "path-aligner")
    {
        throw std::invalid_argument(userParameters.alignerType + " is not a valid aligner type");
    }

    if (!userParameters.region.empty()) {
        // If region contains a colon, it must be a full region string (chr:start-end)
        // Otherwise, it's just a chromosome name (chr22 or 22)
        if (userParameters.region.find(':') != std::string::npos) {
            try {
                graphtools::ReferenceInterval::parseRegion(userParameters.region);
            } catch (const std::exception& e) {
                throw std::invalid_argument(userParameters.region + " is not a valid genomic region");
            }
        }
        // If no colon, assume it's a chromosome name - will be validated during catalog loading
    }

    const int kMinExtensionLength = 500;
    const int kMaxExtensionLength = 1500;
    if (userParameters.regionExtensionLength < kMinExtensionLength
        || userParameters.regionExtensionLength > kMaxExtensionLength)
    {
        const string message = "Extension length of size " + to_string(userParameters.regionExtensionLength)
            + " is not supported; the range of allowed extensions is between " + to_string(kMinExtensionLength)
            + " and " + to_string(kMaxExtensionLength);
        throw std::invalid_argument(message);
    }

    const int kMinQualityCutoffForGoodBaseCall = 5;
    const int kMaxQualityCutoffForGoodBaseCall = 40;
    if (userParameters.qualityCutoffForGoodBaseCall < kMinQualityCutoffForGoodBaseCall
        || userParameters.qualityCutoffForGoodBaseCall > kMaxQualityCutoffForGoodBaseCall)
    {
        const string message = "Base call quality cutoff of " + to_string(userParameters.qualityCutoffForGoodBaseCall)
            + " is not supported; the range of allowed cutoffs is between "
            + to_string(kMinQualityCutoffForGoodBaseCall) + " and " + to_string(kMaxQualityCutoffForGoodBaseCall);
        throw std::invalid_argument(message);
    }

    if (userParameters.threadCount < 1)
    {
        const string message = "Thread count cannot be less than 1";
        throw std::invalid_argument(message);
    }
}

SampleParameters decodeSampleParameters(const UserParameters& userParams)
{
    const string sampleId
        = userParams.sampleId.empty() ? fs::path(userParams.htsFilePath).stem().string() : userParams.sampleId;
    Sex sex = decodeSampleSex(userParams.sampleSexEncoding);
    return SampleParameters(sampleId, sex);
}

AnalysisMode decodeAnalysisMode(const string& encoding)
{
    if (encoding == "seeking")
    {
        return AnalysisMode::kSeeking;
    }
    else if (encoding == "streaming")
    {
        return AnalysisMode::kStreaming;
    }
    else if (encoding == "optimized-streaming")
    {
        return AnalysisMode::kOptimizedStreaming;
    }
    else
    {
        throw std::logic_error("Invalid encoding of data input mode '" + encoding + "'");
    }
}

static OptimizedStreamingGenotypingApproach decodeOptimizedStreamingGenotypingApproach(const string& encoding)
{
    if (encoding == "auto")
    {
        return OptimizedStreamingGenotypingApproach::kAuto;
    }
    else if (encoding == "only-quick")
    {
        return OptimizedStreamingGenotypingApproach::kOnlyQuick;
    }
    else if (encoding == "only-full")
    {
        return OptimizedStreamingGenotypingApproach::kOnlyFull;
    }
    else
    {
        throw std::logic_error(encoding + " is not a valid genotyping approach");
    }
}

LogLevel decodeLogLevel(const string& encoding)
{
    if (encoding == "trace")
    {
        return LogLevel::kTrace;
    }
    if (encoding == "debug")
    {
        return LogLevel::kDebug;
    }
    else if (encoding == "info")
    {
        return LogLevel::kInfo;
    }
    else if (encoding == "warn")
    {
        return LogLevel::kWarn;
    }
    else if (encoding == "error")
    {
        return LogLevel::kError;
    }
    else
    {
        throw std::logic_error("Invalid encoding of logging level " + encoding);
    }
}

static graphtools::AlignerType decodeAlignerType(const string& alignerType)
{
    if (alignerType == "path-aligner")
    {
        return graphtools::AlignerType::PATH_ALIGNER;
    }
    if (alignerType == "dag-aligner")
    {
        return graphtools::AlignerType::DAG_ALIGNER;
    }
    else
    {
        throw std::logic_error(alignerType + " is not a valid aligner type");
    }
}

static MotifCompositionMode decodeMotifCompositionMode(const string& encoding)
{
    if (encoding.empty())
    {
        return MotifCompositionMode::kOff;
    }
    else if (encoding == "all-loci")
    {
        return MotifCompositionMode::kAllLoci;
    }
    else if (encoding == "loci-with-non-ref-motifs")
    {
        return MotifCompositionMode::kLociWithNonRefMotifs;
    }
    else if (encoding == "loci-with-known-motifs")
    {
        return MotifCompositionMode::kLociWithKnownMotifs;
    }
    else
    {
        throw std::logic_error(encoding + " is not a valid motif composition mode");
    }
}

static SortCatalogBy decodeSortCatalogBy(const string& encoding)
{
    if (encoding == "position")
    {
        return SortCatalogBy::kPosition;
    }
    else if (encoding == "id")
    {
        return SortCatalogBy::kLocusId;
    }
    else if (encoding == "none")
    {
        return SortCatalogBy::kNone;
    }
    else
    {
        throw std::logic_error(encoding + " is not a valid sort order");
    }
}

boost::optional<ProgramParameters> tryLoadingProgramParameters(int argc, char** argv)
{
    auto optionalUserParameters = tryParsingUserParameters(argc, argv);
    if (!optionalUserParameters)
    {
        return boost::optional<ProgramParameters>();
    }

    const auto& userParams = *optionalUserParameters;
    assertValidity(userParams);

    InputPaths inputPaths(userParams.htsFilePath, userParams.referencePath, userParams.catalogPath, userParams.htsIndexPath);
    string vcfPath = userParams.outputPrefix + ".vcf";
    string jsonPath = userParams.outputPrefix + ".json";
    if (userParams.compressOutputFiles)
    {
        vcfPath += ".gz";
        jsonPath += ".gz";
    }
    const string bamletPath = userParams.outputPrefix + "_realigned.bam";
    const string timingPath = userParams.outputPrefix + "_timing.tsv";
    OutputPaths outputPaths(vcfPath, jsonPath, bamletPath, timingPath, userParams.outputPrefix);
    SampleParameters sampleParameters = decodeSampleParameters(userParams);
    HeuristicParameters heuristicParameters(
        userParams.regionExtensionLength, userParams.minLocusCoverage, userParams.qualityCutoffForGoodBaseCall,
        userParams.skipUnaligned, decodeAlignerType(userParams.alignerType));
    // The read-length-saturated mixing weight (capping the repeat tract at one read length) is enabled in
    // optimized-streaming mode only, so the other analysis modes keep upstream ExpansionHunter's genotype model.
    // Genotyping bug fixes are not gated this way and apply in every mode.
    heuristicParameters.setIsOptimizedStreamingMode(userParams.analysisMode == "optimized-streaming");

    LogLevel logLevel;
    try
    {
        logLevel = decodeLogLevel(userParams.logLevel);
    }
    catch (std::logic_error&)
    {
        const string message = "Log level must be set to either trace, debug, info, warn, or error";
        throw std::invalid_argument(message);
    }

    AnalysisMode analysisMode;
    try
    {
        analysisMode = decodeAnalysisMode(userParams.analysisMode);
    }
    catch (std::logic_error&)
    {
        const string message = "Analysis mode must be set to one of: seeking, streaming, optimized-streaming";
        throw std::invalid_argument(message);
    }

    SortCatalogBy sortCatalogBy;
    try
    {
        sortCatalogBy = decodeSortCatalogBy(userParams.sortCatalogBy);
    }
    catch (std::logic_error&)
    {
        const string message = "Sort catalog by must be set to either position, id, or none";
        throw std::invalid_argument(message);
    }

    // Load the genotype-quality model: the explicit --genotype-quality-model path takes
    // precedence over the model compiled into the binary. Quality metrics must be enabled
    // for the model to have its AlleleQualityMetrics features to annotate, so skip the
    // (multi-MB parse + resident tree) load entirely when metrics are disabled.
    std::shared_ptr<const gq::GenotypeQualityModel> genotypeQualityModel;
    if (!userParams.disableQualityMetrics)
    {
        if (!userParams.genotypeQualityModelPath.empty())
        {
            try
            {
                auto loadedModel = gq::loadGenotypeQualityModel(userParams.genotypeQualityModelPath);
                loadedModel.validateCanonicalFeatures();
                genotypeQualityModel = std::make_shared<const gq::GenotypeQualityModel>(std::move(loadedModel));
            }
            catch (const std::exception& e)
            {
                throw std::invalid_argument(
                    "Failed to load --genotype-quality-model '" + userParams.genotypeQualityModelPath + "': " + e.what());
            }
        }
        else
        {
            genotypeQualityModel = gq::loadEmbeddedGenotypeQualityModel();
            if (genotypeQualityModel)
            {
                genotypeQualityModel->validateCanonicalFeatures();
            }
        }
    }

    ProgramParameters programParameters(
        inputPaths, sortCatalogBy, outputPaths, sampleParameters, heuristicParameters, analysisMode, userParams.locus,
        userParams.region, userParams.startWith, userParams.nLoci, userParams.compressOutputFiles,
        userParams.plotAll, userParams.disableAllPlots, logLevel, userParams.threadCount, userParams.enableBamletOutput,
        userParams.cacheMates, !userParams.disableQualityMetrics, userParams.copyCatalogFields, userParams.skipHomRef,
        userParams.skipMissingGenotypes, decodeOptimizedStreamingGenotypingApproach(userParams.genotypingApproach),
        !userParams.disableConsensusSequences,
        userParams.maxDepth, userParams.outputGenotypeTiming, userParams.resume, userParams.abortAfterLoci,
        decodeMotifCompositionMode(userParams.motifCompositionMode), userParams.outputFlankingVariants,
        !userParams.disableCompressedReadViz, userParams.discoverOfftargetRegions, userParams.disableOfftargetDiscovery);
    programParameters.setGenotypeQualityModel(std::move(genotypeQualityModel));
    return programParameters;
}

}
