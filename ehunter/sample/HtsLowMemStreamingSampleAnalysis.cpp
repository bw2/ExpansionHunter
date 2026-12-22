/**

TODO: profiling using heaptrack and time profiling using gprof and perf or callgrind

TODO: stop after all loci have been processed and all mates have been collected
TODO: downsample reads?

TODO: implement bamlet writing?
TODO: speed up alignment:  lower coverage, narrower reference region, only process reads with signal
TODO: add multithreading
TODO: add reviewer

Core data structures:

mateExtractor cache
UnpairedReadsCache: a hashset of FullRead objects that have been read but whose mate has not yet been found
LocusCache: a hashmap of LocusCache objects, each of which contains a vector of FullReadPair objects
    that will be analyzed for a given locus

*/

#include "sample/HtsLowMemStreamingSampleAnalysis.hh"

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <chrono>
#include <ctime>
#include <exception>
#include <fstream>
#include <functional>
#include <limits>
#include <list>
#include <memory>
#include <numeric>
#include <queue>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "spdlog/spdlog.h"
#include <boost/optional.hpp>
#include <boost/timer/progress_display.hpp>

#include "core/HtsHelpers.hh"
#include "core/Parameters.hh"
#include "core/Reference.hh"
#include "genotype_quality/GenotypeQualityModel.hh"
#include "io/BamletWriter.hh"
#include "io/CatalogLoading.hh"
#include "io/LocusSpecDecoding.hh"
#include "io/IterativeJsonWriter.hh"
#include "io/IterativeVcfWriter.hh"
#include "io/ParameterLoading.hh"
#include "io/ResumeCheckpoint.hh"
#include "io/StreamingOutputMerge.hh"
#include "io/SampleStats.hh"
#include "io/StringUtils.hh"
#include "io/VcfWriter.hh"
#include "locus/VariantFindings.hh"
#include "locus/LocusAnalyzer.hh"
#include "locus/LocusSpecification.hh"
#include "locus/LocusAnalyzerUtil.hh"
#include "sample/AnalyzerFinder.hh"
#include "sample/GenomeQueryCollection.hh"
#include "sample/HtsFileStreamer.hh"
#include "sample/HtsFileSeeker.hh"
#include "sample/HtsLowMemStreamingHelpers.hh"
#include "sample/HtsSeekingSampleAnalysis.hh"
#include "sample/HtsStreamingReadPairQueue.hh"
#include "sample/MateExtractor.hh"

#include "locus/RepeatAnalyzer.hh" // TODO drop this
#include "genotyping/AlignMatrix.hh" // TODO drop this

using ehunter::locus::initializeLocusAnalyzers;
using ehunter::locus::LocusAnalyzer;
using std::string;
using std::vector;
using std::unordered_map;
using std::shared_ptr;

namespace ehunter
{


FullRead decodeRead(const htshelpers::HtsFileStreamer& readStreamer) {
    // fully parse the current read
    LinearAlignmentStats readAlignmentStats;
    Read read = readStreamer.decodeRead(readAlignmentStats);
    return {std::move(read), std::move(readAlignmentStats)};
}


// the UnpairedReadsCache is used to store reads for which the mate is yet to be found
using UnpairedReadsCache = std::unordered_map<FragmentId, FullRead>;

// The fragment ids of the reads parked in an UnpairedReadsCache, ordered by their mate's (contig, start), so the reads
// whose mate the stream has passed without finding are quick to find. Entries whose read was paired since are skipped.
using MatePositionAndFragmentId = std::tuple<int32_t, int64_t, FragmentId>;
using UnpairedReadsByMatePosition = std::priority_queue<MatePositionAndFragmentId,
    std::vector<MatePositionAndFragmentId>, std::greater<MatePositionAndFragmentId>>;


// Result of genotyping one locus, produced by genotypeLocusFull() (possibly on a worker thread) and
// consumed by the single-threaded writer. Move-only because LocusFindings owns unique_ptrs. The
// LocusAnalyzer is kept alive via shared_ptr so its locusSpec() backs the json/vcf writes without
// copying the heavy graph-bearing LocusSpecification across the thread boundary.
struct LocusOutput {
    enum class Kind { kGenotyped, kFilteredOut, kNoCoverage, kError };

    unsigned locusIndex = 0;
    Kind kind = Kind::kNoCoverage;
    std::shared_ptr<LocusAnalyzer> analyzer;
    LocusFindings findings;
    std::string locusId;
    std::string message;  // error text when kind == kError
};


// True if a read alignment that spans [alignmentStart, alignmentEnd) on contig `contigId` is fully
// contained within at least one of the given read-extraction regions. Defers to the same containment test
// (isAlignmentContainedInInterval) AnalyzerFinder::query (sample/AnalyzerFinder.cpp) applies when deciding
// which locus a read or its mate belongs to in seeking and streaming modes.
bool readIsContainedInAnyExtractionRegion(
    const std::vector<GenomicRegion>& extractionRegions, int32_t contigId, int64_t alignmentStart,
    int64_t alignmentEnd)
{
    for (const auto& extractionRegion : extractionRegions)
    {
        if (extractionRegion.contigIndex() == contigId
            && isAlignmentContainedInInterval(
                   extractionRegion.start(), extractionRegion.end(), alignmentStart, alignmentEnd))
        {
            return true;
        }
    }
    return false;
}


// Apply the plot policy from the --disable-all-plots / --plot-all flags to one locus.
void applyPlotPolicyFromCommandLine(const ProgramParameters& params, LocusSpecification& locusSpec)
{
    if (params.disableAllPlots())
    {
        locusSpec.setPlotPolicy(PlotPolicy::kNone);
    }
    else if (params.plotAll())
    {
        locusSpec.setPlotPolicy(PlotPolicy::kAll);
    }
}


// Milliseconds of this thread's CPU time since `start`. Thread CPU time is immune to contention from the
// other --threads workers.
double threadCpuMillisecondsSince(const timespec& start)
{
    timespec end{};
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &end);
    return (end.tv_sec - start.tv_sec) * 1e3 + (end.tv_nsec - start.tv_nsec) / 1e6;
}


// Annotate each repeat variant's findings: ReservoirSampling when the locus's read set was capped by
// --max-depth (mirrors the fast path's setReservoirSampling), and GenotypingTimeMillis when timing is on.
void annotateRepeatFindings(
    LocusFindings& findings, bool reservoirSampled, const boost::optional<double>& genotypingTimeMillis)
{
    if (!reservoirSampled && !genotypingTimeMillis) {
        return;
    }
    for (auto& variantIdAndFindings : findings.findingsForEachVariant) {
        if (auto* repeatFindings = dynamic_cast<RepeatFindings*>(variantIdAndFindings.second.get())) {
            if (reservoirSampled) { repeatFindings->setReservoirSampling(true); }
            if (genotypingTimeMillis) { repeatFindings->setGenotypingTimeMillis(*genotypingTimeMillis); }
        }
    }
}


// Opens the index-seeking readers the first time a locus needs them, since most catalogs have no such locus: one that
// uses OfftargetRegions (see genotypeLocusWithOfftargetRegions), or one with off-target region discovery. Like seeking
// mode's, the mate extractor is separate from the streaming one and caches mates only under --cache-mates.
void openIndexSeekers(const ProgramParameters& params, std::unique_ptr<htshelpers::HtsFileSeeker>& htsFileSeeker,
    std::unique_ptr<htshelpers::MateExtractor>& mateExtractor)
{
    if (!htsFileSeeker) {
        const InputPaths& inputPaths = params.inputPaths();
        htsFileSeeker = std::make_unique<htshelpers::HtsFileSeeker>(
            inputPaths.htsFile(), inputPaths.htsIndexFile(), inputPaths.reference());
        mateExtractor = std::make_unique<htshelpers::MateExtractor>(
            inputPaths.htsFile(), inputPaths.htsIndexFile(), inputPaths.reference(), params.cacheMates());
    }
}


// Genotype a single locus and return the result instead of writing it inline, so the call can run on a
// worker thread while the json/vcf writes happen later on the single-threaded writer (preserving output
// order). Exceptions are captured into the result (kError) rather than thrown, matching the per-locus
// error isolation of the serial path, except a ReadFailureError while reading the regions found by off-target region
// discovery, which stops the run as in genotypeLocusWithOfftargetRegions. The index-seeking readers that discovery
// reads those regions with are given (opened by openIndexSeekers) only for a locus with off-target region discovery
// whose reads were not reservoir-sampled, and are null otherwise.
LocusOutput genotypeLocusFull(const ProgramParameters& params, Reference& reference, unsigned locusIndex,
                  const LocusDescription& locusDescription,
                  const std::vector<shared_ptr<FullReadPair>>& readPairs, bool reservoirSampled,
                  int typicalReadLength, graphtools::AlignerSelector& alignerSelector,
                  BamletWriterPtr bamletWriter, htshelpers::HtsFileSeeker* indexSeeker,
                  htshelpers::MateExtractor* indexMateExtractor) {

    LocusOutput out;
    out.locusIndex = locusIndex;
    out.locusId = locusDescription.locusId();

    try {
        // Per-locus full-genotyping timing (thread-CPU clock) starts here so it covers graph decode + read
        // alignment + analyze(); only sampled under --output-genotype-timing.
        const bool recordGenotypingTime = params.outputGenotypeTiming();
        timespec genotypingStart{};
        if (recordGenotypingTime) { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &genotypingStart); }

        const Sex& sampleSex = params.sample().sex();
        // convert the lite-weight LocusDescription object into the heavier LocusSpecification
        LocusSpecification locusSpec = decodeLocusSpecification(locusDescription, reference, params.heuristics(), true);
        applyPlotPolicyFromCommandLine(params, locusSpec);
        // No readers means discovery does not run here (see above), so the analyzer does not collect for it
        if (!indexSeeker) { locusSpec.setOfftargetDiscoveryVariantIndex(std::nullopt); }

        // analyze the read data
        //
        // Every read pair is dispatched with RegionType::kTarget: loci whose OfftargetRegions are used never get
        // here (see locusUsesOfftargetRegions and genotypeLocusWithOfftargetRegions).
        // Heap-allocate the analyzer and keep it alive in the result so its locusSpec() backs the
        // json/vcf writes performed later (possibly on the writer thread) without copying the heavy,
        // graph-bearing LocusSpecification across the thread boundary. The constructor already
        // std::move's its by-value parameter.
        out.analyzer = std::make_shared<LocusAnalyzer>(std::move(locusSpec), params.heuristics(), bamletWriter,
                                    params.enableAlleleQualityMetrics(), params.enableConsensusSequences(),
                                    params.enableFlankingVariants(), params.enableCompressedReadViz());
        // Route each cached read pair to the analyzer the same way seeking and streaming modes do via
        // AnalyzerFinder::query (sample/AnalyzerFinder.cpp). When the two ends are nearby but only ONE of
        // them is contained in the locus's target extraction region, that pair is processed single-ended,
        // so the other end — which lies outside the locus — is never aligned to the repeat graph. Passing
        // such a pair as both reads (the previous behavior here) let the out-of-locus end align spuriously
        // into the repeat node and inflate the genotype, which over-called homopolymers in low-mem and
        // optimized streaming full genotyping even though seeking and streaming called them correctly.
        // Pairs with both ends contained, or with far-apart ends, still pass both reads so that genuine
        // in-repeat reads from a real expansion continue to be counted.
        const std::vector<GenomicRegion>& targetExtractionRegions
            = out.analyzer->locusSpec().targetReadExtractionRegions();
        const std::vector<GenomicRegion>& offtargetExtractionRegions
            = out.analyzer->locusSpec().offtargetReadExtractionRegions();
        for (auto const& readPair : readPairs) {
            // Copy the read + mate locally before processMates: align() mutates the Read in place via
            // reverseComplement(), and the same FullReadPair is shared across multiple loci's caches, so
            // genotyping the shared object directly would be a data race between parallel workers.
            Read read = readPair->firstMate->r;
            const LinearAlignmentStats& readStats = readPair->firstMate->s;
            const int64_t readEnd = readStats.pos + static_cast<int64_t>(read.sequence().length());
            const bool readIsInTargetRegion = readIsContainedInAnyExtractionRegion(
                targetExtractionRegions, readStats.chromId, readStats.pos, readEnd);

            // Single-ended entry (the mate was unmapped/unavailable when the read was cached): analyze the
            // read on its own, the same way seeking mode handles such singletons via processMates(read,
            // nullptr). Without a mate there is no out-of-locus end that could align spuriously into the
            // repeat graph, so the containment-based single/paired routing below does not apply.
            if (!readPair->secondMate) {
                if (readIsInTargetRegion) {
                    out.analyzer->processMates(read, nullptr, locus::RegionType::kTarget, alignerSelector);
                }
                continue;
            }

            Read mate = readPair->secondMate->r;
            const LinearAlignmentStats& mateStats = readPair->secondMate->s;
            const int64_t mateEnd = mateStats.pos + static_cast<int64_t>(mate.sequence().length());

            const bool mateIsInTargetRegion = readIsContainedInAnyExtractionRegion(
                targetExtractionRegions, mateStats.chromId, mateStats.pos, mateEnd);
            const bool readIsInAnyRegion = readIsInTargetRegion
                || readIsContainedInAnyExtractionRegion(
                       offtargetExtractionRegions, readStats.chromId, readStats.pos, readEnd);
            const bool mateIsInAnyRegion = mateIsInTargetRegion
                || readIsContainedInAnyExtractionRegion(
                       offtargetExtractionRegions, mateStats.chromId, mateStats.pos, mateEnd);

            const bool matesAreNearby
                = areMatesNearby(readStats.chromId, readStats.pos, mateStats.chromId, mateStats.pos);

            if (matesAreNearby && readIsInTargetRegion && !mateIsInAnyRegion) {
                out.analyzer->processMates(read, nullptr, locus::RegionType::kTarget, alignerSelector);
            } else if (matesAreNearby && mateIsInTargetRegion && !readIsInAnyRegion) {
                out.analyzer->processMates(mate, nullptr, locus::RegionType::kTarget, alignerSelector);
            } else {
                out.analyzer->processMates(read, &mate, locus::RegionType::kTarget, alignerSelector);
            }
        }

        // Off-target region discovery, from the streamed reads and the far-away mates prepareCache cached for them. The
        // caller gives the index-seeking readers only for the loci where it runs.
        if (indexSeeker) {
            std::vector<const FullReadPair*> locusReadPairs;
            for (const auto& readPair : readPairs) {
                locusReadPairs.push_back(readPair.get());
            }
            out.analyzer->setDiscoveredOfftargetReadPairs(findReadPairsInDiscoveredOfftargetRegions(
                *out.analyzer, locusReadPairs, params.heuristics().regionExtensionLength(), typicalReadLength,
                reference.contigInfo(), *indexSeeker, *indexMateExtractor));
        }

        // genotype the locus
        out.findings = out.analyzer->analyze(sampleSex, boost::none, params.outputPaths().outputPrefix());

        // Thread-CPU genotyping time for this locus, measured only under --output-genotype-timing.
        boost::optional<double> genotypingTimeMillis;
        if (recordGenotypingTime) {
            genotypingTimeMillis = threadCpuMillisecondsSince(genotypingStart);
        }
        annotateRepeatFindings(out.findings, reservoirSampled, genotypingTimeMillis);

        // --skip-hom-ref / --skip-missing-genotypes: genotyped but emit no record (still counts as full-genotyped)
        out.kind = shouldFilterLocus(out.analyzer->locusSpec(), out.findings, params.skipHomRef(), params.skipMissingGenotypes())
            ? LocusOutput::Kind::kFilteredOut
            : LocusOutput::Kind::kGenotyped;

        // Add the MotifComposition field to the locus's JSON record. It is extra output and does not change the
        // genotype, so it is skipped for filtered-out loci, which write no record.
        if (out.kind == LocusOutput::Kind::kGenotyped) {
            addMotifComposition(params, reference, out.analyzer->locusSpec(), out.findings, readPairs, typicalReadLength);
        }
    } catch (const htshelpers::ReadFailureError&) {
        // A read failure in off-target region discovery stops the run, as in genotypeLocusWithOfftargetRegions
        throw;
    } catch (const std::exception& e) {
        out.kind = LocusOutput::Kind::kError;
        out.message = e.what();
        out.analyzer.reset();
    }

    return out;
}


// True for a locus whose OfftargetRegions are used: one that lists them and has a RareRepeat variant. In-repeat read
// pairs from off-target regions count only toward a rare repeat (LocusAnalyzer::processOfftargetMates), and for any
// other locus seeking mode throws on them. A locus that lists OfftargetRegions but has no RareRepeat variant is
// therefore genotyped from its streamed reads, ignoring the regions.
bool locusUsesOfftargetRegions(const LocusDescription& locusDescription)
{
    const std::vector<VariantTypeFromUser>& variantTypes = locusDescription.variantTypesFromUser();
    return !locusDescription.offtargetRegions().empty()
        && std::find(variantTypes.begin(), variantTypes.end(), VariantTypeFromUser::kRareRepeat) != variantTypes.end();
}


// Genotype a locus that uses OfftargetRegions (see locusUsesOfftargetRegions) exactly the way seeking mode does, so
// its record matches seeking mode's. The streamed reads cannot be used for such a locus: they hold only reads near the locus, not the
// in-repeat read pairs that mapped to its off-target regions elsewhere in the genome. Instead this collects the
// locus's reads the way seeking mode does (index seeks into its target and off-target regions, then the mates of
// far-apart pairs; see genotypeLocusWithSeekingModeReads). None of optimized-streaming's own departures from
// seeking mode apply to it: no heuristic genotyper, no --max-depth cap, and the genotyper does not cap the repeat
// at one read length in the per-allele read-yield weight (isOptimizedStreamingMode is switched off).
LocusOutput genotypeLocusWithOfftargetRegions(const ProgramParameters& params, Reference& reference,
    unsigned locusIndex, const LocusDescription& locusDescription, int typicalReadLength,
    htshelpers::HtsFileSeeker& htsFileSeeker, htshelpers::MateExtractor& mateExtractor,
    graphtools::AlignerSelector& alignerSelector, BamletWriterPtr bamletWriter)
{
    LocusOutput out;
    out.locusIndex = locusIndex;
    out.locusId = locusDescription.locusId();

    try {
        // Covers graph decode, read collection, alignment, analyze() and motif composition; only sampled under
        // --output-genotype-timing.
        const bool recordGenotypingTime = params.outputGenotypeTiming();
        timespec genotypingStart{};
        if (recordGenotypingTime) { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &genotypingStart); }

        HeuristicParameters seekingModeHeuristics = params.heuristics();
        seekingModeHeuristics.setIsOptimizedStreamingMode(false);
        LocusSpecification locusSpec
            = decodeLocusSpecification(locusDescription, reference, seekingModeHeuristics, true);
        applyPlotPolicyFromCommandLine(params, locusSpec);

        std::vector<std::unique_ptr<LocusAnalyzer>> locusAnalyzers;
        locusAnalyzers.push_back(std::make_unique<LocusAnalyzer>(std::move(locusSpec), seekingModeHeuristics,
            bamletWriter, params.enableAlleleQualityMetrics(), params.enableConsensusSequences(),
            params.enableFlankingVariants(), params.enableCompressedReadViz()));
        out.findings = genotypeLocusWithSeekingModeReads(
            params, locusAnalyzers, htsFileSeeker, mateExtractor, alignerSelector, reference, typicalReadLength);
        out.analyzer = std::move(locusAnalyzers.front());

        boost::optional<double> genotypingTimeMillis;
        if (recordGenotypingTime) {
            genotypingTimeMillis = threadCpuMillisecondsSince(genotypingStart);
        }
        annotateRepeatFindings(out.findings, false, genotypingTimeMillis);

        out.kind = shouldFilterLocus(out.analyzer->locusSpec(), out.findings, params.skipHomRef(), params.skipMissingGenotypes())
            ? LocusOutput::Kind::kFilteredOut
            : LocusOutput::Kind::kGenotyped;
    } catch (const htshelpers::ReadFailureError&) {
        // Stop the run, as seeking mode does: logging this as the locus's error would write no record for it, list it
        // as done for --resume, and let the run succeed
        throw;
    } catch (const std::exception& e) {
        out.kind = LocusOutput::Kind::kError;
        out.message = e.what();
        out.analyzer.reset();
    }

    return out;
}


// ---------------------------------------------------------------------------------------------------------
// Per-contig parallel helpers (shared by the --threads 1 direct-write path and the --threads >1
// per-contig path; see htsLowMemStreamingSampleAnalysis below).
// ---------------------------------------------------------------------------------------------------------

// Read-streamer region for one locus: [minStart - halo, maxEnd + halo] clamped to [0, contigSize].
// halo MUST equal farAwayMateDistanceThreshold (== the locus-activation reach); a narrower halo would
// silently drop nearby mates that lie outside the locus and its flanks.
GenomicRegion clampedContigRegion(int32_t contigIndex, int64_t minStart, int64_t maxEnd, int64_t contigSize, int halo)
{
    const int64_t begin = std::max<int64_t>(0, minStart - halo);
    const int64_t end = std::min<int64_t>(contigSize, maxEnd + halo);
    return GenomicRegion(contigIndex, begin, end);
}

// One per loci-bearing contig: the [catalogBegin, catalogEnd) range of the position-sorted catalog holding
// that contig's loci, plus the read-streamer regions covering them (with the activation halo). Requires the
// catalog to be position-sorted (--sort-catalog-by position), so each contig's loci form one contiguous run
// and the slices come out in ascending contig-index (== merge) order.
struct ContigGenotypingSlice
{
    int32_t contigIndex;
    std::size_t catalogBegin;
    std::size_t catalogEnd;
    std::vector<GenomicRegion> regions;
};

std::vector<ContigGenotypingSlice> perContigGenotypingSlices(
    const LocusDescriptionCatalog& catalog, const ReferenceContigInfo& contigInfo, int halo, int maxGap)
{
    std::vector<ContigGenotypingSlice> slices;
    std::size_t k = 0;
    while (k < catalog.size())
    {
        const int32_t contigIndex = catalog[k].locusContigIndex();
        std::vector<GenomicRegion> regions;
        std::size_t m = k;
        while (m < catalog.size() && catalog[m].locusContigIndex() == contigIndex)
        {
            regions.push_back(clampedContigRegion(contigIndex, catalog[m].locusAndFlanksStart(),
                catalog[m].locusAndFlanksEnd(), contigInfo.getContigSize(contigIndex), halo));
            ++m;
        }
        slices.push_back({ contigIndex, k, m, merge(std::move(regions), maxGap) });
        k = m;
    }
    return slices;
}

// The largest gap between two regions that is streamed through rather than skipped using the index: the average span of a
// CRAM slice, given the number of aligned reads in the file. htslib decodes a CRAM one whole slice (10,000 reads by
// default) at a time, and decodes a slice again for each region that reads from it, so with a much smaller gap, a large
// catalog could take more decoding than the whole file. For a remote file, a skip also has to save more time than it
// takes to send a new request.
int maxGapBetweenRegions(const InputPaths& inputPaths, const ReferenceContigInfo& contigInfo, size_t readCount)
{
    const int64_t kReadsPerCramSlice = 10000;
    const int64_t kMinRemoteGap = 1000000;
    int64_t genomeSize = 0;
    for (int32_t contigIndex = 0; contigIndex < contigInfo.numContigs(); ++contigIndex)
    {
        genomeSize += contigInfo.getContigSize(contigIndex);
    }
    const int64_t sliceSpan = genomeSize * kReadsPerCramSlice / std::max<int64_t>(1, readCount);
    return std::min<int64_t>(
        std::numeric_limits<int>::max(),
        ehunter::isURL(inputPaths.htsFile()) ? std::max(sliceSpan, kMinRemoteGap) : sliceSpan);
}

// Genome-wide typical read length: the max sequence length over the first kProbeReadCount primary aligned
// reads, computed ONCE at startup and held constant for the whole run (and across thread counts). This makes
// the prepass cache contents and the genotyping admission predicate thread-count-independent. It replaces the
// previous per-sweep first-read latch that grew mid-traversal and was therefore read-order-dependent.
int probeTypicalReadLength(const InputPaths& inputPaths)
{
    const int kProbeReadCount = 1000;
    const int kFallbackReadLength = 150;
    htshelpers::HtsFileStreamer probeStreamer(inputPaths.htsFile(), inputPaths.reference(), 1u);
    int maxReadLength = 0;
    int readCount = 0;
    while (readCount < kProbeReadCount && probeStreamer.tryReadingNextPrimaryAlignment()
           && probeStreamer.isStreamingAlignedReads())
    {
        maxReadLength = std::max(maxReadLength, static_cast<int>(probeStreamer.decodeRead().sequence().length()));
        ++readCount;
    }
    return maxReadLength > 0 ? maxReadLength : kFallbackReadLength;
}


// Scans the read file for read pairs whose mates are far away (different contig, or >= the threshold apart)
// and that are near a catalog locus, caching them in `mateCache`. `readStreamer` is either a whole-file
// streamer (at --threads 1) or a region-mode streamer the caller has pointed at one whole contig, so several
// prepass workers, each claiming contigs from a shared queue, can build disjoint private shards concurrently.
// Region-mode streamers use a single decompression thread, to avoid T-way bgzf oversubscription across
// concurrent workers. The caller logs the cache size (per-call counts would interleave across workers).
// Returns the number of reads streamed.
size_t prepareCache(
    Reference& reference, const GenomeQueryCollection& genomeQuery, htshelpers::MateCache& mateCache,
    const int farAwayMateDistanceThreshold, const int typicalReadLength, htshelpers::HtsFileStreamer& readStreamer)
{
    size_t readCount = 0;

    // keep track of the previous chromosome id to make sure that the read input file has the same chromosome ordering
    // as the reference fasta
    int previousReadContigId = -1;

    while (readStreamer.tryReadingNextPrimaryAlignment() && readStreamer.isStreamingAlignedReads())
    {
        ++readCount;

        //skip unpaired reads
        if (!readStreamer.currentIsPaired()) {
            continue;
        }

        const int32_t readContigId = readStreamer.currentReadContigId();
        const int64_t readStart = readStreamer.currentReadPosition();
        int64_t readEnd = readStart + typicalReadLength;

        // handle readStreamer transitioning from one chromosome to the next
        if (previousReadContigId != readContigId) {
            const auto& chromosomeName = reference.contigInfo().getContigName(readContigId);

            // make sure chromosome ordering is consistent between the read input file and the reference fasta
            if (previousReadContigId != -1 && previousReadContigId > readContigId) {
                const auto& previousChromosomeName = reference.contigInfo().getContigName(previousReadContigId);
                throw std::runtime_error(
                    "The input read file contains reads from " + chromosomeName + " before " + previousChromosomeName
                    + ", which is a different chromosome order than the reference input FASTA file.");
            }
            previousReadContigId = readContigId;
        }

        const int32_t mateContigId = readStreamer.currentMateContigId();
        if (mateContigId < 0) {
            // Mate is unplaced/unmapped and will never be streamed as an aligned read to look up this read.
            continue;
        }
        const int64_t mateStart = readStreamer.currentMatePosition();
        int64_t mateEnd = mateStart + typicalReadLength;

        // since prepareCache only caches reads with far-away mates, skip reads with nearby mates
        const bool isMateFarAway = readContigId != mateContigId || std::abs(readStart - mateStart) >= farAwayMateDistanceThreshold;
        if (!isMateFarAway) {
            continue;
        }

        // Only cache this read if its mate can actually look it up in doTheAnalysis: doTheAnalysis skips
        // any far-away read whose [start, end] is outside targetRegionMask, so a read whose mate has
        // neither mateStart nor mateEnd near any target region will never be requested from MateCache.
        const bool isMateNearTargetRegion = genomeQuery.targetRegionMask.query(mateContigId, mateStart)
            || genomeQuery.targetRegionMask.query(mateContigId, mateEnd);
        if (!isMateNearTargetRegion) {
            continue;
        }

        if (genomeQuery.analyzerFinder.query(readContigId, readStart, readEnd, mateContigId, mateStart, mateEnd).empty()) {
            continue;
        }

        // The mate is near a locus and far away from this read, so cache this read.
        const FullRead fullRead = decodeRead(readStreamer);
        if (!mateCache.emplace(fullRead))
        {
            throw std::logic_error("Mate cache already contains mate with id " + fullRead.r.readId().fragmentId());
        }
    }

    return readCount;
}


// Running tally of how each locus was genotyped, summed across all doTheAnalysis calls in a run so the
// "Processed N loci ..." summary is emitted ONCE for the whole run (at --threads >1 there is one call per
// loci-bearing contig, so a per-call summary would print many partial, interleaved lines).
struct GenotypingCounts {
    int fast = 0;
    int full = 0;
    int skipped = 0;
    int zeroCoverage = 0;
};

void logGenotypingSummary(const ProgramParameters& params, const GenotypingCounts& counts)
{
    const int totalProcessed = counts.fast + counts.full + counts.skipped + counts.zeroCoverage;
    if (totalProcessed > 0) {
        const float fastPct = 100.0f * counts.fast / totalProcessed;
        const float fullPct = 100.0f * counts.full / totalProcessed;
        if (counts.skipped > 0) {
            const float skippedPct = 100.0f * counts.skipped / totalProcessed;
            spdlog::info("Processed {} ({:.1f}%) loci via fast genotyping, {} ({:.1f}%) loci via full genotyping, and skipped {} ({:.1f}%) loci",
                add_commas_at_thousands(counts.fast), fastPct,
                add_commas_at_thousands(counts.full), fullPct,
                add_commas_at_thousands(counts.skipped), skippedPct);
        } else {
            spdlog::info("Processed {} ({:.1f}%) loci via fast genotyping, and {} ({:.1f}%) loci via full genotyping",
                add_commas_at_thousands(counts.fast), fastPct,
                add_commas_at_thousands(counts.full), fullPct);
        }
        if (counts.zeroCoverage > 0) {
            const float zeroCoveragePct = 100.0f * counts.zeroCoverage / totalProcessed;
            if (params.skipMissingGenotypes()) {
                spdlog::info("Excluded {} ({:.1f}%) loci with zero coverage from output (--skip-missing-genotypes)",
                    add_commas_at_thousands(counts.zeroCoverage), zeroCoveragePct);
            } else {
                spdlog::info("Emitted {} ({:.1f}%) no-call records for loci with zero coverage",
                    add_commas_at_thousands(counts.zeroCoverage), zeroCoveragePct);
            }
        }
    }
}

// Accumulates this call's per-locus genotyping tallies into `counts` (summed across calls by the caller).
// The "Processed N loci ..." summary is logged here only in whole-catalog mode (showProgress, i.e. --threads 1);
// at --threads >1 the per-contig calls stay silent and the orchestrator logs one aggregate summary.
void doTheAnalysis(
    const ProgramParameters& params, Reference& reference, const LocusDescriptionCatalog& locusDescriptionCatalog,
    size_t catalogBegin, size_t catalogEnd,
    const GenomeQueryCollection& genomeQuery, htshelpers::MateExtractor& mateExtractor,
    BamletWriterPtr bamletWriter, const int farAwayMateDistanceThreshold, const int typicalReadLength,
    IterativeJsonWriter& jsonWriter, IterativeVcfWriter& vcfWriter, GenotypingCounts& counts,
    ResumeCheckpointWriter* checkpoint, htshelpers::HtsFileStreamer& readStreamer, const bool showProgress)
{
    if (catalogBegin >= catalogEnd) {
        return;
    }

    // The per-locus reservoir-sampling cap is derived from --max-depth and the locus window width, and is
    // computed and stored inside each LocusCache at construction (see LocusCache); the offer/admit calls below
    // read it back via locusCache->maxReadPairs(). 0 (from --max-depth 0) disables the cap.

    int fastGenotypedCount = 0;
    int fullGenotypedCount = 0;
    int skippedCount = 0;
    int zeroCoverageCount = 0;

    // Constructed below only when showProgress (the --threads 1 whole-catalog sweep). Otherwise several per-contig
    // genotyping workers run this function concurrently, each with a region-mode readStreamer restricted to one
    // contig's slice, and a progress_display writes its layout to std::cout on construction, so one per worker
    // would garble the terminal.
    std::unique_ptr<boost::timer::progress_display> progressBar;

    // jsonWriter and vcfWriter are injected by the caller. Each sweep finalizes its own writer via the
    // jsonWriter.close()/vcfWriter.close() calls at the end of this function.

    if (showProgress) {
        progressBar = std::make_unique<boost::timer::progress_display>(catalogEnd - catalogBegin);
    }

    // nextLocusDescriptionIndex points to the first locusDescription in the locusDescriptionCatalog whose
    // reference regions + flanks are entirely to the right of the current read
    size_t nextLocusDescriptionIndex = catalogBegin;
    const LocusDescription* nextLocusDescription = &locusDescriptionCatalog[nextLocusDescriptionIndex];

    // list of active locus indices. An active locus L is any locus from the catalog for which the current read overlaps:
    // (L.locusAndFlanksStart - farAwayMateDistanceThreshold, L.locusAndFlanksEnd + farAwayMateDistanceThreshold)
    std::list<size_t> locusIndicesCollectingReads;

    // index of the next locus to analyze. Every locus below the earliest one still collecting reads (or below
    // nextLocusDescriptionIndex, when none is) has all its reads in its locusCache, so it is ready to be analyzed.
    // Analyzing loci in index order, once every earlier-indexed locus has finished collecting reads, writes the JSON/VCF
    // records in catalog order. Each locus's VCF records are written together, so where loci overlap the VCF can step
    // back to an earlier position at the next locus.
    size_t nextLocusIndexToAnalyze = catalogBegin;

    // map of locusIndex to LocusCache object which stores all the read pairs needed to analyze a locus
    unordered_map<size_t, shared_ptr<LocusCache> > locusCachesMap;

    // unpaired read cache
    UnpairedReadsCache unpairedReadsCache;
    UnpairedReadsByMatePosition unpairedReadsByMatePosition;

    // keep track of the previous chromosome id to make sure that the read input file has the same chromosome ordering
    // as the reference fasta
    int previousReadContigId = -1;

    // A single AlignerSelector (and thus a single PinnedDagAligner with its large DP score matrices)
    // reused across all full-genotyped loci on the serial path. The aligner is graph-agnostic — the graph
    // is supplied per align() call via the seed path — so reuse is output-neutral and keeps the matrix
    // buffers warm instead of reallocating ~hundreds of KB per locus.
    graphtools::AlignerSelector alignerSelector(params.heuristics().alignerType());

    // Index-seeking readers for loci that use OfftargetRegions and for off-target region discovery, opened by
    // openIndexSeekers when the first such locus is reached
    std::unique_ptr<htshelpers::HtsFileSeeker> indexSeeker;
    std::unique_ptr<htshelpers::MateExtractor> indexMateExtractor;

    // Genotyping runs serially within this call (one contig / whole-catalog sweep per call); cross-contig
    // parallelism is handled by the caller. genotypeLocusFull copies each Read before processMates instead
    // of passing the shared FullReadPair members by reference. Since align() mutates a Read in place
    // (reverseComplement) and one read pair can belong to multiple loci, this fixes a prior cross-locus
    // mutation of shared reads and so may change output for catalogs with overlapping loci relative to
    // earlier releases.

    // Write one finished locus result, inline as each locus is genotyped, in catalog order. Counter
    // semantics: a locus reaching full genotyping is counted as full-genotyped even if it produces no record
    // because of --skip-hom-ref / --skip-missing-genotypes or an error.
    // --resume: once a locus's output is written, flush it through to the temp files and add the locus to
    // the processed-loci list along with the files' new sizes, so an interrupted run can be cut back to this
    // point. A locus that wrote nothing (e.g. filtered out by --skip-hom-ref, or an error) is listed too, so
    // it is not genotyped again. `checkpoint` is null when --resume is off, and then nothing is flushed early.
    auto checkpointLocus = [&](const std::string& locusId) {
        if (checkpoint) {
            checkpoint->recordLocus(locusId, jsonWriter.flushAndGetFileSize(), vcfWriter.flushAndGetFileSize());
        }
    };

    auto writeOutput = [&](LocusOutput& out) {
        switch (out.kind) {
            case LocusOutput::Kind::kNoCoverage:
                zeroCoverageCount++;
                writeZeroCoverageRecord(params, reference, locusDescriptionCatalog[out.locusIndex], typicalReadLength, jsonWriter, vcfWriter);
                break;
            case LocusOutput::Kind::kError:
                fullGenotypedCount++;
                spdlog::error("Error while processing {}: {}", out.locusId, out.message);
                break;
            case LocusOutput::Kind::kFilteredOut:
                fullGenotypedCount++;
                break;
            case LocusOutput::Kind::kGenotyped:
                fullGenotypedCount++;
                jsonWriter.addRecord(out.analyzer->locusSpec(), out.findings);
                vcfWriter.addRecords(out.analyzer->locusSpec(), out.findings);
                break;
        }
        checkpointLocus(out.locusId);
    };

    // Analyze ready loci in ascending catalog order up to the earliest locus still in flight (all of them at EOF, when
    // none is left). Because locusIndicesCollectingReads appends monotonically increasing indices, its front() is
    // always the smallest active index; delaying ready loci behind an enclosing earlier-starting locus keeps the
    // records in catalog order.
    auto processReadyLoci = [&]() {
        const size_t minInFlightIndex
            = locusIndicesCollectingReads.empty() ? nextLocusDescriptionIndex : locusIndicesCollectingReads.front();
        while (nextLocusIndexToAnalyze < minInFlightIndex) {
            const size_t locusIndex = nextLocusIndexToAnalyze++;
            // A locus that uses OfftargetRegions is genotyped from reads collected the way seeking mode collects
            // them, not from its streamed reads (see genotypeLocusWithOfftargetRegions). This applies under every
            // --genotyping-approach, including only-quick, and even when no reads were streamed for the locus.
            if (locusUsesOfftargetRegions(locusDescriptionCatalog[locusIndex])) {
                openIndexSeekers(params, indexSeeker, indexMateExtractor);
                LocusOutput out = genotypeLocusWithOfftargetRegions(params, reference, locusIndex,
                    locusDescriptionCatalog[locusIndex], typicalReadLength, *indexSeeker, *indexMateExtractor,
                    alignerSelector, bamletWriter);
                writeOutput(out);
                locusCachesMap.erase(locusIndex);
                continue;
            }

            if (locusCachesMap.find(locusIndex) == locusCachesMap.end()) {
                // Locus has zero coverage; emit a no-call record identical to seeking/streaming mode (see
                // writeZeroCoverageRecord) so the output is consistent across analysis modes.
                zeroCoverageCount++;
                writeZeroCoverageRecord(params, reference, locusDescriptionCatalog[locusIndex], typicalReadLength, jsonWriter, vcfWriter);
                checkpointLocus(locusDescriptionCatalog[locusIndex].locusId());
                continue;
            }
            const shared_ptr<LocusCache> locusCache = locusCachesMap[locusIndex];

            if (locusCache->reservoirSampled()) {
                spdlog::info("Locus {} exceeded --max-depth {} and was reservoir-sampled down to {} read pairs "
                             "({:.1f}% of the {} total available)",
                    locusDescriptionCatalog[locusIndex].locusId(), params.maxDepth(), locusCache->maxReadPairs(),
                    100.0 * locusCache->maxReadPairs() / locusCache->offeredCount(), locusCache->offeredCount());
            }

            // TODO check if # of reads >= minLocusCoverage and skip locus if not
            bool needToProcessSlowly = true;
            if (params.genotypingApproach() != OptimizedStreamingGenotypingApproach::kOnlyFull) {
                const bool doneGenotyping = processLocusFast(params, reference,
                    locusDescriptionCatalog[locusIndex], locusCache->readPairs, locusCache->reservoirSampled(),
                    typicalReadLength, jsonWriter, vcfWriter);

                needToProcessSlowly = !doneGenotyping;
                if (doneGenotyping) {
                    fastGenotypedCount++;
                    checkpointLocus(locusDescriptionCatalog[locusIndex].locusId());
                }
            }

            if (needToProcessSlowly) {
                if (params.genotypingApproach() == OptimizedStreamingGenotypingApproach::kOnlyQuick) {
                    skippedCount++;
                    jsonWriter.addSkippedRecord(
                        locusDescriptionCatalog[locusIndex].locusId(), "genotyping_approach_only_quick");
                    checkpointLocus(locusDescriptionCatalog[locusIndex].locusId());
                } else {
                    // Off-target region discovery is skipped when the reads were reservoir-sampled, since the seeds
                    // and the flank coverage would then come from a sample of them. Its readers are opened here,
                    // outside genotypeLocusFull's per-locus error handling, so that a reads file or index that can't be
                    // opened stops the run, as it does for loci that use OfftargetRegions.
                    const bool discoverOfftargetRegions = locusDescriptionCatalog[locusIndex].discoverOfftargetRegions()
                        && !locusCache->reservoirSampled();
                    if (discoverOfftargetRegions) {
                        openIndexSeekers(params, indexSeeker, indexMateExtractor);
                    }
                    LocusOutput out = genotypeLocusFull(params, reference, locusIndex,
                        locusDescriptionCatalog[locusIndex], locusCache->readPairs, locusCache->reservoirSampled(),
                        typicalReadLength, alignerSelector, bamletWriter,
                        discoverOfftargetRegions ? indexSeeker.get() : nullptr,
                        discoverOfftargetRegions ? indexMateExtractor.get() : nullptr);
                    writeOutput(out);
                }
            }

            try {
                locusCachesMap.erase(locusIndex);
            } catch (const std::exception& e) {
                spdlog::error("Unexpected error while erasing locus {}: {}. Skipping this locus.", locusDescriptionCatalog[locusIndex].locusId(), e.what());
            }
        }
    };

    // Add the fragment, as a pair with fullMate or as a single-ended read when fullMate is null, to the LocusCache of
    // every active locus whose window isInLocusWindow accepts. The loci share one FullReadPair, built when the first
    // of them admits the fragment.
    auto offerFragment = [&](const FullRead& fullRead, const FullRead* fullMate, const auto& isInLocusWindow) {
        shared_ptr<FullReadPair> readPair = nullptr;
        const bool isFlaggedPair = isFlaggedAsDuplicateOrFailingQualityChecks(fullRead.s)
            || (fullMate != nullptr && isFlaggedAsDuplicateOrFailingQualityChecks(fullMate->s));
        for (auto const& locusIndex : locusIndicesCollectingReads) {
            const LocusDescription* locusDescription = &locusDescriptionCatalog[locusIndex];
            if (!isInLocusWindow(*locusDescription)) {
                continue;
            }
            if (locusCachesMap.find(locusIndex) == locusCachesMap.end()) {
                locusCachesMap[locusIndex] = std::make_shared<LocusCache>(
                    locusIndex,
                    GenomicRegion {
                        locusDescription->locusContigIndex(),
                        locusDescription->locusAndFlanksStart(),
                        locusDescription->locusAndFlanksEnd()
                    },
                    locusDescription->locusId(), params.maxDepth(), typicalReadLength);
            }
            shared_ptr<LocusCache> locusCache = locusCachesMap[locusIndex];
            // skip if this fragment was already added to this locus (e.g. a far-away pair whose upstream and
            // downstream ends are both contained in this locus window are streamed, and processed, in two separate
            // iterations)
            if (!locusCache->admitFragment(fullRead.r.fragmentId(), isFlaggedPair, locusCache->maxReadPairs())) {
                continue;
            }
            if (readPair == nullptr) {
                readPair = std::make_shared<FullReadPair>();
                readPair->firstMate = fullRead;
                if (fullMate != nullptr) {
                    readPair->secondMate = *fullMate;
                }
            }
            locusCache->offerReadPair(readPair, isFlaggedPair, locusCache->maxReadPairs());
        }
    };

    // Add a read that will never be paired as single-ended evidence to every active locus whose window contains it,
    // mirroring seeking mode's processMates(read, nullptr) handling of a read whose mate it doesn't find.
    auto offerSingleEndedRead = [&](const FullRead& fullRead) {
        const int64_t readEnd = fullRead.s.pos + static_cast<int64_t>(fullRead.r.sequence().length());
        offerFragment(fullRead, nullptr, [&](const LocusDescription& locusDescription) {
            return doesAcontainB(
                locusDescription.locusContigIndex(), locusDescription.locusAndFlanksStart(),
                locusDescription.locusAndFlanksEnd(), fullRead.s.chromId, fullRead.s.pos, readEnd);
        });
    };

    // Offer single-ended, and drop from unpairedReadsCache, every parked read whose mate would have been streamed
    // before (contigId, position) but wasn't, e.g. because the file is a region subset or was filtered by MAPQ.
    // Such a mate can no longer arrive, so without this the read would be dropped, and would stay in the cache.
    auto offerReadsWhoseMateWasNotStreamed = [&](int32_t contigId, int64_t position) {
        while (!unpairedReadsByMatePosition.empty()
            && isAToTheLeftOfB(std::get<0>(unpairedReadsByMatePosition.top()),
                std::get<1>(unpairedReadsByMatePosition.top()), contigId, position)) {
            const auto unpairedReadIter = unpairedReadsCache.find(std::get<2>(unpairedReadsByMatePosition.top()));
            unpairedReadsByMatePosition.pop();
            if (unpairedReadIter != unpairedReadsCache.end()) {
                offerSingleEndedRead(unpairedReadIter->second);
                unpairedReadsCache.erase(unpairedReadIter);
            }
        }
    };

    if (showProgress) {
        spdlog::info("Starting to process {} loci", add_commas_at_thousands(catalogEnd - catalogBegin));
    }
    while (readStreamer.tryReadingNextPrimaryAlignment() && readStreamer.isStreamingAlignedReads())
    {

        //skip unpaired reads
        if (!readStreamer.currentIsPaired()) {
            continue;
        }

        const int32_t readContigId = readStreamer.currentReadContigId();
        const int64_t readStart = readStreamer.currentReadPosition();
        int64_t readEnd = readStart + typicalReadLength;

        // When the mate is unmapped, htslib reports mtid=-1/mpos=-1; fall back to the read's own
        // coordinates (as seeking mode does) so the mate is treated as nearby and we never attempt a
        // region jump to an invalid contig, which would throw in extractMate.
        const bool isMateMapped = readStreamer.currentMateContigId() >= 0;
        const int32_t mateContigId = isMateMapped ? readStreamer.currentMateContigId() : readContigId;
        const int64_t mateStart = isMateMapped ? readStreamer.currentMatePosition() : readStart;
        int64_t mateEnd = mateStart + typicalReadLength;

        const bool isMateFarAway = readContigId != mateContigId || std::abs(readStart - mateStart) >= farAwayMateDistanceThreshold;

        // handle readStreamer transitioning from one chromosome to the next
        if (previousReadContigId != readContigId) {
            const auto& chromosomeName = reference.contigInfo().getContigName(readContigId);

            // make sure chromosome ordering is consistent between the read input file and the reference fasta
            if (previousReadContigId != -1 && previousReadContigId > readContigId) {
                const auto& previousChromosomeName = reference.contigInfo().getContigName(previousReadContigId);
                throw std::runtime_error(
                    "The input read file contains reads from " + chromosomeName + " before " + previousChromosomeName
                    + ", which is a different chromosome order than the reference input FASTA file.");
            }
            previousReadContigId = readContigId;

            // load the next chromosome into the cache
            if (showProgress) {
                spdlog::info("Processing loci on {}", chromosomeName);
            }
            reference.clearContigCache();
            try {
                reference.loadContigIntoCache(chromosomeName);
            } catch (const MissingContigError&) {
                // The read file's header contains a contig absent from the reference FASTA (e.g. _fix
                // patch contigs in assembly38 BAMs aligned against an hg38.fa without patches). No catalog
                // locus can target such a contig, so warn and skip its reads rather than aborting the run.
                // The per-read target/analyzer checks below already discard reads on no-locus contigs, so
                // leaving the contig cache empty is safe (no getSequence call is reached).
                spdlog::warn("Skipping reads on {}: contig not present in the reference FASTA", chromosomeName);
                continue;
            }
        }

        //if read & mate don't overlap any locus, skip this read pair
        const bool isReadNearTargetRegion = genomeQuery.targetRegionMask.query(readContigId, readStart);
        const bool isMateNearTargetRegion = genomeQuery.targetRegionMask.query(mateContigId, mateStart);
        if (!isReadNearTargetRegion && !isMateNearTargetRegion) {
            continue;
        }

        if (genomeQuery.analyzerFinder.query(readContigId, readStart, readEnd, mateContigId, mateStart, mateEnd).empty()) {
            continue;
        }

        // This must come before the loci containing such a read stop collecting reads just below. It always does: a
        // parked read's mate starts less than farAwayMateDistanceThreshold past the read, so before the end of any
        // locus window containing the read plus farAwayMateDistanceThreshold.
        offerReadsWhoseMateWasNotStreamed(readContigId, readStart);

        // check if some windows in the active locus list are now to the left of the current read. If yes, move
        // them out of the active list since read collection is done; processReadyLoci analyzes them in catalog order

        //bool activeLociRemoved = false;
        auto i = locusIndicesCollectingReads.begin();
        while (i != locusIndicesCollectingReads.end())
        {
            const LocusDescription* locusDescription = &locusDescriptionCatalog[*i];
            if (isAToTheLeftOfB(
                locusDescription->locusContigIndex(), locusDescription->locusAndFlanksEnd() + farAwayMateDistanceThreshold,
                readContigId, readStart))
            {
                // this locus has all its reads; processReadyLoci analyzes it once every earlier locus has them too
                locusIndicesCollectingReads.erase(i++);
            } else {
                i++;
            }
        }


        //bool activeLociAdded = false;
        // Increment nextLocusDescriptionIndex until nextLocusDescription window is to the right of the current read.
        // Append locusIndices to the locusIndicesCollectingReads list if their window overlaps the current read start/end.
        while (nextLocusDescriptionIndex < catalogEnd && isAToTheLeftOfB(
               nextLocusDescription->locusContigIndex(), nextLocusDescription->locusAndFlanksStart(), readContigId, readEnd, true))
        {
            // if the current read is contained within the nextLocusDescription window or overlaps its right edge, add
            // the locusIndex to the locusIndicesCollectingReads list
            if (not isAToTheLeftOfB(nextLocusDescription->locusContigIndex(), nextLocusDescription->locusAndFlanksEnd(), readContigId, readStart)) {
                //std::cout << "Adding locus " << nextLocusDescriptionIndex << " (" << nextLocusDescription.locusId << ") to locusIndicesCollectingReads" << std::endl;
                locusIndicesCollectingReads.push_back(nextLocusDescriptionIndex);

                //activeLociAdded = true;
            } else {
                // this locus has no coverage so skip the locusIndicesCollectingReads list; it is ready to be analyzed.
                //spdlog::warn("Locus {} has zero coverage", nextLocusDescription.locusId);

                /*
                spdlog::warn("Next locus {}:{}-{} description {} overlaps end of read {}:{}-{}, but it's start is to the left of the read start",
                                             nextLocusDescription.locusContigIndex+1, nextLocusDescription.locusAndFlanksStart, nextLocusDescription.locusAndFlanksEnd,
                                             nextLocusDescription.locusId, readContigId + 1, readStart, readEnd,
                                );
                */
            }
            //std::cout << "Incrementing nextLocusDescriptionIndex from " << nextLocusDescriptionIndex << " to " << nextLocusDescriptionIndex + 1 << std::endl;
            ++nextLocusDescriptionIndex;
            if (showProgress) { ++(*progressBar); }
            if (nextLocusDescriptionIndex >= catalogEnd) {
                break;
            }
            nextLocusDescription = &locusDescriptionCatalog[nextLocusDescriptionIndex];
        }

        // A far-away pair whose current read is outside targetRegionMask at both readStart and readEnd need not
        // start a MateExtractor lookup here: a read inside a locus window always has an end in the mask, so if
        // the pair belongs to a locus, its in-locus mate collects it, whether the stream has already passed that
        // mate or reaches it later. Skipping avoids a futile lookup and matches prepareCache's mate-near-target
        // admission filter.
        if (isMateFarAway && !isReadNearTargetRegion
            && !genomeQuery.targetRegionMask.query(readContigId, readEnd)) {
            continue;
        }

        // fully parse the current read
        FullRead fullRead = decodeRead(readStreamer);

        // A read whose mate is unmapped (htslib reports mtid<0) has no mate record to pair with: the
        // unmapped mate either never appears in the coordinate-sorted stream or arrives with contig -1,
        // which ends streaming (HtsFileStreamer::isStreamingAlignedReads). Parking the read in
        // unpairedReadsCache to await a pair that never completes would only delay it. Instead add it now as
        // single-ended evidence to every active locus whose window contains it, mirroring seeking mode's
        // processMates(read, nullptr) handling of such singletons.
        if (!isMateMapped) {
            offerSingleEndedRead(fullRead);
            continue;
        }

        // if mate if far away, retrieve it using the MateExtractor and add it to the unpairedReadsCache so that
        // the read pair is available immediately. This way we don't have to wait until the read position reaches
        // the mate locus, allowing the locus to be processed earlier.
        if (isMateFarAway && unpairedReadsCache.find(fullRead.r.fragmentId()) == unpairedReadsCache.end()) {

            //retrieve far-away mate and add it to the unpairedReadsCache
            //auto mateGenomicRegion = GenomicRegion(mateContigId, mateStart, mateStart + 1);
            auto mateNumber = fullRead.r.readId().mateNumber() == MateNumber::kFirstMate ? MateNumber::kSecondMate : MateNumber::kFirstMate;
            auto mateReadId = ReadId(fullRead.r.fragmentId(), mateNumber);
            // NOTE: A far-away mate that the "prepare cache" step did not cache is retrieved on the fly
            // using the mateExtractor. In that case, when the mateExtractor retrieves a far-away mate, it's useful to fetch
            // reads not just at the exact genomic position of the mate, but also in a window around it, whose size is set by
            // mateExtractorWindowSize. The reason is that far-away mates from different repetitive loci often mismap to the
            // same regions of the genome. This window often captures multiple far-away mates that will be needed later. The
            // same reasoning underlies the --cache-mates option which improves performance (ie. speed) in "seeking" mode.
            const int mateExtractorWindowSize = 500;
            auto mateGenomicRegion = GenomicRegion(mateContigId, mateStart - mateExtractorWindowSize, mateStart + mateExtractorWindowSize + 1);
            boost::optional<FullRead> extractedMate = mateExtractor.extractMate(mateReadId, mateGenomicRegion);
            if (extractedMate == boost::none) {
                // The mate isn't in the file (extractMate logs it), so analyze the read on its own, as seeking mode
                // does when it fails to recover a mate
                offerSingleEndedRead(fullRead);
                continue;
            }
            unpairedReadsCache.emplace(fullRead.r.fragmentId(), std::move(*extractedMate));
        }

        // get the mate of the current read from the unpairedReadsCache
        // TODO make the unpaired read cache keep both the read and the mate for far away mates? or skip reads where mate overlaps locus but read doesn't?
        auto unpairedReadIter = unpairedReadsCache.find(fullRead.r.fragmentId());
        if (unpairedReadIter == unpairedReadsCache.end())
        {
            if (isMateFarAway) {
                spdlog::error("Mate not found in unpairedReadsCache even though it is far away from the read");
            }
            // here the mate is < farAwayMateDistanceThreshold away, so we can wait for the read position to reach it
            // and all active locusDescriptions that contain this read will still be in the locusIndicesCollectingReads
            // list so this read and its mate will be added to their LocusCaches when the mate is reached. If the stream
            // passes the mate's position without reaching it (including a mate to the left of the read, which was not
            // streamed), offerReadsWhoseMateWasNotStreamed adds this read on its own instead.
            unpairedReadsByMatePosition.emplace(mateContigId, mateStart, fullRead.r.fragmentId());
            unpairedReadsCache.emplace(fullRead.r.fragmentId(), std::move(fullRead));
            continue;
        }

        FullRead fullMate = std::move(unpairedReadIter->second);
        unpairedReadsCache.erase(unpairedReadIter);

        // Both the read & mate are now available, so recompute readEnd/mateEnd from their ACTUAL sequence
        // lengths (the readEnd/mateEnd above used the genome-wide typicalReadLength estimate). typicalReadLength
        // is a constant seeded once at startup (max over the first primary reads) and is deliberately NOT grown
        // here, so the cache-admission and locus-activation decisions are thread-count-independent.
        const int readSequenceLength = (int) fullRead.r.sequence().length();
        if (readSequenceLength != typicalReadLength) {
            readEnd = readStart + readSequenceLength;
        }
        const int mateSequenceLength = (int) fullMate.r.sequence().length();
        if (mateSequenceLength != typicalReadLength) {
            mateEnd = mateStart + mateSequenceLength;
        }

        // add the read pair to every active locus whose window fully contains the read or its mate
        offerFragment(fullRead, &fullMate, [&](const LocusDescription& locusDescription) {
            return doesAcontainB(
                       locusDescription.locusContigIndex(), locusDescription.locusAndFlanksStart(),
                       locusDescription.locusAndFlanksEnd(), readContigId, readStart, readEnd)
                || doesAcontainB(
                       locusDescription.locusContigIndex(), locusDescription.locusAndFlanksStart(),
                       locusDescription.locusAndFlanksEnd(), mateContigId, mateStart, mateEnd);
        });

        // TODO clean up locusCaches and mateExtractorCache?
        // every 500 bases, process and then destroy caches that are kExtensionLength to the left of the current read

        processReadyLoci();

        if (nextLocusIndexToAnalyze >= catalogEnd) {
            // done processing the locusDescriptionCatalog
            break;
        }
    }

    // EOF reached. No parked read's mate can arrive now, so add those reads on their own while their loci still
    // collect reads. Then drain any loci that were still in flight so they appear in the output rather than
    // being silently dropped — both loci still collecting reads, and catalog loci the read stream never reached.
    offerReadsWhoseMateWasNotStreamed(std::numeric_limits<int32_t>::max(), 0);
    locusIndicesCollectingReads.clear();
    while (nextLocusDescriptionIndex < catalogEnd) {
        ++nextLocusDescriptionIndex;
        if (showProgress) { ++(*progressBar); }
    }
    processReadyLoci();

    reference.clearContigCache();

    if (showProgress) {
        spdlog::info("Writing JSON and VCF output files");
    }

    jsonWriter.close();
    vcfWriter.close();

    GenotypingCounts callCounts;
    callCounts.fast = fastGenotypedCount;
    callCounts.full = fullGenotypedCount;
    callCounts.skipped = skippedCount;
    callCounts.zeroCoverage = zeroCoverageCount;
    // The genotyping summary is logged once by the orchestrator (htsLowMemStreamingSampleAnalysis) after this
    // returns -- in whole-catalog mode from the counts filled here, in --threads >1 mode from the summed per-worker
    // tallies -- so it always prints exactly once at the end, independent of showProgress (the per-contig progress
    // gate). This call only accumulates its tallies into the caller's counts.
    counts.fast += callCounts.fast;
    counts.full += callCounts.full;
    counts.skipped += callCounts.skipped;
    counts.zeroCoverage += callCounts.zeroCoverage;
}



void htsLowMemStreamingSampleAnalysis(
    LocusDescriptionCatalog& locusDescriptionCatalog,
    const ProgramParameters& programParams,
    Reference& reference,
    BamletWriterPtr bamletWriter,
    std::time_t startedEpoch,
    const std::string& commandLine)
{
    const int threadCount = std::max(1, programParams.threadCount);
    // Written into the final JSON output, by its writer when there is one, or by the merge of the per-contig temp
    // files, which leave RunInfo out.
    const std::string runInfoJson = formatAsTopLevelValue(buildRunInfoRecord(programParams.analysisMode(),
        programParams.genotypingApproach(), threadCount, commandLine, programParams.genotypeQualityModel().get()));

    // The contigs the VCF header declares. Taken before --resume drops the finished loci from the catalog,
    // so every temp file and every resumed run declares the same ones.
    const std::set<int32_t> vcfHeaderContigs = contigsWithLoci(locusDescriptionCatalog);

    // --resume: pick up where an interrupted run left off. This runs before anything else, because it
    // filters the catalog down to the loci that still need genotyping and cuts the per-contig temp files the
    // end-of-run merge consumes back to their last finished locus. See io/ResumeCheckpoint.hh.
    const std::string outputPrefix = programParams.outputPaths().outputPrefix();
    const std::string runSignature = buildRunSignature(programParams);
    std::map<int32_t, ResumedContig> resumedContigs;
    bool resumedFromCheckpoint = false;

    if (programParams.resume() && resumeCheckpointExists(outputPrefix))
    {
        try
        {
            const std::string mismatch
                = describeSignatureMismatch(runSignature, readCheckpointRunSignature(outputPrefix));
            if (!mismatch.empty())
            {
                // Deliberately fatal rather than a silent restart: quietly discarding the checkpoint would
                // throw away a whole interrupted run because of, say, a mistyped catalog path.
                throw std::runtime_error(
                    "--resume: the existing checkpoint was written by a different run (" + mismatch + "). Delete "
                    + processedLociPath(outputPrefix)
                    + " to start over, or use a different --output-prefix.");
            }

            const std::size_t catalogSizeBeforeResume = locusDescriptionCatalog.size();
            ResumeLoadResult loaded
                = loadResumeCheckpoint(
                    outputPrefix, programParams.sample(), reference.contigInfo(), locusDescriptionCatalog);
            removeCompletedLoci(locusDescriptionCatalog, loaded.doneLocusIds);
            resumedContigs = std::move(loaded.resumedContigs);
            resumedFromCheckpoint = true;

            spdlog::info("Resuming: {} of {} loci were already genotyped, {} remaining",
                add_commas_at_thousands(catalogSizeBeforeResume - locusDescriptionCatalog.size()),
                add_commas_at_thousands(catalogSizeBeforeResume),
                add_commas_at_thousands(locusDescriptionCatalog.size()));
        }
        catch (const ResumeCheckpointCorruptError& e)
        {
            // Unparseable, as opposed to belonging to a different run: there is nothing to preserve, so
            // start over. The checkpoint writer below truncates the list, and every temp file is rewritten.
            spdlog::warn("Ignoring the existing checkpoint files and starting from the beginning: {}", e.what());
        }
    }

    std::unique_ptr<ResumeCheckpointWriter> checkpointWriter;
    if (programParams.resume())
    {
        spdlog::info("Resume is enabled: finished loci are listed in {}", processedLociPath(outputPrefix));
        checkpointWriter = std::make_unique<ResumeCheckpointWriter>(
            outputPrefix, runSignature, resumedFromCheckpoint, programParams.abortAfterLoci());
    }

    // Every locus may already be done, in which case there is nothing left to genotype and the run goes
    // straight to merging the resumed temp files into the final output.
    const bool nothingLeftToGenotype = locusDescriptionCatalog.empty();

    //initialize the genomeQuery object
    auto genomeQuery = std::make_unique<GenomeQueryCollection>(locusDescriptionCatalog);

    // initialize the mateExtractor for caching far-away mates
    //
    // NOTE: Whatever the catalog size, this mode does a two-pass traversal of the bam/cram file.
    // On the first pass, it reads every contig from start to finish, looking for read pairs where mates are
    // aligned far away from each other. It caches the mates near catalog loci in memory within the mateExtractor.
    // On the second pass, it performs the core ExpansionHunter analysis, reading only the regions around the loci (see
    // perContigGenotypingSlices), and seeking elsewhere in the file only for a distant mate that is not in the cache
    // (e.g. one missing from the file). Only a resumed run with nothing left to genotype skips the first pass.
    // There is a trade-off where increasing the farAwayMateDistanceThreshold will reduce memory requirements of the
    // "prepare cache" step. The downside is that it may increase memory requirements during the main
    // traversal because it will lead to a larger active region which extends from the start of the flank of the
    // nearest-to-the-left locusDescription (eg. L) minus farAwayMateDistanceThreshold to the the start of the current
    // read, (eg. (current read position - (L.locusAndFlanksStart - farAwayMateDistanceThreshold))

    const int farAwayMateDistanceThreshold = 1000;  // base pairs
    const InputPaths& inputPaths = programParams.inputPaths();

    // Phase 0: seed a single genome-wide typicalReadLength and build the far-away-mate admission predicate
    // from the FULL catalog (so the prepass predicate is a superset of every per-contig genotyping predicate).
    const int typicalReadLength = probeTypicalReadLength(inputPaths);
    const ReferenceContigInfo& contigInfo = reference.contigInfo();

    // --threads 1: serial whole-file far-away-mate prepass, then a single analysis pass over the regions around
    // the loci, writing straight to the final JSON/VCF — no temp files, no merge, no cache freeze.
    // This IS the golden serial baseline whose records every higher thread count must reproduce byte-for-byte.
    // --resume checkpoints through the per-contig temp files, so --threads 1 --resume takes the per-contig
    // path below instead, with a single worker.
    if (threadCount == 1 && !programParams.resume())
    {
        htshelpers::MateExtractor mateExtractor(
            inputPaths.htsFile(), inputPaths.htsIndexFile(), inputPaths.reference(), true, farAwayMateDistanceThreshold);
        // Whole-file streamers use all decompression threads, and the prepass validates the read file's contig
        // order against the reference FASTA globally.
        const unsigned htsDecompressionThreads = std::min(threadCount, 12);
        size_t prepassReadCount = 0;
        spdlog::info("Caching read pairs with distant mates");
        {
            htshelpers::HtsFileStreamer prepassStreamer(
                inputPaths.htsFile(), inputPaths.reference(), htsDecompressionThreads);
            prepassReadCount = prepareCache(reference, *genomeQuery, mateExtractor.localCache(),
                farAwayMateDistanceThreshold, typicalReadLength, prepassStreamer);
        }
        spdlog::info(
            "Added {} reads to the mate cache", add_commas_at_thousands(mateExtractor.localCache().size()));

        IterativeJsonWriter jsonWriter(programParams.sample(), reference.contigInfo(), programParams.outputPaths().json(), programParams.copyCatalogFields(), programParams.genotypeQualityModel().get(), startedEpoch, runInfoJson);
        IterativeVcfWriter vcfWriter(
            programParams.sample().id(), reference, vcfHeaderContigs, programParams.outputPaths().vcf());
        GenotypingCounts counts;  // filled by doTheAnalysis; the summary is logged here, always, after it returns
        std::vector<GenomicRegion> regions;
        for (const ContigGenotypingSlice& slice : perContigGenotypingSlices(locusDescriptionCatalog, contigInfo,
                 farAwayMateDistanceThreshold, maxGapBetweenRegions(inputPaths, contigInfo, prepassReadCount)))
        {
            regions.insert(regions.end(), slice.regions.begin(), slice.regions.end());
        }
        htshelpers::HtsFileStreamer readStreamer(
            inputPaths.htsFile(), inputPaths.reference(), inputPaths.htsIndexFile(), htsDecompressionThreads);
        readStreamer.setRegions(std::move(regions));
        doTheAnalysis(programParams, reference, locusDescriptionCatalog, 0, locusDescriptionCatalog.size(),
                      *genomeQuery, mateExtractor, bamletWriter, farAwayMateDistanceThreshold, typicalReadLength,
                      jsonWriter, vcfWriter, counts, nullptr, readStreamer, /*showProgress=*/true);
        logGenotypingSummary(programParams, counts);
        return;
    }

    const int numContigs = std::max(1, contigInfo.numContigs());

    // PARALLEL PREPASS (--threads > 1, or --resume): T workers claim whole contigs one at a time from a shared
    // longest-first queue (the prepass scans EVERY contig because a cross-contig mate makes any contig a
    // potential mate home) and read each via the index, inserting far-away mates into a PRIVATE per-worker
    // shard cache — no shared writes, no locks. The shards are key-disjoint (each read's single primary alignment is
    // streamed by exactly one worker), so after every worker joins they are copied into one immutable cache
    // on the main thread by MateCache::mergeShards (which throws on the never-expected duplicate key).
    // A resumed run with nothing left to genotype skips the prepass: there are no loci for it to find
    // mates for, and its whole-file scan is the most expensive part of an otherwise empty run.
    const int prepassWorkerCount = nothingLeftToGenotype ? 0 : std::min(threadCount, numContigs);
    if (threadCount > 1 && ehunter::isURL(inputPaths.htsFile()) && !htshelpers::hasCramExtension(inputPaths.htsFile()))
    {
        // For URL input paths, download the index once on the main thread before spawning workers: htslib has no
        // protection against multiple threads concurrently writing the same local remote-index cache file. htslib
        // doesn't cache a remote CRAM index (each reader downloads its own copy), so there's nothing to preload then.
        (void)htshelpers::HtsFileSeeker(inputPaths.htsFile(), inputPaths.htsIndexFile(), inputPaths.reference());
    }
    std::vector<htshelpers::MateCache> prepassShards(prepassWorkerCount);
    std::vector<size_t> prepassReadCounts(prepassWorkerCount);
    if (prepassWorkerCount > 0)
    {
        spdlog::info("Caching read pairs with distant mates");
        // Dispatch contigs dynamically in descending contig-length order (longest-processing-time-first)
        // so large contigs (chr1, chr2, ...) start immediately and small contigs fill the tail cleanly.
        std::vector<int32_t> prepassContigOrder(contigInfo.numContigs());
        for (int32_t c = 0; c < contigInfo.numContigs(); ++c)
        {
            prepassContigOrder[c] = c;
        }
        std::sort(prepassContigOrder.begin(), prepassContigOrder.end(),
            [&contigInfo](int32_t a, int32_t b) {
                const int64_t sizeA = contigInfo.getContigSize(a);
                const int64_t sizeB = contigInfo.getContigSize(b);
                return sizeA != sizeB ? sizeA > sizeB : a < b;
            });

        runWorkQueue(prepassWorkerCount, prepassContigOrder.size(), "Prepass", [&](int w, const auto& claimNext) {
            htshelpers::HtsFileStreamer workerStreamer(
                inputPaths.htsFile(), inputPaths.reference(), inputPaths.htsIndexFile(), 1u);
            size_t idx = 0;
            while (claimNext(idx))
            {
                const int32_t c = prepassContigOrder[idx];
                workerStreamer.setRegions({ GenomicRegion(c, 0, contigInfo.getContigSize(c)) });
                prepassReadCounts[w] += prepareCache(reference, *genomeQuery, prepassShards[w],
                    farAwayMateDistanceThreshold, typicalReadLength, workerStreamer);
            }
        });
    }

    // Prepass is complete; free the full-catalog interval trees and genome mask before spawning genotyping workers.
    genomeQuery.reset();

    // Freeze: copy the disjoint shards into one immutable cache on the main thread (happens-after every
    // prepass join via LargeStackThread::join), then publish it read-only to the genotyping workers by value.
    std::vector<htshelpers::MateCache*> shardPtrs;
    shardPtrs.reserve(prepassShards.size());
    for (htshelpers::MateCache& shard : prepassShards)
    {
        shardPtrs.push_back(&shard);
    }
    std::shared_ptr<const htshelpers::MateCache> frozenCache = htshelpers::MateCache::mergeShards(shardPtrs);
    spdlog::info("Added {} reads to the mate cache", add_commas_at_thousands(frozenCache->size()));

    // PARALLEL GENOTYPING (--threads > 1, or --resume): split the position-sorted catalog into one slice per
    // loci-bearing contig, genotype each on a queue-fed worker (its own FastaReference / MateExtractor
    // over the frozen cache / region-restricted streamer) into a per-contig temp JSON+VCF, then merge the temps
    // in ascending-contig-index order. The records are byte-identical to the threadCount==1 direct-write path
    // (with -z only after decompression: the merge writes BGZF blocks where --threads 1 writes one gzip stream): each
    // contig's loci go into one temp file in catalog order, the same order the
    // single whole-catalog sweep uses, and the temps are concatenated in contig (== coordinate) order.
    const std::vector<ContigGenotypingSlice> slices =
        perContigGenotypingSlices(locusDescriptionCatalog, contigInfo, farAwayMateDistanceThreshold,
            maxGapBetweenRegions(inputPaths, contigInfo,
                std::accumulate(prepassReadCounts.begin(), prepassReadCounts.end(), size_t(0))));

    // Contigs to merge: those with loci left to genotype, plus those whose temp files a --resume kept from
    // the interrupted run (a contig whose loci are all finished has no slice, but its records still belong
    // in the output). Every catalog locus is in one of the two, so this is never empty. Ascending order
    // keeps the merge in coordinate order.
    std::vector<int32_t> mergeContigIndices;
    mergeContigIndices.reserve(slices.size() + resumedContigs.size());
    for (const ContigGenotypingSlice& slice : slices)
    {
        mergeContigIndices.push_back(slice.contigIndex);
    }
    for (const auto& contigIndexAndResumed : resumedContigs)
    {
        mergeContigIndices.push_back(contigIndexAndResumed.first);
    }
    std::sort(mergeContigIndices.begin(), mergeContigIndices.end());
    mergeContigIndices.erase(
        std::unique(mergeContigIndices.begin(), mergeContigIndices.end()), mergeContigIndices.end());

    std::vector<std::string> jsonPaths;
    std::vector<std::string> vcfPaths;
    jsonPaths.reserve(mergeContigIndices.size());
    vcfPaths.reserve(mergeContigIndices.size());
    for (int32_t contigIndex : mergeContigIndices)
    {
        jsonPaths.push_back(contigTempJsonPath(outputPrefix, contigIndex));
        vcfPaths.push_back(contigTempVcfPath(outputPrefix, contigIndex));
    }

    // Remove the per-contig temp files on any exit path (success or exception). Ignores ENOENT. Under
    // --resume the temp files are the checkpoint, so they are kept when the run fails, and removal is only
    // enabled once the final output is complete.
    struct TempFileRemover
    {
        const std::vector<std::string>& jsonPaths;
        const std::vector<std::string>& vcfPaths;
        bool enabled;
        ~TempFileRemover()
        {
            if (!enabled)
            {
                return;
            }
            for (const std::vector<std::string>* paths : { &jsonPaths, &vcfPaths })
            {
                for (const std::string& path : *paths)
                {
                    if (std::remove(path.c_str()) != 0 && errno != ENOENT)
                    {
                        spdlog::warn("Could not remove temporary file {}", path);
                    }
                }
            }
        }
    } tempFileRemover{ jsonPaths, vcfPaths, !programParams.resume() };

    // Genotype the per-contig slices on a dynamic work queue ordered by descending locus count, then contig
    // length, then contig index: each slice is claimed by exactly one worker via an atomic index and writes only
    // its own contig's temp files (distinct paths → no file contention). Final merge walks mergeContigIndices in
    // ascending contig order, so the merged records are in the same order as with --threads 1 regardless of
    // slice completion order. Each worker reuses a single FastaReference,
    // MateExtractor (over the shared read-only frozenCache), and region-mode HtsFileStreamer across its slices.
    std::vector<size_t> orderedSliceIndices(slices.size());
    for (size_t i = 0; i < slices.size(); ++i)
    {
        orderedSliceIndices[i] = i;
    }
    std::sort(orderedSliceIndices.begin(), orderedSliceIndices.end(),
        [&slices, &contigInfo](size_t a, size_t b) {
            const size_t lociA = slices[a].catalogEnd - slices[a].catalogBegin;
            const size_t lociB = slices[b].catalogEnd - slices[b].catalogBegin;
            if (lociA != lociB)
            {
                return lociA > lociB;
            }
            const int64_t sizeA = contigInfo.getContigSize(slices[a].contigIndex);
            const int64_t sizeB = contigInfo.getContigSize(slices[b].contigIndex);
            return sizeA != sizeB ? sizeA > sizeB : slices[a].contigIndex < slices[b].contigIndex;
        });

    const int workerCount = std::min(threadCount, static_cast<int>(slices.size()));
    std::vector<GenotypingCounts> workerCounts(workerCount);  // per-worker tallies, summed after join
    // A worker failure is rethrown after all joins, so no merge runs on partial output.
    runWorkQueue(workerCount, orderedSliceIndices.size(), "Genotyping", [&](int w, const auto& claimNext) {
        FastaReference workerReference(inputPaths.reference(), contigInfo);
        htshelpers::MateExtractor workerMateExtractor(inputPaths.htsFile(), inputPaths.htsIndexFile(),
            inputPaths.reference(), true, frozenCache, farAwayMateDistanceThreshold);
        htshelpers::HtsFileStreamer workerStreamer(
            inputPaths.htsFile(), inputPaths.reference(), inputPaths.htsIndexFile(), 1u);

        size_t qIdx = 0;
        while (claimNext(qIdx))
        {
            const ContigGenotypingSlice& slice = slices[orderedSliceIndices[qIdx]];
            GenomeQueryCollection subsetGenomeQuery(
                locusDescriptionCatalog, slice.catalogBegin, slice.catalogEnd);
            // resumedContigs is const from here on, so this concurrent read needs no synchronization.
            const auto resumedContig = resumedContigs.find(slice.contigIndex);
            const bool appendToResumedContig = resumedContig != resumedContigs.end();
            IterativeJsonWriter jsonWriter(programParams.sample(), workerReference.contigInfo(),
                contigTempJsonPath(outputPrefix, slice.contigIndex), programParams.copyCatalogFields(),
                programParams.genotypeQualityModel().get(), startedEpoch, "",
                appendToResumedContig ? JsonOutputMode::kAppendAfterHeader : JsonOutputMode::kTruncate,
                appendToResumedContig && resumedContig->second.hasJsonRecords);
            IterativeVcfWriter vcfWriter(programParams.sample().id(), workerReference, vcfHeaderContigs,
                contigTempVcfPath(outputPrefix, slice.contigIndex),
                appendToResumedContig ? VcfOutputMode::kAppendAfterHeader : VcfOutputMode::kTruncate);
            workerStreamer.setRegions(slice.regions);
            doTheAnalysis(programParams, workerReference, locusDescriptionCatalog,
                slice.catalogBegin, slice.catalogEnd, subsetGenomeQuery,
                workerMateExtractor, bamletWriter, farAwayMateDistanceThreshold, typicalReadLength,
                jsonWriter, vcfWriter, workerCounts[w], checkpointWriter.get(), workerStreamer,
                /*showProgress=*/false);
        }
    });

    // A contig whose loci were all finished before the interruption has a temp file kept from the
    // interrupted run but no genotyping slice, so no worker opened and closed it. Close it here (appending
    // the RunStats footer the writers normally add) so the merge sees a complete document.
    for (const auto& contigIndexAndResumed : resumedContigs)
    {
        const int32_t contigIndex = contigIndexAndResumed.first;
        const bool hasSlice = std::any_of(slices.begin(), slices.end(),
            [contigIndex](const ContigGenotypingSlice& slice) { return slice.contigIndex == contigIndex; });
        if (hasSlice)
        {
            continue;
        }
        IterativeJsonWriter jsonWriter(programParams.sample(), reference.contigInfo(),
            contigTempJsonPath(outputPrefix, contigIndex), programParams.copyCatalogFields(),
            programParams.genotypeQualityModel().get(), startedEpoch, "", JsonOutputMode::kAppendAfterHeader,
            contigIndexAndResumed.second.hasJsonRecords);
        IterativeVcfWriter vcfWriter(programParams.sample().id(), reference, vcfHeaderContigs,
            contigTempVcfPath(outputPrefix, contigIndex), VcfOutputMode::kAppendAfterHeader);
        // Closed explicitly rather than left to the destructors, which have to swallow a write failure: the
        // merge below would otherwise treat a truncated temp as a complete document.
        jsonWriter.close();
        vcfWriter.close();
    }

    spdlog::info("Merging {} per-contig output files into final JSON and VCF", jsonPaths.size());

    // RunStats is built only now, once all genotyping has finished, so its Completed time is the true end of the
    // run rather than one worker's local finish time.
    mergeRegionJsonFiles(programParams.outputPaths().json(), jsonPaths, runInfoJson,
        formatAsTopLevelValue(buildRunStatsRecord(startedEpoch, true)), threadCount);
    mergeRegionVcfFiles(programParams.outputPaths().vcf(), vcfPaths, threadCount);
    if (programParams.resume())
    {
        // The final output is complete, so the checkpoint can go: the processed-loci list first, then the
        // temp files (tempFileRemover, on leaving this function). Interrupted in between, this leaves only
        // temp files, which the next run overwrites, rather than a list whose loci would all be redone.
        const std::string checkpointPath = processedLociPath(outputPrefix);
        if (std::remove(checkpointPath.c_str()) != 0 && errno != ENOENT)
        {
            spdlog::warn("Could not remove checkpoint file {}", checkpointPath);
        }
        tempFileRemover.enabled = true;
    }

    // One run-wide summary (each per-contig worker call stayed silent; sum their tallies here).
    GenotypingCounts aggregateCounts;
    for (const GenotypingCounts& workerTally : workerCounts)
    {
        aggregateCounts.fast += workerTally.fast;
        aggregateCounts.full += workerTally.full;
        aggregateCounts.skipped += workerTally.skipped;
        aggregateCounts.zeroCoverage += workerTally.zeroCoverage;
    }
    logGenotypingSummary(programParams, aggregateCounts);
}

}
