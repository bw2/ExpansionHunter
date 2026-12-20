//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Egor Dolzhenko <edolzhenko@illumina.com>,
//         Chris Saunders <csaunders@illumina.com>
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

#include "sample/HtsSeekingSampleAnalysis.hh"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <functional>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <boost/functional/hash.hpp>
#include <boost/optional.hpp>

// clang-format off
// Note that spdlog.h must be included before ostr.h
#include "spdlog/spdlog.h"
#include "spdlog/fmt/ostr.h"
// clang-format on

#include "core/Read.hh"
#include "core/ReadPairs.hh"
#include "core/WorkerThreads.hh"
#include "locus/LocusAnalyzer.hh"
#include "locus/OfftargetRegionDiscovery.hh"
#include "sample/AnalyzerFinder.hh"
#include "sample/HtsFileSeeker.hh"
#include "sample/HtsLowMemStreamingHelpers.hh"
#include "sample/MateExtractor.hh"

using boost::optional;
using ehunter::htshelpers::HtsFileSeeker;
using ehunter::locus::LocusAnalyzer;
using std::ostream;
using std::string;
using std::unique_ptr;
using std::unordered_map;
using std::vector;

namespace ehunter
{

namespace
{

vector<GenomicRegion>
combineRegions(const vector<GenomicRegion>& targetRegions, const vector<GenomicRegion>& offtargetRegions)
{
    vector<GenomicRegion> combinedRegions(targetRegions);
    combinedRegions.insert(combinedRegions.end(), offtargetRegions.begin(), offtargetRegions.end());
    return combinedRegions;
}

bool checkIfMatesWereMappedNearby(const LinearAlignmentStats& alignmentStats)
{
    const int kMaxMateDistance = 1000;
    if ((alignmentStats.chromId == alignmentStats.mateChromId)
        && (std::abs(alignmentStats.pos - alignmentStats.matePos) < kMaxMateDistance))
    {
        return true;
    }
    return false;
}

bool addMateToRegionIfNearby(
    GenomicRegion& mateGenomicRegion, const ReadId& readId, htshelpers::MateRegionToRecover& mateRegionToRecover)
{
    const int maxDistance = 2000;
    bool isNearby = mateRegionToRecover.genomicRegion.distance(mateGenomicRegion) < maxDistance;

    ReadId mateReadId(readId.fragmentId(),
        (readId.mateNumber() == MateNumber::kFirstMate) ? MateNumber::kSecondMate : MateNumber::kFirstMate);

    if (isNearby) {
        mateRegionToRecover.genomicRegion = GenomicRegion(
            mateRegionToRecover.genomicRegion.contigIndex(),
            std::min(mateRegionToRecover.genomicRegion.start(), mateGenomicRegion.start()),
            std::max(mateRegionToRecover.genomicRegion.end(), mateGenomicRegion.end()));

        mateRegionToRecover.mateReadIds.emplace(mateReadId);
    }

    return isNearby;
}

// Whether to recover the far-away mate of a read collected without it. A primary mate that overlaps one of the locus's
// regions is collected with the read, so the pair gets the read's own region type. An off-target pair counts only when
// each read is an in-repeat read (IrrPairFinder::check), so the mate of a read that isn't one is not recovered. Such
// mates often sit in satellite pileups, where one lookup can read hundreds of thousands of reads (at TNRC6A's TTTCA
// off-target region in one genome, 303 of 304 lookups were for reads that aren't in-repeat reads). Motif composition,
// whose own test for off-target reads is looser, gets only the off-target pairs recovered this way.
bool shouldRecoverMate(
    const FullRead& read, const vector<unique_ptr<LocusAnalyzer>>& locusAnalyzers,
    const AnalyzerFinder& analyzerFinder)
{
    for (const AnalyzerBundle& bundle :
         analyzerFinder.query(read.s.chromId, read.s.pos, read.s.pos + read.r.sequence().length()))
    {
        const auto& irrPairFinder = locusAnalyzers[bundle.locusIndex]->irrPairFinder();
        if (bundle.regionType == locus::RegionType::kTarget || !irrPairFinder
            || irrPairFinder->isInrepeatRead(read.r.sequence()))
        {
            return true;
        }
    }
    return false;
}

// Recovers the far-away mate of each read in `readPairs` collected without it, for the reads `shouldRecover` accepts
void recoverMates(
    htshelpers::MateExtractor& mateExtractor, FullReadPairs& readPairs,
    const std::function<bool(const FullRead&)>& shouldRecover)
{

    // compute a vector of MateRegionToRecover structs, each of which represents a GenomicRegion + a vector of
    // ReadIds that need to be recovered from that region.
    vector<htshelpers::MateRegionToRecover> mateRegionsToRecover;

    for (auto& fragmentIdAndReadPair : readPairs)
    {
        FullReadPair& readPair = fragmentIdAndReadPair.second;

        if (readPair.numMatesSet() == 2)
        {
            continue;
        }

        const FullRead& read = readPair.firstMate ? *readPair.firstMate : *readPair.secondMate;

        if (checkIfMatesWereMappedNearby(read.s) || !shouldRecover(read)) {
            continue;
        }

        const int32_t mateContigIndex = read.s.isMateMapped ? read.s.mateChromId : read.s.chromId;
        const int32_t matePos = read.s.isMateMapped ? read.s.matePos : read.s.pos;

        // check if mate is close to other mates so they can be fetched together
        bool foundNearbyRegion = false;
        for (auto& mateRegionToRecover : mateRegionsToRecover) {
            GenomicRegion mateGenomicRegion = GenomicRegion(mateContigIndex, matePos, matePos + read.r.sequence().length());

            if (addMateToRegionIfNearby(mateGenomicRegion, read.r.readId(), mateRegionToRecover)) {
                foundNearbyRegion = true;
                break;
            }
        }
        if (!foundNearbyRegion) {
            // create a new entry in mateRegionsToRecover
            GenomicRegion mateGenomicRegion = GenomicRegion(mateContigIndex, matePos, matePos + read.r.sequence().length());
            htshelpers::MateRegionToRecover newMateRegionToRecover = { mateGenomicRegion, std::unordered_set<ReadId, boost::hash<ReadId>>() };
            addMateToRegionIfNearby(mateGenomicRegion, read.r.readId(), newMateRegionToRecover);

            mateRegionsToRecover.push_back(newMateRegionToRecover);
        }
    }

    // fetch mates for the regions
    for (auto& mateRegionToRecover : mateRegionsToRecover) {
        for (auto& mate : mateExtractor.extractMates(mateRegionToRecover)) {
            readPairs.AddMateToExistingRead(mate);
        }
    }
}


FullReadPairs collectCandidateReads(
    const vector<GenomicRegion>& targetRegions, const vector<GenomicRegion>& offtargetRegions,
    HtsFileSeeker& htsFileSeeker, htshelpers::MateExtractor& mateExtractor,
    const vector<unique_ptr<LocusAnalyzer>>& locusAnalyzers, const AnalyzerFinder& analyzerFinder)
{
    vector<GenomicRegion> regionsWithReads = combineRegions(targetRegions, offtargetRegions);
    FullReadPairs readPairs;

    for (const auto& regionWithReads : regionsWithReads)
    {
        const int numReadsBeforeCollection = readPairs.NumReads();
        htsFileSeeker.setRegion(regionWithReads);
        while (htsFileSeeker.trySeekingToNextPrimaryAlignment())
        {
            LinearAlignmentStats alignmentStats;
            Read read = htsFileSeeker.decodeRead(alignmentStats);
            if (alignmentStats.isPaired)
            {
                FullRead fullRead(std::move(read), std::move(alignmentStats));
                readPairs.Add(std::move(fullRead));
            }
            else
            {
                spdlog::warn("Skipping {} because it is unpaired", read.readId().toString());
            }
        }
        const int numReadsCollected = readPairs.NumReads() - numReadsBeforeCollection;
        spdlog::debug("Collected {} reads from {}", numReadsCollected, regionWithReads.toString());
    }

    const int numReadsBeforeRecovery = readPairs.NumReads();
    recoverMates(mateExtractor, readPairs, [&](const FullRead& read) {
        return shouldRecoverMate(read, locusAnalyzers, analyzerFinder);
    });
    const int numReadsAfterRecovery = readPairs.NumReads() - numReadsBeforeRecovery;
    spdlog::debug("Recovered {} reads", numReadsAfterRecovery);

    return readPairs;
}

GenomicRegion alignedRegion(const FullRead& read)
{
    return GenomicRegion(read.s.chromId, read.s.pos, read.s.pos + static_cast<int64_t>(read.r.sequence().length()));
}

bool overlapsAny(const GenomicRegion& region, const vector<GenomicRegion>& regions)
{
    return std::any_of(regions.begin(), regions.end(), [&](const GenomicRegion& other) {
        return region.contigIndex() == other.contigIndex() && region.start() < other.end()
            && other.start() < region.end();
    });
}

// The seeds of off-target region discovery among a locus's read pairs: the alignments of the far-away mates of reads in
// the locus's target regions, when those mates are in-repeat reads
vector<GenomicRegion> findDiscoverySeeds(
    const vector<const FullReadPair*>& locusReadPairs, const vector<GenomicRegion>& targetRegions,
    const locus::IrrPairFinder& irrPairFinder)
{
    vector<GenomicRegion> seeds;
    const auto addSeedIfFarMateIsInrepeatRead = [&](const FullRead& anchor, const FullRead& farMate) {
        if (overlapsAny(alignedRegion(anchor), targetRegions) && farMate.s.isMapped
            && irrPairFinder.isInrepeatRead(farMate.r.sequence()))
        {
            seeds.push_back(alignedRegion(farMate));
        }
    };
    for (const FullReadPair* readPair : locusReadPairs)
    {
        if (readPair->numMatesSet() == 2 && !checkIfMatesWereMappedNearby(readPair->firstMate->s))
        {
            addSeedIfFarMateIsInrepeatRead(*readPair->firstMate, *readPair->secondMate);
            addSeedIfFarMateIsInrepeatRead(*readPair->secondMate, *readPair->firstMate);
        }
    }
    return seeds;
}

// The rate of mapped read starts per base in the `flankLength` bases on each side of `variantsRegion` (the locus's
// variants), from the locus's reads
double computeFlankReadStartsPerBase(
    const vector<const FullReadPair*>& locusReadPairs, const GenomicRegion& variantsRegion, int64_t flankLength)
{
    const int64_t leftFlankStart = std::max<int64_t>(0, variantsRegion.start() - flankLength);
    const auto startsInFlank = [&](const std::optional<FullRead>& read) {
        return read && read->s.isMapped && read->s.chromId == variantsRegion.contigIndex()
            && ((leftFlankStart <= read->s.pos && read->s.pos < variantsRegion.start())
                || (variantsRegion.end() <= read->s.pos && read->s.pos < variantsRegion.end() + flankLength));
    };
    int numReadsStartingInFlanks = 0;
    for (const FullReadPair* readPair : locusReadPairs)
    {
        numReadsStartingInFlanks += startsInFlank(readPair->firstMate) + startsInFlank(readPair->secondMate);
    }
    return numReadsStartingInFlanks / static_cast<double>(variantsRegion.start() - leftFlankStart + flankLength);
}

void analyzeReadPair(
    vector<unique_ptr<LocusAnalyzer>>& locusAnalyzers, AnalyzerFinder& analyzerFinder, FullRead& read, FullRead& mate,
    graphtools::AlignerSelector& alignerSelector)
{


    const int64_t readEnd = read.s.pos + read.r.sequence().length();
    const int64_t mateEnd = mate.s.pos + mate.r.sequence().length();
    vector<AnalyzerBundle> analyzers
        = analyzerFinder.query(read.s.chromId, read.s.pos, readEnd, mate.s.chromId, mate.s.pos, mateEnd);

    if (analyzers.empty())
    {
        return;
    }

    assert(analyzers.size() == 1);
    auto& analyzer(analyzers.front());
    processAnalyzerBundleReadPair(
        *locusAnalyzers[analyzer.locusIndex], analyzer.regionType, analyzer.inputType, read.r, mate.r, alignerSelector);
}

void analyzeRead(
    vector<unique_ptr<LocusAnalyzer>>& locusAnalyzers, AnalyzerFinder& analyzerFinder, FullRead& read,
    graphtools::AlignerSelector& alignerSelector)
{
    const int64_t readEnd = read.s.pos + read.r.sequence().length();

    vector<AnalyzerBundle> analyzers = analyzerFinder.query(read.s.chromId, read.s.pos, readEnd);

    if (analyzers.empty())
    {
        return;
    }

    assert(analyzers.size() == 1);
    auto& analyzer(analyzers.front());
    locusAnalyzers[analyzer.locusIndex]->processMates(read.r, nullptr, analyzer.regionType, alignerSelector);
}

// The region type with which processReads gives a read pair, or a lone read, to the locus's analyzer, or boost::none
// when it gives it to no analyzer (for example when no read lies fully inside one of the locus's regions).
boost::optional<locus::RegionType> findRegionTypeGivenToAnalyzer(
    const AnalyzerFinder& analyzerFinder, const FullReadPair& readPair)
{
    vector<AnalyzerBundle> analyzers;
    if (readPair.numMatesSet() == 2)
    {
        const FullRead& read = *readPair.firstMate;
        const FullRead& mate = *readPair.secondMate;
        analyzers = analyzerFinder.query(
            read.s.chromId, read.s.pos, read.s.pos + read.r.sequence().length(), mate.s.chromId, mate.s.pos,
            mate.s.pos + mate.r.sequence().length());
    }
    else
    {
        const FullRead& read = readPair.firstMate ? *readPair.firstMate : *readPair.secondMate;
        analyzers = analyzerFinder.query(read.s.chromId, read.s.pos, read.s.pos + read.r.sequence().length());
    }
    if (analyzers.empty())
    {
        return boost::none;
    }
    return analyzers.front().regionType;
}

void processReads(
    vector<unique_ptr<LocusAnalyzer>>& locusAnalyzers, FullReadPairs& candidateReadPairs,
    AnalyzerFinder& analyzerFinder, graphtools::AlignerSelector& alignerSelector)
{
    for (auto& fragmentIdAndReads : candidateReadPairs)
    {
        auto& readPair = fragmentIdAndReads.second;
        if (readPair.numMatesSet() == 2)
        {
            analyzeReadPair(
                locusAnalyzers, analyzerFinder, *readPair.firstMate, *readPair.secondMate,
                alignerSelector);
        }
        else
        {
            FullRead& read = readPair.firstMate ? *readPair.firstMate : *readPair.secondMate;
            analyzeRead(locusAnalyzers, analyzerFinder, read, alignerSelector);
        }
    }
}

/// \brief Mutable data shared by all worker threads
///
class LocusThreadSharedData
{
public:
    LocusThreadSharedData()
        : isWorkerThreadException(false)
        , locusIndex(0)
    {
    }

    std::atomic<bool> isWorkerThreadException;
    std::atomic<unsigned> locusIndex;
};

/// \brief Data isolated to each locus-processing thread
///
struct LocusThreadLocalData
{
    std::exception_ptr threadExceptionPtr = nullptr;
};

/// \brief Process a series of loci on one thread
///
void processLocus(
    const int threadIndex, const ProgramParameters& programParams,
    const HeuristicParameters& heuristicParams, const RegionCatalog& regionCatalog,
    BamletWriterPtr alignmentWriter, SampleFindings& sampleFindings, LocusThreadSharedData& locusThreadSharedData,
    std::vector<LocusThreadLocalData>& locusThreadLocalDataPool, const ReferenceContigInfo& contigInfo,
    int typicalReadLength)
{
    const InputPaths& inputPaths = programParams.inputPaths();

    LocusThreadLocalData& locusThreadData(locusThreadLocalDataPool[threadIndex]);
    std::string locusId = "Unknown";

    try
    {
        // A reference reader per thread for motif composition (a FastaReference is not safe to share across threads).
        FastaReference reference(inputPaths.reference(), contigInfo);
        HtsFileSeeker htsFileSeeker(inputPaths.htsFile(), inputPaths.htsIndexFile(), inputPaths.reference());
        htshelpers::MateExtractor mateExtractor(inputPaths.htsFile(), inputPaths.htsIndexFile(), inputPaths.reference(), programParams.cacheMates());
        graphtools::AlignerSelector alignerSelector(heuristicParams.alignerType());

        const unsigned size(regionCatalog.size());
        while (true)
        {
            if (locusThreadSharedData.isWorkerThreadException.load())
            {
                return;
            }
            const auto locusIndex(locusThreadSharedData.locusIndex.fetch_add(1));
            if (locusIndex >= size)
            {
                return;
            }

            const auto& locusSpec(regionCatalog[locusIndex]);
            locusId = locusSpec.locusId();

            std::string locusMotif = "";
            const auto& graph = locusSpec.regionGraph();
            for (const auto& variantSpec : locusSpec.variantSpecs()) {
                const int repeatNodeId = static_cast<int>(variantSpec.nodes().front());
                const auto& motif = graph.nodeSeq(repeatNodeId);
                if (locusMotif.length() > 0) {
                    locusMotif += "/";
                }
                locusMotif += motif;
            }

            spdlog::info("Analyzing locus {}: {}", locusIndex + 1, locusId);
            vector<unique_ptr<LocusAnalyzer>> locusAnalyzers;
            auto analyzer(std::make_unique<LocusAnalyzer>(locusSpec, heuristicParams, alignmentWriter,
                                                          programParams.enableAlleleQualityMetrics(),
                                                          programParams.enableConsensusSequences(),
                                                          programParams.enableFlankingVariants(),
                                                          programParams.enableCompressedReadViz()));
            locusAnalyzers.emplace_back(std::move(analyzer));
            sampleFindings[locusIndex] = genotypeLocusWithSeekingModeReads(programParams, locusAnalyzers,
                htsFileSeeker, mateExtractor, alignerSelector, reference, typicalReadLength);
        }
    }
    catch (const std::exception& e)
    {
        locusThreadSharedData.isWorkerThreadException = true;
        locusThreadData.threadExceptionPtr = std::current_exception();

        spdlog::error("Exception caught in thread {} while processing locus: {} : {}", threadIndex, locusId, e.what());
        // Do not re-throw inside a thread's entry point (which invokes std::terminate); the main thread
        // joins all workers and rethrows threadExceptionPtr cleanly.
    }
    catch (...)
    {
        locusThreadSharedData.isWorkerThreadException = true;
        locusThreadData.threadExceptionPtr = std::current_exception();

        spdlog::error("Unknown exception caught in thread {} while processing locus: {}", threadIndex, locusId);
    }
}
}

vector<std::pair<Read, Read>> findReadPairsInDiscoveredOfftargetRegions(
    const LocusAnalyzer& locusAnalyzer, const vector<const FullReadPair*>& locusReadPairs, int64_t flankLength,
    int readLength, const ReferenceContigInfo& contigInfo, HtsFileSeeker& htsFileSeeker,
    htshelpers::MateExtractor& mateExtractor)
{
    const LocusSpecification& locusSpec = locusAnalyzer.locusSpec();
    const locus::IrrPairFinder& irrPairFinder = *locusAnalyzer.offtargetDiscoveryIrrPairFinder();
    const vector<GenomicRegion> seeds
        = findDiscoverySeeds(locusReadPairs, locusSpec.targetReadExtractionRegions(), irrPairFinder);
    const vector<DiscoveredRegion> regions
        = buildDiscoveredRegions(seeds, locusSpec.targetReadExtractionRegions());
    if (regions.empty())
    {
        spdlog::debug("Locus {}: off-target region discovery found {} seeds and no regions", locusSpec.locusId(),
            seeds.size());
        return {};
    }

    // The flanks are on each side of the locus's variants, from the start of the first to the end of the last
    const GenomicRegion& firstVariantRegion = locusSpec.variantSpecs().front().referenceLocus();
    const double flankReadStartsPerBase = computeFlankReadStartsPerBase(locusReadPairs,
        GenomicRegion(firstVariantRegion.contigIndex(), firstVariantRegion.start(),
            locusSpec.variantSpecs().back().referenceLocus().end()),
        flankLength);
    // Pairs already among the locus's reads are left out, so no pair is counted twice
    std::unordered_set<string> locusFragmentIds;
    for (const FullReadPair* readPair : locusReadPairs)
    {
        locusFragmentIds.insert((readPair->firstMate ? readPair->firstMate : readPair->secondMate)->r.fragmentId());
    }

    // Read the regions with the most seeds, skipping any that holds far more reads than the locus's flank coverage
    // predicts. A fragment is attributed to the region it was first found in, for the per-region log lines.
    const size_t numRegionsToRead = std::min<size_t>(regions.size(), kMaxDiscoveredRegions);
    vector<int64_t> numReadsInRegion(numRegionsToRead, 0);
    vector<bool> regionIsTooDeep(numRegionsToRead, false);
    FullReadPairs regionReadPairs;
    unordered_map<string, size_t> regionIndexByFragmentId;
    for (size_t regionIndex = 0; regionIndex != numRegionsToRead; ++regionIndex)
    {
        const GenomicRegion& region = regions[regionIndex].region;
        const int64_t maxReads = maxReadsInDiscoveredRegion(flankReadStartsPerBase, region, readLength);
        vector<FullRead> regionReads;
        htsFileSeeker.setRegion(region);
        while (numReadsInRegion[regionIndex] <= maxReads && htsFileSeeker.trySeekingToNextPrimaryAlignment())
        {
            ++numReadsInRegion[regionIndex];
            LinearAlignmentStats alignmentStats;
            Read read = htsFileSeeker.decodeRead(alignmentStats);
            if (alignmentStats.isPaired && locusFragmentIds.count(read.fragmentId()) == 0)
            {
                regionReads.emplace_back(std::move(read), std::move(alignmentStats));
            }
        }
        regionIsTooDeep[regionIndex] = numReadsInRegion[regionIndex] > maxReads;
        if (!regionIsTooDeep[regionIndex])
        {
            for (FullRead& read : regionReads)
            {
                regionIndexByFragmentId.emplace(read.r.fragmentId(), regionIndex);
                regionReadPairs.Add(std::move(read));
            }
        }
    }
    // As in seeking mode, the far-away mate of an off-target read is looked up only if the read is an in-repeat read
    recoverMates(mateExtractor, regionReadPairs, [&](const FullRead& read) {
        return irrPairFinder.isInrepeatRead(read.r.sequence());
    });

    // A pair counts under the rule AnalyzerFinder applies to fixed OfftargetRegions before processOfftargetMates checks
    // that both reads are in-repeat reads: both reads lie inside the regions, or, if the mates are far apart, one does
    const auto isInsideARegionThatWasRead = [&](const FullRead& read) {
        const GenomicRegion readRegion = alignedRegion(read);
        for (size_t regionIndex = 0; regionIndex != numRegionsToRead; ++regionIndex)
        {
            const GenomicRegion& region = regions[regionIndex].region;
            if (!regionIsTooDeep[regionIndex] && region.contigIndex() == readRegion.contigIndex()
                && isAlignmentContainedInInterval(region.start(), region.end(), readRegion.start(), readRegion.end()))
            {
                return true;
            }
        }
        return false;
    };
    vector<std::pair<Read, Read>> inrepeatReadPairs;
    vector<int> numPairsInRegion(numRegionsToRead, 0);
    for (const auto& fragmentIdAndReadPair : regionReadPairs)
    {
        const FullReadPair& readPair = fragmentIdAndReadPair.second;
        if (readPair.numMatesSet() != 2)
        {
            continue;
        }
        const FullRead& read = *readPair.firstMate;
        const FullRead& mate = *readPair.secondMate;
        const bool readIsInside = isInsideARegionThatWasRead(read);
        const bool mateIsInside = isInsideARegionThatWasRead(mate);
        const bool isCountedAsOfftargetPair = areMatesNearby(read.s.chromId, read.s.pos, mate.s.chromId, mate.s.pos)
            ? readIsInside && mateIsInside
            : readIsInside || mateIsInside;
        if (isCountedAsOfftargetPair && irrPairFinder.check(read.r.sequence(), mate.r.sequence()))
        {
            inrepeatReadPairs.emplace_back(read.r, mate.r);
            ++numPairsInRegion[regionIndexByFragmentId.at(fragmentIdAndReadPair.first)];
        }
    }

    const auto numTooDeep = std::count(regionIsTooDeep.begin(), regionIsTooDeep.end(), true);
    spdlog::info(
        "Locus {}: off-target region discovery found {} seeds and {} regions, read {} ({} skipped as too deep) and "
        "counted {} in-repeat read pairs",
        locusSpec.locusId(), seeds.size(), regions.size(), numRegionsToRead - numTooDeep, numTooDeep,
        inrepeatReadPairs.size());
    for (size_t regionIndex = 0; regionIndex != regions.size(); ++regionIndex)
    {
        const string region = encode(contigInfo, regions[regionIndex].region);
        const int numSeeds = regions[regionIndex].numSeeds;
        if (regionIndex >= numRegionsToRead)
        {
            spdlog::debug("Locus {}: discovered region {} with {} seeds: dropped by the cap of {} regions",
                locusSpec.locusId(), region, numSeeds, kMaxDiscoveredRegions);
        }
        else if (regionIsTooDeep[regionIndex])
        {
            spdlog::debug("Locus {}: discovered region {} with {} seeds: skipped as too deep, with over {} reads",
                locusSpec.locusId(), region, numSeeds, numReadsInRegion[regionIndex] - 1);
        }
        else
        {
            spdlog::debug("Locus {}: discovered region {} with {} seeds: kept, with {} reads and {} in-repeat read pairs",
                locusSpec.locusId(), region, numSeeds, numReadsInRegion[regionIndex], numPairsInRegion[regionIndex]);
        }
    }
    return inrepeatReadPairs;
}

LocusFindings genotypeLocusWithSeekingModeReads(
    const ProgramParameters& programParams, vector<unique_ptr<LocusAnalyzer>>& locusAnalyzers,
    HtsFileSeeker& htsFileSeeker, htshelpers::MateExtractor& mateExtractor,
    graphtools::AlignerSelector& alignerSelector, Reference& reference, int typicalReadLength)
{
    LocusAnalyzer& locusAnalyzer = *locusAnalyzers.front();
    const LocusSpecification& locusSpec = locusAnalyzer.locusSpec();
    AnalyzerFinder analyzerFinder(locusAnalyzers);

    FullReadPairs readPairs = collectCandidateReads(
        locusSpec.targetReadExtractionRegions(), locusSpec.offtargetReadExtractionRegions(), htsFileSeeker,
        mateExtractor, locusAnalyzers, analyzerFinder);

    // Copies of the reads for motif composition, taken before graph alignment reverse-complements them in place. Only
    // the reads the analyzer uses are copied (see findRegionTypeGivenToAnalyzer): the ones it is given as target
    // reads, and the pairs it is given as off-target pairs, which are kept apart since motif composition treats them
    // differently. The analyzer ignores a lone read given as an off-target read (LocusAnalyzer::processMates).
    vector<std::shared_ptr<FullReadPair>> readPairsForMotifComposition;
    vector<std::shared_ptr<FullReadPair>> offtargetReadPairsForMotifComposition;
    if (programParams.motifCompositionMode() != MotifCompositionMode::kOff)
    {
        for (const auto& fragmentIdAndReadPair : readPairs)
        {
            const FullReadPair& readPair = fragmentIdAndReadPair.second;
            const boost::optional<locus::RegionType> regionType
                = findRegionTypeGivenToAnalyzer(analyzerFinder, readPair);
            if (regionType == locus::RegionType::kTarget)
            {
                readPairsForMotifComposition.push_back(std::make_shared<FullReadPair>(readPair));
            }
            else if (regionType == locus::RegionType::kOfftarget && readPair.numMatesSet() == 2)
            {
                offtargetReadPairsForMotifComposition.push_back(std::make_shared<FullReadPair>(readPair));
            }
        }
    }

    // Before processReads, which reverse-complements reads in place
    if (locusAnalyzer.offtargetDiscoveryIrrPairFinder())
    {
        vector<const FullReadPair*> locusReadPairs;
        for (const auto& fragmentIdAndReadPair : readPairs)
        {
            locusReadPairs.push_back(&fragmentIdAndReadPair.second);
        }
        locusAnalyzer.setDiscoveredOfftargetReadPairs(findReadPairsInDiscoveredOfftargetRegions(
            locusAnalyzer, locusReadPairs, programParams.heuristics().regionExtensionLength(), typicalReadLength,
            reference.contigInfo(), htsFileSeeker, mateExtractor));
    }

    processReads(locusAnalyzers, readPairs, analyzerFinder, alignerSelector);
    LocusFindings locusFindings = locusAnalyzer.analyze(
        programParams.sample().sex(), boost::none, programParams.outputPaths().outputPrefix());
    addMotifComposition(programParams, reference, locusSpec, locusFindings, readPairsForMotifComposition,
        typicalReadLength, offtargetReadPairsForMotifComposition);
    return locusFindings;
}

SampleFindings htsSeekingSampleAnalysis(
    const ProgramParameters& programParams, const HeuristicParameters& heuristicParams,
    const RegionCatalog& regionCatalog, BamletWriterPtr alignmentWriter, const ReferenceContigInfo& contigInfo,
    int typicalReadLength)
{
    const int threadCount = programParams.threadCount;
    if (threadCount > 1)
    {
        const InputPaths& inputPaths = programParams.inputPaths();
        if (ehunter::isURL(inputPaths.htsFile()))
        {
            // For URL input paths, the index needs to be downloaded in advance if seeking mode is using multiple threads.
            // This is needed because htslib has no protection against the race condition created by multiple threads
            // independently downloading this index to the same file path.
            //
            (void)HtsFileSeeker(inputPaths.htsFile(), inputPaths.htsIndexFile(), inputPaths.reference());
        }
    }

    LocusThreadSharedData locusThreadSharedData;
    std::vector<LocusThreadLocalData> locusThreadLocalDataPool(threadCount);

    const unsigned locusCount(regionCatalog.size());
    SampleFindings sampleFindings(locusCount);

    // Start all locus worker threads. They read the BAM/CRAM file, so they need a LargeStackThread's stack.
    std::vector<LargeStackThread> locusThreads;
    locusThreads.reserve(threadCount);
    for (int threadIndex(0); threadIndex < threadCount; ++threadIndex)
    {
        locusThreads.emplace_back(
            processLocus, threadIndex, std::cref(programParams), std::cref(heuristicParams),
            std::cref(regionCatalog), alignmentWriter, std::ref(sampleFindings), std::ref(locusThreadSharedData),
            std::ref(locusThreadLocalDataPool), std::cref(contigInfo), typicalReadLength);
    }

    joinWorkersAndRethrowFirstException(locusThreads, locusThreadLocalDataPool);

    return sampleFindings;
}

}
