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

#include "sample/HtsStreamingSampleAnalysis.hh"

#include <functional>
#include <limits>
#include <memory>
#include <queue>
#include <thread>
#include <tuple>
#include <unordered_map>

#include "spdlog/spdlog.h"
#include <boost/optional.hpp>

#include "core/HtsHelpers.hh"
#include "core/ThreadPool.hh"
#include "core/WorkerThreads.hh"
#include "io/StringUtils.hh"
#include "locus/LocusAnalyzer.hh"
#include "locus/LocusAnalyzerUtil.hh"
#include "sample/GenomeQueryCollection.hh"
#include "sample/HtsFileStreamer.hh"
#include "sample/HtsStreamingReadPairQueue.hh"

using ehunter::locus::initializeLocusAnalyzers;
using ehunter::locus::LocusAnalyzer;
using std::string;
using std::vector;

namespace ehunter
{

namespace
{

/// \brief Mutable data shared by all LocusAnalyzer-processing threads
///
class LocusAnalyzerThreadSharedData
{
public:
    LocusAnalyzerThreadSharedData(const unsigned maxActiveLocusAnalyzerQueues, const unsigned locusAnalyzerCount)
        : isWorkerThreadException(false)
        , readPairQueue(maxActiveLocusAnalyzerQueues, locusAnalyzerCount)
    {
    }

    std::atomic<bool> isWorkerThreadException;
    HtsStreamingReadPairQueue readPairQueue;
    vector<std::unique_ptr<LocusAnalyzer>> locusAnalyzers;
};

/// \brief Data isolated to each LocusAnalyzer-processing thread
///
struct LocusAnalyzerThreadLocalData
{
    std::exception_ptr threadExceptionPtr = nullptr;
    std::shared_ptr<graphtools::AlignerSelector> alignerSelectorPtr;
};

/// Process queue for a single LocusAnalyzer on one thread
void processLocusAnalyzerQueue(
    const int threadIndex, LocusAnalyzerThreadSharedData& locusAnalyzerThreadSharedData,
    std::vector<LocusAnalyzerThreadLocalData>& locusAnalyzerThreadLocalDataPool, const unsigned locusIndex)
{
    if (locusAnalyzerThreadSharedData.isWorkerThreadException.load())
    {
        locusAnalyzerThreadSharedData.readPairQueue.deactivateQueue(locusIndex);
        return;
    }

    LocusAnalyzerThreadLocalData& locusAnalyzerThreadData(locusAnalyzerThreadLocalDataPool[threadIndex]);
    auto& locusAnalyzer(*locusAnalyzerThreadSharedData.locusAnalyzers[locusIndex]);

    boost::optional<HtsStreamingReadPairQueue::ReadPair> readPair;

    // Called from a catch block: stores the exception for the main thread, unblocks the producer, and logs the locus
    // and read pair being processed
    auto handleException = [&](const char* message) {
        locusAnalyzerThreadSharedData.isWorkerThreadException.store(true);
        locusAnalyzerThreadData.threadExceptionPtr = std::current_exception();
        locusAnalyzerThreadSharedData.readPairQueue.cancel();
        locusAnalyzerThreadSharedData.readPairQueue.deactivateQueue(locusIndex);

        std::ostringstream oss;
        oss << "Exception caught in thread " << threadIndex << " while processing read pair queue for locus: `"
            << locusAnalyzer.locusId() << "`";
        if (readPair)
        {
            oss << " current readPair: `" << readPair->read.fragmentId() << "`";
        }
        if (message != nullptr)
        {
            oss << ": " << message;
        }
        spdlog::error(oss.str());
    };

    try
    {
        while (true)
        {
            locusAnalyzerThreadSharedData.readPairQueue.getNextReadPair(locusIndex, readPair);
            if (not readPair)
            {
                break;
            }
            processAnalyzerBundleReadPair(
                locusAnalyzer, readPair->regionType, readPair->inputType, readPair->read, readPair->mate,
                *locusAnalyzerThreadData.alignerSelectorPtr);
        }
    }
    catch (const std::exception& e)
    {
        handleException(e.what());
    }
    catch (...)
    {
        handleException(nullptr);
    }
}

/// \brief Mutable data shared by all SampleFindings-processing threads
///
class SampleFindingsThreadSharedData
{
public:
    SampleFindingsThreadSharedData()
        : isWorkerThreadException(false)
        , locusIndex(0)
    {
    }

    std::atomic<bool> isWorkerThreadException;
    std::atomic<unsigned> locusIndex;
};

/// \brief Data isolated to each SampleFindings-processing thread
///
struct SampleFindingsThreadLocalData
{
    std::exception_ptr threadExceptionPtr = nullptr;
};

/// \brief Analyze a series of loci on one thread
///
void analyzeLocus(
    const int threadIndex, const Sex sampleSex, vector<std::unique_ptr<LocusAnalyzer>>& locusAnalyzers,
    SampleFindings& sampleFindings, SampleFindingsThreadSharedData& sampleFindingsThreadSharedData,
    std::vector<SampleFindingsThreadLocalData>& sampleFindingsThreadLocalData,
    const std::string& outputPrefix)
{
    SampleFindingsThreadLocalData& sampleFindingsThreadData(sampleFindingsThreadLocalData[threadIndex]);
    std::string locusId = "Unknown";

    try
    {

        const unsigned size(locusAnalyzers.size());
        while (true)
        {
            if (sampleFindingsThreadSharedData.isWorkerThreadException.load())
            {
                return;
            }
            const auto locusIndex(sampleFindingsThreadSharedData.locusIndex.fetch_add(1));
            if (locusIndex >= size)
            {
                return;
            }

            auto& locusAnalyzer(*locusAnalyzers[locusIndex]);
            locusId = locusAnalyzer.locusId();
            sampleFindings[locusIndex] = locusAnalyzer.analyze(sampleSex, boost::none, outputPrefix);
        }
    }
    catch (const std::exception& e)
    {
        sampleFindingsThreadSharedData.isWorkerThreadException = true;
        sampleFindingsThreadData.threadExceptionPtr = std::current_exception();

        spdlog::error("Exception caught in thread {} while analyzing locus: {} : {}", threadIndex, locusId, e.what());
        // Do not re-throw inside a std::thread entry point (which invokes std::terminate); the main thread
        // joins all workers and rethrows threadExceptionPtr cleanly.
    }
    catch (...)
    {
        sampleFindingsThreadSharedData.isWorkerThreadException = true;
        sampleFindingsThreadData.threadExceptionPtr = std::current_exception();

        spdlog::error("Unknown exception caught in thread {} while analyzing locus: {}", threadIndex, locusId);
    }
}

}

SampleFindings htsStreamingSampleAnalysis(
    const ProgramParameters& programParams, const HeuristicParameters& heuristicParams,
    const RegionCatalog& regionCatalog, BamletWriterPtr bamletWriter)
{
    // Setup thread-specific data structures and thread pool
    const InputPaths& inputPaths = programParams.inputPaths();
    const Sex sampleSex = programParams.sample().sex();

    const int threadCount = programParams.threadCount;
    const unsigned maxActiveLocusAnalyzerQueues(threadCount + 5);
    const unsigned locusAnalyzerCount(regionCatalog.size());
    LocusAnalyzerThreadSharedData locusAnalyzerThreadSharedData(maxActiveLocusAnalyzerQueues, locusAnalyzerCount);
    std::vector<LocusAnalyzerThreadLocalData> locusAnalyzerThreadLocalDataPool(threadCount);
    for (int threadIndex(0); threadIndex < threadCount; ++threadIndex)
    {
        auto& locusAnalyzerThreadData(locusAnalyzerThreadLocalDataPool[threadIndex]);
        locusAnalyzerThreadData.alignerSelectorPtr.reset(
            new graphtools::AlignerSelector(heuristicParams.alignerType()));
    }
    ctpl::thread_pool pool(threadCount);

    spdlog::info("Initializing all {} loci", add_commas_at_thousands((unsigned long) locusAnalyzerCount));
    graphtools::AlignerSelector alignerSelector(heuristicParams.alignerType());
    locusAnalyzerThreadSharedData.locusAnalyzers
        = initializeLocusAnalyzers(regionCatalog, heuristicParams, bamletWriter, threadCount,
                                   programParams.enableAlleleQualityMetrics(),
                                   programParams.enableConsensusSequences(),
                                   programParams.enableFlankingVariants(),
                                   programParams.enableCompressedReadViz());
    GenomeQueryCollection genomeQuery(locusAnalyzerThreadSharedData.locusAnalyzers);

    spdlog::info("Streaming reads");

    // A read's (mate contig, mate start, read contig, read start, fragment id)
    using UnpairedReadPositions = std::tuple<int32_t, int64_t, int32_t, int64_t, FragmentId>;
    // The reads awaiting their mate, with their positions
    using ReadCatalog = std::unordered_map<FragmentId, std::pair<Read, UnpairedReadPositions>>;
    ReadCatalog unpairedReads;
    unpairedReads.reserve(1000);

    // The positions of the reads in unpairedReads, soonest mate first, so the reads whose mate the stream has passed
    // without finding are quick to find. Entries whose read was paired since are skipped. Reads are added as they are
    // parked only if the input is coordinate-sorted: otherwise nothing is popped before the end of the file, so the
    // heap would hold an entry for every read in the file.
    std::priority_queue<UnpairedReadPositions, vector<UnpairedReadPositions>, std::greater<UnpairedReadPositions>>
        unpairedReadsByMatePosition;

    // Queues the read on its own for every analyzer whose regions contain it, as seeking mode's processMates(read,
    // nullptr) does for a read whose mate it doesn't find
    auto sendSingleEndedRead = [&](const Read& read, int32_t contigId, int64_t position) {
        vector<AnalyzerBundle> singleEndedBundles
            = genomeQuery.analyzerFinder.query(contigId, position, position + read.sequence().length());
        for (auto& bundle : singleEndedBundles)
        {
            // The mate slot is required by ReadPair but ignored for kReadOnly (the worker calls
            // processMates(read, nullptr)); pass a copy of the read to satisfy Read's non-default
            // constructor. Force kReadOnly because the single-ended query returns kBothReads bundles.
            HtsStreamingReadPairQueue::ReadPair readPair{
                bundle.regionType, AnalyzerInputType::kReadOnly, read, read
            };
            if (locusAnalyzerThreadSharedData.readPairQueue.insertReadPair(bundle.locusIndex, std::move(readPair)))
            {
                pool.push(
                    processLocusAnalyzerQueue, std::ref(locusAnalyzerThreadSharedData),
                    std::ref(locusAnalyzerThreadLocalDataPool), bundle.locusIndex);
            }
        }
    };

    // Sends single-ended, and drops from unpairedReads, every read whose mate would have been streamed before
    // (contigId, position) but wasn't, e.g. because the file is a region subset or was filtered by MAPQ. In a
    // coordinate-sorted file such a mate can no longer arrive, so without this the read would be dropped, and would
    // stay in unpairedReads.
    auto sendReadsWhoseMateWasNotStreamed = [&](int32_t contigId, int64_t position) {
        while (!unpairedReadsByMatePosition.empty()
               && std::make_pair(std::get<0>(unpairedReadsByMatePosition.top()),
                      std::get<1>(unpairedReadsByMatePosition.top())) < std::make_pair(contigId, position))
        {
            const UnpairedReadPositions& positions = unpairedReadsByMatePosition.top();
            const auto unpairedReadIterator = unpairedReads.find(std::get<4>(positions));
            if (unpairedReadIterator != unpairedReads.end())
            {
                sendSingleEndedRead(
                    unpairedReadIterator->second.first, std::get<2>(positions), std::get<3>(positions));
                unpairedReads.erase(unpairedReadIterator);
            }
            unpairedReadsByMatePosition.pop();
        }
    };

    const unsigned htsDecompressionThreads(std::min(threadCount, 12));
    htshelpers::HtsFileStreamer readStreamer(inputPaths.htsFile(), inputPaths.reference(), htsDecompressionThreads);
    // Streaming mode also accepts files that aren't coordinate-sorted, where a mate can come after reads at later
    // positions, so their unpaired reads wait until the end of the file, and unplaced reads (contig -1) can come
    // anywhere rather than only in a block at the end
    const bool isCoordinateSorted = readStreamer.isCoordinateSorted();
    while (readStreamer.tryReadingNextPrimaryAlignment()
           && (readStreamer.isStreamingAlignedReads() || !isCoordinateSorted))
    {
        // Stop processing reads if an exception is thrown in the worker pool:
        if (locusAnalyzerThreadSharedData.isWorkerThreadException.load())
        {
            break;
        }

        if (readStreamer.currentReadContigId() == -1)
        {
            continue;
        }

        if (isCoordinateSorted)
        {
            sendReadsWhoseMateWasNotStreamed(readStreamer.currentReadContigId(), readStreamer.currentReadPosition());
        }

        const bool isReadNearTargetRegion = genomeQuery.targetRegionMask.query(
            readStreamer.currentReadContigId(), readStreamer.currentReadPosition());
        const bool isMateNearTargetRegion = genomeQuery.targetRegionMask.query(
            readStreamer.currentMateContigId(), readStreamer.currentMatePosition());
        if (!isReadNearTargetRegion && !isMateNearTargetRegion)
        {
            continue;
        }

        if (not readStreamer.currentIsPaired())
        {
            continue;
        }

        // A read whose mate has no alignment coordinate (mtid < 0) will never be paired in the
        // coordinate-sorted stream: such a mate is either absent or sits in the trailing unmapped block
        // (contig -1), which ends streaming (HtsFileStreamer::isStreamingAlignedReads). Parking the read in
        // unpairedReads to await a mate that never arrives would only delay it, so analyze it single-ended
        // now, mirroring optimized-streaming mode (isMateMapped = currentMateContigId() >= 0) and seeking mode's
        // processMates(read, nullptr).
        //
        // A placed-unmapped mate (BAM_FUNMAP but mtid >= 0, as BWA-MEM/DRAGEN emit) is intentionally NOT
        // caught here: it IS streamed and pairs with this read normally, so its in-repeat-read evidence must
        // be preserved by letting this read fall through to the normal pairing path below.
        if (readStreamer.currentMateContigId() < 0)
        {
            sendSingleEndedRead(
                readStreamer.decodeRead(), readStreamer.currentReadContigId(), readStreamer.currentReadPosition());
            continue;
        }

        Read read = readStreamer.decodeRead();
        const auto mateIterator = unpairedReads.find(read.fragmentId());
        if (mateIterator == unpairedReads.end())
        {
            // If the stream passes the mate's position without reaching it, sendReadsWhoseMateWasNotStreamed sends
            // this read on its own
            UnpairedReadPositions positions(readStreamer.currentMateContigId(), readStreamer.currentMatePosition(),
                readStreamer.currentReadContigId(), readStreamer.currentReadPosition(), read.fragmentId());
            if (isCoordinateSorted)
            {
                unpairedReadsByMatePosition.push(positions);
            }
            unpairedReads.try_emplace(read.fragmentId(), std::move(read), std::move(positions));
            continue;
        }
        Read mate = mateIterator->second.first;
        unpairedReads.erase(mateIterator);

        const int64_t readEnd = readStreamer.currentReadPosition() + read.sequence().length();
        const int64_t mateEnd = readStreamer.currentMatePosition() + mate.sequence().length();

        vector<AnalyzerBundle> analyzerBundles = genomeQuery.analyzerFinder.query(
            readStreamer.currentReadContigId(), readStreamer.currentReadPosition(), readEnd,
            readStreamer.currentMateContigId(), readStreamer.currentMatePosition(), mateEnd);

        const unsigned bundleCount(analyzerBundles.size());
        for (unsigned bundleIndex(0); bundleIndex < bundleCount; ++bundleIndex)
        {
            auto& bundle(analyzerBundles[bundleIndex]);
            auto sendReadPair = [&](HtsStreamingReadPairQueue::ReadPair readPair)
            {
                if (locusAnalyzerThreadSharedData.readPairQueue.insertReadPair(bundle.locusIndex, std::move(readPair)))
                {
                    pool.push(
                        processLocusAnalyzerQueue, std::ref(locusAnalyzerThreadSharedData),
                        std::ref(locusAnalyzerThreadLocalDataPool), bundle.locusIndex);
                }
            };

            if ((bundleIndex + 1) < bundleCount)
            {
                sendReadPair({ bundle.regionType, bundle.inputType, read, mate });
            }
            else
            {
                sendReadPair({ bundle.regionType, bundle.inputType, std::move(read), std::move(mate) });
            }
        }
    }

    // No mate of a read still in unpairedReads will be streamed now. If the input isn't coordinate-sorted, the heap
    // gets those reads only now, so that they are sent in the same order as for sorted input.
    if (!isCoordinateSorted)
    {
        for (const auto& fragmentIdAndRead : unpairedReads)
        {
            unpairedReadsByMatePosition.push(fragmentIdAndRead.second.second);
        }
    }
    sendReadsWhoseMateWasNotStreamed(std::numeric_limits<int32_t>::max(), 0);

    pool.stop(true);

    rethrowFirstWorkerException(locusAnalyzerThreadLocalDataPool);

    spdlog::info("Analyzing read evidence");

    SampleFindingsThreadSharedData sampleFindingsThreadSharedData;
    std::vector<SampleFindingsThreadLocalData> sampleFindingsThreadLocalDataPool(threadCount);

    const unsigned locusCount(locusAnalyzerThreadSharedData.locusAnalyzers.size());
    SampleFindings sampleFindings(locusCount);

    // Start all sampleFindings worker threads
    std::vector<std::thread> sampleFindingsThreads;
    for (int threadIndex(0); threadIndex < threadCount; ++threadIndex)
    {
        sampleFindingsThreads.emplace_back(
            analyzeLocus, threadIndex, sampleSex, std::ref(locusAnalyzerThreadSharedData.locusAnalyzers),
            std::ref(sampleFindings), std::ref(sampleFindingsThreadSharedData),
            std::ref(sampleFindingsThreadLocalDataPool),
            programParams.outputPaths().outputPrefix());
    }

    joinWorkersAndRethrowFirstException(sampleFindingsThreads, sampleFindingsThreadLocalDataPool);

    return sampleFindings;
}

}
