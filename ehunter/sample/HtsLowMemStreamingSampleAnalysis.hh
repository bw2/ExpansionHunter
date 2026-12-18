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

#include <atomic>
#include <exception>
#include <memory>
#include <string>
#include <vector>

#include "spdlog/spdlog.h"

#include "io/BamletWriter.hh"
#include "core/Parameters.hh"
#include "core/WorkerThreads.hh"
#include "locus/LocusAnalyzer.hh"
#include "locus/LocusFindings.hh"
#include "locus/LocusSpecification.hh"

namespace ehunter
{

// Runs workerCount threads that share a queue of items 0..itemCount-1. Each thread calls worker(w, claimNext)
// once, so it can set up per-worker resources and reuse them across the items it claims; claimNext(item) sets
// item to the next unclaimed one and returns false when none is left, or once any worker has failed, so that a
// failure surfaces without the other workers first working through the rest of the queue. The first worker
// failure is rethrown after every thread has joined.
template <typename Worker>
void runWorkQueue(int workerCount, size_t itemCount, const std::string& phaseName, Worker worker)
{
    std::atomic<size_t> nextItem(0);
    std::atomic<bool> isWorkerFailed(false);
    const auto claimNext = [&nextItem, &isWorkerFailed, itemCount](size_t& item) {
        if (isWorkerFailed.load())
        {
            return false;
        }
        item = nextItem.fetch_add(1, std::memory_order_relaxed);
        return item < itemCount;
    };
    std::vector<std::exception_ptr> exceptions(workerCount);
    // The workers read the BAM/CRAM file, so they need a LargeStackThread's stack.
    std::vector<LargeStackThread> threads;
    threads.reserve(workerCount);
    for (int w = 0; w < workerCount; ++w)
    {
        threads.emplace_back([&, w]() {
            try
            {
                worker(w, claimNext);
            }
            catch (...)
            {
                exceptions[w] = std::current_exception();
                isWorkerFailed.store(true);
            }
        });
    }
    for (LargeStackThread& thread : threads)
    {
        thread.join();
    }
    for (int w = 0; w < workerCount; ++w)
    {
        if (exceptions[w])
        {
            spdlog::error("{} worker {} failed", phaseName, w);
            std::rethrow_exception(exceptions[w]);
        }
    }
}

void htsLowMemStreamingSampleAnalysis(LocusDescriptionCatalog& locusDescriptionCatalog,
	const ProgramParameters& programParams, Reference& reference, BamletWriterPtr bamletWriter,
	std::time_t startedEpoch, const std::string& commandLine);

// Genome-wide typical read length: the max sequence length over the first ~1000 primary aligned reads
// (fallback 150 bp if none are found). Computed once at startup and reused for read-length-dependent
// catalog filtering as well as the optimized-streaming far-away-mate window.
int probeTypicalReadLength(const InputPaths& inputPaths);

}
