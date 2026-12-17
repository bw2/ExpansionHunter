//
// ExpansionHunter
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

#include "sample/HtsStreamingReadPairQueue.hh"

#include <atomic>
#include <chrono>
#include <future>
#include <string>
#include <thread>

#include "gtest/gtest.h"

using namespace ehunter;

namespace
{

HtsStreamingReadPairQueue::ReadPair makeReadPair(const std::string& fragmentId)
{
    return { locus::RegionType::kTarget, AnalyzerInputType::kBothReads,
             Read(ReadId(fragmentId, MateNumber::kFirstMate), "ACGT", false),
             Read(ReadId(fragmentId, MateNumber::kSecondMate), "TGCA", true) };
}

}  // namespace

TEST(HtsStreamingReadPairQueueTest, CancelUnblocksAProducerWaitingForAQueueSlot)
{
    // Only one queue can be active at a time and locus 0 takes it, so an insertion for locus 1 waits
    HtsStreamingReadPairQueue queue(/*maxActiveLocusAnalyzerQueues=*/1, /*locusAnalyzerCount=*/2);
    EXPECT_TRUE(queue.insertReadPair(0, makeReadPair("frag1")));

    std::atomic<bool> producerStarted(false);
    std::future<bool> insertResult = std::async(std::launch::async, [&]() {
        producerStarted.store(true);
        return queue.insertReadPair(1, makeReadPair("frag2"));
    });
    while (!producerStarted.load())
    {
        std::this_thread::yield();
    }
    // Give the producer time to reach the wait, and check that it is still waiting
    std::this_thread::sleep_for(std::chrono::milliseconds(50));
    EXPECT_EQ(std::future_status::timeout, insertResult.wait_for(std::chrono::milliseconds(0)));

    queue.cancel();
    const bool cancelWokeTheProducer = insertResult.wait_for(std::chrono::seconds(10)) == std::future_status::ready;
    // Frees locus 0's slot, so the producer returns even when cancel() did not wake it
    queue.deactivateQueue(0);
    EXPECT_TRUE(cancelWokeTheProducer);
    EXPECT_FALSE(insertResult.get());
}
