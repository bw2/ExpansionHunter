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

#include "core/WorkerThreads.hh"

#include <atomic>
#include <chrono>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <thread>
#include <vector>

#include "gtest/gtest.h"

#include "sample/HtsLowMemStreamingSampleAnalysis.hh"

using namespace ehunter;

namespace
{

// Writes and reads back one byte per page of a 4 MB stack buffer: 8x the 512 KB a std::thread gets on macOS, where
// running it on one crashes with SIGBUS, like htslib's CRAM 3.1 decoders did in seeking mode.
int useFourMegabytesOfStack(int seed)
{
    constexpr std::size_t kBufferSize = 4 * 1024 * 1024;
    constexpr std::size_t kPageSize = 4096;
    volatile char buffer[kBufferSize];
    for (std::size_t offset = 0; offset < kBufferSize; offset += kPageSize)
    {
        buffer[offset] = static_cast<char>(seed + offset / kPageSize);
    }
    int sum = 0;
    for (std::size_t offset = 0; offset < kBufferSize; offset += kPageSize)
    {
        sum += buffer[offset];
    }
    return sum;
}

}

TEST(LargeStackThread, RunsAFunctionThatNeedsMoreStackThanAStdThreadGetsOnMacOs)
{
    int result = 0;
    LargeStackThread thread([&result](int seed) { result = useFourMegabytesOfStack(seed); }, 7);
    thread.join();
    EXPECT_EQ(useFourMegabytesOfStack(7), result);
}

TEST(LargeStackThread, PassesArgumentsInStdRefByReferenceAndCanBeMovedInAVector)
{
    int firstSum = 0;
    int secondSum = 0;
    const auto add = [](int& sum, int value) { sum += value; };
    std::vector<LargeStackThread> threads; // no reserve, so adding the second thread moves the first
    threads.emplace_back(add, std::ref(firstSum), 1);
    threads.emplace_back(add, std::ref(secondSum), 2);
    for (LargeStackThread& thread : threads)
    {
        thread.join();
    }
    EXPECT_EQ(1, firstSum);
    EXPECT_EQ(2, secondSum);
}

TEST(RunWorkQueue, StopsClaimingItemsOnceAWorkerFailsAndRethrowsItsException)
{
    // Worker 0 fails on its first item. Worker 1 starts claiming items only then, and spends a millisecond on each, so
    // without the failure flag it would work through all the other items.
    const std::size_t itemCount = 1000;
    std::atomic<bool> isWorker0Failing(false);
    std::atomic<std::size_t> itemsDoneByWorker1(0);
    const auto worker = [&](int w, const auto& claimNext) {
        std::size_t item = 0;
        if (w == 0)
        {
            claimNext(item);
            isWorker0Failing.store(true);
            throw std::runtime_error("worker 0 failed");
        }
        while (!isWorker0Failing.load())
        {
            std::this_thread::yield();
        }
        while (claimNext(item))
        {
            ++itemsDoneByWorker1;
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
    };

    try
    {
        runWorkQueue(2, itemCount, "Test", worker);
        FAIL() << "runWorkQueue did not rethrow the worker's exception";
    }
    catch (const std::runtime_error& e)
    {
        EXPECT_STREQ("worker 0 failed", e.what());
    }
    EXPECT_LT(itemsDoneByWorker1.load(), itemCount - 1);
}
