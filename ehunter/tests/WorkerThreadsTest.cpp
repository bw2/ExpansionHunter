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

#include <cstddef>
#include <functional>
#include <vector>

#include "gtest/gtest.h"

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
