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

#pragma once

#include <exception>
#include <thread>
#include <vector>

namespace ehunter
{

// Rethrows the first exception that a worker thread stored in its threadExceptionPtr, in thread order
template <typename ThreadLocalData>
void rethrowFirstWorkerException(const std::vector<ThreadLocalData>& threadLocalDataPool)
{
    for (const ThreadLocalData& threadLocalData : threadLocalDataPool)
    {
        if (threadLocalData.threadExceptionPtr)
        {
            std::rethrow_exception(threadLocalData.threadExceptionPtr);
        }
    }
}

// Waits for every worker thread to finish, then rethrows the first exception one of them stored. Joining first keeps
// a joinable std::thread from being destroyed while the exception unwinds the stack, which would call std::terminate.
template <typename ThreadLocalData>
void joinWorkersAndRethrowFirstException(
    std::vector<std::thread>& threads, const std::vector<ThreadLocalData>& threadLocalDataPool)
{
    for (std::thread& thread : threads)
    {
        thread.join();
    }
    rethrowFirstWorkerException(threadLocalDataPool);
}

}
