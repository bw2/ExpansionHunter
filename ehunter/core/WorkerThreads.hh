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

#include <pthread.h>

#include <cstddef>
#include <exception>
#include <functional>
#include <memory>
#include <system_error>
#include <thread>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace ehunter
{

// A thread with an 8 MB stack, for every thread that reads a BAM or CRAM file. std::thread can't set its stack size,
// and threads other than the main one get 512 KB on macOS (8 MB on Linux), which htslib's CRAM 3.1 rANS decoders
// overflow: seeking mode crashed with SIGBUS in rans_uncompress_O1_32x16_neon. htslib gives its own pool threads at
// least 3 MB for the same reason.
class LargeStackThread
{
public:
    static constexpr std::size_t kStackSize = 8 * 1024 * 1024;

    // Runs function(args...) on the new thread. As with std::thread, the arguments are copied (pass std::ref to share
    // one), and an exception escaping the function calls std::terminate.
    template <typename Function, typename... Args>
    explicit LargeStackThread(Function&& function, Args&&... args)
    {
        auto task = std::make_unique<std::function<void()>>(
            [function = std::decay_t<Function>(std::forward<Function>(function)),
             arguments = std::make_tuple(std::decay_t<Args>(std::forward<Args>(args))...)]() mutable {
                std::apply(function, std::move(arguments));
            });
        pthread_attr_t attributes;
        pthread_attr_init(&attributes);
        int error = pthread_attr_setstacksize(&attributes, kStackSize);
        if (error == 0)
        {
            error = pthread_create(&thread_, &attributes, &run, task.get());
        }
        pthread_attr_destroy(&attributes);
        if (error != 0)
        {
            throw std::system_error(error, std::generic_category(), "Failed to start a thread");
        }
        task.release(); // now owned by the thread
        joinable_ = true;
    }

    LargeStackThread(LargeStackThread&& other) noexcept
        : thread_(other.thread_)
        , joinable_(other.joinable_)
    {
        other.joinable_ = false;
    }

    ~LargeStackThread()
    {
        if (joinable_)
        {
            std::terminate(); // as for a joinable std::thread
        }
    }

    void join()
    {
        const int error = pthread_join(thread_, nullptr);
        if (error != 0)
        {
            throw std::system_error(error, std::generic_category(), "Failed to join a thread");
        }
        joinable_ = false;
    }

private:
    static void* run(void* task) noexcept
    {
        const std::unique_ptr<std::function<void()>> ownedTask(static_cast<std::function<void()>*>(task));
        (*ownedTask)();
        return nullptr;
    }

    pthread_t thread_;
    bool joinable_ = false;
};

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

// Waits for every worker thread (std::thread or LargeStackThread) to finish, then rethrows the first exception one of
// them stored. Joining first keeps a joinable thread from being destroyed while the exception unwinds the stack, which
// would call std::terminate.
template <typename Thread, typename ThreadLocalData>
void joinWorkersAndRethrowFirstException(
    std::vector<Thread>& threads, const std::vector<ThreadLocalData>& threadLocalDataPool)
{
    for (Thread& thread : threads)
    {
        thread.join();
    }
    rethrowFirstWorkerException(threadLocalDataPool);
}

}
