//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Felix Schlesinger <fschlesinger@illumina.com>,
//         Egor Dolzhenko <edolzhenko@illumina.com>,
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

#pragma once

#include <exception>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>

#include "boost/noncopyable.hpp"
// cppcheck-suppress missingInclude
#include "htslib/hts.h"
// cppcheck-suppress missingInclude
#include "htslib/sam.h"

#include "core/ConcurrentQueue.hh"
#include "core/Read.hh"
#include "core/ReferenceContigInfo.hh"
#include "graphalign/GraphAlignment.hh"
#include "graphcore/GraphReferenceMapping.hh"
#include "graphio/AlignmentWriter.hh"
#include "locus/LocusSpecification.hh"

namespace ehunter
{

class BamletWriter : public graphtools::AlignmentWriter
{
public:
    BamletWriter() = default;
    ~BamletWriter() override = default;

    virtual void initLocusSpec(const LocusSpecification& locusSpec);

    /// Drops what initLocusSpec stored for a locus, whose alignments are then no longer written. Must not run
    /// while write() for that locus is in progress, since write() uses the stored mapping after unlocking.
    virtual void removeLocusSpec(const std::string& locusId);

    void write(
        const std::string& locusId, const std::string& fragmentName, const std::string& query, bool isFirstMate,
        bool isReversed, bool isMateReversed, const graphtools::GraphAlignment& alignment) override;

    /// Flush any buffered output and surface a deferred write error. No-op for the base no-op writer.
    virtual void finish() {}
};

/// Supports multiple threads calling the write() method on the same object. To make this more efficient for high
/// thread counts, this object creates its own asynchronous write thread to prevent calling threads from blocking
/// on the final bam record write operation.
///
class BamletWriterImpl : public BamletWriter, private boost::noncopyable
{
public:
    BamletWriterImpl(
        const std::string& bamletPath, const ReferenceContigInfo& contigInfo, const RegionCatalog& regionCatalog);
    ~BamletWriterImpl() override;

    // Join the writer thread and rethrow any exception it captured (e.g. a failed bam_write1), then close the
    // file, throwing if that fails. Must be called once after all write()s are done, on a path where throwing
    // is allowed — the destructor cannot rethrow because destructors are implicitly noexcept (rethrowing there
    // would call std::terminate).
    void finish() override;

    void initLocusSpec(const LocusSpecification& locusSpec) override;
    void removeLocusSpec(const std::string& locusId) override;

    /// Thread safe
    void write(
        const std::string& locusId, const std::string& fragmentName, const std::string& query, bool isFirstMate,
        bool isReversed, bool isMateReversed, const graphtools::GraphAlignment& alignment) override;

private:
    void writeHeader();

    /// Thread safe
    void write(
        const graphtools::ReferenceInterval& interval, const std::string& fragmentName, const std::string& query,
        bool isFirstMate, bool isReversed, bool isMateReversed, const graphtools::GraphAlignment& alignment);

    /// Function executed by dedicated bam writer thread
    void writeHtsAlignments();

    std::unique_ptr<htsFile, decltype(&hts_close)> filePtr_;
    std::unique_ptr<bam_hdr_t, decltype(&bam_hdr_destroy)> bamHeader_;
    ReferenceContigInfo contigInfo_;

    std::unordered_map<std::string, graphtools::GraphReferenceMapping> graphReferenceMappings_;
    // Guards graphReferenceMappings_ so initLocusSpec() and write() can run from multiple worker threads
    // (optimized-streaming builds LocusAnalyzers, and thus calls initLocusSpec, on worker threads). Modes
    // that pre-build all analyzers serially leave this uncontended.
    std::mutex graphReferenceMappingsMutex_;

    ConcurrentQueue<bam1_t*> writeQueue_;
    std::thread writeThread_;
    // Captures the first failure on writeThread_ so it can be re-raised on the main thread by finish(); an
    // exception escaping the thread's top-level function would otherwise call std::terminate.
    // Used only by writeThread_ until join(), so no synchronization is needed.
    std::exception_ptr writeThreadException_;
};

using BamletWriterPtr = std::shared_ptr<BamletWriter>;

}
