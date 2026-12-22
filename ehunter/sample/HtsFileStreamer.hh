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

#include <string>
#include <vector>

extern "C"
{
#include "htslib/hts.h"
#include "htslib/sam.h"
}

#include "core/GenomicRegion.hh"
#include "core/Read.hh"
#include "core/ReferenceContigInfo.hh"

namespace ehunter
{

namespace htshelpers
{

class HtsFileStreamer
{
public:
    /// \param[in] decompressionThreads Total size of thread pool used for bgzip decompression of the hts file. Has no
    /// effect if the file is uncompressed. When set to one or less the calling thread handles all decompression and no
    /// thread pool is used.
    ///
    HtsFileStreamer(
        const std::string& htsFilePath, const std::string& htsReferencePath, const unsigned decompressionThreads = 1)
        : htsFilePath_(htsFilePath)
        , htsReferencePath_(htsReferencePath)
        , contigInfo_({})
    {
        HandleGuard guard{ this };
        openHtsFile(decompressionThreads);
        loadHeader();
        prepareForStreamingAlignments();
        guard.dismiss();
    }

    /// Region-restricted construction path: streams only the reads overlapping the regions given to setRegions,
    /// using the hts index iterator. Until setRegions is called the streamer reports finished and produces no reads.
    ///
    /// \param[in] decompressionThreads See the whole-file constructor.
    ///
    HtsFileStreamer(
        const std::string& htsFilePath, const std::string& htsReferencePath, const std::string& htsIndexPath,
        const unsigned decompressionThreads)
        : htsFilePath_(htsFilePath)
        , htsReferencePath_(htsReferencePath)
        , htsIndexPath_(htsIndexPath)
        , contigInfo_({})
        , status_(Status::kFinishedStreaming)
        , regionMode_(true)
    {
        HandleGuard guard{ this };
        openHtsFile(decompressionThreads);
        loadHeader();
        prepareForStreamingAlignments();
        guard.dismiss();
    }
    ~HtsFileStreamer();

    // Points a region-mode streamer (keeping htsFile, header, and index open) at new regions, which must be sorted by
    // position and not overlap. A read that overlaps several of them is streamed once.
    void setRegions(std::vector<GenomicRegion> regions);

    bool tryReadingNextPrimaryAlignment();

    int32_t currentReadContigId() const { return htsAlignmentPtr_->core.tid; }
    hts_pos_t currentReadPosition() const { return htsAlignmentPtr_->core.pos; }
    int32_t currentMateContigId() const { return htsAlignmentPtr_->core.mtid; }
    hts_pos_t currentMatePosition() const { return htsAlignmentPtr_->core.mpos; }

    bool currentIsPaired() const { return (htsAlignmentPtr_->core.flag & BAM_FPAIRED); }

    bool isStreamingAlignedReads() const;

    // Whether the header declares the file coordinate-sorted (@HD SO:coordinate)
    bool isCoordinateSorted() const;

    Read decodeRead() const;
    Read decodeRead(LinearAlignmentStats& alignmentStats) const;

private:
    enum class Status
    {
        kStreamingReads,
        kFinishedStreaming
    };

    void openHtsFile(unsigned decompressionThreads);
    void loadHeader();
    void prepareForStreamingAlignments();
    // Starts streaming the next of regions_, or returns false if there are none left
    bool startNextRegion();
    // Whether the current read also overlaps the region before the current one, and so was already streamed from it
    bool currentReadWasStreamedFromPreviousRegion() const;

    // Destroy every owned htslib handle (file, header, alignment, thread pool, region index/iterator) and null
    // it out. Idempotent: safe to call more than once and with some handles still null. Used by the destructor
    // and by HandleGuard, so a constructor that throws part-way still releases what it already acquired (a
    // throwing constructor means ~HtsFileStreamer() never runs).
    void releaseHandles();

    // RAII guard that releases the owned htslib handles if a constructor throws before dismiss() is reached.
    struct HandleGuard
    {
        HtsFileStreamer* streamer;
        ~HandleGuard()
        {
            if (streamer)
                streamer->releaseHandles();
        }
        void dismiss() { streamer = nullptr; }
    };

    const std::string htsFilePath_;
    const std::string htsReferencePath_;
    const std::string htsIndexPath_;
    ReferenceContigInfo contigInfo_;
    Status status_ = Status::kStreamingReads;

    htsFile* htsFilePtr_ = nullptr;
    bam1_t* htsAlignmentPtr_ = nullptr;
    bam_hdr_t* htsHeaderPtr_ = nullptr;
    htsThreadPool htsThreadPool_ = { nullptr, 0 };

    // Region-restricted streaming state. In whole-file mode regionMode_ is false and both handles stay null.
    bool regionMode_ = false;
    std::vector<GenomicRegion> regions_;
    size_t nextRegionIndex_ = 0;
    hts_idx_t* htsIndexPtr_ = nullptr;
    hts_itr_t* currentItr_ = nullptr;
};

}
}
