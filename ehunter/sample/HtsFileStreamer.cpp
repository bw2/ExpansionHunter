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

#include "sample/HtsFileStreamer.hh"

#include "core/HtsHelpers.hh"

namespace ehunter
{

namespace htshelpers
{

void HtsFileStreamer::openHtsFile(const unsigned decompressionThreads)
{
    htsFilePtr_ = sam_open(htsFilePath_.c_str(), "r");

    if (!htsFilePtr_)
    {
        throw std::runtime_error("Failed to read BAM file " + htsFilePath_);
    }

    // Required step for parsing of some CRAMs
    if (hts_set_fai_filename(htsFilePtr_, htsReferencePath_.c_str()) != 0)
    {
        throw std::runtime_error("Failed to set index of: " + htsReferencePath_);
    }

    restrictCramDecodingToUsedFields(htsFilePtr_);

    /// Create thread pool for bgzf block decompression. The behavior of htslib seems to be to use this pool instead of
    /// (not in addition to) the calling thread, therefore there is no point in creating a decompression thread-pool
    /// with less than 2 threads.
    if (decompressionThreads > 1)
    {
        htsThreadPool_.pool = hts_tpool_init(decompressionThreads);
        if (not htsThreadPool_.pool)
        {
            throw std::runtime_error(
                "HtsFileStreamer: Error creating htslib threadpool with " + std::to_string(decompressionThreads)
                + " threads.");
        }
        hts_set_opt(htsFilePtr_, HTS_OPT_THREAD_POOL, &htsThreadPool_);
    }
}

void HtsFileStreamer::loadHeader()
{
    htsHeaderPtr_ = sam_hdr_read(htsFilePtr_);

    if (!htsHeaderPtr_)
    {
        throw std::runtime_error("Failed to read header of " + htsFilePath_);
    }

    contigInfo_ = htshelpers::decodeContigInfo(htsHeaderPtr_);
}

void HtsFileStreamer::prepareForStreamingAlignments() { htsAlignmentPtr_ = bam_init1(); }

void HtsFileStreamer::setRegions(std::vector<GenomicRegion> regions)
{
    if (!regionMode_)
    {
        throw std::logic_error("setRegions called on a whole-file HtsFileStreamer");
    }
    status_ = Status::kFinishedStreaming;
    if (!htsIndexPtr_)
    {
        htsIndexPtr_ = openHtsIndex(htsFilePtr_, htsFilePath_, htsIndexPath_);
        if (!htsIndexPtr_)
        {
            throw std::runtime_error("Failed to read index of " + htsFilePath_);
        }
    }
    regions_ = std::move(regions);
    nextRegionIndex_ = 0;
    if (startNextRegion())
    {
        status_ = Status::kStreamingReads;
    }
}

bool HtsFileStreamer::startNextRegion()
{
    hts_itr_destroy(currentItr_);
    currentItr_ = nullptr;
    if (nextRegionIndex_ == regions_.size())
    {
        return false;
    }
    const GenomicRegion& region = regions_[nextRegionIndex_++];
    currentItr_ = sam_itr_queryi(htsIndexPtr_, region.contigIndex(), region.start(), region.end());
    if (!currentItr_)
    {
        throw std::runtime_error("Unable to jump to a region in " + htsFilePath_);
    }
    return true;
}

bool HtsFileStreamer::currentReadWasStreamedFromPreviousRegion() const
{
    if (nextRegionIndex_ < 2)
    {
        return false;
    }
    const GenomicRegion& previousRegion = regions_[nextRegionIndex_ - 2];
    return previousRegion.contigIndex() == currentReadContigId() && currentReadPosition() < previousRegion.end();
}

bool HtsFileStreamer::tryReadingNextPrimaryAlignment()
{
    if (status_ != Status::kStreamingReads)
    {
        return false;
    }

    if (regionMode_)
    {
        do
        {
            int32_t returnCode = 0;

            while ((returnCode = sam_itr_next(htsFilePtr_, currentItr_, htsAlignmentPtr_)) >= 0)
            {
                if (isPrimaryAlignment(htsAlignmentPtr_) && !currentReadWasStreamedFromPreviousRegion())
                    return true;
            }

            if (isReadFailure(htsFilePtr_, returnCode))
            {
                throw ReadFailureError("Failed to extract a record from " + htsFilePath_);
            }
        } while (startNextRegion());

        status_ = Status::kFinishedStreaming;
        return false;
    }

    int32_t returnCode = 0;

    while ((returnCode = sam_read1(htsFilePtr_, htsHeaderPtr_, htsAlignmentPtr_)) >= 0)
    {
        if (isPrimaryAlignment(htsAlignmentPtr_))
            return true;
    }

    status_ = Status::kFinishedStreaming;

    if (isWholeFileReadFailure(htsFilePtr_, returnCode))
    {
        throw ReadFailureError("Failed to extract a record from " + htsFilePath_);
    }

    return false;
}

bool HtsFileStreamer::isStreamingAlignedReads() const
{
    return status_ != Status::kFinishedStreaming && currentReadContigId() != -1;
}

bool HtsFileStreamer::isCoordinateSorted() const
{
    kstring_t sortOrder = KS_INITIALIZE;
    const bool isSorted
        = sam_hdr_find_tag_hd(htsHeaderPtr_, "SO", &sortOrder) == 0 && std::string(ks_str(&sortOrder)) == "coordinate";
    ks_free(&sortOrder);
    return isSorted;
}

Read HtsFileStreamer::decodeRead() const { return htshelpers::decodeRead(htsAlignmentPtr_); }

Read HtsFileStreamer::decodeRead(LinearAlignmentStats& alignmentStats) const
{
    alignmentStats = decodeAlignmentStats(htsAlignmentPtr_);
    return htshelpers::decodeRead(htsAlignmentPtr_);
}

void HtsFileStreamer::releaseHandles()
{
    if (htsAlignmentPtr_)
    {
        bam_destroy1(htsAlignmentPtr_);
        htsAlignmentPtr_ = nullptr;
    }

    if (currentItr_)
    {
        hts_itr_destroy(currentItr_);
        currentItr_ = nullptr;
    }

    if (htsIndexPtr_)
    {
        hts_idx_destroy(htsIndexPtr_);
        htsIndexPtr_ = nullptr;
    }

    if (htsHeaderPtr_)
    {
        bam_hdr_destroy(htsHeaderPtr_);
        htsHeaderPtr_ = nullptr;
    }

    if (htsFilePtr_)
    {
        sam_close(htsFilePtr_);
        htsFilePtr_ = nullptr;
    }

    if (htsThreadPool_.pool)
    {
        hts_tpool_destroy(htsThreadPool_.pool);
        htsThreadPool_.pool = nullptr;
    }
}

HtsFileStreamer::~HtsFileStreamer() { releaseHandles(); }

}

}
