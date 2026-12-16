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

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include <boost/optional.hpp>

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


// Represents one or more mates that need to be recovered from a specific genomic region.
struct MateRegionToRecover {
    GenomicRegion genomicRegion;

    //stores the ReadId of each mate that needs to be recovered from the genomicRegion
    std::unordered_set<ReadId, boost::hash<ReadId>> mateReadIds;
};

// Compact, flat-pool hash table storing cached mates without duplicate ReadIds, per-read heap
// allocations, or std::unordered_map node overhead. Read sequences over {A,C,G,T,N,a,c,g,t,n}
// are packed 4 bits/base (with lossless 8-bit fallback for any other IUPAC symbol), alignment
// booleans are packed into a single byte, and all variable-length payloads live in contiguous
// pools so both building and mergeShards stay cache-friendly and ~3x smaller than an
// unordered_map<ReadId, FullRead>.
class MateCache
{
public:
    MateCache() = default;

    size_t size() const { return entries_.size(); }
    boost::optional<FullRead> tryGet(const ReadId& readId) const;
    // Stores fullRead keyed by its read id. Returns false, leaving the existing entry unchanged, when that id is
    // already present.
    bool emplace(const FullRead& fullRead);

    // Copies the shards built by the parallel prepass workers (each claiming whole contigs from a shared queue)
    // into one immutable cache shared read-only by the genotyping workers. The shards must be key-disjoint,
    // guaranteed when each read's single primary alignment is streamed by exactly one prepass worker, so a
    // duplicate key across shards throws std::logic_error (kept as defense-in-depth against duplicate primary
    // alignments). Runs on the main thread after all prepass threads have joined; each shard's storage is
    // released as soon as it has been copied.
    static std::shared_ptr<const MateCache> mergeShards(const std::vector<MateCache*>& shards);

private:
    static constexpr uint32_t kEmptyBucket = UINT32_MAX;

    enum FlagBits : uint8_t
    {
        kFlagIsReversed = 1 << 0,
        kFlagIsPaired = 1 << 1,
        kFlagIsMapped = 1 << 2,
        kFlagIsMateMapped = 1 << 3,
        kFlagIsSupplementary = 1 << 4,
        kFlagIsSecondary = 1 << 5,
        kFlagIsDuplicate = 1 << 6,
        kFlagIsQCFail = 1 << 7,
    };

    enum MetaBits : uint8_t
    {
        kMetaIsSecondMate = 1 << 0,
        kMetaRawAsciiSeq = 1 << 1,
    };

    struct Entry
    {
        uint64_t hash;
        uint64_t qnameOffset;
        uint64_t seqOffset;
        uint64_t cigarOffset;
        int32_t chromId;
        int32_t pos;
        int32_t mapq;
        int32_t mateChromId;
        int32_t matePos;
        uint32_t seqLen;
        uint16_t qnameLen;
        uint16_t cigarLen;
        uint8_t flags;
        uint8_t meta;
    };

    static uint64_t computeHash(const char* qname, size_t qnameLen, bool isSecondMate);
    bool keyMatches(const Entry& entry, const char* qname, size_t qnameLen, bool isSecondMate) const;
    // Linear probe from the hash's home slot. Returns the slot holding the matching entry, or the empty slot
    // where it would be inserted. Requires a non-empty buckets_.
    size_t findSlot(uint64_t hash, const char* qname, size_t qnameLen, bool isSecondMate) const;
    uint32_t findEntryIndex(const ReadId& readId) const;
    FullRead decodeEntry(const Entry& entry) const;
    void rehash(size_t newBucketCount);

    std::vector<Entry> entries_;
    std::vector<uint32_t> buckets_;
    std::vector<char> qnamePool_;
    std::vector<uint8_t> seqPool_;
    std::vector<uint32_t> cigarPool_;
};

class MateExtractor
{
public:
    MateExtractor(const std::string& htsFilePath, const std::string& htsIndexPath,
                  const std::string& htsReferencePath, const bool cacheMates,
                  const int farAwayMateDistanceThreshold = 1000);
    MateExtractor(const std::string& htsFilePath, const std::string& htsIndexPath,
                  const std::string& htsReferencePath, const bool cacheMates,
                  std::shared_ptr<const MateCache> sharedCache,
                  const int farAwayMateDistanceThreshold = 1000);
    ~MateExtractor();

    boost::optional<FullRead> extractMate(const ReadId& mateReadId, const GenomicRegion& genomicRegion);
    std::vector<FullRead> extractMates(const MateRegionToRecover& mateRegionToRecover);
    // The cache this extractor fills and looks mates up in, for the --threads 1 prepass to fill directly.
    MateCache& localCache() { return localCache_; }
    uint64_t extractedMatesCounter() const { return extractedTotalCounter_; }
    uint64_t extractedMatesFromDiskCounter() const { return extractedFromDiskCounter_; }

private:
    void openFile();
    void loadHeader();
    void loadIndex();
    // Throws if sam_itr_next's last return code means a read failed rather than the end of the region
    void throwIfReadingRecordFailed(int32_t samItrNextReturnCode) const;

    std::string htsFilePath_;
    std::string htsReferencePath_;
    std::string htsIndexPath_;
    ReferenceContigInfo contigInfo_;
    MateCache localCache_;
    std::shared_ptr<const MateCache> sharedCache_;
    bool cacheMates_;

    htsFile* htsFilePtr_ = nullptr;
    bam_hdr_t* htsHeaderPtr_ = nullptr;
    hts_idx_t* htsIndexPtr_ = nullptr;
    bam1_t* htsAlignmentPtr_ = nullptr;

    int farAwayMateDistanceThreshold_ = 1000;

    uint64_t extractedTotalCounter_ = 0;
    uint64_t extractedFromDiskCounter_ = 0;

};

}

}
