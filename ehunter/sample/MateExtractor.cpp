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

#include "sample/MateExtractor.hh"

#include <cstring>
#include <memory>
#include <stdexcept>

#include "core/HtsHelpers.hh"
#include "spdlog/spdlog.h"
#include "htslib/hts.h"

namespace ehunter
{

using boost::optional;
using std::string;

namespace htshelpers
{

namespace
{
// 4-bit lossless base packing for the 10 symbols produced by htshelpers::decodeRead on standard reads:
// high-quality (upper-case) and low-quality (lower-case) A/C/G/T/N. Any other character triggers the
// lossless raw-ASCII fallback flag on that entry.
constexpr char kDecode4Bit[10] = { 'A', 'C', 'G', 'T', 'N', 'a', 'c', 'g', 't', 'n' };

inline uint8_t encodeBase4Bit(unsigned char c)
{
    switch (c)
    {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    case 'N': return 4;
    case 'a': return 5;
    case 'c': return 6;
    case 'g': return 7;
    case 't': return 8;
    case 'n': return 9;
    default: return 0xFF;
    }
}

size_t nextPowerOfTwo(size_t n)
{
    size_t p = 16;
    while (p < n)
    {
        p <<= 1;
    }
    return p;
}
}  // namespace

uint64_t MateCache::computeHash(const char* qname, size_t qnameLen, bool isSecondMate)
{
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < qnameLen; ++i)
    {
        h ^= static_cast<uint8_t>(qname[i]);
        h *= 1099511628211ULL;
    }
    h ^= static_cast<uint64_t>(isSecondMate ? 2U : 1U);
    h *= 1099511628211ULL;
    // Murmur3 64-bit avalanche finalizer for uniform low-bit distribution in power-of-2 tables
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    h *= 0xc4ceb9fe1a85ec53ULL;
    h ^= h >> 33;
    return h;
}

bool MateCache::keyMatches(const Entry& entry, const char* qname, size_t qnameLen, bool isSecondMate) const
{
    const bool entryIsSecond = (entry.meta & kMetaIsSecondMate) != 0;
    if (entryIsSecond != isSecondMate || entry.qnameLen != qnameLen)
    {
        return false;
    }
    return std::memcmp(qnamePool_.data() + entry.qnameOffset, qname, qnameLen) == 0;
}

size_t MateCache::findSlot(uint64_t hash, const char* qname, size_t qnameLen, bool isSecondMate) const
{
    const size_t mask = buckets_.size() - 1;
    size_t slot = static_cast<size_t>(hash) & mask;
    while (buckets_[slot] != kEmptyBucket)
    {
        const Entry& entry = entries_[buckets_[slot]];
        if (entry.hash == hash && keyMatches(entry, qname, qnameLen, isSecondMate))
        {
            break;
        }
        slot = (slot + 1) & mask;
    }
    return slot;
}

uint32_t MateCache::findEntryIndex(const ReadId& readId) const
{
    if (buckets_.empty())
    {
        return kEmptyBucket;
    }
    const std::string& frag = readId.fragmentId();
    const bool isSecond = (readId.mateNumber() == MateNumber::kSecondMate);
    return buckets_[findSlot(computeHash(frag.data(), frag.size(), isSecond), frag.data(), frag.size(), isSecond)];
}

FullRead MateCache::decodeEntry(const Entry& entry) const
{
    std::string frag(qnamePool_.data() + entry.qnameOffset, entry.qnameLen);
    const MateNumber mateNum = (entry.meta & kMetaIsSecondMate) ? MateNumber::kSecondMate : MateNumber::kFirstMate;

    std::string seq;
    seq.resize(entry.seqLen);
    const uint8_t* src = seqPool_.data() + entry.seqOffset;
    if (entry.meta & kMetaRawAsciiSeq)
    {
        std::memcpy(&seq[0], src, entry.seqLen);
    }
    else
    {
        const uint32_t fullPairs = entry.seqLen >> 1;
        for (uint32_t i = 0; i < fullPairs; ++i)
        {
            const uint8_t byte = src[i];
            seq[2 * i] = kDecode4Bit[byte & 0x0F];
            seq[2 * i + 1] = kDecode4Bit[(byte >> 4) & 0x0F];
        }
        if (entry.seqLen & 1U)
        {
            seq[entry.seqLen - 1] = kDecode4Bit[src[fullPairs] & 0x0F];
        }
    }

    const bool isReversed = (entry.flags & kFlagIsReversed) != 0;
    Read read(ReadId(std::move(frag), mateNum), std::move(seq), isReversed);

    LinearAlignmentStats stats;
    stats.chromId = entry.chromId;
    stats.pos = entry.pos;
    stats.mapq = entry.mapq;
    stats.mateChromId = entry.mateChromId;
    stats.matePos = entry.matePos;
    stats.isPaired = (entry.flags & kFlagIsPaired) != 0;
    stats.isMapped = (entry.flags & kFlagIsMapped) != 0;
    stats.isMateMapped = (entry.flags & kFlagIsMateMapped) != 0;
    stats.isSupplementaryAlignment = (entry.flags & kFlagIsSupplementary) != 0;
    stats.isSecondaryAlignment = (entry.flags & kFlagIsSecondary) != 0;
    stats.isFlaggedAsDuplicate = (entry.flags & kFlagIsDuplicate) != 0;
    stats.isFlaggedAsFailingQualityChecks = (entry.flags & kFlagIsQCFail) != 0;
    if (entry.cigarLen > 0)
    {
        const uint32_t* cigarSrc = cigarPool_.data() + entry.cigarOffset;
        stats.cigar.assign(cigarSrc, cigarSrc + entry.cigarLen);
    }

    return FullRead(std::move(read), std::move(stats));
}

void MateCache::rehash(size_t newBucketCount)
{
    buckets_.assign(newBucketCount, kEmptyBucket);
    const size_t mask = newBucketCount - 1;
    for (uint32_t idx = 0; idx < static_cast<uint32_t>(entries_.size()); ++idx)
    {
        size_t slot = static_cast<size_t>(entries_[idx].hash) & mask;
        while (buckets_[slot] != kEmptyBucket)
        {
            slot = (slot + 1) & mask;
        }
        buckets_[slot] = idx;
    }
}

boost::optional<FullRead> MateCache::tryGet(const ReadId& readId) const
{
    const uint32_t idx = findEntryIndex(readId);
    if (idx == kEmptyBucket)
    {
        return boost::none;
    }
    return decodeEntry(entries_[idx]);
}

bool MateCache::emplace(const FullRead& fullRead)
{
    if ((entries_.size() + 1) * 10 >= buckets_.size() * 7)
    {
        rehash(buckets_.empty() ? 16 : buckets_.size() * 2);
    }

    const ReadId& readId = fullRead.r.readId();
    const std::string& frag = readId.fragmentId();
    if (frag.size() > UINT16_MAX)
    {
        throw std::length_error("Fragment id exceeds MateCache maximum length");
    }
    if (fullRead.s.cigar.size() > UINT16_MAX)
    {
        throw std::length_error("CIGAR op count exceeds MateCache maximum length");
    }

    const bool isSecond = (readId.mateNumber() == MateNumber::kSecondMate);
    const uint64_t h = computeHash(frag.data(), frag.size(), isSecond);
    const size_t slot = findSlot(h, frag.data(), frag.size(), isSecond);
    if (buckets_[slot] != kEmptyBucket)
    {
        return false;  // match std::unordered_map::emplace: do not overwrite existing entry
    }

    Entry entry{};
    entry.hash = h;
    entry.qnameOffset = qnamePool_.size();
    entry.qnameLen = static_cast<uint16_t>(frag.size());
    qnamePool_.insert(qnamePool_.end(), frag.data(), frag.data() + frag.size());

    const std::string& seq = fullRead.r.sequence();
    entry.seqOffset = seqPool_.size();
    entry.seqLen = static_cast<uint32_t>(seq.size());
    entry.meta = isSecond ? kMetaIsSecondMate : 0;

    bool all4Bit = true;
    for (char c : seq)
    {
        if (encodeBase4Bit(static_cast<unsigned char>(c)) == 0xFF)
        {
            all4Bit = false;
            break;
        }
    }
    if (all4Bit)
    {
        const size_t packedBytes = (seq.size() + 1) >> 1;
        const size_t baseOffset = seqPool_.size();
        seqPool_.resize(baseOffset + packedBytes);
        uint8_t* dst = seqPool_.data() + baseOffset;
        const size_t fullPairs = seq.size() >> 1;
        for (size_t i = 0; i < fullPairs; ++i)
        {
            const uint8_t lo = encodeBase4Bit(static_cast<unsigned char>(seq[2 * i]));
            const uint8_t hi = encodeBase4Bit(static_cast<unsigned char>(seq[2 * i + 1]));
            dst[i] = static_cast<uint8_t>(lo | (hi << 4));
        }
        if (seq.size() & 1U)
        {
            dst[fullPairs] = encodeBase4Bit(static_cast<unsigned char>(seq.back()));
        }
    }
    else
    {
        entry.meta |= kMetaRawAsciiSeq;
        seqPool_.insert(seqPool_.end(), reinterpret_cast<const uint8_t*>(seq.data()),
                        reinterpret_cast<const uint8_t*>(seq.data()) + seq.size());
    }

    entry.cigarOffset = cigarPool_.size();
    entry.cigarLen = static_cast<uint16_t>(fullRead.s.cigar.size());
    if (!fullRead.s.cigar.empty())
    {
        cigarPool_.insert(cigarPool_.end(), fullRead.s.cigar.begin(), fullRead.s.cigar.end());
    }

    entry.chromId = fullRead.s.chromId;
    entry.pos = fullRead.s.pos;
    entry.mapq = fullRead.s.mapq;
    entry.mateChromId = fullRead.s.mateChromId;
    entry.matePos = fullRead.s.matePos;

    uint8_t flags = 0;
    if (fullRead.r.isReversed()) flags |= kFlagIsReversed;
    if (fullRead.s.isPaired) flags |= kFlagIsPaired;
    if (fullRead.s.isMapped) flags |= kFlagIsMapped;
    if (fullRead.s.isMateMapped) flags |= kFlagIsMateMapped;
    if (fullRead.s.isSupplementaryAlignment) flags |= kFlagIsSupplementary;
    if (fullRead.s.isSecondaryAlignment) flags |= kFlagIsSecondary;
    if (fullRead.s.isFlaggedAsDuplicate) flags |= kFlagIsDuplicate;
    if (fullRead.s.isFlaggedAsFailingQualityChecks) flags |= kFlagIsQCFail;
    entry.flags = flags;

    const uint32_t newIdx = static_cast<uint32_t>(entries_.size());
    entries_.push_back(entry);
    buckets_[slot] = newIdx;
    return true;
}

std::shared_ptr<const MateCache> MateCache::mergeShards(const std::vector<MateCache*>& shards)
{
    size_t totalEntries = 0;
    size_t totalQnameBytes = 0;
    size_t totalSeqBytes = 0;
    size_t totalCigarOps = 0;
    for (const MateCache* shard : shards)
    {
        totalEntries += shard->entries_.size();
        totalQnameBytes += shard->qnamePool_.size();
        totalSeqBytes += shard->seqPool_.size();
        totalCigarOps += shard->cigarPool_.size();
    }

    auto merged = std::make_shared<MateCache>();
    if (totalEntries == 0)
    {
        return merged;
    }

    merged->entries_.reserve(totalEntries);
    merged->qnamePool_.reserve(totalQnameBytes);
    merged->seqPool_.reserve(totalSeqBytes);
    merged->cigarPool_.reserve(totalCigarOps);

    const size_t bucketCount = nextPowerOfTwo((totalEntries * 10) / 7 + 1);
    merged->buckets_.assign(bucketCount, kEmptyBucket);

    for (MateCache* shard : shards)
    {
        const uint64_t qnameBase = merged->qnamePool_.size();
        const uint64_t seqBase = merged->seqPool_.size();
        const uint64_t cigarBase = merged->cigarPool_.size();

        merged->qnamePool_.insert(merged->qnamePool_.end(), shard->qnamePool_.begin(), shard->qnamePool_.end());
        merged->seqPool_.insert(merged->seqPool_.end(), shard->seqPool_.begin(), shard->seqPool_.end());
        merged->cigarPool_.insert(merged->cigarPool_.end(), shard->cigarPool_.begin(), shard->cigarPool_.end());

        for (Entry entry : shard->entries_)
        {
            entry.qnameOffset += qnameBase;
            entry.seqOffset += seqBase;
            entry.cigarOffset += cigarBase;

            const char* qname = merged->qnamePool_.data() + entry.qnameOffset;
            const bool isSecond = (entry.meta & kMetaIsSecondMate) != 0;

            const size_t slot = merged->findSlot(entry.hash, qname, entry.qnameLen, isSecond);
            if (merged->buckets_[slot] != kEmptyBucket)
            {
                const int mateNumInt = isSecond ? static_cast<int>(MateNumber::kSecondMate)
                                                : static_cast<int>(MateNumber::kFirstMate);
                throw std::logic_error("Mate cache shards both contain mate with id "
                    + std::string(qname, entry.qnameLen) + " (mate number " + std::to_string(mateNumInt) + ")");
            }

            const uint32_t newIdx = static_cast<uint32_t>(merged->entries_.size());
            merged->entries_.push_back(entry);
            merged->buckets_[slot] = newIdx;
        }

        // Release this shard's storage immediately to bound peak RAM during merge.
        *shard = MateCache();
    }

    return merged;
}


MateExtractor::MateExtractor(const string& htsFilePath, const std::string& htsIndexPath, const std::string& htsReferencePath, const bool cacheMates, const int farAwayMateDistanceThreshold)
    : htsFilePath_(htsFilePath)
    , htsReferencePath_(htsReferencePath)
    , htsIndexPath_(htsIndexPath)
    , contigInfo_({})
    , cacheMates_(cacheMates)
    , farAwayMateDistanceThreshold_(farAwayMateDistanceThreshold)
{
    openFile();
    loadHeader();
    loadIndex();
    htsAlignmentPtr_ = bam_init1();
}

MateExtractor::MateExtractor(const string& htsFilePath, const std::string& htsIndexPath, const std::string& htsReferencePath, const bool cacheMates, std::shared_ptr<const MateCache> sharedCache, const int farAwayMateDistanceThreshold)
    : htsFilePath_(htsFilePath)
    , htsReferencePath_(htsReferencePath)
    , htsIndexPath_(htsIndexPath)
    , contigInfo_({})
    , sharedCache_(std::move(sharedCache))
    , cacheMates_(cacheMates)
    , farAwayMateDistanceThreshold_(farAwayMateDistanceThreshold)
{
    openFile();
    loadHeader();
    loadIndex();
    htsAlignmentPtr_ = bam_init1();
}

MateExtractor::~MateExtractor()
{
    bam_destroy1(htsAlignmentPtr_);
    htsAlignmentPtr_ = nullptr;

    hts_idx_destroy(htsIndexPtr_);
    htsIndexPtr_ = nullptr;

    bam_hdr_destroy(htsHeaderPtr_);
    htsHeaderPtr_ = nullptr;

    sam_close(htsFilePtr_);
    htsFilePtr_ = nullptr;
}

void MateExtractor::openFile()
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
}

void MateExtractor::loadHeader()
{
    htsHeaderPtr_ = sam_hdr_read(htsFilePtr_);

    if (!htsHeaderPtr_)
    {
        throw std::runtime_error("Failed to read header of " + htsFilePath_);
    }

    contigInfo_ = htshelpers::decodeContigInfo(htsHeaderPtr_);
}

void MateExtractor::loadIndex()
{
    htsIndexPtr_ = openHtsIndex(htsFilePtr_, htsFilePath_, htsIndexPath_);

    if (!htsIndexPtr_)
    {
        throw std::runtime_error("Failed to read index of " + htsFilePath_);
    }
}

void MateExtractor::throwIfReadingRecordFailed(const int32_t samItrNextReturnCode) const
{
    // Treating a failed read (for example when the connection to a gs:// file drops) like the end of the region would
    // silently leave out the mates not found yet, so fail instead, as HtsFileSeeker does for the reads at the locus.
    if (isReadFailure(htsFilePtr_, samItrNextReturnCode))
    {
        throw ReadFailureError("Failed to extract a record from " + htsFilePath_ + " while recovering mates");
    }
}


boost::optional<FullRead> MateExtractor::extractMate(const ReadId& mateReadId, const GenomicRegion& genomicRegion) {
    extractedTotalCounter_ += 1;
    if (sharedCache_) {
        if (auto found = sharedCache_->tryGet(mateReadId)) {
            return found;
        }
    }
    if (cacheMates_) {
        if (auto found = localCache_.tryGet(mateReadId)) {
            return found;
        }
    }

    hts_itr_t* htsRegionPtr_ = sam_itr_queryi(htsIndexPtr_, genomicRegion.contigIndex(), genomicRegion.start(), genomicRegion.end());

    if (!htsRegionPtr_)
    {
        const string& contigName = contigInfo_.getContigName(genomicRegion.contigIndex());
        const string regionEncoding
            = contigName + ":" + std::to_string(genomicRegion.start()) + "-" + std::to_string(genomicRegion.end());

        throw std::logic_error("Unable to jump to " + regionEncoding + " to recover a mate");
    }

    // RAII guard so the iterator is released on any exit path (including exceptions thrown while decoding reads)
    std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> htsRegionGuard(htsRegionPtr_, hts_itr_destroy);

    boost::optional<FullRead> mate = boost::none;
    int32_t returnCode = 0;
    while ((returnCode = sam_itr_next(htsFilePtr_, htsRegionPtr_, htsAlignmentPtr_)) >= 0)
    {
        const bool isSecondaryAlignment = htsAlignmentPtr_->core.flag & BAM_FSECONDARY;
        const bool isSupplementaryAlignment = htsAlignmentPtr_->core.flag & BAM_FSUPPLEMENTARY;
        const bool isPrimaryAlignment = !(isSecondaryAlignment || isSupplementaryAlignment);
        if (!isPrimaryAlignment)
        {
            continue;
        }

        ReadId putativeMateReadId = decodeReadId(htsAlignmentPtr_);

        // if this is one of the fragment ids we're looking for, check if forms a proper pair with the 1st read with
        // this fragmentId. If it does, decode this read and add it to the list of mates to return
        const bool foundRequestedMate = putativeMateReadId == mateReadId;
        if (foundRequestedMate || cacheMates_) {
            Read putativeMate = htshelpers::decodeRead(htsAlignmentPtr_);
            LinearAlignmentStats mateStats = decodeAlignmentStats(htsAlignmentPtr_);
            FullRead putativeFullMate = {std::move(putativeMate), std::move(mateStats)};

            if (foundRequestedMate) {
                // copy into the return slot BEFORE moving into the cache below
                extractedFromDiskCounter_ += 1;
                mate = putativeFullMate;
            }
            if (cacheMates_) {
                // Cache every primary read in the queried window. The caller only invokes extractMate with a
                // window centered on a far-away mate position, so these are effectively the far-away reads;
                // this differs from extractMates, which gates caching on farAwayMateDistanceThreshold_.
                localCache_.emplace(putativeFullMate);
            }
            if (foundRequestedMate) {
                break;
            }
        }
    }

    throwIfReadingRecordFailed(returnCode);

    if (mate == boost::none) {
        spdlog::warn("Failed to recover mate: {}", mateReadId.fragmentId());
    }

    return mate;
}


std::vector<FullRead> MateExtractor::extractMates(const MateRegionToRecover& mateRegionToRecover)
{
    std::unordered_set<ReadId, boost::hash<ReadId>> mateReadIdsNotFoundYet = mateRegionToRecover.mateReadIds;
    std::vector<FullRead> extractedMates;

    if (cacheMates_) {
        for (const ReadId& mateReadId : mateRegionToRecover.mateReadIds) {
            if (auto found = localCache_.tryGet(mateReadId)) {
                extractedMates.push_back(std::move(*found));
                mateReadIdsNotFoundYet.erase(mateReadId);
            }
        }
        if (mateReadIdsNotFoundYet.size() == 0) {
            extractedTotalCounter_ += extractedMates.size();
            return extractedMates;
        }
    }

    const int32_t searchRegionContigIndex = mateRegionToRecover.genomicRegion.contigIndex();
    const int32_t searchRegionStart = mateRegionToRecover.genomicRegion.start();
    const int32_t searchRegionEnd = mateRegionToRecover.genomicRegion.end();

    hts_itr_t* htsRegionPtr_
        = sam_itr_queryi(htsIndexPtr_, searchRegionContigIndex, searchRegionStart, searchRegionEnd);

    if (!htsRegionPtr_)
    {
        const string& contigName = contigInfo_.getContigName(searchRegionContigIndex);
        const string regionEncoding
            = contigName + ":" + std::to_string(searchRegionStart) + "-" + std::to_string(searchRegionEnd);

        throw std::logic_error("Unable to jump to " + regionEncoding + " to recover a mate");
    }

    // RAII guard so the iterator is released on any exit path (including exceptions thrown while decoding reads)
    std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> htsRegionGuard(htsRegionPtr_, hts_itr_destroy);

    int32_t returnCode = 0;
    while ((returnCode = sam_itr_next(htsFilePtr_, htsRegionPtr_, htsAlignmentPtr_)) >= 0)
    {
        const bool isSecondaryAlignment = htsAlignmentPtr_->core.flag & BAM_FSECONDARY;
        const bool isSupplementaryAlignment = htsAlignmentPtr_->core.flag & BAM_FSUPPLEMENTARY;
        const bool isPrimaryAlignment = !(isSecondaryAlignment || isSupplementaryAlignment);
        if (!isPrimaryAlignment)
        {
            continue;
        }

        ReadId putativeMateReadId = decodeReadId(htsAlignmentPtr_);

        // if this is one of the fragment ids we're looking for, check if forms a proper pair with the 1st read with
        // this fragmentId. If it does, decode this read and add it to the list of mates to return
        bool foundRequestedMate = mateReadIdsNotFoundYet.count(putativeMateReadId) > 0;
        if (foundRequestedMate || cacheMates_) {
            LinearAlignmentStats mateStats = decodeAlignmentStats(htsAlignmentPtr_);

            // cache the mate if --cache-mates flag was specified and the mate mapped sufficiently far away from the
            // read, suggesting there's a chance that it signals a large expansion at this locus
            bool shouldCacheThisMate = cacheMates_ && (
                mateStats.chromId != mateStats.mateChromId || std::abs(mateStats.pos - mateStats.matePos) >= farAwayMateDistanceThreshold_);

            if (foundRequestedMate || shouldCacheThisMate) {
                Read putativeMate = htshelpers::decodeRead(htsAlignmentPtr_);
                FullRead putativeFullMate = {std::move(putativeMate), std::move(mateStats)};
                if (foundRequestedMate) {
                    extractedFromDiskCounter_ += 1;
                    extractedMates.push_back(putativeFullMate);
                    mateReadIdsNotFoundYet.erase(putativeFullMate.r.readId());
                }
                if (shouldCacheThisMate) {
                    localCache_.emplace(putativeFullMate);
                }
                if (foundRequestedMate && mateReadIdsNotFoundYet.size() == 0 && !cacheMates_) {
                    break;  // found all requested mates
                }
            }

        }
    }

    throwIfReadingRecordFailed(returnCode);

    if (mateReadIdsNotFoundYet.size() > 0) {
        std::ostringstream out;
        out <<  "Failed to recover " << mateReadIdsNotFoundYet.size() << " mate(s): ";
        for (const auto& readId: mateReadIdsNotFoundYet) {
            out << readId.fragmentId() << "  ";
        }
        spdlog::warn(out.str());
    }

    extractedTotalCounter_ += extractedMates.size();
    return extractedMates;
}

}

}
