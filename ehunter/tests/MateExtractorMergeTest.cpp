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

#include <stdexcept>
#include <string>

#include "gtest/gtest.h"

#include "core/Read.hh"
#include "sample/MateExtractor.hh"

using namespace ehunter;
using ehunter::htshelpers::MateCache;

namespace
{
FullRead makeFullRead(const std::string& fragmentId, MateNumber mateNumber, const std::string& sequence)
{
    return FullRead(Read(ReadId(fragmentId, mateNumber), sequence, false), LinearAlignmentStats{});
}

void addToCache(MateCache& cache, const FullRead& read) { ASSERT_TRUE(cache.emplace(read)); }

// FullRead's operator== compares only the read id and sequence, so check every field MateCache packs.
void expectSameFullRead(const boost::optional<FullRead>& actual, const FullRead& expected)
{
    ASSERT_TRUE(actual.has_value());
    EXPECT_TRUE(actual->r == expected.r);
    EXPECT_EQ(actual->r.isReversed(), expected.r.isReversed());
    EXPECT_EQ(actual->s.chromId, expected.s.chromId);
    EXPECT_EQ(actual->s.pos, expected.s.pos);
    EXPECT_EQ(actual->s.mapq, expected.s.mapq);
    EXPECT_EQ(actual->s.mateChromId, expected.s.mateChromId);
    EXPECT_EQ(actual->s.matePos, expected.s.matePos);
    EXPECT_EQ(actual->s.isPaired, expected.s.isPaired);
    EXPECT_EQ(actual->s.isMapped, expected.s.isMapped);
    EXPECT_EQ(actual->s.isMateMapped, expected.s.isMateMapped);
    EXPECT_EQ(actual->s.isSupplementaryAlignment, expected.s.isSupplementaryAlignment);
    EXPECT_EQ(actual->s.isSecondaryAlignment, expected.s.isSecondaryAlignment);
    EXPECT_EQ(actual->s.isFlaggedAsDuplicate, expected.s.isFlaggedAsDuplicate);
    EXPECT_EQ(actual->s.isFlaggedAsFailingQualityChecks, expected.s.isFlaggedAsFailingQualityChecks);
    EXPECT_EQ(actual->s.cigar, expected.s.cigar);
}
}  // namespace

// A read keyed by its own id is found again, including with a fragment id longer than any std::string small
// buffer, as real read names are. A second read with the same id is refused and leaves the first in place.
TEST(MateCache, EmplacedReadIsFoundByItsIdAndDuplicatesAreRefused)
{
    MateCache cache;
    const ReadId id("A00123:45:HXXXXXXXX:1:1101:12345:6789", MateNumber::kSecondMate);
    const FullRead read = makeFullRead(id.fragmentId(), id.mateNumber(), "ACGT");
    EXPECT_TRUE(cache.emplace(read));
    EXPECT_FALSE(cache.emplace(makeFullRead(id.fragmentId(), id.mateNumber(), "TTTT")));
    ASSERT_TRUE(cache.tryGet(id).has_value());
    EXPECT_EQ(cache.tryGet(id)->r.sequence(), "ACGT");
}

// Each prepass worker fills a private shard; mergeShards copies the key-disjoint shards into one immutable
// cache. Read1 vs read2 of the same fragment are distinct keys.
TEST(MateCacheMergeShards, DisjointShardsMergeIntoUnion)
{
    MateCache shardA;
    MateCache shardB;
    addToCache(shardA, makeFullRead("f1", MateNumber::kFirstMate, "ACGTACGT"));
    addToCache(shardA, makeFullRead("f2", MateNumber::kSecondMate, "TTTTTTTT"));
    addToCache(shardB, makeFullRead("f3", MateNumber::kFirstMate, "GGGGGGGG"));
    // Same fragment id as f1 but the OTHER mate number — a distinct key, must not collide on merge.
    addToCache(shardB, makeFullRead("f1", MateNumber::kSecondMate, "CCCCCCCC"));

    std::shared_ptr<const MateCache> frozen = MateCache::mergeShards({ &shardA, &shardB });

    EXPECT_EQ(frozen->size(), 4u);
    ASSERT_TRUE(frozen->tryGet(ReadId("f1", MateNumber::kFirstMate)).has_value());
    ASSERT_TRUE(frozen->tryGet(ReadId("f1", MateNumber::kSecondMate)).has_value());
    ASSERT_TRUE(frozen->tryGet(ReadId("f2", MateNumber::kSecondMate)).has_value());
    ASSERT_TRUE(frozen->tryGet(ReadId("f3", MateNumber::kFirstMate)).has_value());
    EXPECT_EQ(frozen->tryGet(ReadId("f1", MateNumber::kFirstMate))->r.sequence(), "ACGTACGT");
    EXPECT_EQ(frozen->tryGet(ReadId("f1", MateNumber::kSecondMate))->r.sequence(), "CCCCCCCC");
    EXPECT_EQ(frozen->tryGet(ReadId("f3", MateNumber::kFirstMate))->r.sequence(), "GGGGGGGG");

    // Shards are emptied after merging (storage released).
    EXPECT_EQ(shardA.size(), 0u);
    EXPECT_EQ(shardB.size(), 0u);
}

// A key can never appear in two shards (one primary alignment per read), but a buggy aligner could emit
// duplicate primaries — mergeShards must throw, not silently drop one.
TEST(MateCacheMergeShards, DuplicateKeyAcrossShardsThrows)
{
    MateCache shardA;
    MateCache shardB;
    addToCache(shardA, makeFullRead("dup", MateNumber::kFirstMate, "ACGT"));
    addToCache(shardB, makeFullRead("dup", MateNumber::kFirstMate, "TGCA"));

    EXPECT_THROW(MateCache::mergeShards({ &shardA, &shardB }), std::logic_error);
}

TEST(MateCacheMergeShards, CompactMateCachePreservesAllFieldsLosslessly)
{
    MateCache shard;

    // The 8 flag bits (strand plus 7 alignment flags) are numbered 0-7, and read k sets flag i iff bit k of i
    // is set. Every flag then has a distinct on/off pattern across the 3 reads, so swapping any two flags in the
    // packing or decoding changes at least one read.

    // Standard 4-bit packed read with odd length, mixed case (low-quality bases), N, and all alignment fields set.
    // Flags with bit 0 set: paired (1), mate mapped (3), secondary (5), QC fail (7).
    LinearAlignmentStats stats1;
    stats1.chromId = 7;
    stats1.pos = 123456;
    stats1.mapq = 42;
    stats1.mateChromId = 19;
    stats1.matePos = 654321;
    stats1.isPaired = true;
    stats1.isMapped = false;
    stats1.isMateMapped = true;
    stats1.isSupplementaryAlignment = false;
    stats1.isSecondaryAlignment = true;
    stats1.isFlaggedAsDuplicate = false;
    stats1.isFlaggedAsFailingQualityChecks = true;
    stats1.cigar = { 1600u, 33u, 800u };

    const ReadId id1("frag_odd_len", MateNumber::kSecondMate);
    const FullRead read1(Read(id1, "ACGTNacgtnA", false), stats1);
    addToCache(shard, read1);

    // IUPAC character triggers raw-ASCII fallback path losslessly.
    // Flags with bit 1 set: mapped (2), mate mapped (3), duplicate (6), QC fail (7).
    LinearAlignmentStats stats2;
    stats2.chromId = 2;
    stats2.pos = 500;
    stats2.mapq = 60;
    stats2.isMapped = true;
    stats2.isMateMapped = true;
    stats2.isFlaggedAsDuplicate = true;
    stats2.isFlaggedAsFailingQualityChecks = true;
    const ReadId id2("frag_iupac", MateNumber::kFirstMate);
    const FullRead read2(Read(id2, "ACGTRYSWKM=", false), stats2);
    addToCache(shard, read2);

    // Flags with bit 2 set: supplementary (4), secondary (5), duplicate (6), QC fail (7).
    LinearAlignmentStats stats3;
    stats3.chromId = 3;
    stats3.pos = 900;
    stats3.mapq = 3;
    stats3.isSupplementaryAlignment = true;
    stats3.isSecondaryAlignment = true;
    stats3.isFlaggedAsDuplicate = true;
    stats3.isFlaggedAsFailingQualityChecks = true;
    const ReadId id3("frag_flags", MateNumber::kFirstMate);
    const FullRead read3(Read(id3, "TTGCA", false), stats3);
    addToCache(shard, read3);

    // Reversed is flag 0, so no read above sets it; this read checks that the strand round-trips.
    const ReadId id4("frag_reversed", MateNumber::kFirstMate);
    const FullRead read4(Read(id4, "GATTACA", true), LinearAlignmentStats{});
    addToCache(shard, read4);

    std::shared_ptr<const MateCache> frozen = MateCache::mergeShards({ &shard });
    EXPECT_EQ(frozen->size(), 4u);
    expectSameFullRead(frozen->tryGet(id1), read1);
    expectSameFullRead(frozen->tryGet(id2), read2);
    expectSameFullRead(frozen->tryGet(id3), read3);
    expectSameFullRead(frozen->tryGet(id4), read4);
}
