//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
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

#include "io/BamletWriter.hh"

#include <csignal>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <sys/resource.h>

#include <boost/filesystem.hpp>

#include "gtest/gtest.h"
#include "htslib/bgzf.h"

#include "graphalign/GraphAlignmentOperations.hh"
#include "io/GraphBlueprint.hh"
#include "io/RegionGraph.hh"

using namespace ehunter;
namespace fs = boost::filesystem;

namespace
{

const std::string kLocusId = "TestLocus";
// An odd length, so the last byte of each record's 4-bit-per-base sequence holds a single base.
const std::string kQuery = "ATTCGACAG";

// Lowers the file size limit to `maxFileSize` bytes until destroyed. Writes past it then fail with EFBIG,
// the way they would on a full disk, instead of raising SIGXFSZ.
class FileSizeLimit
{
public:
    explicit FileSizeLimit(rlim_t maxFileSize)
    {
        getrlimit(RLIMIT_FSIZE, &original_);
        previousHandler_ = std::signal(SIGXFSZ, SIG_IGN);
        rlimit limited = original_;
        limited.rlim_cur = maxFileSize;
        setrlimit(RLIMIT_FSIZE, &limited);
    }
    ~FileSizeLimit()
    {
        setrlimit(RLIMIT_FSIZE, &original_);
        std::signal(SIGXFSZ, previousHandler_);
    }

private:
    rlimit original_;
    void (*previousHandler_)(int);
};

class BamletWriterTest : public testing::Test
{
protected:
    BamletWriterTest()
        : bamletPath_((fs::temp_directory_path() / fs::unique_path("BamletWriterTest_%%%%%%%%.bam")).string())
        , contigInfo_({ { "chr1", 1000 } })
        , locusSpec_(
              kLocusId, ChromType::kAutosome, { GenomicRegion(0, 94, 112) },
              makeRegionGraph(decodeFeaturesFromRegex("ATTCGA(CAG)*ATGTCG")), { { 0, GenomicRegion(0, 100, 106) } },
              GenotyperParameters(10), false)
    {
    }
    ~BamletWriterTest() override { fs::remove(bamletPath_); }

    void writeRead(BamletWriterImpl& writer, const std::string& fragmentName)
    {
        writer.write(
            kLocusId, fragmentName, kQuery, true, false, false,
            graphtools::decodeGraphAlignment(0, "0[6M]1[3M]", &locusSpec_.regionGraph()));
    }

    // The name and the 4-bit-per-base sequence bytes of each record in the finished bamlet.
    std::vector<std::pair<std::string, std::vector<uint8_t>>> readRecords() const
    {
        std::vector<std::pair<std::string, std::vector<uint8_t>>> records;
        htsFile* file = hts_open(bamletPath_.c_str(), "r");
        bam_hdr_t* header = sam_hdr_read(file);
        bam1_t* record = bam_init1();
        while (sam_read1(file, header, record) >= 0)
        {
            const uint8_t* sequence = bam_get_seq(record);
            records.emplace_back(
                bam_get_qname(record), std::vector<uint8_t>(sequence, sequence + (record->core.l_qseq + 1) / 2));
        }
        bam_destroy1(record);
        bam_hdr_destroy(header);
        hts_close(file);
        return records;
    }

    std::string bamletPath_;
    ReferenceContigInfo contigInfo_;
    LocusSpecification locusSpec_;
};

}

TEST_F(BamletWriterTest, TheUnusedHalfOfAnOddLengthReadsLastSequenceByteIsZero)
{
    // Record names of this length make each record's data a 64-byte allocation.
    const std::string fragmentName(40, 'x');
    {
        BamletWriterImpl writer(bamletPath_, contigInfo_, RegionCatalog{});
        writer.initLocusSpec(locusSpec_);
        for (int readIndex = 0; readIndex != 20; ++readIndex)
        {
            // Fill freed 64-byte blocks with set bits, so that a record allocated from one shows any byte
            // it fails to initialize. This only works where malloc hands freed blocks back uncleared (glibc,
            // for one). macOS clears them, so on macOS this test can't catch the bug.
            std::vector<void*> blocks;
            for (int blockIndex = 0; blockIndex != 32; ++blockIndex)
            {
                blocks.push_back(std::malloc(64));
                std::memset(blocks.back(), 0xff, 64);
            }
            for (void* block : blocks)
            {
                std::free(block);
            }
            writeRead(writer, fragmentName);
        }
        writer.finish();
    }

    // A=1, C=2, G=4, T=8, two bases per byte, first base in the high nibble
    const std::vector<uint8_t> expectedSequence = { 0x18, 0x82, 0x41, 0x21, 0x40 };
    const auto records = readRecords();
    ASSERT_EQ(records.size(), 20u);
    for (const auto& record : records)
    {
        EXPECT_EQ(record.second, expectedSequence);
    }
}

TEST_F(BamletWriterTest, FinishCompletesTheFile)
{
    BamletWriterImpl writer(bamletPath_, contigInfo_, RegionCatalog{});
    writer.initLocusSpec(locusSpec_);
    writeRead(writer, "fragment");
    writer.finish();

    // Checked while the writer is still alive: finish() itself has to write the end-of-file marker.
    BGZF* file = bgzf_open(bamletPath_.c_str(), "r");
    ASSERT_NE(file, nullptr);
    EXPECT_EQ(bgzf_check_EOF(file), 1);
    bgzf_close(file);
    EXPECT_EQ(readRecords().size(), 1u);
}

TEST_F(BamletWriterTest, FinishReportsAFailedClose)
{
    BamletWriterImpl writer(bamletPath_, contigInfo_, RegionCatalog{});
    writer.initLocusSpec(locusSpec_);
    writeRead(writer, "fragment");
    // The record is still buffered, so nothing fails until closing writes it and the end-of-file marker.
    const FileSizeLimit limit(fs::file_size(bamletPath_));

    EXPECT_THROW(writer.finish(), std::runtime_error);
}

TEST_F(BamletWriterTest, FinishReportsAFailedRecordWrite)
{
    BamletWriterImpl writer(bamletPath_, contigInfo_, RegionCatalog{});
    writer.initLocusSpec(locusSpec_);
    const FileSizeLimit limit(fs::file_size(bamletPath_));
    // Many BGZF blocks' worth, so the writer thread's bam_write1 fails part way through, and keeps receiving
    // records after that.
    for (int readIndex = 0; readIndex != 20000; ++readIndex)
    {
        writeRead(writer, "fragment" + std::to_string(readIndex));
    }

    try
    {
        writer.finish();
        FAIL() << "expected the failed write to be reported";
    }
    catch (const std::logic_error& e)
    {
        EXPECT_STREQ(e.what(), "Cannot write alignment");
    }
}

TEST_F(BamletWriterTest, AlignmentsOfARemovedLocusAreNotWritten)
{
    {
        BamletWriterImpl writer(bamletPath_, contigInfo_, RegionCatalog{});
        writer.initLocusSpec(locusSpec_);
        writeRead(writer, "kept");
        writer.removeLocusSpec(kLocusId);
        writeRead(writer, "dropped");
        writer.finish();
    }

    const auto records = readRecords();
    ASSERT_EQ(records.size(), 1u);
    EXPECT_EQ(records.front().first, "kept");
}
