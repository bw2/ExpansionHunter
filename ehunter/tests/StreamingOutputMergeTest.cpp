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

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <zlib.h>

#include "htslib/hts.h"

#include "gtest/gtest.h"

#include "core/GenomicRegion.hh"
#include "io/StreamingOutputMerge.hh"

namespace ehunter
{
// Free helpers defined (with external linkage, not header-declared) in HtsLowMemStreamingSampleAnalysis.cpp.
GenomicRegion clampedContigRegion(int32_t contigIndex, int64_t minStart, int64_t maxEnd, int64_t contigSize, int halo);
}

using namespace ehunter;

namespace
{
std::string readFile(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

void writeFile(const std::string& path, const std::string& content)
{
    std::ofstream out(path, std::ios::binary);
    out << content;
}

// IterativeJsonWriter wrapper format that mergeRegionJsonFiles slices on (a per-contig temp file has no
// RunInfo). Each region file's own RunStats ("Runtime": "1s" here) is discarded by the merge in favor of
// the caller-supplied runStatsJson (see kTestRunStats below), so it's deliberately distinct from that value.
std::string jsonRegionFile(const std::string& body)
{
    return "{\n  \"SampleParameters\": {\n    \"SampleId\": \"s\"\n  },\n  \"LocusResults\": {" + body
        + "\n  },\n  \"RunStats\": {\n    \"Runtime\": \"1s\"\n  }\n}\n";
}

// Stand-ins for the run-wide RunInfo and RunStats a real caller (htsLowMemStreamingSampleAnalysis) would build.
const std::string kTestRunInfo = "{\n    \"Threads\": 99\n  }";
const std::string kTestRunStats = "{\n    \"Runtime\": \"99s\"\n  }";

// The merged output's start, up to and including the opening of LocusResults.
const std::string kMergedHeader = "{\n  \"SampleParameters\": {\n    \"SampleId\": \"s\"\n  },\n  \"RunInfo\": "
    + kTestRunInfo + ",\n  \"LocusResults\": {";
}  // namespace

TEST(ClampedContigRegion, HaloClampedToContigBounds)
{
    // Interior locus: full [minStart-halo, maxEnd+halo].
    const GenomicRegion interior = clampedContigRegion(2, 1500, 1800, 3000, 1000);
    EXPECT_EQ(interior.contigIndex(), 2);
    EXPECT_EQ(interior.start(), 500);
    EXPECT_EQ(interior.end(), 2800);

    // Near contig start: clamped to 0.
    const GenomicRegion atStart = clampedContigRegion(0, 200, 400, 1000, 1000);
    EXPECT_EQ(atStart.start(), 0);
    EXPECT_EQ(atStart.end(), 1000);

    // Near contig end: clamped to contigSize.
    const GenomicRegion atEnd = clampedContigRegion(0, 600, 900, 1000, 1000);
    EXPECT_EQ(atEnd.start(), 0);
    EXPECT_EQ(atEnd.end(), 1000);
}

TEST(MergeRegionJsonFiles, AscendingBodiesJoinedSkippingEmpty)
{
    const std::string f0 = "/tmp/eh_merge_json_0.json";
    const std::string f1 = "/tmp/eh_merge_json_1.json";
    const std::string f2 = "/tmp/eh_merge_json_2.json";
    const std::string merged = "/tmp/eh_merge_json_merged.json";

    writeFile(f0, jsonRegionFile("\n    \"L0\": {\"a\": 0}"));
    writeFile(f1, jsonRegionFile(""));  // header-only / zero-record interior file
    writeFile(f2, jsonRegionFile("\n    \"L2\": {\"a\": 2}"));

    mergeRegionJsonFiles(merged, { f0, f1, f2 }, kTestRunInfo, kTestRunStats);
    const std::string out = readFile(merged);

    // SampleParameters prefix from file[0] followed by the caller-supplied RunInfo, bodies joined with ", ",
    // empty body skipped (no double comma), caller-supplied RunStats appended (not any region file's own copy).
    const std::string expected = kMergedHeader
        + "\n    \"L0\": {\"a\": 0}, \n    \"L2\": {\"a\": 2}"
          "\n  },\n  \"RunStats\": " + kTestRunStats + "\n}\n";
    EXPECT_EQ(out, expected);

    // Path-vector order is load-bearing: a non-ascending order yields different bytes.
    const std::string mergedSwapped = "/tmp/eh_merge_json_merged_swapped.json";
    mergeRegionJsonFiles(mergedSwapped, { f2, f1, f0 }, kTestRunInfo, kTestRunStats);
    EXPECT_NE(readFile(mergedSwapped), out);

    for (const std::string& p : { f0, f1, f2, merged, mergedSwapped }) { std::remove(p.c_str()); }
}

TEST(MergeRegionJsonFiles, LeadingEmptyFileStillSuppliesSampleParameters)
{
    const std::string f0 = "/tmp/eh_merge_json_lead0.json";
    const std::string f1 = "/tmp/eh_merge_json_lead1.json";
    const std::string merged = "/tmp/eh_merge_json_lead_merged.json";

    writeFile(f0, jsonRegionFile(""));  // empty body first
    writeFile(f1, jsonRegionFile("\n    \"L1\": {\"a\": 1}"));

    mergeRegionJsonFiles(merged, { f0, f1 }, kTestRunInfo, kTestRunStats);
    const std::string out = readFile(merged);

    // No stray leading ", " before the first non-empty body; SampleParameters still emitted.
    const std::string expected = kMergedHeader
        + "\n    \"L1\": {\"a\": 1}"
          "\n  },\n  \"RunStats\": " + kTestRunStats + "\n}\n";
    EXPECT_EQ(out, expected);

    for (const std::string& p : { f0, f1, merged }) { std::remove(p.c_str()); }
}

TEST(MergeRegionJsonFiles, SingleFileBodyKeptRunStatsReplaced)
{
    const std::string f0 = "/tmp/eh_merge_json_single.json";
    const std::string merged = "/tmp/eh_merge_json_single_merged.json";
    writeFile(f0, jsonRegionFile("\n    \"L0\": {\"a\": 0}"));
    mergeRegionJsonFiles(merged, { f0 }, kTestRunInfo, kTestRunStats);

    // Body (and SampleParameters) carried over verbatim; the file's own RunStats ("Runtime": "1s") is
    // discarded in favor of the caller-supplied kTestRunStats ("Runtime": "99s").
    const std::string expected = kMergedHeader
        + "\n    \"L0\": {\"a\": 0}"
          "\n  },\n  \"RunStats\": " + kTestRunStats + "\n}\n";
    EXPECT_EQ(readFile(merged), expected);
    for (const std::string& p : { f0, merged }) { std::remove(p.c_str()); }
}

TEST(MergeRegionVcfFiles, FirstFileVerbatimRestRecordsOnly)
{
    const std::string v0 = "/tmp/eh_merge_vcf_0.vcf";
    const std::string v1 = "/tmp/eh_merge_vcf_1.vcf";
    const std::string v2 = "/tmp/eh_merge_vcf_2.vcf";
    const std::string merged = "/tmp/eh_merge_vcf_merged.vcf";

    writeFile(v0, "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr1\t10\tL0\n");
    writeFile(v1, "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\n");  // header-only (zero records)
    writeFile(v2, "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr2\t20\tL2\n");

    mergeRegionVcfFiles(merged, { v0, v1, v2 });
    const std::string out = readFile(merged);

    const std::string expected =
        "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr1\t10\tL0\n"  // file[0] verbatim (header + record)
        "chr2\t20\tL2\n";                                        // file[2] record only; file[1] contributes nothing
    EXPECT_EQ(out, expected);

    for (const std::string& p : { v0, v1, v2, merged }) { std::remove(p.c_str()); }
}

TEST(MergeRegionFiles, ParallelBgzfOutputDecompressesIdenticallyToPlain)
{
    const std::string v0 = "/tmp/eh_bgzf_vcf_0.vcf";
    const std::string v1 = "/tmp/eh_bgzf_vcf_1.vcf";
    const std::string mergedPlain = "/tmp/eh_bgzf_vcf_merged.vcf";
    const std::string mergedGz = "/tmp/eh_bgzf_vcf_merged.vcf.gz";

    writeFile(v0, "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr1\t10\tL0\nchr1\t20\tL1\n");
    writeFile(v1, "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr2\t30\tL2\n");

    mergeRegionVcfFiles(mergedPlain, { v0, v1 }, 1);
    mergeRegionVcfFiles(mergedGz, { v0, v1 }, 4);

    // gzread passes plain input through unchanged, so first check that the file really is BGZF.
    htsFile* hts = hts_open(mergedGz.c_str(), "r");
    ASSERT_NE(hts, nullptr);
    EXPECT_EQ(hts_get_format(hts)->compression, bgzf);
    hts_close(hts);

    // Decompress with standard zlib gzopen to verify standard gzip compatibility of BGZF output.
    gzFile gz = gzopen(mergedGz.c_str(), "rb");
    ASSERT_NE(gz, nullptr);
    std::string decompressed;
    char buf[4096];
    int n = 0;
    while ((n = gzread(gz, buf, sizeof(buf))) > 0)
    {
        decompressed.append(buf, static_cast<size_t>(n));
    }
    EXPECT_EQ(n, 0);
    EXPECT_EQ(gzclose(gz), Z_OK);

    EXPECT_EQ(decompressed, readFile(mergedPlain));

    for (const std::string& p : { v0, v1, mergedPlain, mergedGz }) { std::remove(p.c_str()); }
}
