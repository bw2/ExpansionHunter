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

#include "core/HtsHelpers.hh"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>

extern "C"
{
#include "htslib/cram.h"
}

#include "spdlog/spdlog.h"

using std::pair;
using std::string;
using std::vector;

namespace spd = spdlog;

namespace ehunter
{
namespace htshelpers
{

// Split a path/URL into (path-component, suffix). The suffix is the first '?' or '#'
// onward (URL query string / fragment); for local paths the suffix is empty.
// This lets us manipulate the file-extension portion of remote URLs without
// corrupting presigned signatures (e.g. `https://…/x.bam?X-Goog-Signature=…`).
static std::pair<std::string, std::string> splitPathAndUrlSuffix(const std::string& pathOrUrl)
{
    const size_t suffixPos = pathOrUrl.find_first_of("?#");
    if (suffixPos == std::string::npos)
    {
        return {pathOrUrl, std::string()};
    }
    return {pathOrUrl.substr(0, suffixPos), pathOrUrl.substr(suffixPos)};
}

/* Open a local or remote .bai, .csi or .crai index file. This supports direct access to files in Google Storage or S3.
 *
 * @param htsFilePtr pointer to an already open .bam or .cram file
 * @param htsFilePath path of the .bam or .cram file (may be a presigned URL with a query string)
 */
hts_idx_t* openHtsIndex(htsFile* htsFilePtr, std::string htsFilePath, const std::string& htsIndexPath) {
    if (!htsIndexPath.empty())
    {
        return sam_index_load3(htsFilePtr, htsFilePath.c_str(), htsIndexPath.c_str(), HTS_IDX_SAVE_REMOTE);
    }

    const std::string indexExt = (htsFilePtr->format.format == cram) ? ".crai" : ".bai";
    const std::string dataExt  = (htsFilePtr->format.format == cram) ? ".cram" : ".bam";

    // Separate the URL's path component from any query/fragment suffix so the suffix
    // (e.g. an S3/GCS signature) is preserved unchanged when we manipulate the extension.
    const auto [pathComponent, urlSuffix] = splitPathAndUrlSuffix(htsFilePath);

    // Attempts 1 and 2 don't log a miss (for a BAM; htslib's CRAM index loader always logs), since one is expected
    // whenever the index uses another name. Attempt 3 reports the failure if nothing is found.
    // Attempt 1: append .bai/.crai to the full path (gives <file>.bam.bai / <file>.cram.crai).
    std::string indexFilePath = pathComponent + indexExt + urlSuffix;
    hts_idx_t* htsIndexPtr_ = sam_index_load3(
        htsFilePtr, htsFilePath.c_str(), indexFilePath.c_str(), HTS_IDX_SAVE_REMOTE | HTS_IDX_SILENT_FAIL);

    if (!htsIndexPtr_)
    {
        // Attempt 2: replace the .bam/.cram extension with .bai/.crai (yields <file>.bai / <file>.crai).
        // Only do this if the path component actually ends in the expected extension — otherwise we'd be
        // truncating arbitrary characters off a URL whose data file lives at a non-standard path.
        if (pathComponent.size() >= dataExt.size()
            && pathComponent.compare(pathComponent.size() - dataExt.size(), dataExt.size(), dataExt) == 0)
        {
            indexFilePath = pathComponent.substr(0, pathComponent.size() - dataExt.size()) + indexExt + urlSuffix;
            htsIndexPtr_ = sam_index_load3(
                htsFilePtr, htsFilePath.c_str(), indexFilePath.c_str(), HTS_IDX_SAVE_REMOTE | HTS_IDX_SILENT_FAIL);
        }
    }

    if (!htsIndexPtr_)
    {
        // Attempt 3: let htslib search for the index. Only its own search finds a .csi (<file>.bam.csi or
        // <file>.csi); given an explicit index path, as above, it never looks for one.
        htsIndexPtr_ = sam_index_load3(htsFilePtr, htsFilePath.c_str(), nullptr, HTS_IDX_SAVE_REMOTE);
    }

    return htsIndexPtr_;
}

bool hasCramExtension(const std::string& htsFilePath)
{
    const std::string pathComponent = splitPathAndUrlSuffix(htsFilePath).first;
    const std::string cramExt = ".cram";
    return pathComponent.size() >= cramExt.size()
        && pathComponent.compare(pathComponent.size() - cramExt.size(), cramExt.size(), cramExt) == 0;
}

void restrictCramDecodingToUsedFields(htsFile* htsFilePtr)
{
    hts_set_opt(htsFilePtr, CRAM_OPT_REQUIRED_FIELDS,
        SAM_QNAME | SAM_FLAG | SAM_RNAME | SAM_POS | SAM_MAPQ | SAM_CIGAR | SAM_RNEXT | SAM_PNEXT | SAM_SEQ | SAM_QUAL);
}

string decodeQuals(bam1_t* htsAlignPtr)
{
    string quals;
    uint8_t* htsQualsPtr = bam_get_qual(htsAlignPtr);
    const int readLength = htsAlignPtr->core.l_qseq;
    quals.resize(readLength);

    for (int index = 0; index < readLength; ++index)
    {
        quals[index] = static_cast<char>(33 + htsQualsPtr[index]);
    }

    return quals;
}

string decodeBases(bam1_t* htsAlignPtr)
{
    string bases;
    uint8_t* htsSeqPtr = bam_get_seq(htsAlignPtr);
    const int32_t readLength = htsAlignPtr->core.l_qseq;
    bases.resize(readLength);

    for (int32_t index = 0; index < readLength; ++index)
    {
        bases[index] = seq_nt16_str[bam_seqi(htsSeqPtr, index)];
    }

    return bases;
}

LinearAlignmentStats decodeAlignmentStats(bam1_t* htsAlignPtr)
{
    LinearAlignmentStats alignmentStats;
    alignmentStats.chromId = htsAlignPtr->core.tid;
    alignmentStats.pos = htsAlignPtr->core.pos; //0-based
    alignmentStats.mapq = htsAlignPtr->core.qual;
    alignmentStats.mateChromId = htsAlignPtr->core.mtid;
    alignmentStats.matePos = htsAlignPtr->core.mpos;

    uint32_t samFlag = htsAlignPtr->core.flag;
    alignmentStats.isPaired = samFlag & BAM_FPAIRED;
    alignmentStats.isMapped = !(samFlag & BAM_FUNMAP);
    alignmentStats.isMateMapped = !(samFlag & BAM_FMUNMAP);
    alignmentStats.isSecondaryAlignment = samFlag & BAM_FSECONDARY;
    alignmentStats.isSupplementaryAlignment = samFlag & BAM_FSUPPLEMENTARY;
    alignmentStats.isFlaggedAsDuplicate = samFlag & BAM_FDUP;
    alignmentStats.isFlaggedAsFailingQualityChecks = samFlag & BAM_FQCFAIL;

    if (alignmentStats.isMapped && htsAlignPtr->core.n_cigar > 0) {
        const uint32_t* cigarPtr = bam_get_cigar(htsAlignPtr);
        if (cigarPtr) {
            alignmentStats.cigar.assign(cigarPtr, cigarPtr + htsAlignPtr->core.n_cigar);
        }
    }

    return alignmentStats;
}

bool isPrimaryAlignment(bam1_t* htsAlignPtr)
{
    return !((htsAlignPtr->core.flag & BAM_FSECONDARY) || (htsAlignPtr->core.flag & BAM_FSUPPLEMENTARY));
}

bool isReadFailure(htsFile* htsFilePtr, const int samReadReturnCode)
{
    if (samReadReturnCode < -1)
    {
        return true;
    }

    // For a CRAM, a failed read of the next container's header also returns -1, like a normal end of the region or
    // file, but leaves cram_eof at 2 instead of 1 (hts_close then warns that "EOF marker is absent")
    return samReadReturnCode == -1 && htsFilePtr->format.format == cram && cram_eof(htsFilePtr->fp.cram) == 2;
}

bool isWholeFileReadFailure(htsFile* htsFilePtr, const int samReadReturnCode)
{
    if (isReadFailure(htsFilePtr, samReadReturnCode))
    {
        return true;
    }

    if (samReadReturnCode != -1 || htsFilePtr->format.format != cram)
    {
        return false;
    }

    // With a thread pool, htslib sets cram_eof to 1 once the pool's queue is empty, even after a failed read, so
    // check instead that the last container read was the EOF container that ends every CRAM since version 2.1
    cram_fd* cramFdPtr = htsFilePtr->fp.cram;
    const bool cramVersionEndsWithEofContainer
        = cram_major_vers(cramFdPtr) > 2 || (cram_major_vers(cramFdPtr) == 2 && cram_minor_vers(cramFdPtr) >= 1);
    return cramVersionEndsWithEofContainer && !cram_container_is_empty(cramFdPtr);
}

/// Lower-case version of htslib seq_nt16_str table;
class Cache_seq_nt16_str_lc
{
public:
    Cache_seq_nt16_str_lc()
    {
        for (unsigned i(0); i < 16; ++i)
        {
            data[i] = std::tolower(seq_nt16_str[i]);
        }
    }

    char data[16];
};

static Cache_seq_nt16_str_lc seq_nt16_str_lc;

ReadId decodeReadId(bam1_t* htsAlignPtr) {
    const uint32_t samFlag = htsAlignPtr->core.flag;
    const bool isFirstMate = samFlag & BAM_FREAD1;

    const char* qname(bam_get_qname(htsAlignPtr));
    MateNumber mateNumber = isFirstMate ? MateNumber::kFirstMate : MateNumber::kSecondMate;
    ReadId readId(qname, mateNumber);

    return readId;
}

Read decodeRead(bam1_t* htsAlignPtr)
{
    ReadId readId = decodeReadId(htsAlignPtr);

    const uint32_t samFlag = htsAlignPtr->core.flag;
    const bool isReversed = samFlag & BAM_FREVERSE;

    string bases;

    {
        // Decode bases and convert low-quality bases to lowercase:
        static const uint8_t lowBaseQualityCutoff(20);

        const uint8_t* htsSeqPtr = bam_get_seq(htsAlignPtr);
        const uint8_t* htsQualPtr = bam_get_qual(htsAlignPtr);
        const int32_t readLength = htsAlignPtr->core.l_qseq;
        bases.resize(readLength);

        for (int32_t index = 0; index < readLength; ++index)
        {
            const char* converter((htsQualPtr[index] <= lowBaseQualityCutoff) ? seq_nt16_str_lc.data : seq_nt16_str);
            bases[index] = converter[bam_seqi(htsSeqPtr, index)];
        }
    }

    return { std::move(readId), std::move(bases), isReversed };
}

ReferenceContigInfo decodeContigInfo(bam_hdr_t* htsHeaderPtr)
{
    vector<pair<string, int64_t>> contigNamesAndSizes;
    const int32_t numContigs = htsHeaderPtr->n_targets;
    contigNamesAndSizes.reserve(numContigs);

    for (int32_t contigIndex = 0; contigIndex != numContigs; ++contigIndex)
    {
        const string contig = htsHeaderPtr->target_name[contigIndex];
        int64_t size = htsHeaderPtr->target_len[contigIndex];
        contigNamesAndSizes.push_back(std::make_pair(contig, size));
    }

    return ReferenceContigInfo(contigNamesAndSizes);
}

} // namespace htshelpers
}
