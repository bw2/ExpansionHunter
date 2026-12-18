//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Egor Dolzhenko <edolzhenko@illumina.com>,
//         Mitch Bekritsky <mbekritsky@illumina.com>, Richard Shaw
// Concept: Michael Eberle <meberle@illumina.com>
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

#include "core/Reference.hh"

#include <algorithm>
#include <memory>
#include <stdexcept>

using std::string;
using std::to_string;
using std::vector;

namespace ehunter
{

FastaReference::FastaReference(const string& referencePath, const ReferenceContigInfo& contigInfo)
    : referencePath_(referencePath)
    , fastaContigInfo_({})
    , bamHeaderContigInfo_(contigInfo)
{
    htsFastaIndexPtr_ = fai_load(referencePath_.c_str());
    if (!htsFastaIndexPtr_)
    {
        throw std::runtime_error("Failed to load FASTA index for " + referencePath_);
    }

    std::vector<std::pair<std::string, int64_t>> internalNamesAndSizes;

    for (int contigIndex = 0; contigIndex != faidx_nseq(htsFastaIndexPtr_); ++contigIndex)
    {
        const char* sequenceName = faidx_iseq(htsFastaIndexPtr_, contigIndex);
        int64_t sequenceLength = faidx_seq_len(htsFastaIndexPtr_, sequenceName);
        internalNamesAndSizes.emplace_back(sequenceName, sequenceLength);
    }

    fastaContigInfo_ = ReferenceContigInfo(internalNamesAndSizes);
    assertConsistency();
}

void FastaReference::assertConsistency() const
{
    // This is a stub for a function that should throw an error unless all of the following holds
    // 1. Every reference sequence (used in the catalog) has an ID from the BAM header (up to 'chr' mismatches)
    // 2. Same name refers to same chromosome (coordinate system)
}

FastaReference::~FastaReference() {
    fai_destroy(htsFastaIndexPtr_);
}

string FastaReference::getSequence(const string& contigName, int64_t start, int64_t end)
{
    const auto extractionError = [&]() {
        return std::runtime_error(
            "Unable to extract " + contigName + ":" + to_string(start) + "-" + to_string(end) + " from "
            + referencePath_);
    };

	// Use find() rather than operator[] on the cache-hit path: operator[] default-inserts on a miss,
	// which structurally mutates the map. Keeping reads non-mutating lets multiple worker threads call
	// getSequence() concurrently on an already-loaded contig (the cached string itself is immutable
	// until clearContigCache()).
	const auto cachedContig = contigCache_.find(contigName);
	if (cachedContig != contigCache_.end())
	{
		// Fail like the uncached path below, rather than letting substr truncate at the contig end
		const string& contig = cachedContig->second;
		if (start < 0 || end < start || end > static_cast<int64_t>(contig.size()))
		{
			throw extractionError();
		}
		return contig.substr(start, end - start);
	}

	//std::cout << "getSequence cache miss: " << contigName << ":" << start << "-" << end << std::endl;

    const int contigIndex = fastaContigInfo_.getContigId(contigName);
    const char* contigNamePtr = faidx_iseq(htsFastaIndexPtr_, contigIndex);

    int extractedLength;
    // This htslib function is 0-based closed but our coordinates are half open
    char* sequencePtr = faidx_fetch_seq(htsFastaIndexPtr_, contigNamePtr, start, end - 1, &extractedLength);

    if (!sequencePtr || extractedLength < 0 || extractedLength < end - start)
    {
        free(sequencePtr);
        throw extractionError();
    }

    string sequence(sequencePtr);
    free(sequencePtr);
    std::transform(sequence.begin(), sequence.end(), sequence.begin(), ::toupper);

    return sequence;
}

//std::unordered_map<std::string, std::string> contigCache_;
//void loadContigIntoCache(const std::string& contigIndex) const;
void FastaReference::loadContigIntoCache(const std::string& contigName)
{
	// if the contig is already in the cache, throw an error
	if (contigCache_.find(contigName) != contigCache_.end())
	{
		throw std::runtime_error("Contig " + contigName + " is already in the cache");
	}

	const int contigIndex = fastaContigInfo_.getContigId(contigName);
	const int contigSize = fastaContigInfo_.getContigSize(contigIndex);

	const char* contigNamePtr = faidx_iseq(htsFastaIndexPtr_, contigIndex);

	int extractedLength;
	// This htslib function is 0-based closed but our coordinates are half open
	char* sequencePtr = faidx_fetch_seq(htsFastaIndexPtr_, contigNamePtr, 0, contigSize - 1, &extractedLength);

	if (!sequencePtr || extractedLength < 0 || extractedLength < contigSize)
	{
		throw std::runtime_error("Unable to load contig " + contigName + " from " + referencePath_);
	}

	string sequence(sequencePtr);
	free(sequencePtr);
	std::transform(sequence.begin(), sequence.end(), sequence.begin(), ::toupper);

	contigCache_.emplace(string(contigName), std::move(sequence));
}

void FastaReference::clearContigCache()
{
	contigCache_.clear();
}

string FastaReference::getSequence(const GenomicRegion& region)
{
    return getSequence(bamHeaderContigInfo_.getContigName(region.contigIndex()), region.start(), region.end());
}

}
