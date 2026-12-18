//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Felix Schlesinger <fschlesinger@illumina.com>,
//         Egor Dolzhenko <edolzhenko@illumina.com>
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

#include "io/BamletWriter.hh"

#include <exception>
#include <vector>

#include <boost/algorithm/string/join.hpp>

#include "spdlog/spdlog.h"

// cppcheck-suppress missingInclude
#include "htslib/bgzf.h"
// cppcheck-suppress missingInclude
#include "htslib/kseq.h"
// cppcheck-suppress missingInclude
#include "htslib/sam.h"

using graphtools::GraphAlignment;
using graphtools::GraphReferenceMapping;
using graphtools::ReferenceInterval;
using std::string;
using std::to_string;
using std::vector;

namespace ehunter
{

void BamletWriter::initLocusSpec([[maybe_unused]] const LocusSpecification& locusSpec) {}

void BamletWriter::removeLocusSpec([[maybe_unused]] const std::string& locusId) {}

void BamletWriter::write(
    [[maybe_unused]] const std::string& locusId,
    [[maybe_unused]] const std::string& fragmentName,
    [[maybe_unused]] const std::string& query,
    [[maybe_unused]] bool isFirstMate,
    [[maybe_unused]] bool isReversed,
    [[maybe_unused]] bool isMateReversed,
    [[maybe_unused]] const graphtools::GraphAlignment& alignment)
{
}

// Set a base in the bit-backed read sequence representation of a BAM record. (4 bits per base).
// Sets position i to base c in sequence s.
#define bam1_seq_seti(s, i, c) ((s)[(i) >> 1] = ((s)[(i) >> 1] & 0xf << (((i)&1) << 2)) | (c) << ((~(i)&1) << 2))

BamletWriterImpl::BamletWriterImpl(
    const string& bamletPath, const ReferenceContigInfo& contigInfo, const RegionCatalog& regionCatalog)
    : filePtr_(hts_open(bamletPath.c_str(), "wb"), hts_close)
    , bamHeader_(bam_hdr_init(), bam_hdr_destroy)
    , contigInfo_(contigInfo)
{
    // Validate the open before doing anything else: writeHeader() dereferences filePtr_->fp.bgzf, so a
    // failed hts_open (e.g. an unwritable output directory) would otherwise be a null dereference.
    if (!filePtr_ || !filePtr_->fp.bgzf)
    {
        throw std::runtime_error("Failed to open bamlet output file: " + bamletPath);
    }

    for (const auto& locusSpec : regionCatalog)
    {
        initLocusSpec(locusSpec);
    }

    writeHeader();

    // Force htslib to build the header's name->tid dictionary (bamHeader_->hrecs) now, on this single
    // constructing thread. bam_hdr_write above serializes the manually-built header without hrecs, so the
    // first bam_name2id() in write() would otherwise lazily populate hrecs and mutate the shared header —
    // a data race once multiple worker threads call write() concurrently (parallel optimized-streaming
    // genotyping). After this warm-up, every later bam_name2id() is a read-only dictionary lookup.
    if (contigInfo_.numContigs() > 0)
    {
        bam_name2id(bamHeader_.get(), contigInfo_.getContigName(0).c_str());
    }

    // Launch the async writer only after the file, header, and contig dictionary are fully initialized.
    // If any step above throws, writeThread_ is still default-constructed (non-joinable), so the failed
    // construction unwinds cleanly — a joinable std::thread destroyed during stack unwinding would call
    // std::terminate.
    writeThread_ = std::thread(&BamletWriterImpl::writeHtsAlignments, this);
}

void BamletWriterImpl::initLocusSpec(const LocusSpecification& locusSpec)
{
    std::lock_guard<std::mutex> lock(graphReferenceMappingsMutex_);
    if (graphReferenceMappings_.find(locusSpec.locusId()) != graphReferenceMappings_.end())
    {
        return;
    }

    GraphReferenceMapping graphReferenceMapping(&locusSpec.regionGraph());

    for (const auto& nodeAndRegion : locusSpec.referenceProjectionOfNodes())
    {
        const graphtools::NodeId nodeId = nodeAndRegion.first;
        const auto& region = nodeAndRegion.second;
        const auto& regionEncoding = encode(contigInfo_, region);
        ReferenceInterval referenceInterval = ReferenceInterval::parseRegion(regionEncoding);
        graphReferenceMapping.addMapping(nodeId, referenceInterval);
    }

    graphReferenceMappings_.emplace(locusSpec.locusId(), graphReferenceMapping);
}

void BamletWriterImpl::removeLocusSpec(const std::string& locusId)
{
    std::lock_guard<std::mutex> lock(graphReferenceMappingsMutex_);
    graphReferenceMappings_.erase(locusId);
}

void BamletWriterImpl::finish()
{
    // Drain and join the writer thread (idempotent: the destructor checks joinable() so a second
    // teardown is a no-op).
    if (writeThread_.joinable())
    {
        writeQueue_.push(nullptr);
        writeThread_.join();
    }

    // Re-raise a failure that occurred on the writer thread (it captured the exception instead of letting
    // it escape and call std::terminate). This runs on a normal call path, so the throw propagates to the
    // caller (main's catch) as intended. Clear it first so the destructor does not also report it.
    if (writeThreadException_)
    {
        std::exception_ptr captured = writeThreadException_;
        writeThreadException_ = nullptr;
        std::rethrow_exception(captured);
    }

    // Close here rather than in the destructor, whose hts_close result would be lost: closing writes the last
    // BGZF block and the EOF marker, so a failure (e.g. a full disk) leaves a truncated bamlet.
    if (filePtr_)
    {
        const string bamletPath = filePtr_->fn;
        if (hts_close(filePtr_.release()) != 0)
        {
            throw std::runtime_error("Failed to finish writing bamlet output file " + bamletPath);
        }
    }
}

BamletWriterImpl::~BamletWriterImpl()
{
    // Ensure the writer thread is always joined, even if finish() was never called (e.g. an exception
    // unwound past the finish() call site). A destructor is implicitly noexcept, so it must NOT rethrow a
    // captured writer-thread failure — that would call std::terminate. Errors are meant to be surfaced by
    // finish(); if one reaches only the destructor, log it instead of throwing.
    if (writeThread_.joinable())
    {
        writeQueue_.push(nullptr);
        writeThread_.join();
    }

    if (writeThreadException_)
    {
        try
        {
            std::rethrow_exception(writeThreadException_);
        }
        catch (const std::exception& e)
        {
            spdlog::error("Bamlet writer thread failed (surfaced only at teardown): {}", e.what());
        }
        catch (...)
        {
            spdlog::error("Bamlet writer thread failed with an unknown exception (surfaced only at teardown)");
        }
    }
}

void BamletWriterImpl::writeHeader()
{
    const string initHeader = "@HD\tVN:1.4\tSO:unknown\n";
    bamHeader_->l_text = strlen(initHeader.c_str());
    bamHeader_->text = strdup(initHeader.c_str());
    bamHeader_->n_targets = contigInfo_.numContigs();

    // All this memory gets freed by the header (bam_hdr_destroy) using free
    bamHeader_->target_len = (uint32_t*)calloc(contigInfo_.numContigs(), sizeof(uint32_t));
    bamHeader_->target_name = (char**)calloc(contigInfo_.numContigs(), sizeof(char*));

    for (int index = 0; index != contigInfo_.numContigs(); ++index)
    {
        const string& contigName = contigInfo_.getContigName(index);
        bamHeader_->target_name[index] = (char*)malloc(contigName.length() + 1);
        memcpy(bamHeader_->target_name[index], contigName.c_str(), contigName.length() + 1);
        bamHeader_->target_len[index] = contigInfo_.getContigSize(index);
    }

    if (bam_hdr_write(filePtr_->fp.bgzf, bamHeader_.get()) != 0)
    {
        throw std::logic_error("Failed to write header");
    }
}

void BamletWriterImpl::write(
    const string& locusId, const string& fragmentName, const string& query, bool isFirstMate, bool isReversed,
    bool isMateReversed, const GraphAlignment& alignment)
{
    // Look up the (immutable, once-inserted) mapping under the lock, then use it after unlocking: an
    // unordered_map element reference stays valid across other threads' inserts/rehashes — only the
    // lookup itself must not race with a concurrent emplace in initLocusSpec().
    const GraphReferenceMapping* referenceMappingPtr = nullptr;
    {
        std::lock_guard<std::mutex> lock(graphReferenceMappingsMutex_);
        const auto cachedMapping = graphReferenceMappings_.find(locusId);
        if (cachedMapping == graphReferenceMappings_.end())
        {
            return;
        }
        referenceMappingPtr = &cachedMapping->second;
    }
    const GraphReferenceMapping& referenceMapping = *referenceMappingPtr;
    auto optionalReferenceInterval = referenceMapping.map(alignment.path());

    if (optionalReferenceInterval)
    {
        write(*optionalReferenceInterval, fragmentName, query, isFirstMate, isReversed, isMateReversed, alignment);
    }
    else
    {
        ReferenceInterval interval("", -1, -1);
        write(interval, fragmentName, query, isFirstMate, isReversed, isMateReversed, alignment);
    }
}

// TODO: Consider moving to graph tools
static string summarizeAlignment(const GraphAlignment& alignment)
{
    const vector<string> customTagComponents
        = { alignment.path().graphRawPtr()->graphId, to_string(alignment.path().startPosition()),
            alignment.generateCigar() };

    return boost::algorithm::join(customTagComponents, ",");
}

static const string graphAlignmentBamTag = "XG";

static vector<int> extractQualityScores(const string& query)
{
    const int kLowQualityScore = 0;
    const int kHighQualityScore = 40;

    vector<int> qualities;
    qualities.resize(query.length());

    for (int index = 0; index != static_cast<int>(query.size()); ++index)
    {
        qualities[index] = isupper(query[index]) ? kHighQualityScore : kLowQualityScore;
    }

    return qualities;
}

void BamletWriterImpl::write(
    const ReferenceInterval& interval, const string& fragmentName, const string& query, bool isFirstMate,
    bool isReversed, bool isMateReversed, const GraphAlignment& alignment)
{

    bam1_t* htsAlignmentPtr = bam_init1();

    if (interval.contig.empty())
    {
        htsAlignmentPtr->core.tid = -1;
    }
    else
    {
        htsAlignmentPtr->core.tid = bam_name2id(bamHeader_.get(), interval.contig.c_str());
        if (htsAlignmentPtr->core.tid == -1)
        {
            throw std::logic_error("Unknown contig name " + interval.contig);
        }
    }

    htsAlignmentPtr->core.pos = interval.start;
    htsAlignmentPtr->core.mtid = -1;
    htsAlignmentPtr->core.mpos = -1;
    htsAlignmentPtr->core.flag = BAM_FUNMAP;

    htsAlignmentPtr->core.flag += BAM_FPAIRED + BAM_FMUNMAP;

    if (isReversed)
        htsAlignmentPtr->core.flag += BAM_FREVERSE;
    if (isMateReversed)
        htsAlignmentPtr->core.flag += BAM_FMREVERSE;

    htsAlignmentPtr->core.flag += isFirstMate ? BAM_FREAD1 : BAM_FREAD2;

    const vector<int> qualities = extractQualityScores(query);

    htsAlignmentPtr->core.l_qname = fragmentName.length() + 1; // +1 includes the tailing '\0'
    htsAlignmentPtr->core.l_qseq = query.length();
    htsAlignmentPtr->core.n_cigar = 0; // we have no cigar sequence

    //`q->data` structure: qname-cigar-seq-qual-aux
    int seqQualLength = (int)(1.5 * query.length() + (query.length() % 2 != 0));
    htsAlignmentPtr->l_data = htsAlignmentPtr->core.l_qname + seqQualLength;
    htsAlignmentPtr->m_data = htsAlignmentPtr->l_data;
    kroundup32(htsAlignmentPtr->m_data);
    htsAlignmentPtr->data = (uint8_t*)realloc(htsAlignmentPtr->data, htsAlignmentPtr->m_data);
    memcpy(htsAlignmentPtr->data, fragmentName.c_str(), htsAlignmentPtr->core.l_qname); // first set qname

    uint8_t* htsSequencePtr = bam_get_seq(htsAlignmentPtr);
    // bam1_seq_seti keeps the other base in each byte, so start from zeros: otherwise an odd-length read's last
    // byte keeps an uninitialized low nibble from the realloc above, and the bamlet's bytes aren't reproducible.
    memset(htsSequencePtr, 0, (htsAlignmentPtr->core.l_qseq + 1) / 2);
    for (int index = 0; index < htsAlignmentPtr->core.l_qseq; ++index)
    {
        bam1_seq_seti(htsSequencePtr, index, seq_nt16_table[(unsigned char)query[index]]);
    }

    htsSequencePtr = bam_get_qual(htsAlignmentPtr);
    if (!qualities.empty() && qualities.size() != query.length())
    {
        throw std::logic_error("Mismatched sequence and quality lengths");
    }

    for (unsigned index = 0; index < query.length(); ++index)
    {
        htsSequencePtr[index] = qualities.empty() ? 0xFF : qualities[index];
    }

    string alignmentEncoding = summarizeAlignment(alignment);
    bam_aux_append(
        htsAlignmentPtr, graphAlignmentBamTag.c_str(), 'Z', alignmentEncoding.length() + 1,
        reinterpret_cast<uint8_t*>(&alignmentEncoding[0]));

    writeQueue_.push(htsAlignmentPtr);
}

void BamletWriterImpl::writeHtsAlignments()
{
    // An exception escaping this function (the writer thread's top-level routine) would call
    // std::terminate, so capture it for finish() to re-raise on the main thread.
    try
    {
        bam1_t* htsAlignmentPtr(nullptr);
        while (true)
        {
            writeQueue_.pop(htsAlignmentPtr);
            if (not htsAlignmentPtr)
                return;
            // bam_write1 returns the number of bytes written (>0) on success and a negative value on
            // failure; it never returns 0, so the error must be detected with `< 0`.
            // After a failure, keep popping and freeing records without writing them until finish(), rather than
            // leaving the records that worker threads go on queuing to pile up. finish() reports the first error.
            if (!writeThreadException_ && bam_write1(filePtr_->fp.bgzf, htsAlignmentPtr) < 0)
            {
                writeThreadException_ = std::make_exception_ptr(std::logic_error("Cannot write alignment"));
            }
            bam_destroy1(htsAlignmentPtr);
        }
    }
    catch (...)
    {
        writeThreadException_ = std::current_exception();
    }
}

}
