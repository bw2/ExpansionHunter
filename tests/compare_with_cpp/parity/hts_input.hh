// Region queries on a BAM/CRAM file, for the harnesses that collect the reads around a locus with htslib themselves
// (alignment, quick, reviewer). Whatever keeps reads from being found throws, since a dump that misses them would only
// make the oracle and the port agree on less input.
#pragma once

#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <htslib/hts.h>
#include <htslib/sam.h>

#include "core/GenomicRegion.hh"
#include "core/HtsHelpers.hh"
#include "core/Read.hh"

struct HtsInput
{
    htsFile* file = nullptr;
    bam_hdr_t* header = nullptr;
    hts_idx_t* index = nullptr;
    bam1_t* record = bam_init1();

    HtsInput(const std::string& readsPath, const std::string& referencePath)
    {
        file = hts_open(readsPath.c_str(), "r");
        if (file == nullptr)
        {
            throw std::runtime_error("cannot open " + readsPath);
        }
        hts_set_fai_filename(file, referencePath.c_str());
        header = sam_hdr_read(file);
        index = sam_index_load(file, readsPath.c_str());
        if (header == nullptr || index == nullptr)
        {
            throw std::runtime_error("cannot read the header or index of " + readsPath);
        }
    }
    HtsInput(const HtsInput&) = delete;
    HtsInput& operator=(const HtsInput&) = delete;
    ~HtsInput()
    {
        bam_destroy1(record);
        hts_idx_destroy(index);
        bam_hdr_destroy(header);
        hts_close(file);
    }
};

// Calls visit(record) for every primary alignment overlapping [start, end) of a contig
template <typename Visit>
void forEachPrimaryRead(HtsInput& input, int32_t contigIndex, int64_t start, int64_t end, Visit visit)
{
    hts_itr_t* iterator = sam_itr_queryi(input.index, contigIndex, start, end);
    if (iterator == nullptr)
    {
        throw std::runtime_error("region query failed");
    }
    int code;
    while ((code = sam_itr_next(input.file, iterator, input.record)) >= 0)
    {
        if (ehunter::htshelpers::isPrimaryAlignment(input.record))
        {
            visit(input.record);
        }
    }
    hts_itr_destroy(iterator);
    if (code < -1)
    {
        throw std::runtime_error("read failure in a region query");
    }
}

// The primary reads of a fragment, by mate number
struct CollectedFragment
{
    std::string id;
    ehunter::FullReadPair mates;
    bool isSecondMateSeenFirst;

    // Its one or two reads in file order: by position, or as they were seen if both have the same position
    std::vector<ehunter::FullRead*> readsInFileOrder()
    {
        if (mates.numMatesSet() == 1)
        {
            return { mates.firstMate ? &*mates.firstMate : &*mates.secondMate };
        }
        const auto position = [](const ehunter::FullRead& read) { return std::make_pair(read.s.chromId, read.s.pos); };
        const auto first = position(*mates.firstMate), second = position(*mates.secondMate);
        if (second < first || (second == first && isSecondMateSeenFirst))
        {
            return { &*mates.secondMate, &*mates.firstMate };
        }
        return { &*mates.firstMate, &*mates.secondMate };
    }
};

// The primary reads overlapping the regions, by fragment, in the order in which the first read of each fragment is
// seen, and the mates that lie outside the regions, looked up at their positions
inline std::vector<CollectedFragment>
collectFragments(HtsInput& input, const std::vector<ehunter::GenomicRegion>& regions)
{
    std::vector<CollectedFragment> fragments;
    std::map<std::string, size_t> indexById;
    const auto addRead = [&](bam1_t* alignment) {
        const ehunter::Read read = ehunter::htshelpers::decodeRead(alignment);
        const auto [it, isNew] = indexById.emplace(read.fragmentId(), fragments.size());
        if (isNew)
        {
            fragments.push_back({ read.fragmentId(), {}, !read.isFirstMate() });
        }
        ehunter::FullReadPair& mates = fragments[it->second].mates;
        auto& slot = read.isFirstMate() ? mates.firstMate : mates.secondMate;
        if (!slot)
        {
            slot = ehunter::FullRead(read, ehunter::htshelpers::decodeAlignmentStats(alignment));
        }
    };
    for (const auto& region : regions)
    {
        forEachPrimaryRead(input, region.contigIndex(), region.start(), region.end(), addRead);
    }
    for (const CollectedFragment& fragment : fragments)
    {
        const bool isFirstMateKnown = fragment.mates.firstMate.has_value();
        const auto& known = isFirstMateKnown ? fragment.mates.firstMate->s : fragment.mates.secondMate->s;
        if (fragment.mates.numMatesSet() == 2 || !known.isPaired || known.mateChromId < 0)
        {
            continue;
        }
        forEachPrimaryRead(input, known.mateChromId, known.matePos, known.matePos + 1, [&](bam1_t* alignment) {
            if (fragment.id == bam_get_qname(alignment)
                && static_cast<bool>(alignment->core.flag & BAM_FREAD1) != isFirstMateKnown)
            {
                addRead(alignment);
            }
        });
    }
    return fragments;
}
