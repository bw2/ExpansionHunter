// The text-dump helpers shared by the parity harnesses that dump loci and fragments (alignment, and locus and
// reviewer_locus through locus_dump.hh) and by the gq one: reads and fragments, tab-separated fields and the encodings
// of alignments and count tables.
#pragma once

#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "graphalign/GraphAlignment.hh"

#include "core/CountTable.hh"
#include "core/Read.hh"

#include "parity_common.hh"

// A read of a dumped fragment
struct DumpRead
{
    int mateNumber;
    bool isReversed;
    std::string bases;
};

inline std::vector<std::string> splitTabs(const std::string& line)
{
    std::vector<std::string> fields;
    std::stringstream in(line);
    std::string field;
    while (std::getline(in, field, '\t'))
    {
        fields.push_back(field);
    }
    return fields;
}

inline std::string encodeAlignment(const graphtools::GraphAlignment& alignment)
{
    return alignment.path().encode() + "\t" + alignment.generateCigar();
}

inline std::string encodeCounts(const ehunter::CountTable& counts)
{
    std::string encoding;
    for (const auto& elementAndCount : counts)
    {
        encoding += (encoding.empty() ? "" : ",") + std::to_string(elementAndCount.first) + ":"
            + std::to_string(elementAndCount.second);
    }
    return encoding.empty() ? "-" : encoding;
}

inline DumpRead toDumpRead(const ehunter::Read& read)
{
    return { read.isFirstMate() ? 1 : 2, read.isReversed(), read.sequence() };
}

// The fields of a read on a fragment or pair line, each after a tab
inline void writeRead(std::ostream& out, const DumpRead& read)
{
    out << "\t" << read.mateNumber << "\t" << (read.isReversed ? 1 : 0) << "\t" << read.bases;
}

// The reads of a fragment or pair line, from field `first` on
inline std::vector<DumpRead> readsFrom(const std::vector<std::string>& fields, size_t first)
{
    std::vector<DumpRead> reads;
    for (size_t index = first; index + 3 <= fields.size(); index += 3)
    {
        reads.push_back({ std::stoi(fields.at(index)), fields.at(index + 1) == "1", fields.at(index + 2) });
    }
    return reads;
}

inline ehunter::Read makeRead(const std::string& fragmentId, const DumpRead& read)
{
    return ehunter::Read(
        ehunter::ReadId(
            fragmentId, read.mateNumber == 1 ? ehunter::MateNumber::kFirstMate : ehunter::MateNumber::kSecondMate),
        read.bases, read.isReversed);
}

// The read pairs of dumped two-read fragments (any fragment type with an id and reads)
template <typename Fragment>
std::vector<std::pair<ehunter::Read, ehunter::Read>> makePairs(const std::vector<Fragment>& fragments)
{
    std::vector<std::pair<ehunter::Read, ehunter::Read>> readPairs;
    for (const auto& fragment : fragments)
    {
        readPairs.emplace_back(
            makeRead(fragment.id, fragment.reads.at(0)), makeRead(fragment.id, fragment.reads.at(1)));
    }
    return readPairs;
}
