//
// ExpansionHunter
// Copyright 2016-2021 Illumina, Inc.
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

#include "reviewer/CompressedReadViz.hh"

#include <algorithm>
#include <array>
#include <cctype>
#include <limits>
#include <list>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

#include "graphalign/GraphAlignmentOperations.hh"
#include "graphalign/LinearAlignmentOperations.hh"

namespace ehunter
{
namespace reviewer
{

namespace
{

using graphtools::getQuerySequencesForEachNode;
using graphtools::getSequencesForEachOperation;
using graphtools::Graph;
using graphtools::NodeId;
using graphtools::OperationType;
using graphtools::Path;

constexpr int kFlankBasesToKeep = 50;
constexpr uint8_t kNodeFlagIsLoop = 0x01;
constexpr uint8_t kNodeFlagIsAscii = 0x02;

constexpr uint8_t kReadFlagIsReversed = 0x01;
constexpr uint8_t kReadFlagIsAmbiguous = 0x02;
constexpr uint8_t kReadFlagEndAtHapLen = 0x04;
constexpr uint8_t kReadFlagIsOfftarget = 0x08;

constexpr int kMaxInlineOpLen = 30;
constexpr uint8_t kInlineLenEscape = 31;

inline bool isStandardAcgt(char c)
{
    return c == 'A' || c == 'C' || c == 'G' || c == 'T';
}

inline int encodeAcgt2Bit(char c)
{
    switch (c)
    {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return -1;
    }
}

inline char decodeAcgt2Bit(uint8_t v)
{
    static constexpr char kBases[4] = { 'A', 'C', 'G', 'T' };
    return kBases[v & 0x03];
}

inline std::string toUpperAscii(const std::string& s)
{
    std::string out;
    out.reserve(s.size());
    for (char c : s)
    {
        out.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
    }
    return out;
}

inline bool isAllStandardAcgt(const std::string& s)
{
    return std::all_of(s.begin(), s.end(), isStandardAcgt);
}

inline uint32_t zigzagEncode(int32_t v)
{
    return (static_cast<uint32_t>(v) << 1) ^ static_cast<uint32_t>(v >> 31);
}

inline int32_t zigzagDecode(uint32_t u)
{
    return static_cast<int32_t>((u >> 1) ^ -static_cast<uint32_t>(u & 1u));
}

class ByteWriter
{
public:
    void writeU8(uint8_t v) { buf_.push_back(v); }

    void writeVarint(uint32_t v)
    {
        while (v >= 0x80u)
        {
            buf_.push_back(static_cast<uint8_t>((v & 0x7Fu) | 0x80u));
            v >>= 7;
        }
        buf_.push_back(static_cast<uint8_t>(v));
    }

    void writeSVarint(int32_t v) { writeVarint(zigzagEncode(v)); }

    void writeBytes(const std::string& s)
    {
        buf_.insert(buf_.end(), s.begin(), s.end());
    }

    void writePacked2Bit(const std::string& bases)
    {
        const size_t numBytes = (bases.size() + 3) / 4;
        const size_t startOffset = buf_.size();
        buf_.resize(startOffset + numBytes, 0);
        for (size_t i = 0; i < bases.size(); ++i)
        {
            const int code = encodeAcgt2Bit(bases[i]);
            if (code > 0)
            {
                buf_[startOffset + (i >> 2)] |= static_cast<uint8_t>(code << ((i & 3) * 2));
            }
        }
    }

    void writeBaseStream(const std::string& bases)
    {
        if (bases.empty())
        {
            return;
        }
        std::vector<std::pair<uint32_t, uint8_t>> nonAcgt;
        for (size_t i = 0; i < bases.size(); ++i)
        {
            if (encodeAcgt2Bit(bases[i]) < 0)
            {
                nonAcgt.emplace_back(static_cast<uint32_t>(i), static_cast<uint8_t>(bases[i]));
            }
        }
        writeVarint(static_cast<uint32_t>(nonAcgt.size()));
        uint32_t prevIdx = 0;
        for (size_t i = 0; i < nonAcgt.size(); ++i)
        {
            const uint32_t idx = nonAcgt[i].first;
            const uint32_t delta = (i == 0) ? idx : (idx - prevIdx - 1);
            writeVarint(delta);
            writeU8(nonAcgt[i].second);
            prevIdx = idx;
        }
        writePacked2Bit(bases);
    }

    const std::vector<uint8_t>& bytes() const { return buf_; }

private:
    std::vector<uint8_t> buf_;
};

class ByteReader
{
public:
    explicit ByteReader(const std::vector<uint8_t>& buf)
        : buf_(buf)
    {
    }

    bool eof() const { return pos_ >= buf_.size(); }
    size_t remaining() const { return buf_.size() - pos_; }

    uint8_t readU8()
    {
        if (pos_ >= buf_.size())
        {
            throw std::runtime_error("CompressedReadViz: unexpected end of buffer");
        }
        return buf_[pos_++];
    }

    uint32_t readVarint()
    {
        uint32_t result = 0;
        int shift = 0;
        while (true)
        {
            if (shift >= 35)
            {
                throw std::runtime_error("CompressedReadViz: varint overflow");
            }
            const uint8_t byte = readU8();
            if (shift == 28 && (byte & 0xF0u) != 0)
            {
                throw std::runtime_error("CompressedReadViz: varint exceeds uint32 range");
            }
            result |= static_cast<uint32_t>(byte & 0x7Fu) << shift;
            if ((byte & 0x80u) == 0)
            {
                return result;
            }
            shift += 7;
        }
    }

    int32_t readSVarint() { return zigzagDecode(readVarint()); }

    std::string readAscii(size_t len)
    {
        if (len > remaining())
        {
            throw std::runtime_error("CompressedReadViz: truncated ASCII string");
        }
        std::string s(reinterpret_cast<const char*>(buf_.data() + pos_), len);
        pos_ += len;
        return s;
    }

    std::string readPacked2Bit(size_t numBases)
    {
        const size_t numBytes = (numBases + 3) / 4;
        if (numBytes > remaining())
        {
            throw std::runtime_error("CompressedReadViz: truncated 2-bit base stream");
        }
        std::string out(numBases, 'A');
        for (size_t i = 0; i < numBases; ++i)
        {
            const uint8_t byte = buf_[pos_ + (i >> 2)];
            out[i] = decodeAcgt2Bit(static_cast<uint8_t>((byte >> ((i & 3) * 2)) & 0x03u));
        }
        pos_ += numBytes;
        return out;
    }

    std::string readBaseStream(size_t totalBases)
    {
        if (totalBases == 0)
        {
            return {};
        }
        const uint32_t numNonAcgt = readVarint();
        if (numNonAcgt > totalBases || numNonAcgt > remaining() / 2)
        {
            throw std::runtime_error("CompressedReadViz: invalid non-ACGT base count");
        }
        std::vector<std::pair<size_t, char>> nonAcgt;
        nonAcgt.reserve(numNonAcgt);
        size_t idx = 0;
        for (uint32_t i = 0; i < numNonAcgt; ++i)
        {
            const uint32_t delta = readVarint();
            const uint8_t ch = readU8();
            idx = (i == 0) ? static_cast<size_t>(delta) : (idx + 1 + static_cast<size_t>(delta));
            if (idx >= totalBases)
            {
                throw std::runtime_error("CompressedReadViz: non-ACGT index out of bounds");
            }
            nonAcgt.emplace_back(idx, static_cast<char>(ch));
        }
        std::string bases = readPacked2Bit(totalBases);
        for (const auto& entry : nonAcgt)
        {
            bases[entry.first] = entry.second;
        }
        return bases;
    }

private:
    const std::vector<uint8_t>& buf_;
    size_t pos_ = 0;
};

enum class RawOpKind : uint8_t
{
    kMatch,
    kMismatch,
    kDeletion,
    kSoftclip,
    kInsertion
};

struct RawOp
{
    RawOpKind kind;
    int length;
    std::string bases;
};

enum class BaseStateKind : uint8_t
{
    kMatch,
    kMismatch,
    kDeletion,
    kSoftclip
};

struct TrimmedReadState
{
    int start = 0;
    int end = 0;
    bool isReversed = false;
    bool isAmbiguous = false;
    bool isOfftarget = false;
    std::vector<BaseStateKind> states;
    std::vector<char> queryBases;
    std::vector<int> insertions;  // relative offsets in [0, end - start], sorted non-decreasing
};

bool pathsAreIdentical(const Path& a, const Path& b)
{
    return a.nodeIds() == b.nodeIds() && a.startPosition() == b.startPosition() && a.endPosition() == b.endPosition();
}

std::vector<VizPathRun> encodePathRuns(const Path& path)
{
    std::vector<VizPathRun> runs;
    for (NodeId nodeId : path.nodeIds())
    {
        const uint32_t id = static_cast<uint32_t>(nodeId);
        if (!runs.empty() && runs.back().nodeId == id)
        {
            runs.back().count += 1;
        }
        else
        {
            runs.push_back(VizPathRun{ id, 1 });
        }
    }
    return runs;
}

std::string expandPanelHaplotypeSeq(const std::vector<VizNode>& nodes, const std::vector<VizPathRun>& runs)
{
    size_t totalLen = 0;
    for (const auto& run : runs)
    {
        totalLen += nodes[run.nodeId].seq.size() * static_cast<size_t>(run.count);
    }
    std::string hapSeq;
    hapSeq.reserve(totalLen);
    for (const auto& run : runs)
    {
        const std::string& seq = nodes[run.nodeId].seq;
        for (uint32_t c = 0; c < run.count; ++c)
        {
            hapSeq.append(seq);
        }
    }
    return hapSeq;
}

std::optional<TrimmedReadState> extractTrimmedReadState(const ClippedRead& readInfo, int hapLen)
{
    const auto& align = readInfo.align;
    if (align.alignments().empty() || align.alignments().front().operations().empty())
    {
        return std::nullopt;
    }

    int segmentStart = static_cast<int>(readInfo.origin.start());
    const auto& firstOperation = align.alignments().front().front();
    if (firstOperation.type() == OperationType::kSoftclip)
    {
        segmentStart -= static_cast<int>(firstOperation.queryLength());
    }

    std::vector<RawOp> rawOps;
    const size_t numNodes = align.path().numNodes();
    auto readPiecesByNode = getQuerySequencesForEachNode(align, readInfo.read);
    auto nodeReadPieceIt = readPiecesByNode.begin();

    for (size_t nodeIndex = 0; nodeIndex != numNodes; ++nodeIndex)
    {
        const auto node = align.path().getNodeIdByIndex(nodeIndex);
        const auto& nodeSeq = align.path().graphRawPtr()->nodeSeq(node);
        const auto& nodeAlign = align.alignments()[nodeIndex];
        const auto& nodeReadPiece = *nodeReadPieceIt;
        auto opReadPieces = getSequencesForEachOperation(nodeAlign, nodeSeq, nodeReadPiece);
        auto opReadPieceIt = opReadPieces.begin();

        for (const auto& operation : nodeAlign.operations())
        {
            const auto& opQuerySeq = opReadPieceIt->second;
            const int opLen = static_cast<int>(operation.length());
            switch (operation.type())
            {
            case OperationType::kMatch:
                rawOps.push_back(RawOp{ RawOpKind::kMatch, opLen, toUpperAscii(opQuerySeq) });
                break;
            case OperationType::kMismatch:
                rawOps.push_back(RawOp{ RawOpKind::kMismatch, opLen, toUpperAscii(opQuerySeq) });
                break;
            case OperationType::kDeletionFromRef:
                rawOps.push_back(RawOp{ RawOpKind::kDeletion, opLen, {} });
                break;
            case OperationType::kSoftclip:
                rawOps.push_back(RawOp{ RawOpKind::kSoftclip, opLen, toUpperAscii(opQuerySeq) });
                break;
            case OperationType::kInsertionToRef:
                rawOps.push_back(RawOp{ RawOpKind::kInsertion, 0, {} });
                break;
            default:
                break;
            }
            ++opReadPieceIt;
        }
        ++nodeReadPieceIt;
    }

    // Apply the exact same [0, hapLen] trimming semantics as trimSegments() in LanePlot.cpp.
    std::vector<RawOp> trimmedOps;
    int segmentPos = segmentStart;
    auto opIt = rawOps.begin();
    while (opIt != rawOps.end() && segmentPos + opIt->length <= 0)
    {
        segmentPos += opIt->length;
        ++opIt;
    }

    if (opIt != rawOps.end() && segmentPos < 0)
    {
        const int skipLeft = -segmentPos;
        const int availLen = opIt->length + segmentPos;
        const int trimmedLen = std::min(availLen, hapLen);
        std::string trimmedBases;
        if (!opIt->bases.empty())
        {
            trimmedBases = opIt->bases.substr(static_cast<size_t>(skipLeft), static_cast<size_t>(trimmedLen));
        }
        trimmedOps.push_back(RawOp{ opIt->kind, trimmedLen, std::move(trimmedBases) });
        segmentPos += opIt->length;
        ++opIt;
    }

    while (opIt != rawOps.end() && segmentPos < hapLen)
    {
        if (segmentPos + opIt->length > hapLen)
        {
            const int trimmedLen = hapLen - segmentPos;
            std::string trimmedBases;
            if (!opIt->bases.empty())
            {
                trimmedBases = opIt->bases.substr(0, static_cast<size_t>(trimmedLen));
            }
            trimmedOps.push_back(RawOp{ opIt->kind, trimmedLen, std::move(trimmedBases) });
        }
        else
        {
            trimmedOps.push_back(*opIt);
        }
        segmentPos += opIt->length;
        ++opIt;
    }

    const int trimmedStart = std::max(0, segmentStart);
    int totalSpan = 0;
    for (const auto& op : trimmedOps)
    {
        totalSpan += op.length;
    }
    if (totalSpan <= 0)
    {
        return std::nullopt;
    }

    TrimmedReadState readState;
    readState.start = trimmedStart;
    readState.end = trimmedStart + totalSpan;
    readState.isReversed = readInfo.isReversed;
    readState.isAmbiguous = readInfo.consistentWithMultipleHaplotypes;
    readState.isOfftarget = readInfo.isOfftarget;
    readState.states.reserve(static_cast<size_t>(totalSpan));
    readState.queryBases.reserve(static_cast<size_t>(totalSpan));

    int relPos = 0;
    for (const auto& op : trimmedOps)
    {
        switch (op.kind)
        {
        case RawOpKind::kMatch:
            for (int i = 0; i < op.length; ++i)
            {
                readState.states.push_back(BaseStateKind::kMatch);
                readState.queryBases.push_back(op.bases[static_cast<size_t>(i)]);
            }
            relPos += op.length;
            break;
        case RawOpKind::kMismatch:
            for (int i = 0; i < op.length; ++i)
            {
                readState.states.push_back(BaseStateKind::kMismatch);
                readState.queryBases.push_back(op.bases[static_cast<size_t>(i)]);
            }
            relPos += op.length;
            break;
        case RawOpKind::kDeletion:
            for (int i = 0; i < op.length; ++i)
            {
                readState.states.push_back(BaseStateKind::kDeletion);
                readState.queryBases.push_back('\0');
            }
            relPos += op.length;
            break;
        case RawOpKind::kSoftclip:
            for (int i = 0; i < op.length; ++i)
            {
                readState.states.push_back(BaseStateKind::kSoftclip);
                readState.queryBases.push_back(op.bases[static_cast<size_t>(i)]);
            }
            relPos += op.length;
            break;
        case RawOpKind::kInsertion:
            readState.insertions.push_back(relPos);
            break;
        }
    }

    return readState;
}

std::vector<VizConsensusMismatch> computeConsensusMismatches(
    const std::string& hapSeq, const std::vector<TrimmedReadState>& reads)
{
    const size_t hapLen = hapSeq.size();
    if (reads.size() < 2 || hapLen == 0)
    {
        return {};
    }

    // Track per-position match count and mismatch counts for A/C/G/T (restricting consensus mismatches to standard
    // ACGT reference bases and ACGT mismatch bases avoids any IUPAC interaction and covers >99.9% of clonal edits).
    std::vector<int> matchCounts(hapLen, 0);
    std::vector<std::array<int, 4>> mismatchCounts(hapLen, { 0, 0, 0, 0 });

    for (const auto& read : reads)
    {
        const size_t span = read.states.size();
        for (size_t rel = 0; rel < span; ++rel)
        {
            const size_t pos = static_cast<size_t>(read.start) + rel;
            if (!isStandardAcgt(hapSeq[pos]))
            {
                continue;
            }
            if (read.states[rel] == BaseStateKind::kMatch)
            {
                matchCounts[pos] += 1;
            }
            else if (read.states[rel] == BaseStateKind::kMismatch)
            {
                const int code = encodeAcgt2Bit(read.queryBases[rel]);
                if (code >= 0)
                {
                    mismatchCounts[pos][static_cast<size_t>(code)] += 1;
                }
            }
        }
    }

    std::vector<VizConsensusMismatch> consensus;
    for (size_t pos = 0; pos < hapLen; ++pos)
    {
        if (!isStandardAcgt(hapSeq[pos]))
        {
            continue;
        }
        int bestCode = -1;
        int bestCount = 0;
        for (int c = 0; c < 4; ++c)
        {
            if (mismatchCounts[pos][static_cast<size_t>(c)] > bestCount)
            {
                bestCount = mismatchCounts[pos][static_cast<size_t>(c)];
                bestCode = c;
            }
        }
        // Require a strict net reduction of at least 2 per-read ops so the consensus table always pays for itself.
        if (bestCode >= 0 && bestCount >= matchCounts[pos] + 2)
        {
            consensus.push_back(VizConsensusMismatch{ static_cast<int>(pos), decodeAcgt2Bit(static_cast<uint8_t>(bestCode)) });
        }
    }
    return consensus;
}

void buildResidualRead(
    const std::string& hapSeq,
    const std::vector<char>& consensusByPos,
    const TrimmedReadState& state,
    VizRead& outRead)
{
    outRead.start = state.start;
    outRead.end = state.end;
    outRead.isReversed = state.isReversed;
    outRead.isAmbiguous = state.isAmbiguous;
    outRead.isOfftarget = state.isOfftarget;
    outRead.ops.clear();
    outRead.iupacMatchBases.clear();

    const int span = state.end - state.start;
    size_t insIdx = 0;

    auto emitInsertionsAt = [&](int rel)
    {
        while (insIdx < state.insertions.size() && state.insertions[insIdx] == rel)
        {
            outRead.ops.push_back(VizReadOp{ kCompressedReadVizOpInsertion, rel, 0, {} });
            ++insIdx;
        }
    };

    auto pushOrMergeOp = [&](uint8_t opType, int rel, char baseChar)
    {
        if (!outRead.ops.empty())
        {
            auto& prev = outRead.ops.back();
            if (prev.type == opType && prev.relPos + prev.length == rel)
            {
                prev.length += 1;
                if (opType == kCompressedReadVizOpMismatch || opType == kCompressedReadVizOpSoftclip)
                {
                    prev.bases.push_back(baseChar);
                }
                return;
            }
        }
        VizReadOp op;
        op.type = opType;
        op.relPos = rel;
        op.length = 1;
        if (opType == kCompressedReadVizOpMismatch || opType == kCompressedReadVizOpSoftclip)
        {
            op.bases.push_back(baseChar);
        }
        outRead.ops.push_back(std::move(op));
    };

    for (int rel = 0; rel < span; ++rel)
    {
        emitInsertionsAt(rel);

        const int hapPos = state.start + rel;
        const char consBase = consensusByPos[static_cast<size_t>(hapPos)];
        const BaseStateKind kind = state.states[static_cast<size_t>(rel)];
        const char queryBase = state.queryBases[static_cast<size_t>(rel)];

        switch (kind)
        {
        case BaseStateKind::kMatch:
            if (consBase != '\0')
            {
                pushOrMergeOp(kCompressedReadVizOpRevert, rel, '\0');
            }
            if (!isStandardAcgt(hapSeq[static_cast<size_t>(hapPos)]))
            {
                outRead.iupacMatchBases.push_back(queryBase);
            }
            break;
        case BaseStateKind::kMismatch:
            if (queryBase != consBase)
            {
                pushOrMergeOp(kCompressedReadVizOpMismatch, rel, queryBase);
            }
            break;
        case BaseStateKind::kDeletion:
            pushOrMergeOp(kCompressedReadVizOpDeletion, rel, '\0');
            break;
        case BaseStateKind::kSoftclip:
            pushOrMergeOp(kCompressedReadVizOpSoftclip, rel, queryBase);
            break;
        }
    }
    emitInsertionsAt(span);
}

int computeModeSpan(const std::vector<VizRead>& reads, int hapLen)
{
    std::unordered_map<int, int> counts;
    int bestSpan = 0;
    int bestCount = 0;
    for (const auto& read : reads)
    {
        if (read.end == hapLen)
        {
            continue;
        }
        const int span = read.end - read.start;
        const int c = ++counts[span];
        if (c > bestCount || (c == bestCount && span < bestSpan))
        {
            bestCount = c;
            bestSpan = span;
        }
    }
    return bestSpan;
}

bool segmentsOverlap(const Segment& first, const Segment& second)
{
    const int64_t leftBound = first.start > second.start ? first.start : second.start;
    const int64_t rightBound = first.end < second.end ? first.end : second.end;
    return leftBound <= rightBound;
}

}  // namespace

std::string base64UrlEncode(const std::vector<uint8_t>& bytes)
{
    static constexpr char kAlphabet[65] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";
    std::string out;
    out.reserve((bytes.size() * 4 + 2) / 3);

    size_t i = 0;
    while (i + 3 <= bytes.size())
    {
        const uint32_t triple = (static_cast<uint32_t>(bytes[i]) << 16)
            | (static_cast<uint32_t>(bytes[i + 1]) << 8)
            | static_cast<uint32_t>(bytes[i + 2]);
        out.push_back(kAlphabet[(triple >> 18) & 0x3Fu]);
        out.push_back(kAlphabet[(triple >> 12) & 0x3Fu]);
        out.push_back(kAlphabet[(triple >> 6) & 0x3Fu]);
        out.push_back(kAlphabet[triple & 0x3Fu]);
        i += 3;
    }

    const size_t rem = bytes.size() - i;
    if (rem == 1)
    {
        const uint32_t v = static_cast<uint32_t>(bytes[i]) << 16;
        out.push_back(kAlphabet[(v >> 18) & 0x3Fu]);
        out.push_back(kAlphabet[(v >> 12) & 0x3Fu]);
    }
    else if (rem == 2)
    {
        const uint32_t v = (static_cast<uint32_t>(bytes[i]) << 16) | (static_cast<uint32_t>(bytes[i + 1]) << 8);
        out.push_back(kAlphabet[(v >> 18) & 0x3Fu]);
        out.push_back(kAlphabet[(v >> 12) & 0x3Fu]);
        out.push_back(kAlphabet[(v >> 6) & 0x3Fu]);
    }

    return out;
}

std::vector<uint8_t> base64UrlDecode(const std::string& encoded)
{
    static const std::array<int8_t, 256> kDecodeTable = []
    {
        std::array<int8_t, 256> t;
        t.fill(-1);
        for (int i = 0; i < 26; ++i)
        {
            t[static_cast<size_t>('A' + i)] = static_cast<int8_t>(i);
            t[static_cast<size_t>('a' + i)] = static_cast<int8_t>(26 + i);
        }
        for (int i = 0; i < 10; ++i)
        {
            t[static_cast<size_t>('0' + i)] = static_cast<int8_t>(52 + i);
        }
        t[static_cast<size_t>('-')] = 62;
        t[static_cast<size_t>('+')] = 62;
        t[static_cast<size_t>('_')] = 63;
        t[static_cast<size_t>('/')] = 63;
        return t;
    }();

    size_t len = encoded.size();
    while (len > 0 && encoded[len - 1] == '=')
    {
        --len;
    }
    if (len % 4 == 1)
    {
        throw std::runtime_error("CompressedReadViz: invalid Base64 length");
    }

    std::vector<uint8_t> out;
    out.reserve((len * 3) / 4);

    size_t i = 0;
    while (i + 4 <= len)
    {
        const int8_t v0 = kDecodeTable[static_cast<unsigned char>(encoded[i])];
        const int8_t v1 = kDecodeTable[static_cast<unsigned char>(encoded[i + 1])];
        const int8_t v2 = kDecodeTable[static_cast<unsigned char>(encoded[i + 2])];
        const int8_t v3 = kDecodeTable[static_cast<unsigned char>(encoded[i + 3])];
        if (v0 < 0 || v1 < 0 || v2 < 0 || v3 < 0)
        {
            throw std::runtime_error("CompressedReadViz: invalid Base64 character");
        }
        const uint32_t triple = (static_cast<uint32_t>(v0) << 18) | (static_cast<uint32_t>(v1) << 12)
            | (static_cast<uint32_t>(v2) << 6) | static_cast<uint32_t>(v3);
        out.push_back(static_cast<uint8_t>((triple >> 16) & 0xFFu));
        out.push_back(static_cast<uint8_t>((triple >> 8) & 0xFFu));
        out.push_back(static_cast<uint8_t>(triple & 0xFFu));
        i += 4;
    }

    const size_t rem = len - i;
    if (rem == 2)
    {
        const int8_t v0 = kDecodeTable[static_cast<unsigned char>(encoded[i])];
        const int8_t v1 = kDecodeTable[static_cast<unsigned char>(encoded[i + 1])];
        if (v0 < 0 || v1 < 0)
        {
            throw std::runtime_error("CompressedReadViz: invalid Base64 character");
        }
        out.push_back(static_cast<uint8_t>((static_cast<uint32_t>(v0) << 2) | (static_cast<uint32_t>(v1) >> 4)));
    }
    else if (rem == 3)
    {
        const int8_t v0 = kDecodeTable[static_cast<unsigned char>(encoded[i])];
        const int8_t v1 = kDecodeTable[static_cast<unsigned char>(encoded[i + 1])];
        const int8_t v2 = kDecodeTable[static_cast<unsigned char>(encoded[i + 2])];
        if (v0 < 0 || v1 < 0 || v2 < 0)
        {
            throw std::runtime_error("CompressedReadViz: invalid Base64 character");
        }
        out.push_back(static_cast<uint8_t>((static_cast<uint32_t>(v0) << 2) | (static_cast<uint32_t>(v1) >> 4)));
        out.push_back(static_cast<uint8_t>(((static_cast<uint32_t>(v1) & 0x0Fu) << 4) | (static_cast<uint32_t>(v2) >> 2)));
    }

    return out;
}

std::optional<std::string> encodeCompressedReadViz(
    std::vector<Path> paths,
    const FragById& fragById,
    const FragAssignment& fragAssignment,
    const FragPathAlignsById& fragPathAlignsById)
{
    if (paths.empty())
    {
        return std::nullopt;
    }

    auto infoByRead = extractClippedReads(paths, fragById, fragAssignment, fragPathAlignsById, kFlankBasesToKeep);
    if (infoByRead.empty())
    {
        return std::nullopt;
    }

    // Collapse diploid loci whose two visual paths are identical (homozygous or both alleles capped to the same length)
    // into a single combined panel instead of REViewer's random coin-flip split.
    bool collapsedIdenticalPaths = false;
    if (paths.size() == 2 && pathsAreIdentical(paths[0], paths[1]))
    {
        collapsedIdenticalPaths = true;
        paths.pop_back();
        for (auto& readInfo : infoByRead)
        {
            readInfo.origin = GenomicRegion(0, readInfo.origin.start(), readInfo.origin.end());
            readInfo.consistentWithMultipleHaplotypes = false;
        }
    }

    const Graph& graph = *paths.front().graphRawPtr();
    const size_t numNodes = graph.numNodes();
    std::vector<VizNode> nodes(numNodes);
    for (NodeId nodeId = 0; nodeId != numNodes; ++nodeId)
    {
        nodes[nodeId].isLoop = graph.hasEdge(nodeId, nodeId);
        if (nodeId == 0 && paths[0].firstNodeId() == 0)
        {
            nodes[nodeId].seq = paths[0].getNodeSeq(0);
        }
        else if (nodeId + 1 == numNodes && paths[0].lastNodeId() == nodeId)
        {
            nodes[nodeId].seq = paths[0].getNodeSeq(paths[0].numNodes() - 1);
        }
        else
        {
            nodes[nodeId].seq = graph.nodeSeq(nodeId);
        }
    }

    struct PanelBuild
    {
        std::vector<VizPathRun> runs;
        std::string hapSeq;
        std::vector<VizConsensusMismatch> consensus;
        std::vector<VizRead> reads;
    };

    std::vector<PanelBuild> panelBuilds(paths.size());
    size_t totalTrimmedReads = 0;
    bool anyConsensus = false;

    for (size_t panelIdx = 0; panelIdx < paths.size(); ++panelIdx)
    {
        auto& pb = panelBuilds[panelIdx];
        pb.runs = encodePathRuns(paths[panelIdx]);
        pb.hapSeq = expandPanelHaplotypeSeq(nodes, pb.runs);
        const int hapLen = static_cast<int>(pb.hapSeq.size());

        std::vector<TrimmedReadState> rawReads;
        for (const auto& readInfo : infoByRead)
        {
            if (readInfo.origin.contigIndex() != static_cast<int>(panelIdx))
            {
                continue;
            }
            auto trimmed = extractTrimmedReadState(readInfo, hapLen);
            if (trimmed)
            {
                rawReads.push_back(std::move(*trimmed));
            }
        }

        // Stable sort by (start, end): keeps delta-coded starts minimal and preserves relative order for identical
        // (start, end) intervals so stable sorting by (end, start) during decoding reproduces exact REViewer lanes.
        std::stable_sort(
            rawReads.begin(), rawReads.end(),
            [](const TrimmedReadState& a, const TrimmedReadState& b)
            { return std::tie(a.start, a.end) < std::tie(b.start, b.end); });

        totalTrimmedReads += rawReads.size();

        pb.consensus = computeConsensusMismatches(pb.hapSeq, rawReads);
        if (!pb.consensus.empty())
        {
            anyConsensus = true;
        }

        std::vector<char> consensusByPos(pb.hapSeq.size(), '\0');
        for (const auto& cm : pb.consensus)
        {
            consensusByPos[static_cast<size_t>(cm.pos)] = cm.base;
        }

        pb.reads.resize(rawReads.size());
        for (size_t i = 0; i < rawReads.size(); ++i)
        {
            buildResidualRead(pb.hapSeq, consensusByPos, rawReads[i], pb.reads[i]);
        }
    }

    if (totalTrimmedReads == 0)
    {
        return std::nullopt;
    }

    uint8_t flags = kCompressedReadVizFlagHasStrand;
    if (collapsedIdenticalPaths)
    {
        flags |= kCompressedReadVizFlagCollapsedIdenticalPaths;
    }
    if (anyConsensus)
    {
        flags |= kCompressedReadVizFlagHasConsensusEdits;
    }

    ByteWriter writer;
    writer.writeU8(static_cast<uint8_t>((kCompressedReadVizVersion << 4) | (flags & 0x0Fu)));

    // Section 1: Graph nodes
    writer.writeVarint(static_cast<uint32_t>(nodes.size()));
    for (const auto& node : nodes)
    {
        const bool ascii = !isAllStandardAcgt(node.seq);
        uint8_t nodeFlags = 0;
        if (node.isLoop)
        {
            nodeFlags |= kNodeFlagIsLoop;
        }
        if (ascii)
        {
            nodeFlags |= kNodeFlagIsAscii;
        }
        writer.writeU8(nodeFlags);
        writer.writeVarint(static_cast<uint32_t>(node.seq.size()));
        if (ascii)
        {
            writer.writeBytes(node.seq);
        }
        else
        {
            writer.writePacked2Bit(node.seq);
        }
    }

    // Section 2: Panels
    writer.writeVarint(static_cast<uint32_t>(panelBuilds.size()));
    for (const auto& pb : panelBuilds)
    {
        const int hapLen = static_cast<int>(pb.hapSeq.size());

        // 2a. Run-length encoded haplotype path
        writer.writeVarint(static_cast<uint32_t>(pb.runs.size()));
        for (const auto& run : pb.runs)
        {
            writer.writeVarint(run.nodeId);
            writer.writeVarint(run.count);
        }

        // 2b. Majority-consensus mismatch positions (bases go at the head of this panel's base stream)
        std::string panelBases;
        if (anyConsensus)
        {
            writer.writeVarint(static_cast<uint32_t>(pb.consensus.size()));
            int prevPos = 0;
            for (size_t i = 0; i < pb.consensus.size(); ++i)
            {
                const int pos = pb.consensus[i].pos;
                const uint32_t delta = (i == 0) ? static_cast<uint32_t>(pos) : static_cast<uint32_t>(pos - prevPos - 1);
                writer.writeVarint(delta);
                panelBases.push_back(pb.consensus[i].base);
                prevPos = pos;
            }
        }

        // 2c. Reads
        writer.writeVarint(static_cast<uint32_t>(pb.reads.size()));
        if (pb.reads.empty())
        {
            // Still emit consensus bases if a panel somehow had consensus with 0 reads (impossible, since consensus
            // requires >= 2 reads, but keeps encoder/decoder strictly symmetric).
            writer.writeBaseStream(panelBases);
            continue;
        }

        // 2d. Per-read 4-bit flags (2 reads per byte)
        const size_t flagBytes = (pb.reads.size() + 1) / 2;
        size_t numOpenSpans = 0;
        for (size_t b = 0; b < flagBytes; ++b)
        {
            uint8_t packed = 0;
            for (size_t half = 0; half < 2; ++half)
            {
                const size_t idx = b * 2 + half;
                if (idx >= pb.reads.size())
                {
                    break;
                }
                const auto& r = pb.reads[idx];
                uint8_t nibble = 0;
                if (r.isReversed)
                {
                    nibble |= kReadFlagIsReversed;
                }
                if (r.isAmbiguous)
                {
                    nibble |= kReadFlagIsAmbiguous;
                }
                if (r.end == hapLen)
                {
                    nibble |= kReadFlagEndAtHapLen;
                }
                else
                {
                    ++numOpenSpans;
                }
                if (r.isOfftarget)
                {
                    nibble |= kReadFlagIsOfftarget;
                }
                packed |= static_cast<uint8_t>(nibble << (half * 4));
            }
            writer.writeU8(packed);
        }

        // 2e. Delta-coded read start positions
        int prevStart = 0;
        for (size_t i = 0; i < pb.reads.size(); ++i)
        {
            const int start = pb.reads[i].start;
            writer.writeVarint(static_cast<uint32_t>((i == 0) ? start : (start - prevStart)));
            prevStart = start;
        }

        // 2f. Open spans (for reads with end < hapLen)
        if (numOpenSpans > 0)
        {
            const int modeSpan = computeModeSpan(pb.reads, hapLen);
            writer.writeVarint(static_cast<uint32_t>(modeSpan));
            for (const auto& r : pb.reads)
            {
                if (r.end < hapLen)
                {
                    writer.writeSVarint(static_cast<int32_t>((r.end - r.start) - modeSpan));
                }
            }
        }

        // 2g. Residual edit ops (every read; 0 ops for a read without edits)
        for (const auto& r : pb.reads)
        {
            writer.writeVarint(static_cast<uint32_t>(r.ops.size()));
            int cursor = 0;
            for (const auto& op : r.ops)
            {
                uint8_t inlineLen = 0;
                if (op.type != kCompressedReadVizOpInsertion)
                {
                    inlineLen = (op.length <= kMaxInlineOpLen) ? static_cast<uint8_t>(op.length) : kInlineLenEscape;
                }
                writer.writeU8(static_cast<uint8_t>((op.type << 5) | inlineLen));
                writer.writeVarint(static_cast<uint32_t>(op.relPos - cursor));
                if (op.type != kCompressedReadVizOpInsertion && inlineLen == kInlineLenEscape)
                {
                    writer.writeVarint(static_cast<uint32_t>(op.length - kInlineLenEscape));
                }
                cursor = op.relPos + op.length;
            }
        }

        // 2h. Panel base stream: consensus bases + per-read (X/S bases, then matched non-ATCG IUPAC query bases)
        for (const auto& r : pb.reads)
        {
            for (const auto& op : r.ops)
            {
                if (op.type == kCompressedReadVizOpMismatch || op.type == kCompressedReadVizOpSoftclip)
                {
                    panelBases.append(op.bases);
                }
            }
            panelBases.append(r.iupacMatchBases);
        }
        writer.writeBaseStream(panelBases);
    }

    return base64UrlEncode(writer.bytes());
}

DecodedReadViz decodeCompressedReadViz(const std::string& encoded)
{
    const std::vector<uint8_t> raw = base64UrlDecode(encoded);
    ByteReader reader(raw);

    const uint8_t header = reader.readU8();
    const uint8_t version = static_cast<uint8_t>(header >> 4);
    const uint8_t flags = static_cast<uint8_t>(header & 0x0Fu);
    if (version != kCompressedReadVizVersion)
    {
        throw std::runtime_error("CompressedReadViz: unsupported format version " + std::to_string(version));
    }
    if ((flags & kCompressedReadVizFlagDeflated) != 0)
    {
        throw std::runtime_error("CompressedReadViz: deflated flag is not supported in v1 decoder");
    }

    DecodedReadViz decoded;
    decoded.version = version;
    decoded.flags = flags;

    // Section 1: Graph nodes
    const uint32_t numNodes = reader.readVarint();
    if (numNodes == 0 || numNodes > reader.remaining() / 2)
    {
        throw std::runtime_error("CompressedReadViz: invalid node count");
    }
    decoded.nodes.resize(numNodes);
    for (uint32_t i = 0; i < numNodes; ++i)
    {
        const uint8_t nodeFlags = reader.readU8();
        const uint32_t seqLen = reader.readVarint();
        decoded.nodes[i].isLoop = (nodeFlags & kNodeFlagIsLoop) != 0;
        if ((nodeFlags & kNodeFlagIsAscii) != 0)
        {
            decoded.nodes[i].seq = reader.readAscii(seqLen);
        }
        else
        {
            decoded.nodes[i].seq = reader.readPacked2Bit(seqLen);
        }
    }

    // Section 2: Panels
    const uint32_t numPanels = reader.readVarint();
    if (numPanels == 0 || numPanels > 2u)
    {
        throw std::runtime_error("CompressedReadViz: invalid panel count");
    }
    decoded.panels.resize(numPanels);

    const bool hasConsensusSection = (flags & kCompressedReadVizFlagHasConsensusEdits) != 0;

    for (uint32_t p = 0; p < numPanels; ++p)
    {
        auto& panel = decoded.panels[p];

        // 2a. Run-length encoded haplotype path
        const uint32_t numRuns = reader.readVarint();
        if (numRuns == 0 || numRuns > reader.remaining() / 2)
        {
            throw std::runtime_error("CompressedReadViz: invalid path run count");
        }
        panel.runs.resize(numRuns);
        uint64_t checkedHapLen = 0;
        for (uint32_t r = 0; r < numRuns; ++r)
        {
            const uint32_t nodeId = reader.readVarint();
            const uint32_t count = reader.readVarint();
            if (nodeId >= numNodes || count == 0)
            {
                throw std::runtime_error("CompressedReadViz: invalid path run");
            }
            const uint64_t nodeLen = decoded.nodes[nodeId].seq.size();
            if (nodeLen > 0 && static_cast<uint64_t>(count) > (10000000ULL - checkedHapLen) / nodeLen)
            {
                throw std::runtime_error("CompressedReadViz: haplotype length exceeds limit");
            }
            checkedHapLen += nodeLen * static_cast<uint64_t>(count);
            panel.runs[r] = VizPathRun{ nodeId, count };
        }
        if (checkedHapLen == 0)
        {
            throw std::runtime_error("CompressedReadViz: empty haplotype sequence");
        }

        const std::string hapSeq = expandPanelHaplotypeSeq(decoded.nodes, panel.runs);
        const int hapLen = static_cast<int>(hapSeq.size());

        // 2b. Consensus mismatch positions
        if (hasConsensusSection)
        {
            const uint32_t numConsensus = reader.readVarint();
            if (numConsensus > reader.remaining())
            {
                throw std::runtime_error("CompressedReadViz: invalid consensus mismatch count");
            }
            panel.consensusMismatches.resize(numConsensus);
            int pos = 0;
            for (uint32_t i = 0; i < numConsensus; ++i)
            {
                const uint32_t delta = reader.readVarint();
                pos = (i == 0) ? static_cast<int>(delta) : (pos + 1 + static_cast<int>(delta));
                if (pos < 0 || pos >= hapLen || !isStandardAcgt(hapSeq[static_cast<size_t>(pos)]))
                {
                    throw std::runtime_error("CompressedReadViz: consensus mismatch position out of range");
                }
                panel.consensusMismatches[i].pos = pos;
            }
        }

        // 2c. Reads
        const uint32_t numReads = reader.readVarint();
        if (numReads == 0)
        {
            const std::string bases = reader.readBaseStream(panel.consensusMismatches.size());
            for (size_t i = 0; i < panel.consensusMismatches.size(); ++i)
            {
                panel.consensusMismatches[i].base = bases[i];
            }
            continue;
        }
        if (numReads > reader.remaining())
        {
            throw std::runtime_error("CompressedReadViz: read count exceeds payload size");
        }

        panel.reads.resize(numReads);
        std::vector<uint8_t> readFlags(numReads, 0);
        size_t numOpenSpans = 0;
        const size_t flagBytes = (numReads + 1) / 2;
        for (size_t b = 0; b < flagBytes; ++b)
        {
            const uint8_t packed = reader.readU8();
            for (size_t half = 0; half < 2; ++half)
            {
                const size_t idx = b * 2 + half;
                if (idx >= numReads)
                {
                    break;
                }
                const uint8_t nibble = static_cast<uint8_t>((packed >> (half * 4)) & 0x0Fu);
                readFlags[idx] = nibble;
                panel.reads[idx].isReversed = (nibble & kReadFlagIsReversed) != 0;
                panel.reads[idx].isAmbiguous = (nibble & kReadFlagIsAmbiguous) != 0;
                panel.reads[idx].isOfftarget = (nibble & kReadFlagIsOfftarget) != 0;
                if ((nibble & kReadFlagEndAtHapLen) == 0)
                {
                    ++numOpenSpans;
                }
            }
        }

        // 2e. Read starts
        int start = 0;
        for (uint32_t i = 0; i < numReads; ++i)
        {
            const uint32_t delta = reader.readVarint();
            start = (i == 0) ? static_cast<int>(delta) : (start + static_cast<int>(delta));
            if (start < 0 || start >= hapLen)
            {
                throw std::runtime_error("CompressedReadViz: read start out of range");
            }
            panel.reads[i].start = start;
        }

        // 2f. Read ends via modeSpan + open spans
        int modeSpan = 0;
        if (numOpenSpans > 0)
        {
            modeSpan = static_cast<int>(reader.readVarint());
        }
        for (uint32_t i = 0; i < numReads; ++i)
        {
            if ((readFlags[i] & kReadFlagEndAtHapLen) != 0)
            {
                panel.reads[i].end = hapLen;
            }
            else
            {
                const int span = modeSpan + reader.readSVarint();
                if (span <= 0 || panel.reads[i].start + span > hapLen)
                {
                    throw std::runtime_error("CompressedReadViz: read span out of range");
                }
                panel.reads[i].end = panel.reads[i].start + span;
            }
        }

        // 2g. Residual edit ops
        size_t totalBases = panel.consensusMismatches.size();
        std::vector<size_t> iupacCounts(numReads, 0);

        for (uint32_t i = 0; i < numReads; ++i)
        {
            auto& read = panel.reads[i];
            const int span = read.end - read.start;
            const uint32_t numOps = reader.readVarint();
            if (numOps > reader.remaining() / 2)
            {
                throw std::runtime_error("CompressedReadViz: invalid edit op count");
            }
            read.ops.resize(numOps);
            int cursor = 0;
            for (uint32_t k = 0; k < numOps; ++k)
            {
                const uint8_t tag = reader.readU8();
                const uint8_t opType = static_cast<uint8_t>(tag >> 5);
                const uint8_t inlineLen = static_cast<uint8_t>(tag & 0x1Fu);
                if (opType > kCompressedReadVizOpRevert)
                {
                    throw std::runtime_error("CompressedReadViz: unknown edit op type");
                }
                const uint32_t deltaPos = reader.readVarint();
                const int relPos = cursor + static_cast<int>(deltaPos);
                int opLen = 0;
                if (opType != kCompressedReadVizOpInsertion)
                {
                    if (inlineLen == 0)
                    {
                        throw std::runtime_error("CompressedReadViz: non-insertion op has zero length");
                    }
                    opLen = (inlineLen == kInlineLenEscape)
                        ? (kInlineLenEscape + static_cast<int>(reader.readVarint()))
                        : static_cast<int>(inlineLen);
                }
                if (relPos < 0 || relPos + opLen > span)
                {
                    throw std::runtime_error("CompressedReadViz: edit op out of read bounds");
                }
                read.ops[k] = VizReadOp{ opType, relPos, opLen, {} };
                cursor = relPos + opLen;
                if (opType == kCompressedReadVizOpMismatch || opType == kCompressedReadVizOpSoftclip)
                {
                    totalBases += static_cast<size_t>(opLen);
                }
            }

            // Count matched non-ACGT reference positions in [read.start, read.end)
            size_t opCursor = 0;
            for (int rel = 0; rel < span; ++rel)
            {
                while (opCursor < read.ops.size()
                       && (read.ops[opCursor].type == kCompressedReadVizOpInsertion
                           || read.ops[opCursor].relPos + read.ops[opCursor].length <= rel))
                {
                    ++opCursor;
                }
                const bool coveredByNonMatch = (opCursor < read.ops.size())
                    && (read.ops[opCursor].relPos <= rel)
                    && (read.ops[opCursor].type == kCompressedReadVizOpMismatch
                        || read.ops[opCursor].type == kCompressedReadVizOpDeletion
                        || read.ops[opCursor].type == kCompressedReadVizOpSoftclip);
                if (!coveredByNonMatch && !isStandardAcgt(hapSeq[static_cast<size_t>(read.start + rel)]))
                {
                    iupacCounts[i] += 1;
                }
            }
            totalBases += iupacCounts[i];
        }

        // 2h. Panel base stream
        const std::string bases = reader.readBaseStream(totalBases);
        size_t baseOffset = 0;
        for (auto& cm : panel.consensusMismatches)
        {
            cm.base = bases[baseOffset++];
        }
        for (uint32_t i = 0; i < numReads; ++i)
        {
            auto& read = panel.reads[i];
            for (auto& op : read.ops)
            {
                if (op.type == kCompressedReadVizOpMismatch || op.type == kCompressedReadVizOpSoftclip)
                {
                    op.bases = bases.substr(baseOffset, static_cast<size_t>(op.length));
                    baseOffset += static_cast<size_t>(op.length);
                }
            }
            if (iupacCounts[i] > 0)
            {
                read.iupacMatchBases = bases.substr(baseOffset, iupacCounts[i]);
                baseOffset += iupacCounts[i];
            }
        }
    }

    if (!reader.eof())
    {
        throw std::runtime_error("CompressedReadViz: trailing unread bytes in payload");
    }

    return decoded;
}

std::vector<LanePlot> decodeCompressedReadVizToLanePlots(const std::string& encoded)
{
    const DecodedReadViz viz = decodeCompressedReadViz(encoded);

    // Assign exact REViewer ColorPicker colors per nodeId
    const std::vector<std::string> readLoopColors = { "#fc8d62", "#66c2a5" };
    const std::vector<std::string> pathLoopColors = { "url(#OrangeWhiteOrange)", "url(#GreenWhiteGreen)" };
    std::vector<std::string> readColorByNode(viz.nodes.size());
    std::vector<std::string> pathColorByNode(viz.nodes.size());
    size_t loopIndex = 0;
    for (size_t nodeId = 0; nodeId < viz.nodes.size(); ++nodeId)
    {
        if (viz.nodes[nodeId].isLoop)
        {
            readColorByNode[nodeId] = readLoopColors[loopIndex % readLoopColors.size()];
            pathColorByNode[nodeId] = pathLoopColors[loopIndex % pathLoopColors.size()];
            ++loopIndex;
        }
        else
        {
            readColorByNode[nodeId] = "#8da0cb";
            pathColorByNode[nodeId] = "url(#BlueWhiteBlue)";
        }
    }
    const std::string offtargetReadColor = kOfftargetReadColor;

    std::vector<LanePlot> lanePlots;
    lanePlots.reserve(viz.panels.size());

    for (const auto& panel : viz.panels)
    {
        const std::string hapSeq = expandPanelHaplotypeSeq(viz.nodes, panel.runs);
        const size_t hapLen = hapSeq.size();

        // Map each haplotype coordinate to its nodeId, and record node occurrence metadata for lanes 0 and 1
        std::vector<uint32_t> nodeAtPos;
        nodeAtPos.reserve(hapLen);
        std::vector<int> loopTotalUnits(viz.nodes.size(), 0);
        std::vector<int> loopFirstPos(viz.nodes.size(), -1);
        size_t totalNodeOccurrences = 0;
        for (const auto& run : panel.runs)
        {
            totalNodeOccurrences += run.count;
            if (viz.nodes[run.nodeId].isLoop)
            {
                if (loopFirstPos[run.nodeId] < 0)
                {
                    loopFirstPos[run.nodeId] = static_cast<int>(nodeAtPos.size());
                }
                loopTotalUnits[run.nodeId] += static_cast<int>(run.count);
            }
            const size_t seqLen = viz.nodes[run.nodeId].seq.size();
            for (uint32_t c = 0; c < run.count; ++c)
            {
                nodeAtPos.insert(nodeAtPos.end(), seqLen, run.nodeId);
            }
        }

        LanePlot lanePlot;

        // Lane 0: repeat unit arrows (matching addLabelLane in LanePlot.cpp)
        {
            std::vector<Segment> labelSegments;
            for (size_t nodeId = 0; nodeId < viz.nodes.size(); ++nodeId)
            {
                if (viz.nodes[nodeId].isLoop && loopTotalUnits[nodeId] > 0)
                {
                    const int motifLen = static_cast<int>(viz.nodes[nodeId].seq.size());
                    std::vector<Feature> features
                        = { Feature(FeatureType::kArrows, motifLen * loopTotalUnits[nodeId], "black", "black") };
                    features.back().label = std::to_string(loopTotalUnits[nodeId]) + " units";
                    labelSegments.emplace_back(loopFirstPos[nodeId], std::move(features), 1.0);
                }
            }
            lanePlot.emplace_back(12, std::move(labelSegments));
        }

        // Lane 1: haplotype path boxes (matching addHaplotypePathLane in LanePlot.cpp)
        {
            std::vector<Feature> pathFeatures;
            pathFeatures.reserve(totalNodeOccurrences);
            size_t occIndex = 0;
            for (const auto& run : panel.runs)
            {
                const auto& seq = viz.nodes[run.nodeId].seq;
                const int featureLen = static_cast<int>(seq.size());
                const auto& fill = pathColorByNode[run.nodeId];
                for (uint32_t c = 0; c < run.count; ++c)
                {
                    FeatureType ft = FeatureType::kRect;
                    if (occIndex == 0)
                    {
                        ft = FeatureType::kRectWithLeftBreak;
                    }
                    else if (occIndex + 1 == totalNodeOccurrences)
                    {
                        ft = FeatureType::kRectWithRightBreak;
                    }
                    pathFeatures.emplace_back(ft, featureLen, fill, "black");
                    pathFeatures.back().label = seq;
                    ++occIndex;
                }
            }
            lanePlot.emplace_back(18, std::vector<Segment>{ Segment(0, std::move(pathFeatures), 1.0) });
        }

        // Build per-position consensus lookup
        std::vector<char> consensusByPos(hapLen, '\0');
        for (const auto& cm : panel.consensusMismatches)
        {
            consensusByPos[static_cast<size_t>(cm.pos)] = cm.base;
        }

        // Reconstruct read segments
        std::list<Segment> readSegments;
        for (const auto& read : panel.reads)
        {
            const int span = read.end - read.start;
            std::vector<BaseStateKind> states(static_cast<size_t>(span), BaseStateKind::kMatch);
            std::vector<char> labels(static_cast<size_t>(span), ' ');
            std::vector<int> insertions;

            // Initialize with consensus mismatches
            for (int rel = 0; rel < span; ++rel)
            {
                const char cons = consensusByPos[static_cast<size_t>(read.start + rel)];
                if (cons != '\0')
                {
                    states[static_cast<size_t>(rel)] = BaseStateKind::kMismatch;
                    labels[static_cast<size_t>(rel)] = cons;
                }
            }

            // Overlay residual ops
            for (const auto& op : read.ops)
            {
                switch (op.type)
                {
                case kCompressedReadVizOpMismatch:
                    for (int i = 0; i < op.length; ++i)
                    {
                        states[static_cast<size_t>(op.relPos + i)] = BaseStateKind::kMismatch;
                        labels[static_cast<size_t>(op.relPos + i)] = op.bases[static_cast<size_t>(i)];
                    }
                    break;
                case kCompressedReadVizOpSoftclip:
                    for (int i = 0; i < op.length; ++i)
                    {
                        states[static_cast<size_t>(op.relPos + i)] = BaseStateKind::kSoftclip;
                        labels[static_cast<size_t>(op.relPos + i)] = op.bases[static_cast<size_t>(i)];
                    }
                    break;
                case kCompressedReadVizOpDeletion:
                    for (int i = 0; i < op.length; ++i)
                    {
                        states[static_cast<size_t>(op.relPos + i)] = BaseStateKind::kDeletion;
                        labels[static_cast<size_t>(op.relPos + i)] = '\0';
                    }
                    break;
                case kCompressedReadVizOpRevert:
                    for (int i = 0; i < op.length; ++i)
                    {
                        states[static_cast<size_t>(op.relPos + i)] = BaseStateKind::kMatch;
                        labels[static_cast<size_t>(op.relPos + i)] = ' ';
                    }
                    break;
                case kCompressedReadVizOpInsertion:
                    insertions.push_back(op.relPos);
                    break;
                default:
                    break;
                }
            }

            // Fill IUPAC match query bases
            size_t iupacIdx = 0;
            for (int rel = 0; rel < span; ++rel)
            {
                if (states[static_cast<size_t>(rel)] == BaseStateKind::kMatch
                    && !isStandardAcgt(hapSeq[static_cast<size_t>(read.start + rel)]))
                {
                    labels[static_cast<size_t>(rel)] = read.iupacMatchBases[iupacIdx++];
                }
            }

            // Emit Features split at edit boundaries, insertion ticks, and node-color boundaries
            std::vector<Feature> features;
            size_t insIdx = 0;
            auto emitInsertionsAt = [&](int rel)
            {
                while (insIdx < insertions.size() && insertions[insIdx] == rel)
                {
                    features.emplace_back(FeatureType::kVerticalLine, 0, "none", "black");
                    ++insIdx;
                }
            };

            int rel = 0;
            while (rel < span)
            {
                emitInsertionsAt(rel);

                const BaseStateKind kind = states[static_cast<size_t>(rel)];
                if (kind == BaseStateKind::kDeletion)
                {
                    int runEnd = rel + 1;
                    while (runEnd < span && states[static_cast<size_t>(runEnd)] == BaseStateKind::kDeletion
                           && (insIdx >= insertions.size() || insertions[insIdx] != runEnd))
                    {
                        ++runEnd;
                    }
                    features.emplace_back(FeatureType::kLine, runEnd - rel, "none", "black");
                    rel = runEnd;
                }
                else if (kind == BaseStateKind::kMismatch || kind == BaseStateKind::kSoftclip)
                {
                    int runEnd = rel + 1;
                    while (runEnd < span
                           && (states[static_cast<size_t>(runEnd)] == BaseStateKind::kMismatch
                               || states[static_cast<size_t>(runEnd)] == BaseStateKind::kSoftclip)
                           && (insIdx >= insertions.size() || insertions[insIdx] != runEnd))
                    {
                        ++runEnd;
                    }
                    features.emplace_back(FeatureType::kRect, runEnd - rel, "#cdcdcd", "none");
                    features.back().label = std::string(labels.begin() + rel, labels.begin() + runEnd);
                    rel = runEnd;
                }
                else
                {
                    const auto matchColorAt = [&](int pos) -> const std::string&
                    { return read.isOfftarget ? offtargetReadColor : readColorByNode[nodeAtPos[static_cast<size_t>(read.start + pos)]]; };
                    const std::string& color = matchColorAt(rel);
                    int runEnd = rel + 1;
                    while (runEnd < span && states[static_cast<size_t>(runEnd)] == BaseStateKind::kMatch
                           && matchColorAt(runEnd) == color
                           && (insIdx >= insertions.size() || insertions[insIdx] != runEnd))
                    {
                        ++runEnd;
                    }
                    features.emplace_back(FeatureType::kRect, runEnd - rel, color, "none");
                    features.back().label = std::string(labels.begin() + rel, labels.begin() + runEnd);
                    rel = runEnd;
                }
            }
            emitInsertionsAt(span);

            const double opacity = read.isAmbiguous ? 0.7 : 1.0;
            readSegments.emplace_back(read.start, std::move(features), opacity);
        }

        // Exact REViewer greedy lane packing (addSegmentLanes in LanePlot.cpp)
        readSegments.sort(
            [](const Segment& lhs, const Segment& rhs)
            { return std::tuple<int, int>(lhs.end, lhs.start) < std::tuple<int, int>(rhs.end, rhs.start); });

        while (!readSegments.empty())
        {
            std::vector<Segment> laneSegments;
            auto iter = readSegments.begin();
            while (iter != readSegments.end())
            {
                if (laneSegments.empty() || !segmentsOverlap(laneSegments.back(), *iter))
                {
                    laneSegments.push_back(std::move(*iter));
                    iter = readSegments.erase(iter);
                }
                else
                {
                    ++iter;
                }
            }
            lanePlot.emplace_back(10, std::move(laneSegments));
        }

        lanePlots.push_back(std::move(lanePlot));
    }

    return lanePlots;
}

}  // namespace reviewer
}  // namespace ehunter
