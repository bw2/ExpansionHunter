//
// GraphTools library
// Copyright 2017-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Roman Petrovski <RPetrovski@illumina.com>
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

#pragma once

#include <list>
#include <map>
#include <string>
#include <type_traits>

#include <boost/throw_exception.hpp>

#include "graphalign/DagAlignerAffine.hh"
#include "graphalign/GraphAlignment.hh"
#include "graphalign/Operation.hh"
#include "graphalign/dagAligner/BaseMatchingPenaltyMatrix.hh"
#include "graphcore/Graph.hh"
#include "graphcore/Path.hh"

namespace graphtools
{

using PathAndAlignment = std::pair<Path, Alignment>;

template <bool penalizeMove, bool clipFront = true>
class BaseMatchingDagAligner : public graphalign::dagAligner::Aligner<
                                   graphalign::dagAligner::AffineAlignMatrixVectorized<
                                       graphalign::dagAligner::BaseMatchingPenaltyMatrix, penalizeMove>,
                                   clipFront>
{
    typedef graphalign::dagAligner::BaseMatchingPenaltyMatrix PenaltyMatrix;
    typedef graphalign::dagAligner::Score Score;

public:
    BaseMatchingDagAligner(const PenaltyMatrix& penaltyMatrix, Score gapOpen, Score gapExt)
        : graphalign::dagAligner::Aligner<
              graphalign::dagAligner::AffineAlignMatrixVectorized<PenaltyMatrix, penalizeMove>, clipFront>(
              penaltyMatrix, gapOpen, gapExt)
    {
    }

    BaseMatchingDagAligner(graphalign::dagAligner::Score match, Score mismatch, Score gapOpen, Score gapExt)
        : graphalign::dagAligner::Aligner<
              graphalign::dagAligner::AffineAlignMatrixVectorized<PenaltyMatrix, penalizeMove>, clipFront>(
              PenaltyMatrix(match, mismatch), gapOpen, gapExt)
    {
    }
};

/**
 * Performs alignment of query pieces that start or end at the seed in the graph
 */
class PinnedDagAligner
{
    typedef std::pair<int, int> Edge;
    typedef std::vector<Edge> Edges;
    typedef graphalign::dagAligner::Cigar Cigar;
    BaseMatchingDagAligner<true, false> aligner_;
    graphalign::dagAligner::BaseMatchingPenaltyMatrix penaltyMatrix_;
    int32_t matchScore_;
    int32_t mismatchScore_;
    int32_t gapOpenScore_;
    int32_t gapExtendScore_;

    // Reusable scratch for prefixAlign/suffixAlign (called sequentially, never nested). Cleared at the
    // start of each call; heap capacity persists across the many alignments handled by one per-locus
    // aligner instance, avoiding four container allocations per extension call. Output-neutral.
    std::vector<int> nodeIdsScratch_;
    std::vector<std::pair<int, int>> edgesScratch_;
    std::string targetScratch_;
    std::vector<NodeId> originalIdsScratch_;

    static void appendOperation(OperationType type, uint32_t length, std::list<Operation>& operations)
    {
        if (operations.empty() || operations.back().type() != type)
        {
            operations.push_back(Operation(type, length));
        }
        else
        {
            operations.back() = Operation(type, operations.back().length() + length);
        }
    }

    template <typename GraphT, typename PathT>
    static void parseGraphCigar(
        const GraphT& graph, const graphalign::dagAligner::Cigar& cigar, PathT& path, std::list<Operation>& operations)
    {
        using namespace graphalign::dagAligner;
        for (const Cigar::Operation& op : cigar)
        {
            if (Cigar::NODE_START == op.code_)
            {
                if (path.lastNodeId() != op.value_
                    || std::size_t(path.endPosition()) == graph.nodeSeq(op.value_).length())
                {
                    path.extendEndToNode(op.value_);
                }
            }
            else if (Cigar::NODE_END == op.code_)
            {
            }
            else
                switch (op.code_)
                {
                case Cigar::MATCH:
                {
                    appendOperation(OperationType::kMatch, op.value_, operations);
                    path.shiftEndAlongNode(op.value_);
                    break;
                }
                case Cigar::MISMATCH:
                {
                    appendOperation(OperationType::kMismatch, op.value_, operations);
                    path.shiftEndAlongNode(op.value_);
                    break;
                }
                case Cigar::INSERT:
                {
                    appendOperation(OperationType::kInsertionToRef, op.value_, operations);
                    break;
                }
                case Cigar::SOFT_CLIP:
                {
                    appendOperation(OperationType::kSoftclip, op.value_, operations);
                    break;
                }
                case Cigar::DELETE:
                {
                    appendOperation(OperationType::kDeletionFromRef, op.value_, operations);
                    path.shiftEndAlongNode(op.value_);
                    break;
                }
                default:
                {
                    throw std::logic_error(std::string("Unexpected graph cigar operation:") + std::to_string(op.code_));
                }
                }
        }
    }

    typedef int MappedId;

    // Flat replacement for std::multimap<NodeId, MappedId>: entries are appended in non-decreasing
    // NodeId order (the producing loop iterates a std::map<NodeId,int> keyed by NodeId), so the
    // vector stays sorted by NodeId and supports the same equal_range queries with no per-node
    // red-black-tree allocation. Insertion order within equal keys is preserved, matching multimap.
    typedef std::vector<std::pair<NodeId, MappedId>> MappedIdMap;
    struct MappedIdKeyLess
    {
        bool operator()(const std::pair<NodeId, MappedId>& a, NodeId b) const { return a.first < b; }
        bool operator()(NodeId a, const std::pair<NodeId, MappedId>& b) const { return a < b.first; }
    };

    void unmapNodeIds(const std::vector<NodeId>& originalIds, graphalign::dagAligner::Cigar& cigar)
    {
        using namespace graphalign::dagAligner;
        for (Cigar::Operation& op : cigar)
        {
            if (Cigar::NODE_START == op.code_ || Cigar::NODE_END == op.code_)
            {
                op.value_ = originalIds.at(op.value_);
            }
        }
    }

    /**
     * \brief Tests if the cigar first node is a repeat expansion and corrects
     *        cigar to ensure that fraction of the first expansion is interpreted correctly
     */
    template <typename PathT>
    void fixFirstNodeExpansion(
        const std::vector<MappedId>& nodeIds, const std::vector<NodeId>& originalIds, const PathT& seedPath,
        graphalign::dagAligner::Cigar& cigar)
    {
        using namespace graphalign::dagAligner;

        if (seedPath.lastNodeId() != originalIds.at(cigar.firstNode()) || MappedId(cigar.firstNode()) != nodeIds[0])
        {
            const int skipLen
                = seedPath.graphRawPtr()->nodeSeq(seedPath.lastNodeId()).length() - seedPath.endPosition();
            if (0 > skipLen)
            {
                throw std::logic_error("invalid distance to skip");
            }
            if (skipLen)
            {
                const Cigar::Operation skipFirstNode[]
                    = { Cigar::Operation(
                            Cigar::NODE_START, nodeIds[0]), // endPosition is on the base that belongs to the path...
                        Cigar::Operation(Cigar::DELETE, skipLen), Cigar::Operation(Cigar::NODE_END, nodeIds[0]) };

                cigar.insert(
                    cigar.begin(), skipFirstNode, skipFirstNode + sizeof(skipFirstNode) / sizeof(skipFirstNode[0]));
            }
        }
    }

public:
    explicit PinnedDagAligner(
        const int32_t matchScore, const int32_t mismatchScore, const int32_t gapOpenScore, const int32_t gapExtendScore)
        : aligner_(matchScore, mismatchScore, gapOpenScore, gapExtendScore)
        , penaltyMatrix_(matchScore, mismatchScore)
        , matchScore_(matchScore)
        , mismatchScore_(mismatchScore)
        , gapOpenScore_(gapOpenScore)
        , gapExtendScore_(gapExtendScore)
    {
    }

    std::list<PathAndAlignment>
    prefixAlign(const Path& seedPath, const std::string& queryPiece, size_t extensionLen, int& score)
    {
        using namespace graphalign::dagAligner;
        std::vector<MappedId>& nodeIds = nodeIdsScratch_;
        nodeIds.clear();
        Edges& edges = edgesScratch_;
        edges.clear();
        std::string& target = targetScratch_;
        target.clear();

        // when repeat expansions are unrolled each copy gets a unique id, so, all
        // ids have to be remapped
        std::vector<NodeId>& originalIds = originalIdsScratch_;
        originalIds.clear();

        bfsDiscoverEdges(
            *seedPath.graphRawPtr(), seedPath.nodeIds().back(), seedPath.endPosition(), extensionLen,
            queryPiece.begin(), queryPiece.end(), nodeIds, edges, target, originalIds);
        edges.push_back(Edge(target.length(), target.length()));

        std::list<PathAndAlignment> ret;
        if (!target.empty())
        {
            const EdgeMap alignerEdges(edges, nodeIds);

            aligner_.align(queryPiece.begin(), queryPiece.end(), target.begin(), target.end(), alignerEdges);

            std::vector<Cigar> cigars;
            Score secondBestScore = 0;
            Score bestScore = aligner_.backtrackAllPaths<false>(alignerEdges, cigars, secondBestScore);

            score = bestScore;
            for (Cigar& cigar : cigars)
            {
                fixFirstNodeExpansion(nodeIds, originalIds, seedPath, cigar);

                unmapNodeIds(originalIds, cigar);

                Path path = seedPath;
                std::list<Operation> operations;
                parseGraphCigar(*seedPath.graphRawPtr(), cigar, path, operations);

                ret.push_back(PathAndAlignment(path, Alignment(seedPath.seq().length(), operations)));
            }
        }

        return ret;
    }

    std::list<PathAndAlignment>
    suffixAlign(const Path& seedPath, const std::string& queryPiece, size_t extensionLen, int& score)
    {
        using namespace graphalign::dagAligner;
        std::vector<MappedId>& nodeIds = nodeIdsScratch_;
        nodeIds.clear();
        Edges& edges = edgesScratch_;
        edges.clear();
        std::string& target = targetScratch_;
        target.clear();

        // when repeat expansions are unrolled each copy gets a unique id, so, all
        // ids have to be remapped
        std::vector<NodeId>& originalIds = originalIdsScratch_;
        originalIds.clear();

        ReverseGraph rg(*seedPath.graphRawPtr());
        bfsDiscoverEdges(
            rg, seedPath.nodeIds().front(),
            // endPosition is on the base that belongs to the path...
            ConstReversePath(seedPath).endPosition(), extensionLen,
            queryPiece.rbegin(), queryPiece.rend(), nodeIds, edges, target, originalIds);
        edges.push_back(Edge(target.length(), target.length()));

        std::list<PathAndAlignment> ret;
        if (!target.empty())
        {
            const EdgeMap alignerEdges(edges, nodeIds);

            // Reverse-iterate the query in place rather than copying it (by-value param) and
            // std::reverse-ing the copy; the aligner consumes the same reversed character sequence.
            aligner_.align(queryPiece.rbegin(), queryPiece.rend(), target.begin(), target.end(), alignerEdges);

            std::vector<Cigar> cigars;
            Score secondBestScore = 0;
            Score bestScore = aligner_.backtrackAllPaths<false>(alignerEdges, cigars, secondBestScore);

            score = bestScore;
            for (Cigar& cigar : cigars)
            {
                fixFirstNodeExpansion(nodeIds, originalIds, ConstReversePath(seedPath), cigar);

                unmapNodeIds(originalIds, cigar);

                Path path = seedPath;
                ReversePath rp(path);
                std::list<Operation> operations;
                parseGraphCigar(rg, cigar, rp, operations);
                operations.reverse();

                // reversed alignments always start at the beginning of the path because
                // the seed path gets start-extended to incorporate them
                ret.push_back(PathAndAlignment(path, Alignment(0, operations)));
            }
        }

        return ret;
    }

private:
    template <typename GraphT>
    static std::map<NodeId, int> extractSubgraph(
        const GraphT& graph, const NodeId startNodeId, const std::size_t startNodeOffset, const std::size_t seqLen)
    {
        std::map<NodeId, int> nodeStartSeqOffset;

        if (graph.nodeSeq(startNodeId).length() == startNodeOffset)
        {
            // flag empty start node in a special way
            nodeStartSeqOffset[startNodeId] = -1;
        }
        else
        {
            // first node start is at the start of the sequence
            nodeStartSeqOffset[startNodeId] = 0;
        }

        // nodes to be visited by bfs
        std::deque<NodeId> shouldVisit(1, startNodeId);

        // extract longest subgraph of nodes such that each node begins within
        // seqLen from the start of the start node
        while (!shouldVisit.empty())
        {
            const NodeId currentNodeId = shouldVisit.front();
            shouldVisit.pop_front();

            const std::string& currentNodeSeq = graph.nodeSeq(currentNodeId);
            const int currentNodeSeqOffset = nodeStartSeqOffset[currentNodeId];

            // avoid dealing with individual node startNodeOffset (only start node has it)
            // by pretending the sequence starts at the start node start
            if (seqLen + startNodeOffset - std::max(0, currentNodeSeqOffset) > currentNodeSeq.length())
            {
                const int successorSeqOffset
                    = -1 == currentNodeSeqOffset ? 0 : currentNodeSeqOffset + currentNodeSeq.length();
                // sequence does not terminate at this node, enqueue successors
                const std::set<NodeId>& successors = graph.successors(currentNodeId);
                for (const NodeId successorId : successors)
                {
                    const auto seenSuccessor = nodeStartSeqOffset.find(successorId);
                    if (nodeStartSeqOffset.end() == seenSuccessor || seenSuccessor->second > successorSeqOffset)
                    {
                        // some successors will end up listed in shouldVisit more than once at a time
                        shouldVisit.push_back(successorId);
                        nodeStartSeqOffset[successorId] = successorSeqOffset;
                    }
                }
            }
        }

        return nodeStartSeqOffset;
    }

    typedef std::pair<MappedId, MappedId> IdEdge;
    typedef std::vector<IdEdge> IdEdges;

    /**
     * \brief expands repeats up to remainder of sequnce length
     * \return pairs of mapped node ids indicating an edge between them.
     * \postcondition result array is ordered by successor id then by predecessor id
     */
    template <typename GraphT>
    static IdEdges unrollRepeats(
        const GraphT& graph, const std::size_t seqLen, const std::map<NodeId, int>& nodeStartSeqOffset,
        std::vector<NodeId>& originalIds, MappedIdMap& mappedIds)
    {
        IdEdges idEdges;
        for (const auto& nodeIdOffset : nodeStartSeqOffset)
        {
            if (int(seqLen) <= nodeIdOffset.second)
            {
                throw std::logic_error("node should not be in the subgraph");
            }

            const std::set<NodeId>& successors = graph.successors(nodeIdOffset.first);
            if (successors.end() != successors.find(nodeIdOffset.first))
            {
                const std::size_t nodeSeqLen = graph.nodeSeq(nodeIdOffset.first).length();
                // don't forget empty repeat start node has special sequence offset -1
                for (std::size_t lenLeft = seqLen - std::max(0, nodeIdOffset.second); lenLeft;)
                {
                    // chain unrolled repeat nodes together
                    IdEdge edge(mappedIds.size(), mappedIds.size() + 1);
                    idEdges.push_back(edge);
                    mappedIds.emplace_back(nodeIdOffset.first, static_cast<MappedId>(originalIds.size()));
                    originalIds.push_back(nodeIdOffset.first);
                    lenLeft -= std::min(lenLeft, nodeSeqLen);
                }

                // since edges point forward, above loop always produces one more edge than we need
                idEdges.pop_back();
            }
            else
            {
                mappedIds.emplace_back(nodeIdOffset.first, static_cast<MappedId>(originalIds.size()));
                originalIds.push_back(nodeIdOffset.first);
            }
        }

        linkPredecessors(graph, originalIds, mappedIds, idEdges);

        // group edges by successor node
        std::sort(idEdges.begin(), idEdges.end(), [](const IdEdge& left, const IdEdge& right) {
            return left.second < right.second || (left.second == right.second && left.first < right.first);
        });

        return idEdges;
    }

    static void dfsExtractOrderedNodeIds(
        const MappedId currentId, const IdEdges& idEdges, const std::vector<std::size_t>& idEdgesIndex,
        std::vector<char>& seenNodes, std::vector<MappedId>& nodeIds)
    {
        if (!seenNodes.at(currentId))
        {
            seenNodes[currentId] = true;
            for (std::size_t predOffset = idEdgesIndex.at(currentId); idEdgesIndex.at(currentId + 1) != predOffset;
                 ++predOffset)
            {
                if (idEdges.at(predOffset).second != currentId)
                {
                    throw std::logic_error(
                        "dfsExtractOrderedNodeIds: Invalid edge for node " + std::to_string(currentId));
                }

                dfsExtractOrderedNodeIds(idEdges[predOffset].first, idEdges, idEdgesIndex, seenNodes, nodeIds);
            }
            nodeIds.push_back(currentId);
        }
    }
    /**
     * \brief dfs in order to produce the topological ordering with start node on top
     */
    static std::vector<MappedId>
    extractOrderedNodeIds(const IdEdges& idEdges, const std::vector<std::size_t>& idEdgesIndex)
    {
        std::vector<MappedId> nodeIds;
        std::vector<char> seenNodes(idEdgesIndex.size(), false);
        for (std::size_t mappedId = 0; idEdgesIndex.size() - 1 != mappedId; ++mappedId)
        {
            dfsExtractOrderedNodeIds(mappedId, idEdges, idEdgesIndex, seenNodes, nodeIds);
        }

        return nodeIds;
    }

    /**
     * \brief self-repeat edges already in idEdges, add all mapped predecessor edges to each first expansion
     *        and non-repeat nodes
     */
    template <typename GraphT>
    static void linkPredecessors(
        const GraphT& graph, const std::vector<NodeId>& originalIds,
        const MappedIdMap& mappedIds, IdEdges& idEdges)
    {
        for (MappedId mappedId = 0; MappedId(mappedIds.size()) != mappedId;)
        {
            const NodeId originalId = originalIds.at(mappedId);

            bool selfRepeat = false;
            for (const NodeId& predecessorId : graph.predecessors(originalId))
            {
                if (predecessorId != originalId)
                {
                    auto mappedPredIds = std::equal_range(mappedIds.begin(), mappedIds.end(), predecessorId, MappedIdKeyLess{});

                    // other nodes, insert edges for each predecessor instance
                    // empty ranges indicate predecessors that are not part of subgraph
                    while (mappedPredIds.second != mappedPredIds.first)
                    {
                        IdEdge edge(mappedPredIds.first->second, mappedId);
                        idEdges.push_back(edge);
                        ++mappedPredIds.first;
                    }
                }
                else
                {
                    selfRepeat = true;
                }
            }

            if (selfRepeat)
            {
                // skip all instances of self repeat so that only first node gets edges
                // from predecessors
                auto mappedIdsRange = std::equal_range(mappedIds.begin(), mappedIds.end(), originalId, MappedIdKeyLess{});
                mappedId += std::distance(mappedIdsRange.first, mappedIdsRange.second);
            }
            else
            {
                ++mappedId;
            }
        }
    }

    static std::vector<std::size_t> indexEdges(const IdEdges& idEdges, const std::vector<NodeId>& originalIds)
    {
        std::vector<std::size_t> index;
        index.reserve(idEdges.size() + 1);
        index.push_back(0);
        if (!idEdges.size())
        {
            // no edges. Single-node graph, just close the index
            index.push_back(0);
        }
        else
        {
            MappedId lastId = -1;
            for (const IdEdge& edge : idEdges)
            {
                while (lastId != edge.second)
                {
                    index.push_back(index.back());
                    ++lastId;
                }
                ++index.back();
            }
            // add nodes without predecessors to index
            while (lastId != MappedId(originalIds.size() - 1))
            {
                index.push_back(index.back());
                ++lastId;
            }
        }

        return index;
    }

    // Compute an exact upper bound on how many bases of any sink node (a node with no outgoing edges
    // in the unrolled DAG, such as a 1,000 bp locus flank) can ever be consumed by an optimal (or tied-
    // optimal) global-query / semi-global-target alignment.
    // Proof:
    //  1. Walk one valid path starting at an entry node in the DAG and score the query gaplessly along
    //     it (with trailing insertions if the path ends before qLen bases). Because this corresponds to
    //     a valid alignment in the DP matrix, its score `sLower` satisfies `sLower <= bestScore`.
    //  2. Any alignment ending at the k-th base (k = qLen + d, d >= 1) of a sink node must traverse all
    //     k bases linearly, so at most qLen of them can match/mismatch (total <= qLen * matchScore_) and
    //     at least d of them must be deletions (penalty <= gapOpenScore_ + d * gapExtendScore_).
    //  3. Therefore, any base k = qLen + d with `qLen * matchScore_ + gapOpenScore_ + d * gapExtendScore_ < sLower`
    //     has strictly sub-optimal score and can never be part of or tied with an optimal path.
    template <typename GraphT, typename QueryIt>
    std::size_t computeMaxSinkNodeLen(
        const GraphT& graph, const std::size_t startNodeOffset, const std::vector<MappedId>& nodeIds,
        const std::vector<NodeId>& originalIds, const IdEdges& idEdges, const std::vector<uint8_t>& hasOutgoing,
        QueryIt queryBegin, QueryIt queryEnd) const
    {
        const std::size_t qLen = static_cast<std::size_t>(std::distance(queryBegin, queryEnd));
        if (qLen == 0 || nodeIds.empty() || matchScore_ <= 0 || mismatchScore_ > matchScore_
            || gapOpenScore_ > 0 || gapExtendScore_ >= 0)
        {
            return std::numeric_limits<std::size_t>::max();
        }

        // ReverseGraph::nodeSeq returns a reversed copy by value, so keep one copy per distinct node rather than
        // re-reversing a whole flank at every step of the walk below. Graph::nodeSeq returns a reference.
        std::map<NodeId, std::string> reversedSeqs;
        auto nodeSeq = [&](NodeId nodeId) -> const std::string& {
            if constexpr (std::is_reference_v<decltype(graph.nodeSeq(nodeId))>)
            {
                return graph.nodeSeq(nodeId);
            }
            else
            {
                auto it = reversedSeqs.find(nodeId);
                if (it == reversedSeqs.end())
                {
                    it = reversedSeqs.emplace(nodeId, graph.nodeSeq(nodeId)).first;
                }
                return it->second;
            }
        };

        // Only worth computing if at least one sink node actually exceeds qLen bases.
        bool hasLongSink = false;
        for (std::size_t idx = 0; idx < nodeIds.size(); ++idx)
        {
            const MappedId mappedId = nodeIds[idx];
            if (!hasOutgoing[mappedId])
            {
                // A first node fully consumed by the seed has startNodeOffset == its length, so partLen is 0.
                const std::size_t offset = (idx == 0) ? startNodeOffset : 0;
                const std::size_t partLen = nodeSeq(originalIds[mappedId]).length() - offset;
                if (partLen > qLen)
                {
                    hasLongSink = true;
                    break;
                }
            }
        }
        if (!hasLongSink)
        {
            return std::numeric_limits<std::size_t>::max();
        }

        // Translate query once into BaseCode for fast O(qLen) scoring matching BaseMatchingPenaltyMatrix.
        std::vector<graphtools::codes::BaseCode> qCodes;
        qCodes.reserve(qLen);
        graphalign::dagAligner::BaseMatchingPenaltyMatrix::translateQuery(queryBegin, queryEnd, std::back_inserter(qCodes));

        auto scoreSegment = [&](const std::string& seq, std::size_t seqOff, std::size_t qOff, std::size_t len) -> int {
            int s = 0;
            for (std::size_t i = 0; i < len; ++i)
            {
                const auto rc = graphtools::codes::kReferenceBaseEncodingTable[static_cast<unsigned char>(seq[seqOff + i])];
                s += penaltyMatrix_(qCodes[qOff + i], rc);
            }
            return s;
        };

        // Walk greedily along a valid DAG path of up to qLen bases to get a tight lower bound `sLower`.
        // When the seed consumed the whole first node, startNodeOffset equals its length, so the walk takes no
        // bases from it and moves straight on to its best successor.
        MappedId curNode = nodeIds[0];
        std::size_t curOffset = startNodeOffset;
        int pathScore = 0;
        std::size_t qPos = 0;
        while (qPos < qLen)
        {
            const std::string& seq = nodeSeq(originalIds[curNode]);
            const std::size_t avail = seq.length() - curOffset;
            const std::size_t take = std::min(qLen - qPos, avail);
            pathScore += scoreSegment(seq, curOffset, qPos, take);
            qPos += take;
            if (qPos >= qLen)
            {
                break;
            }
            if (!hasOutgoing[curNode])
            {
                // Finish remaining query bases via insertion at the end of this sink node.
                const std::size_t rem = qLen - qPos;
                pathScore += gapOpenScore_ + static_cast<int>(rem) * gapExtendScore_;
                break;
            }
            int bestSuccScore = std::numeric_limits<int>::min();
            MappedId bestSucc = -1;
            for (const IdEdge& e : idEdges)
            {
                if (e.first == curNode)
                {
                    const std::string& nextSeq = nodeSeq(originalIds[e.second]);
                    const std::size_t lookahead = std::min<std::size_t>({ qLen - qPos, nextSeq.length(), 16 });
                    const int sc = scoreSegment(nextSeq, 0, qPos, lookahead);
                    if (sc > bestSuccScore)
                    {
                        bestSuccScore = sc;
                        bestSucc = e.second;
                    }
                }
            }
            curNode = bestSucc;
            curOffset = 0;
        }

        // Solve qLen * M + O + d * E >= pathScore for max d (strict < is unreachable).
        const int numerator = static_cast<int>(qLen) * matchScore_ + gapOpenScore_ - pathScore;
        const int dMax = (numerator >= 0) ? (numerator / (-gapExtendScore_)) : 0;
        return qLen + static_cast<std::size_t>(dMax);
    }

    template <typename GraphT>
    static std::string buildTargetSequence(
        const GraphT& graph, const std::size_t startNodeOffset, const std::vector<MappedId>& nodeIds,
        const std::vector<NodeId>& originalIds, const std::map<NodeId, int>& nodeStartSeqOffset,
        const std::vector<std::size_t>& idEdgesIndex, const IdEdges& idEdges,
        const std::vector<uint8_t>& hasOutgoing, const std::size_t maxSinkNodeLen, std::vector<Edge>& edges)
    {
        std::string target;
        std::vector<int> mappedIdEndOffset(nodeIds.size(), 0);
        // when first node is a repeat expansion fully consumed by seed, just pretend that query start
        // at the beginning of the node rather than after the end...
        std::size_t startOffset = startNodeOffset;
        for (const MappedId mappedId : nodeIds)
        {
            const NodeId originalId = originalIds.at(mappedId);
            const std::string& nodeSeq = graph.nodeSeq(originalId);
            if (!startOffset || -1 != nodeStartSeqOffset.at(originalId))
            {
                std::size_t nodePartLen = nodeSeq.length() - startOffset;
                if (!nodePartLen)
                {
                    throw std::logic_error("Empty node in expanded subgraph and it is not the first one");
                }
                if (!hasOutgoing[mappedId] && nodePartLen > maxSinkNodeLen)
                {
                    nodePartLen = maxSinkNodeLen;
                }

                for (std::size_t predOffset = idEdgesIndex[mappedId]; idEdgesIndex[mappedId + 1] != predOffset;
                     ++predOffset)
                {
                    if (idEdges[predOffset].second != mappedId)
                    {
                        throw std::logic_error("bfsDiscoverEdges: Invalid edge");
                    }
                    Edge edge(mappedIdEndOffset.at(idEdges[predOffset].first), target.length());
                    edges.push_back(edge);
                }
                target.append(nodeSeq, startOffset, nodePartLen);
            }
            mappedIdEndOffset[mappedId] = target.length() - 1;
            startOffset = 0;
        }

        return target;
    }

    /**
     * \param seqLen    extensionLen + offset in the first node. This simplifies
     * the process
     *                  by assuming that sequence starts at the node start
     */
    template <typename GraphT, typename QueryIt>
    void bfsDiscoverEdges(
        const GraphT& graph, const NodeId startNodeId, const std::size_t startNodeOffset, const std::size_t seqLen,
        QueryIt queryBegin, QueryIt queryEnd,
        std::vector<MappedId>& nodeIds, std::vector<Edge>& edges, std::string& target,
        std::vector<NodeId>& originalIds) const
    {
        // length of shortest path to the first node character
        const std::map<NodeId, int> nodeStartSeqOffset = extractSubgraph(graph, startNodeId, startNodeOffset, seqLen);

        // Repeat expansions need to be unrolled, so we create unique id for each unrolled instance and map
        // them to original ids
        MappedIdMap mappedIds;
        const IdEdges idEdges
            = unrollRepeats(graph, startNodeOffset + seqLen, nodeStartSeqOffset, originalIds, mappedIds);

        // index the edge array so that for each mappedId there is a pair of entries index[mappedId],
        // index[mappedId+1] which contains offsets of all predecessor edges in the idEdges;
        const std::vector<std::size_t> idEdgesIndex = indexEdges(idEdges, originalIds);

        nodeIds = extractOrderedNodeIds(idEdges, idEdgesIndex);
        if (nodeIds.size() != mappedIds.size())
        {
            throw std::logic_error(
                "Invalid number of nodeIds entries " + std::to_string(nodeIds.size()) + " expected "
                + std::to_string(mappedIds.size()));
        }

        if (originalIds.at(nodeIds.at(0)) != startNodeId)
        {
            // nodeIds must be topologically sorted. Since we're discovering our subgraph from the
            // start node, its first expansion must sort to the top.
            throw std::logic_error("First expansion of start node must be the first node");
        }

        std::vector<uint8_t> hasOutgoing(originalIds.size(), 0);
        for (const IdEdge& e : idEdges)
        {
            hasOutgoing[e.first] = 1;
        }

        const std::size_t maxSinkNodeLen = computeMaxSinkNodeLen(
            graph, startNodeOffset, nodeIds, originalIds, idEdges, hasOutgoing, queryBegin, queryEnd);

        // extract target sequence in the proper order
        target = buildTargetSequence(
            graph, startNodeOffset, nodeIds, originalIds, nodeStartSeqOffset, idEdgesIndex, idEdges,
            hasOutgoing, maxSinkNodeLen, edges);

        if (-1 == nodeStartSeqOffset.at(startNodeId))
        {
            // if the first node is an empty repeat expansion (consumed by seed), remove it as it has no
            // corresponding sequence in the target.
            nodeIds.erase(nodeIds.begin());
        }
    }
};
}
