//
// ExpansionHunter
// Copyright 2016-2021 Illumina, Inc.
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
// Adapted from REViewer (Copyright 2020 Illumina, Inc., GPL-3.0 license)
//

#include "reviewer/FragLenFilter.hh"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>

namespace ehunter
{
namespace reviewer
{

FragPathAlignsById placeInrepeatPairsByFragLen(
    int meanFragLen, const Diplotype& paths, const FragById& inrepeatFragById, std::mt19937& rng)
{
    FragPathAlignsById fragPathAlignsById;
    for (const auto& [fragId, frag] : inrepeatFragById)
    {
        const GraphAlign& readAlign = frag.read.align;
        const GraphAlign& mateAlign = frag.mate.align;
        const graphtools::NodeId repeatNode = readAlign.path().nodeIds().front();
        const int motifLen = static_cast<int>(readAlign.path().graphRawPtr()->nodeSeq(repeatNode).length());
        const int readUnits = static_cast<int>(readAlign.path().numNodes());
        const int mateUnits = static_cast<int>(mateAlign.path().numNodes());
        const int readStart = static_cast<int>(readAlign.path().startPosition());
        const int mateStart = static_cast<int>(mateAlign.path().startPosition());
        const int readEnd = readStart + static_cast<int>(readAlign.referenceLength());
        const int mateLen = static_cast<int>(mateAlign.referenceLength());

        // The mate's start unit minus the read's start unit ("shift") determines the fragment length. Collect, in path
        // order, the shifts whose fragment length is closest to meanFragLen across all paths, each with the read's start
        // units that keep both mates on the repeat; each (path, shift, read start) combination is one best placement.
        struct BestShift
        {
            int pathIndex;
            int shift;
            int firstReadIndex;
            int numReadIndexes;
        };
        int bestDeviation = std::numeric_limits<int>::max();
        std::vector<BestShift> bestShifts;
        int numBestPlacements = 0;
        for (int pathIndex = 0; pathIndex != static_cast<int>(paths.size()); ++pathIndex)
        {
            const auto& pathNodes = paths[pathIndex].nodeIds();
            const int pathUnits = static_cast<int>(std::count(pathNodes.begin(), pathNodes.end(), repeatNode));
            if (pathUnits < std::max(readUnits, mateUnits))
            {
                continue;
            }
            for (int shift = readUnits - pathUnits; shift <= pathUnits - mateUnits; ++shift)
            {
                const int mateBegin = shift * motifLen + mateStart;
                const int fragLen = std::max(readEnd, mateBegin + mateLen) - std::min(readStart, mateBegin);
                const int deviation = std::abs(fragLen - meanFragLen);
                if (deviation < bestDeviation)
                {
                    bestDeviation = deviation;
                    bestShifts.clear();
                    numBestPlacements = 0;
                }
                if (deviation == bestDeviation)
                {
                    const int firstReadIndex = std::max(0, -shift);
                    const int lastReadIndex = std::min(pathUnits - readUnits, pathUnits - mateUnits - shift);
                    bestShifts.push_back({ pathIndex, shift, firstReadIndex, lastReadIndex - firstReadIndex + 1 });
                    numBestPlacements += lastReadIndex - firstReadIndex + 1;
                }
            }
        }

        if (bestShifts.empty())
        {
            continue;
        }

        // Choose uniformly among all the best placements, and keep one placement on each path: the chosen one, or else
        // the path's first best placement
        int chosenPlacement = std::uniform_int_distribution<int>(0, numBestPlacements - 1)(rng);
        const auto readAlignPtr = std::make_shared<GraphAlign>(readAlign);
        const auto mateAlignPtr = std::make_shared<GraphAlign>(mateAlign);
        auto& placements = fragPathAlignsById[fragId];
        for (size_t index = 0; index != bestShifts.size();)
        {
            const int pathIndex = bestShifts[index].pathIndex;
            int shift = bestShifts[index].shift;
            int readIndex = bestShifts[index].firstReadIndex;
            bool isChosen = false;
            for (; index != bestShifts.size() && bestShifts[index].pathIndex == pathIndex; ++index)
            {
                const BestShift& bestShift = bestShifts[index];
                if (0 <= chosenPlacement && chosenPlacement < bestShift.numReadIndexes)
                {
                    shift = bestShift.shift;
                    readIndex = bestShift.firstReadIndex + chosenPlacement;
                    isChosen = true;
                }
                chosenPlacement -= bestShift.numReadIndexes;
            }
            const GraphPath& path = paths[pathIndex];
            const int repeatStartIndex
                = static_cast<int>(std::find(path.nodeIds().begin(), path.nodeIds().end(), repeatNode) - path.nodeIds().begin());
            const FragPathAlign placement(
                ReadPathAlign(path, pathIndex, repeatStartIndex + readIndex, readAlignPtr),
                ReadPathAlign(path, pathIndex, repeatStartIndex + readIndex + shift, mateAlignPtr));
            placements.insert(isChosen ? placements.begin() : placements.end(), placement);
        }
    }

    return fragPathAlignsById;
}

static int calcFragLen(const ReadPathAlign& readAlign, const ReadPathAlign& mateAlign)
{
    if (readAlign.pathIndex != mateAlign.pathIndex)
    {
        return std::numeric_limits<int>::max();
    }

    return std::max(readAlign.end, mateAlign.end) - std::min(readAlign.begin, mateAlign.begin);
}

FragPathAlignsById resolveByFragLen(int meanFragLen, const Diplotype& paths, const PairPathAlignById& pairPathAlignById)
{
    FragPathAlignsById fragPathAlignsById;

    for (const auto& idAndPairPathAlign : pairPathAlignById)
    {
        const auto& fragId = idAndPairPathAlign.first;
        const PairPathAlign& pairPathAlign = idAndPairPathAlign.second;

        int bestFragLen = std::numeric_limits<int>::max();
        for (const auto& readAlign : pairPathAlign.readAligns)
        {
            for (const auto& mateAlign : pairPathAlign.mateAligns)
            {
                if (readAlign.pathIndex != mateAlign.pathIndex)
                {
                    continue;
                }

                // Suppress unused variable warning - paths is kept for API consistency
                (void)paths;
                const int fragLen = calcFragLen(readAlign, mateAlign);

                if (std::abs(fragLen - meanFragLen) < std::abs(bestFragLen - meanFragLen))
                {
                    bestFragLen = fragLen;
                    fragPathAlignsById[fragId].clear();
                }

                if (std::abs(fragLen - meanFragLen) == std::abs(bestFragLen - meanFragLen))
                {
                    fragPathAlignsById[fragId].emplace_back(readAlign, mateAlign);
                }

                // Legacy behavior (standalone REViewer): sets bestFragLen to meanFragLen, so the equality check
                // against meanFragLen always passes and all same-path alignments are retained. This is a bug because
                // it defeats the fragment-length filtering step; replaced by the code above.
                // if (std::abs(fragLen - meanFragLen) < std::abs(bestFragLen - meanFragLen))
                // {
                //     bestFragLen = meanFragLen;
                //     fragPathAlignsById[fragId].clear();
                // }
                //
                // if (meanFragLen == bestFragLen)
                // {
                //     fragPathAlignsById[fragId].emplace_back(readAlign, mateAlign);
                // }
            }
        }
    }

    return fragPathAlignsById;
}

int getMeanFragLen(const FragById& fragById)
{
    if (fragById.empty())
    {
        throw std::runtime_error("There are no read alignments in the target region");
    }

    graphtools::NodeId leftFlankId = 0;
    const auto& firstFrag = fragById.begin()->second;
    graphtools::NodeId rightFlankId = firstFrag.read.align.path().graphRawPtr()->numNodes() - 1;

    double fragLenSum = 0;
    int numFlankingReads = 0;
    for (const auto& idAndFrag : fragById)
    {
        const auto& frag = idAndFrag.second;

        const auto readStartNode = frag.read.align.path().getNodeIdByIndex(0);
        const auto mateStartNode = frag.mate.align.path().getNodeIdByIndex(0);

        const bool matesStartOnLeftFlank = readStartNode == leftFlankId && mateStartNode == leftFlankId;
        const bool matesStartOnRightFlank = readStartNode == rightFlankId && mateStartNode == rightFlankId;

        if (!matesStartOnLeftFlank && !matesStartOnRightFlank)
        {
            continue;
        }

        const int readStart = static_cast<int>(frag.read.align.path().startPosition());
        const int readEnd = readStart + static_cast<int>(frag.read.align.queryLength());

        const int mateStart = static_cast<int>(frag.mate.align.path().startPosition());
        const int mateEnd = mateStart + static_cast<int>(frag.mate.align.queryLength());

        fragLenSum += readEnd <= mateEnd ? mateEnd - readStart : readEnd - mateStart;
        ++numFlankingReads;
    }

    if (numFlankingReads == 0)
    {
        throw std::runtime_error("Unable to determine fragment length due to missing flanking read fragments");
    }

    return static_cast<int>(fragLenSum / numFlankingReads);
}

}  // namespace reviewer
}  // namespace ehunter
