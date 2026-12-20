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
//

#include "locus/IrrPairFinder.hh"

#include <cctype>
#include <limits>
#include <list>
#include <vector>

#include "graphalign/GraphAlignmentOperations.hh"
#include "graphutils/BaseMatching.hh"
#include "graphutils/SequenceOperations.hh"

using std::string;

namespace ehunter
{
namespace locus
{

RepeatNodeAlignment alignToRepeatNode(const graphtools::Graph& graph, graphtools::NodeId repeatNode, const string& read)
{
    const string& motif = graph.nodeSeq(repeatNode);
    const int motifLen = static_cast<int>(motif.length());
    const int readLen = static_cast<int>(read.length());
    string upperRead(read);
    for (char& base : upperRead)
    {
        base = static_cast<char>(std::toupper(static_cast<unsigned char>(base)));
    }
    const string strands[2] = { upperRead, graphtools::reverseComplement(upperRead) };

    int bestMismatches = std::numeric_limits<int>::max();
    int bestStrand = 0;
    int bestOffset = 0;
    for (int strand = 0; strand != 2; ++strand)
    {
        for (int offset = 0; offset != motifLen; ++offset)
        {
            int mismatches = 0;
            for (int pos = 0; pos != readLen; ++pos)
            {
                mismatches += !graphtools::checkIfReferenceBaseMatchesQueryBase(
                    motif[(offset + pos) % motifLen], strands[strand][pos]);
            }
            if (mismatches < bestMismatches)
            {
                bestMismatches = mismatches;
                bestStrand = strand;
                bestOffset = offset;
            }
        }
    }

    // Run-length encode matches and mismatches into a linear alignment along the repeat copies
    std::list<graphtools::Operation> operations;
    const string& seq = strands[bestStrand];
    int runStart = 0;
    for (int pos = 1; pos <= readLen; ++pos)
    {
        const auto isMatch = [&](int p)
        { return graphtools::checkIfReferenceBaseMatchesQueryBase(motif[(bestOffset + p) % motifLen], seq[p]); };
        if (pos == readLen || isMatch(pos) != isMatch(runStart))
        {
            operations.emplace_back(
                isMatch(runStart) ? graphtools::OperationType::kMatch : graphtools::OperationType::kMismatch,
                static_cast<uint32_t>(pos - runStart));
            runStart = pos;
        }
    }

    const int numNodes = (bestOffset + readLen + motifLen - 1) / motifLen;
    const int endOnLastNode = bestOffset + readLen - (numNodes - 1) * motifLen;
    graphtools::Path path(&graph, bestOffset, std::vector<graphtools::NodeId>(numNodes, repeatNode), endOnLastNode);
    return { graphtools::projectAlignmentOntoGraph(graphtools::Alignment(0, std::move(operations)), path),
             bestStrand == 1 };
}

IrrPairFinder::IrrPairFinder(string motif)
    : targetMotif_(std::move(motif))
    , purityCalculator_(targetMotif_)
{
}

bool IrrPairFinder::isInrepeatRead(const string& read) const
{
    return purityCalculator_.score(read) >= purityCutoff_;
}

bool IrrPairFinder::check(const string& read, const string& mate) const
{
    return isInrepeatRead(read) && isInrepeatRead(mate);
}

}
}