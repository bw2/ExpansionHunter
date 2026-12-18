//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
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

#pragma once

#include <algorithm>
#include <cstdint>

#include <htslib/sam.h>

namespace ehunter
{

// Where a read's original alignment places the repeat tract, the locus [locusStart, locusEnd), in the read, and how
// many bases of the repeat allele the read shows, built up one CIGAR operation at a time. The fast genotyper uses it
// for its size vote and consensus tract (processRead), and motif composition for assigning reads to alleles
// (summarizeAlignment), so the two always agree.
//
// Three kinds of operation can place a tract edge:
//   - an aligned match (M/=/X), which puts a read base at the reference position;
//   - a whole-motif insertion exactly on the edge, which is how an aligner represents extra repeat copies it pushed
//     just outside the locus, and whose bases the allele length counts;
//   - a deletion containing the edge, where the read has no base at those positions and the current read position
//     already is the first base after (or the last base before) the deleted stretch. This is common, since aligners
//     left-align an STR deletion onto the locus edge.
// A soft clip never places an edge, since it carries no reference position, and neither does a skipped-reference (N)
// operation, which DNA aligners don't emit. The start edge uses half-open containment (locusStart < operation end), so
// an operation that merely ends at the locus start doesn't claim it; the end edge is inclusive for matches, since the
// tract ends exactly at an operation's end. Edges are first-wins, except that a whole-motif insertion on the end edge
// extends the end that the match right before it placed.
struct RepeatTractEdges
{
    RepeatTractEdges(int64_t locusStart, int64_t locusEnd, int motifSize)
        : locusStart(locusStart)
        , locusEnd(locusEnd)
        , motifSize(motifSize)
    {
    }

    // Takes the read's next CIGAR operation, which starts at referencePosition and readPosition
    void addOperation(int operation, int length, int64_t referencePosition, int readPosition)
    {
        switch (operation)
        {
        case BAM_CMATCH:
        case BAM_CEQUAL:
        case BAM_CDIFF:
        {
            const int64_t operationEnd = referencePosition + length;
            alleleLength += static_cast<int>(
                std::max<int64_t>(0, std::min(operationEnd, locusEnd) - std::max(referencePosition, locusStart)));
            if (start == -1 && referencePosition <= locusStart && locusStart < operationEnd)
            {
                start = readPosition + static_cast<int>(locusStart - referencePosition);
                referencePositionAtStart = locusStart;
            }
            if (end == -1 && referencePosition <= locusEnd && locusEnd <= operationEnd)
            {
                end = readPosition + static_cast<int>(locusEnd - referencePosition);
            }
            break;
        }
        case BAM_CINS:
            if (length % motifSize != 0)
            {
                break;
            }
            if (referencePosition >= locusStart - motifSize - 1 && referencePosition <= locusEnd + motifSize)
            {
                alleleLength += length;
                if (referencePosition < locusStart)
                {
                    wholeMotifInsertedBasesLeftOfTract += length;
                }
                else if (referencePosition > locusEnd)
                {
                    wholeMotifInsertedBasesRightOfTract += length;
                }
            }
            if (start == -1 && referencePosition == locusStart)
            {
                start = readPosition;
                referencePositionAtStart = locusStart - length;
                startsWithEdgeInsertion = true;
            }
            if (referencePosition == locusEnd && end == readPosition)
            {
                end += length;
                endsWithEdgeInsertion = true;
            }
            break;
        case BAM_CDEL:
        {
            const int64_t operationEnd = referencePosition + length;
            if (start == -1 && referencePosition <= locusStart && locusStart < operationEnd)
            {
                start = readPosition;
                referencePositionAtStart = operationEnd;
            }
            if (end == -1 && referencePosition <= locusEnd && locusEnd < operationEnd)
            {
                end = readPosition;
            }
            break;
        }
        default:
            break;
        }
    }

    int64_t locusStart;
    int64_t locusEnd;
    int motifSize;

    // Read position of the tract's first base, or -1 if no operation placed the start edge
    int start = -1;
    // The reference position the tract's first base stands for: locusStart, the position after a deletion that
    // contains locusStart, or locusStart minus a whole-motif insertion on it
    int64_t referencePositionAtStart = 0;
    // Read position just past the tract's last base, or -1 if no operation placed the end edge
    int end = -1;
    // Whether the tract starts or ends with a whole-motif insertion on the edge
    bool startsWithEdgeInsertion = false;
    bool endsWithEdgeInsertion = false;
    // Aligned bases in [locusStart, locusEnd) plus whole-motif insertions in [locusStart - motifSize - 1,
    // locusEnd + motifSize]
    int alleleLength = 0;
    // Bases of those insertions before locusStart or after locusEnd, which the tract leaves out
    int wholeMotifInsertedBasesLeftOfTract = 0;
    int wholeMotifInsertedBasesRightOfTract = 0;
};

}
