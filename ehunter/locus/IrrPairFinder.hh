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

#include <string>

#include "graphalign/GraphAlignment.hh"
#include "graphcore/Graph.hh"

#include "core/WeightedPurityCalculator.hh"

namespace ehunter
{
namespace locus
{

struct RepeatNodeAlignment
{
    graphtools::GraphAlignment align;
    bool isReverseComplemented;  // Whether align is of the reverse complement of the read
};

/// Ungapped alignment of an in-repeat read (or its reverse complement, whichever fits better) to copies of a repeat
/// node, starting at the motif rotation with the fewest mismatches; ties go to the forward strand and the earliest
/// rotation. Bases are compared case-insensitively, and a degenerate base of the motif (eg. the R of RFC1's AARRG)
/// matches each base it stands for, as in graph alignment.
RepeatNodeAlignment
alignToRepeatNode(const graphtools::Graph& graph, graphtools::NodeId repeatNode, const std::string& read);

class IrrPairFinder
{
public:
    explicit IrrPairFinder(std::string motif);

    const std::string& targetMotif() const { return targetMotif_; }
    bool isInrepeatRead(const std::string& read) const;
    // Whether both reads are in-repeat reads
    bool check(const std::string& read, const std::string& mate) const;

private:
    std::string targetMotif_;
    WeightedPurityCalculator purityCalculator_;
    double purityCutoff_ = 0.90;
};

}
}
