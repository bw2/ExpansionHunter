//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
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

#include "locus/VariantAnalyzer.hh"

bool ehunter::isLocusLowDepth(const LocusStats& stats, double minLocusCoverage)
{
    const double diploidCoverage = stats.alleleCount() == AlleleCount::kTwo ? stats.depth() : 2 * stats.depth();
    return (stats.meanReadLength() == 0 || diploidCoverage < minLocusCoverage);
}

bool ehunter::hasInsufficientBreakpointCoverage(
    AlleleCount alleleCount, int minBreakpointSpanningReads, int numReadsSpanningLeftBreakpoint,
    int numReadsSpanningRightBreakpoint)
{
    const int minReads = alleleCount == AlleleCount::kTwo ? minBreakpointSpanningReads : minBreakpointSpanningReads / 2;
    return numReadsSpanningLeftBreakpoint < minReads || numReadsSpanningRightBreakpoint < minReads;
}

bool ehunter::VariantAnalyzer::isLowDepth(const LocusStats& stats) const
{
    return isLocusLowDepth(stats, genotyperParams_.minLocusCoverage);
}
