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

#pragma once

#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "io/BamletWriter.hh"

#include "core/Parameters.hh"
#include "core/Reference.hh"
#include "locus/LocusAnalyzer.hh"
#include "locus/LocusFindings.hh"
#include "locus/LocusSpecification.hh"
#include "sample/HtsFileSeeker.hh"
#include "sample/MateExtractor.hh"

namespace ehunter
{

// `contigInfo` (the reads file's contigs) and `typicalReadLength` are used by --output-motif-composition and by
// off-target region discovery: each thread opens its own reference reader with `contigInfo`, which discovery also names
// its regions with in the log, and `typicalReadLength` decides which motif sizes qualify and which discovered regions
// are skipped as too deep.
SampleFindings htsSeekingSampleAnalysis(
    const ProgramParameters& programParams, const HeuristicParameters& heuristicParams,
    const RegionCatalog& regionCatalog, BamletWriterPtr alignmentWriter, const ReferenceContigInfo& contigInfo,
    int typicalReadLength);

// Off-target region discovery (see locus/OfftargetRegionDiscovery.hh) for a locus whose analyzer has an
// offtargetDiscoveryIrrPairFinder(). `locusReadPairs` are the read pairs the locus is genotyped from, with the far-away
// mates of its reads, and give the seeds and the coverage of the `flankLength` bases on each side of its variants. Reads
// the discovered regions through the index, recovers the far-away mates of their in-repeat reads, and returns the
// read pairs found there whose reads are both in-repeat reads (first mate first), leaving out the fragments in
// `locusReadPairs`. A pair is kept as it would be at a locus that listed the regions as OfftargetRegions: only if both
// of its reads lie inside the regions, or, if they are far apart, one of them does.
// Logs one info line when there were regions to read, and one debug line per region. `contigInfo` names the regions
// in the log.
std::vector<std::pair<Read, Read>> findReadPairsInDiscoveredOfftargetRegions(
    const locus::LocusAnalyzer& locusAnalyzer, const std::vector<const FullReadPair*>& locusReadPairs,
    int64_t flankLength, int readLength, const ReferenceContigInfo& contigInfo, htshelpers::HtsFileSeeker& htsFileSeeker,
    htshelpers::MateExtractor& mateExtractor);

// Genotypes one locus from the reads seeking mode collects for it: every primary paired read in the locus's target
// and off-target read-extraction regions, then the mates of far-apart pairs. Seeking mode genotypes every locus with
// it, and optimized-streaming mode calls it for loci that use OfftargetRegions, so their records match seeking mode's. `locusAnalyzers` holds exactly the
// locus's analyzer (AnalyzerFinder routes reads by index into this vector). Under --output-motif-composition the
// returned findings also carry the locus's MotifComposition, computed from the reads as they were before graph
// alignment (which reverse-complements reads in place), with `reference` and `typicalReadLength` as
// addMotifComposition uses them. At a locus with off-target region discovery, `reference` and `typicalReadLength` are
// also passed to findReadPairsInDiscoveredOfftargetRegions.
LocusFindings genotypeLocusWithSeekingModeReads(
    const ProgramParameters& programParams, std::vector<std::unique_ptr<locus::LocusAnalyzer>>& locusAnalyzers,
    htshelpers::HtsFileSeeker& htsFileSeeker, htshelpers::MateExtractor& mateExtractor,
    graphtools::AlignerSelector& alignerSelector, Reference& reference, int typicalReadLength);

}
