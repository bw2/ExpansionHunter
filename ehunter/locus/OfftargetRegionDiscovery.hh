//
// ExpansionHunter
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

#include <cstdint>
#include <vector>

#include "core/GenomicRegion.hh"

namespace ehunter
{

// Off-target region discovery, for a locus with "DiscoverOfftargetRegions": true (or under
// --discover-offtarget-regions). Reads from a long expansion that are entirely repeat often align far from the locus.
// The regions where they land are found for each sample from seeds: the far-away mates of the locus's reads that are
// themselves in-repeat reads. Each seed is padded, overlapping seeds are merged into regions, and the regions with the
// most seeds are read. The in-repeat read pairs found there give the locus a second genotype
// (GenotypeWithOfftargetReads), while its regular genotype stays as it is.

// Bases added on each side of a seed's alignment
const int kDiscoveredRegionPadding = 300;
// Most discovered regions read for a locus
const int kMaxDiscoveredRegions = 25;
// A discovered region that holds more than this many times the reads expected from the locus's flank coverage is
// skipped, rather than read in full: it is usually a satellite pileup, where reading it would take long and use a lot
// of memory
const int kMaxDiscoveredRegionDepthFactor = 20;

struct DiscoveredRegion
{
    GenomicRegion region;
    int numSeeds;
};

// Turns seeds (the alignments of the far-away mates) into discovered regions: pads each seed by
// kDiscoveredRegionPadding on each side (not past the contig start), merges padded seeds that overlap or touch, and
// drops the regions that overlap any of `locusRegions` (the locus's own read-extraction regions). Returns all the
// regions, most seeds first, with ties in genome order, so that the result does not depend on the order of the seeds.
// Callers read at most kMaxDiscoveredRegions of them.
std::vector<DiscoveredRegion>
buildDiscoveredRegions(std::vector<GenomicRegion> seeds, const std::vector<GenomicRegion>& locusRegions);

// The most reads `region` may hold before it is skipped: kMaxDiscoveredRegionDepthFactor times the number of reads
// expected to overlap it, given the rate of read starts per base in the locus's flanks and the read length (and at
// least kMaxDiscoveredRegionDepthFactor)
int64_t maxReadsInDiscoveredRegion(double flankReadStartsPerBase, const GenomicRegion& region, int readLength);

}
