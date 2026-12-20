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

#include "locus/OfftargetRegionDiscovery.hh"

#include <algorithm>
#include <cmath>

namespace ehunter
{

std::vector<DiscoveredRegion>
buildDiscoveredRegions(std::vector<GenomicRegion> seeds, const std::vector<GenomicRegion>& locusRegions)
{
    std::sort(seeds.begin(), seeds.end());

    // GenomicRegion::overlaps counts regions that touch as overlapping, so padded seeds that touch are merged too
    std::vector<DiscoveredRegion> mergedRegions;
    for (const GenomicRegion& seed : seeds)
    {
        const GenomicRegion paddedSeed = seed.extend(kDiscoveredRegionPadding);
        if (!mergedRegions.empty() && mergedRegions.back().region.overlaps(paddedSeed))
        {
            DiscoveredRegion& lastRegion = mergedRegions.back();
            lastRegion.region.setEnd(std::max(lastRegion.region.end(), paddedSeed.end()));
            lastRegion.numSeeds++;
        }
        else
        {
            mergedRegions.push_back({ paddedSeed, 1 });
        }
    }

    std::vector<DiscoveredRegion> regions;
    for (const DiscoveredRegion& region : mergedRegions)
    {
        const bool overlapsLocus
            = std::any_of(locusRegions.begin(), locusRegions.end(), [&](const GenomicRegion& locusRegion) {
                  return region.region.contigIndex() == locusRegion.contigIndex()
                      && region.region.start() < locusRegion.end() && locusRegion.start() < region.region.end();
              });
        if (!overlapsLocus)
        {
            regions.push_back(region);
        }
    }

    // Merged regions are already in genome order, so a stable sort by seed count breaks ties in genome order
    std::stable_sort(regions.begin(), regions.end(), [](const DiscoveredRegion& region1, const DiscoveredRegion& region2) {
        return region1.numSeeds > region2.numSeeds;
    });
    return regions;
}

int64_t maxReadsInDiscoveredRegion(double flankReadStartsPerBase, const GenomicRegion& region, int readLength)
{
    const double expectedReads = flankReadStartsPerBase * static_cast<double>(region.length() + readLength);
    return static_cast<int64_t>(std::ceil(kMaxDiscoveredRegionDepthFactor * std::max(expectedReads, 1.0)));
}

}
