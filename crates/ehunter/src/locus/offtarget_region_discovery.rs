//! Off-target region discovery: building, merging and ranking the regions to read (the pure part of
//! `locus/OfftargetRegionDiscovery.{hh,cpp}`).
//!
//! For a locus with "DiscoverOfftargetRegions": true (or under --discover-offtarget-regions). Reads from a long
//! expansion that are entirely repeat often align far from the locus. The regions where they land are found for each
//! sample from seeds: the far-away mates of the locus's reads that are themselves in-repeat reads. Each seed is padded,
//! overlapping seeds are merged into regions, and the regions with the most seeds are read. The in-repeat read pairs
//! found there give the locus a second genotype (GenotypeWithOfftargetReads), while its regular genotype stays as it
//! is.

use crate::core::genomic_region::GenomicRegion;

/// Bases added on each side of a seed's alignment (`locus/OfftargetRegionDiscovery.hh:34`)
pub const DISCOVERED_REGION_PADDING: i32 = 300;
/// Most discovered regions read for a locus (`locus/OfftargetRegionDiscovery.hh:36`)
pub const MAX_DISCOVERED_REGIONS: usize = 25;
/// A discovered region that holds more than this many times the reads expected from the locus's flank coverage is
/// skipped, rather than read in full: it is usually a satellite pileup (`locus/OfftargetRegionDiscovery.hh:37-40`)
pub const MAX_DISCOVERED_REGION_DEPTH_FACTOR: i32 = 20;

/// A merged, padded region and the number of seeds in it (`locus/OfftargetRegionDiscovery.hh:42-46`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DiscoveredRegion {
    pub region: GenomicRegion,
    pub num_seeds: i32,
}

/// Whether `region` overlaps one of `regions` by at least one base (`overlapsAny`,
/// `sample/HtsSeekingSampleAnalysis.cpp:234-240`). [`GenomicRegion::overlaps`] also counts regions that only touch.
pub fn overlaps_any(region: &GenomicRegion, regions: &[GenomicRegion]) -> bool {
    regions.iter().any(|other| {
        region.contig_index == other.contig_index
            && region.start < other.end
            && other.start < region.end
    })
}

/// Turns seeds (the alignments of the far-away mates) into discovered regions: pads each seed by
/// [`DISCOVERED_REGION_PADDING`] on each side (not past the contig start), merges padded seeds that overlap or touch,
/// and drops the regions that overlap any of `locus_regions` (the locus's own read-extraction regions). Returns all
/// the regions, most seeds first, with ties in genome order, so that the result does not depend on the order of the
/// seeds. Callers read at most [`MAX_DISCOVERED_REGIONS`] of them (`locus/OfftargetRegionDiscovery.cpp:25-66`).
pub fn build_discovered_regions(
    mut seeds: Vec<GenomicRegion>,
    locus_regions: &[GenomicRegion],
) -> Vec<DiscoveredRegion> {
    seeds.sort_unstable();

    // GenomicRegion::overlaps counts regions that touch as overlapping, so padded seeds that touch are merged too
    let mut merged_regions: Vec<DiscoveredRegion> = Vec::new();
    for seed in &seeds {
        let padded_seed = seed.extend(DISCOVERED_REGION_PADDING);
        match merged_regions.last_mut() {
            Some(last_region) if last_region.region.overlaps(&padded_seed) => {
                last_region.region.end = last_region.region.end.max(padded_seed.end);
                last_region.num_seeds += 1;
            }
            _ => merged_regions.push(DiscoveredRegion {
                region: padded_seed,
                num_seeds: 1,
            }),
        }
    }

    let mut regions: Vec<DiscoveredRegion> = merged_regions
        .into_iter()
        .filter(|region| !overlaps_any(&region.region, locus_regions))
        .collect();

    // Merged regions are already in genome order, so a stable sort by seed count breaks ties in genome order
    regions.sort_by(|region1, region2| region2.num_seeds.cmp(&region1.num_seeds));
    regions
}

/// The most reads `region` may hold before it is skipped: [`MAX_DISCOVERED_REGION_DEPTH_FACTOR`] times the number of
/// reads expected to overlap it, given the rate of read starts per base in the locus's flanks and the read length (and
/// at least [`MAX_DISCOVERED_REGION_DEPTH_FACTOR`]) (`locus/OfftargetRegionDiscovery.cpp:68-72`).
///
/// The conversion to an integer saturates and maps NaN (a NaN rate) to 0, as on arm64; it is undefined behavior in C++.
pub fn max_reads_in_discovered_region(
    flank_read_starts_per_base: f64,
    region: &GenomicRegion,
    read_length: i32,
) -> i64 {
    let expected_reads =
        flank_read_starts_per_base * (region.length() + i64::from(read_length)) as f64;
    // std::max(expectedReads, 1.0), which keeps a NaN
    let at_least_one = if expected_reads < 1.0 {
        1.0
    } else {
        expected_reads
    };
    (f64::from(MAX_DISCOVERED_REGION_DEPTH_FACTOR) * at_least_one).ceil() as i64
}

#[cfg(test)]
mod tests {
    //! `locus/OfftargetRegionDiscoveryTest.cpp`

    use super::*;

    /// (contig index, start, end, seeds) of each region
    fn summarize(regions: &[DiscoveredRegion]) -> Vec<(i32, i64, i64, i32)> {
        regions
            .iter()
            .map(|region| {
                (
                    region.region.contig_index,
                    region.region.start,
                    region.region.end,
                    region.num_seeds,
                )
            })
            .collect()
    }

    fn region(contig_index: i32, start: i64, end: i64) -> GenomicRegion {
        GenomicRegion::new(contig_index, start, end)
    }

    #[test]
    fn seeds_are_padded_merged_ranked_and_excluded_from_the_locus() {
        // chr1..chr4 are contigs 0..3
        let seeds = vec![
            region(1, 1000, 1150),
            region(1, 1500, 1650),
            region(0, 5000, 5150),
            region(3, 100, 250),
            region(0, 9000, 9150),
            region(0, 9100, 9250),
        ];
        let expected = vec![(0, 8700, 9550, 2), (1, 700, 1950, 2), (0, 4700, 5450, 1)];
        assert_eq!(
            summarize(&build_discovered_regions(seeds, &[region(3, 0, 2000)])),
            expected
        );
    }

    #[test]
    fn result_does_not_depend_on_the_order_of_the_seeds() {
        let mut seeds = vec![
            region(2, 50000, 50150),
            region(0, 70000, 70150),
            region(1, 1000, 1150),
            region(0, 10000, 10150),
            region(0, 10100, 10250),
        ];
        let expected = summarize(&build_discovered_regions(seeds.clone(), &[]));
        seeds.reverse();
        assert_eq!(summarize(&build_discovered_regions(seeds, &[])), expected);
        // Ties are in genome order
        let expected_order = vec![
            (0, 9700, 10550, 2),
            (0, 69700, 70450, 1),
            (1, 700, 1450, 1),
            (2, 49700, 50450, 1),
        ];
        assert_eq!(expected, expected_order);
    }

    #[test]
    fn padded_seeds_that_touch_are_merged() {
        // The padded seeds are 700-1450 and 1450-2200
        let regions =
            build_discovered_regions(vec![region(0, 1000, 1150), region(0, 1750, 1900)], &[]);
        assert_eq!(summarize(&regions), vec![(0, 700, 2200, 2)]);
    }

    #[test]
    fn regions_that_only_touch_the_locus_are_kept() {
        let regions =
            build_discovered_regions(vec![region(0, 3300, 3450)], &[region(0, 1000, 3000)]);
        assert_eq!(regions.len(), 1);
        assert_eq!(regions[0].region, region(0, 3000, 3750));
    }

    #[test]
    fn padding_is_clipped_at_the_contig_start() {
        let regions = build_discovered_regions(vec![region(0, 100, 250)], &[]);
        assert_eq!(regions.len(), 1);
        assert_eq!(regions[0].region, region(0, 0, 550));
    }

    #[test]
    fn all_regions_are_returned_for_callers_to_cap() {
        let seeds = (0..100_000)
            .step_by(2000)
            .map(|position| region(0, position, position + 150))
            .collect();
        assert_eq!(build_discovered_regions(seeds, &[]).len(), 50);
    }

    #[test]
    fn is_the_depth_factor_times_the_expected_reads() {
        // 0.1 read starts per base over 1,000 + 150 bases: 115 expected reads, so at most 20 * 115 reads
        assert_eq!(
            max_reads_in_discovered_region(0.1, &region(0, 0, 1000), 150),
            2300
        );
    }

    #[test]
    fn at_least_one_read_is_expected() {
        assert_eq!(
            max_reads_in_discovered_region(0.0, &region(0, 0, 1000), 150),
            i64::from(MAX_DISCOVERED_REGION_DEPTH_FACTOR)
        );
        assert_eq!(
            max_reads_in_discovered_region(0.0001, &region(0, 0, 1000), 150),
            i64::from(MAX_DISCOVERED_REGION_DEPTH_FACTOR)
        );
    }

    #[test]
    fn nan_rate_gives_zero() {
        assert_eq!(
            max_reads_in_discovered_region(f64::NAN, &region(0, 0, 1000), 150),
            0
        );
    }
}
