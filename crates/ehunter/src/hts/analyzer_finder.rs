//! Finds the loci that a read or read pair belongs to, from the genomic coordinates of its alignments (port of
//! `sample/AnalyzerFinder.{hh,cpp}` and the interval tree of `thirdparty/intervaltree/IntervalTree.h`).
//!
//! Where C++ returns analyzer pointers, this returns the locus's index (its position among the loci the finder was
//! built from) with which reads to give it. Only the regions where a locus's reads are expected to align are searched:
//! the in-repeat read pairs of its off-target regions are collected apart from the locus's reads
//! ([`crate::modes::offtarget_read_pairs`]).

use std::collections::BTreeMap;

use crate::catalog::locus_description::LocusDescription;
use crate::core::genomic_region::GenomicRegion;
use crate::locus::locus_specification::LocusSpecification;
use crate::util::LookupMap;

/// Which reads of a pair to give a locus (`AnalyzerInputType`, `sample/AnalyzerFinder.hh:38-44`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AnalyzerInputType {
    ReadOnly,
    MateOnly,
    BothReads,
}

/// A locus that a read belongs to, and how to give it the reads (`AnalyzerBundle`, `sample/AnalyzerFinder.hh:46-59`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct AnalyzerBundle {
    pub input_type: AnalyzerInputType,
    pub locus_index: usize,
}

impl AnalyzerBundle {
    fn new(locus_index: usize) -> Self {
        Self {
            input_type: AnalyzerInputType::BothReads,
            locus_index,
        }
    }
}

/// Mates on the same contig whose start positions are fewer than this many bases apart are nearby; all others are far
/// away (`kMaxMateDistance`, `sample/AnalyzerFinder.hh:61-65`, and `farAwayMateDistanceThreshold`,
/// `sample/MateExtractor.hh:141`, `sample/HtsLowMemStreamingSampleAnalysis.cpp:1266`). In optimized-streaming mode a
/// locus also collects reads until the stream is this far past its window; the two distances must be equal.
pub const MAX_MATE_DISTANCE: i64 = 1000;

/// Whether two mates are nearby: on the same contig, with start positions fewer than 1,000 bases apart. Used for
/// routing read pairs, by seeking mode's mate recovery (`checkIfMatesWereMappedNearby`,
/// `sample/HtsSeekingSampleAnalysis.cpp:77-86`, which computes the same thing), and to tell which mates the mate
/// extractor and optimized-streaming mode cache as far away. Port of `areMatesNearby`
/// (`sample/AnalyzerFinder.cpp:155-158`).
pub fn are_mates_nearby(
    read_contig_id: i32,
    read_position: i64,
    mate_contig_id: i32,
    mate_position: i64,
) -> bool {
    read_contig_id == mate_contig_id && (read_position - mate_position).abs() < MAX_MATE_DISTANCE
}

/// Whether the alignment [alignment_start, alignment_end) lies within [interval_start, interval_end). Port of
/// `isAlignmentContainedInInterval` (`sample/AnalyzerFinder.cpp:160-164`).
pub fn is_alignment_contained_in_interval(
    interval_start: i64,
    interval_end: i64,
    alignment_start: i64,
    alignment_end: i64,
) -> bool {
    interval_start <= alignment_start && alignment_end <= interval_end
}

/// Whether an alignment lies within one of the regions (`readIsContainedInAnyExtractionRegion`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:130-144`).
pub fn is_contained_in_any_region(regions: &[GenomicRegion], alignment: &GenomicRegion) -> bool {
    regions.iter().any(|region| {
        region.contig_index == alignment.contig_index
            && is_alignment_contained_in_interval(
                region.start,
                region.end,
                alignment.start,
                alignment.end,
            )
    })
}

/// An interval of the tree, with unsigned coordinates as in C++ (`Interval<std::size_t, AnalyzerBundle>`,
/// `thirdparty/intervaltree/IntervalTree.h:14-25`): the constructor orders the ends.
#[derive(Debug, Clone, Copy)]
struct Interval {
    start: u64,
    stop: u64,
    value: AnalyzerBundle,
}

impl Interval {
    fn new(start: i64, end: i64, value: AnalyzerBundle) -> Self {
        let (start, end) = (start as u64, end as u64);
        Self {
            start: start.min(end),
            stop: start.max(end),
            value,
        }
    }
}

/// A centered interval tree (`IntervalTree`, `thirdparty/intervaltree/IntervalTree.h:43-339`), built with the C++
/// defaults (depth 16, buckets of fewer than 64 intervals stay in one node). Queries visit the node's intervals, then
/// the left subtree, then the right one, so results come in the same order as in C++. C++ sorts by start with
/// `std::sort`, which leaves the order of equal starts to the standard library (libc++ keeps it for fewer than 24
/// intervals); this sort is stable, so intervals with equal starts stay in the order they were added.
#[derive(Debug, Clone)]
struct IntervalTree {
    intervals: Vec<Interval>,
    left: Option<Box<IntervalTree>>,
    right: Option<Box<IntervalTree>>,
    center: u64,
}

impl IntervalTree {
    const DEPTH: usize = 16;
    const MIN_BUCKET: usize = 64;

    /// Sorts the intervals by start once, as the C++ root does; splitting them up between the nodes keeps that order,
    /// so the C++ re-sort of every leaf (and the left/right extents, which only decide whether a node sorts) is left out
    fn new(mut intervals: Vec<Interval>) -> Self {
        intervals.sort_by_key(|interval| interval.start);
        Self::build(intervals, Self::DEPTH)
    }

    /// `thirdparty/intervaltree/IntervalTree.h:92-163`, for intervals sorted by start
    fn build(intervals: Vec<Interval>, depth: usize) -> Self {
        let depth = depth - 1;
        let center = match (
            intervals.iter().map(|interval| interval.start).min(),
            intervals.iter().map(|interval| interval.stop).max(),
        ) {
            (Some(min_start), Some(max_stop)) => min_start.wrapping_add(max_stop) / 2,
            _ => 0,
        };
        let mut tree = Self {
            intervals: Vec::new(),
            left: None,
            right: None,
            center,
        };
        if depth == 0 || intervals.len() < Self::MIN_BUCKET {
            tree.intervals = intervals;
            return tree;
        }

        let mut lefts = Vec::new();
        let mut rights = Vec::new();
        for interval in intervals {
            if interval.stop < center {
                lefts.push(interval);
            } else if interval.start > center {
                rights.push(interval);
            } else {
                tree.intervals.push(interval);
            }
        }
        if !lefts.is_empty() {
            tree.left = Some(Box::new(Self::build(lefts, depth)));
        }
        if !rights.is_empty() {
            tree.right = Some(Box::new(Self::build(rights, depth)));
        }
        tree
    }

    /// Calls `visit` on every interval that overlaps the closed interval [start, stop], in the order of the C++
    /// `visit_overlapping` (`thirdparty/intervaltree/IntervalTree.h:165-197`): the node's intervals, then the left
    /// subtree, then the right one. A node's intervals are in start order (the root sorts them before they are split
    /// up), so the scan of a node stops at the first one that starts after `stop`.
    fn visit_overlapping(&self, start: u64, stop: u64, visit: &mut impl FnMut(&Interval)) {
        for interval in self
            .intervals
            .iter()
            .take_while(|interval| interval.start <= stop)
        {
            if interval.stop >= start {
                visit(interval);
            }
        }
        if let Some(left) = &self.left {
            if start <= self.center {
                left.visit_overlapping(start, stop, visit);
            }
        }
        if let Some(right) = &self.right {
            if stop >= self.center {
                right.visit_overlapping(start, stop, visit);
            }
        }
    }

    /// Whether an interval contains [start, stop]. A node's left intervals end before its center and its right ones
    /// start after it, so at most one side can hold such an interval.
    fn has_containing(&self, start: i64, stop: i64) -> bool {
        let center = self.center as i64;
        let subtree = if stop < center {
            &self.left
        } else if start > center {
            &self.right
        } else {
            &None
        };
        self.intervals
            .iter()
            .take_while(|interval| interval.start as i64 <= start)
            .any(|interval| stop <= interval.stop as i64)
            || subtree
                .as_ref()
                .is_some_and(|subtree| subtree.has_containing(start, stop))
    }
}

/// Removes the bundles whose locus is among the common bundles; all of them if there are as many common bundles.
/// Port of `filterOutCommonBundles` (`sample/AnalyzerFinder.cpp:47-76`).
fn filter_out_common_bundles(common_bundles: &[AnalyzerBundle], bundles: &mut Vec<AnalyzerBundle>) {
    if common_bundles.len() == bundles.len() {
        bundles.clear();
    } else {
        bundles.retain(|bundle| {
            !common_bundles
                .iter()
                .any(|common_bundle| common_bundle.locus_index == bundle.locus_index)
        });
    }
}

/// The bundles of the loci that both reads belong to, removed from both lists. Port of `coalesceCommonBundles`
/// (`sample/AnalyzerFinder.cpp:82-106`).
fn coalesce_common_bundles(
    read_bundles: &mut Vec<AnalyzerBundle>,
    mate_bundles: &mut Vec<AnalyzerBundle>,
) -> Vec<AnalyzerBundle> {
    let common_bundles: Vec<AnalyzerBundle> = read_bundles
        .iter()
        .filter(|read_bundle| {
            mate_bundles
                .iter()
                .any(|mate_bundle| mate_bundle.locus_index == read_bundle.locus_index)
        })
        .copied()
        .collect();
    if !common_bundles.is_empty() {
        filter_out_common_bundles(&common_bundles, read_bundles);
        filter_out_common_bundles(&common_bundles, mate_bundles);
    }
    common_bundles
}

/// Locates loci by the target regions their reads come from (`AnalyzerFinder`, `sample/AnalyzerFinder.hh:79-100`).
#[derive(Debug, Clone, Default)]
pub struct AnalyzerFinder {
    interval_trees: LookupMap<i32, IntervalTree>,
}

impl AnalyzerFinder {
    /// One tree per contig over the intervals added locus by locus; the order within a contig decides the order of
    /// equal starts.
    fn from_intervals(intervals: impl IntoIterator<Item = (i32, Interval)>) -> Self {
        let mut contig_to_intervals: BTreeMap<i32, Vec<Interval>> = BTreeMap::new();
        for (contig_index, interval) in intervals {
            contig_to_intervals
                .entry(contig_index)
                .or_default()
                .push(interval);
        }
        let mut interval_trees = LookupMap::new();
        for (contig_index, intervals) in contig_to_intervals {
            interval_trees.insert(contig_index, IntervalTree::new(intervals));
        }
        Self { interval_trees }
    }

    /// A finder over the target read extraction regions of the given loci, which are numbered in order (seeking mode
    /// builds one per locus). Port of `AnalyzerFinder(locusAnalyzers)` (`sample/AnalyzerFinder.cpp:185-216`), which
    /// adds the off-target regions too.
    pub fn from_locus_specs<'a>(
        locus_specs: impl IntoIterator<Item = &'a LocusSpecification>,
    ) -> Self {
        Self::from_intervals(locus_specs.into_iter().enumerate().flat_map(
            |(locus_index, locus_spec)| {
                locus_spec
                    .target_read_extraction_regions()
                    .iter()
                    .map(move |region| region_interval(region, AnalyzerBundle::new(locus_index)))
            },
        ))
    }

    /// A finder over the windows (locus plus flanks) of the loci `begin..end` of the catalog, numbered by catalog index;
    /// optimized-streaming mode uses it as a read filter. Port of `AnalyzerFinder(locusDescriptions, beginIdx, endIdx)`
    /// (`sample/AnalyzerFinder.cpp:218-241`).
    pub fn from_locus_descriptions(
        locus_descriptions: &[LocusDescription],
        begin: usize,
        end: usize,
    ) -> Self {
        Self::from_intervals((begin..end).map(|locus_index| {
            let locus = &locus_descriptions[locus_index];
            (
                locus.locus_contig_index(),
                Interval::new(
                    locus.locus_and_flanks_start(),
                    locus.locus_and_flanks_end(),
                    AnalyzerBundle::new(locus_index),
                ),
            )
        }))
    }

    /// The loci with a region that fully contains the read [start, end). Port of the single-read `query`
    /// (`sample/AnalyzerFinder.cpp:243-265`).
    pub fn query(&self, contig_index: i32, start: i64, end: i64) -> Vec<AnalyzerBundle> {
        let Some(tree) = self.interval_trees.get(&contig_index) else {
            return Vec::new();
        };
        let mut bundles = Vec::new();
        tree.visit_overlapping(start as u64, end as u64, &mut |interval| {
            if is_alignment_contained_in_interval(
                interval.start as i64,
                interval.stop as i64,
                start,
                end,
            ) {
                bundles.push(interval.value);
            }
        });
        bundles
    }

    /// Whether any locus has a region that fully contains the read [start, end), that is, whether [`Self::query`] finds one.
    pub fn is_in_any_region(&self, contig_index: i32, start: i64, end: i64) -> bool {
        self.interval_trees
            .get(&contig_index)
            .is_some_and(|tree| tree.has_containing(start, end))
    }

    /// The loci a read pair belongs to and which reads to give each. A locus that both reads belong to gets both.
    /// Otherwise, for nearby mates each locus of one read gets only that read; for far-away mates every locus of either
    /// read gets both. Port of the read-pair `query` (`sample/AnalyzerFinder.cpp:267-287`).
    pub fn query_pair(
        &self,
        read_contig_id: i32,
        read_start: i64,
        read_end: i64,
        mate_contig_id: i32,
        mate_start: i64,
        mate_end: i64,
    ) -> Vec<AnalyzerBundle> {
        let mut read_bundles = self.query(read_contig_id, read_start, read_end);
        let mut mate_bundles = self.query(mate_contig_id, mate_start, mate_end);
        let mut bundles = coalesce_common_bundles(&mut read_bundles, &mut mate_bundles);
        if read_bundles.is_empty() && mate_bundles.is_empty() {
            return bundles;
        }
        if are_mates_nearby(read_contig_id, read_start, mate_contig_id, mate_start) {
            // coalesceBundlesForNearbyMates (sample/AnalyzerFinder.cpp:108-133)
            for (one_read_bundles, input_type) in [
                (read_bundles, AnalyzerInputType::ReadOnly),
                (mate_bundles, AnalyzerInputType::MateOnly),
            ] {
                bundles.extend(one_read_bundles.into_iter().map(|bundle| AnalyzerBundle {
                    input_type,
                    ..bundle
                }));
            }
        } else {
            // coalesceBundlesForFarawayMates (sample/AnalyzerFinder.cpp:135-152); `query` returns every bundle with
            // BothReads
            bundles.extend(read_bundles.into_iter().chain(mate_bundles));
        }
        bundles
    }
}

/// `(contig, Interval(start, end, bundle))` of a region
fn region_interval(region: &GenomicRegion, bundle: AnalyzerBundle) -> (i32, Interval) {
    (
        region.contig_index,
        Interval::new(region.start, region.end, bundle),
    )
}

#[cfg(test)]
mod tests {
    use graphtools::test_support::Rng;

    use super::*;

    fn bundle(locus_index: usize, input_type: AnalyzerInputType) -> AnalyzerBundle {
        AnalyzerBundle {
            input_type,
            locus_index,
        }
    }

    fn finder(regions: &[(usize, GenomicRegion)]) -> AnalyzerFinder {
        AnalyzerFinder::from_intervals(regions.iter().map(|&(locus_index, region)| {
            region_interval(&region, AnalyzerBundle::new(locus_index))
        }))
    }

    use AnalyzerInputType::{BothReads, MateOnly, ReadOnly};

    #[test]
    fn mates_are_nearby_on_the_same_contig_within_1000_bases() {
        assert!(are_mates_nearby(1, 5000, 1, 5999));
        assert!(are_mates_nearby(1, 5999, 1, 5000));
        assert!(!are_mates_nearby(1, 5000, 1, 6000));
        assert!(!are_mates_nearby(1, 5000, 2, 5000));
        assert!(is_alignment_contained_in_interval(100, 200, 100, 200));
        assert!(!is_alignment_contained_in_interval(100, 200, 99, 150));
        assert!(!is_alignment_contained_in_interval(100, 200, 150, 201));
        let regions = [
            GenomicRegion::new(1, 100, 200),
            GenomicRegion::new(2, 0, 50),
        ];
        for (alignment, is_contained) in [
            (GenomicRegion::new(1, 100, 200), true),
            (GenomicRegion::new(2, 10, 20), true),
            (GenomicRegion::new(1, 10, 20), false),
            (GenomicRegion::new(3, 100, 200), false),
        ] {
            assert_eq!(
                is_contained_in_any_region(&regions, &alignment),
                is_contained
            );
        }
    }

    #[test]
    fn reads_are_routed_only_to_regions_that_contain_them() {
        let finder = finder(&[
            (0, GenomicRegion::new(1, 1000, 2000)),
            (1, GenomicRegion::new(1, 1500, 3000)),
            (1, GenomicRegion::new(2, 100, 400)),
        ]);
        assert_eq!(finder.query(1, 1000, 1100), [bundle(0, BothReads)]);
        assert_eq!(
            finder.query(1, 1600, 1700),
            [bundle(0, BothReads), bundle(1, BothReads)]
        );
        assert_eq!(finder.query(1, 1900, 2001), [bundle(1, BothReads)]);
        assert!(finder.query(1, 900, 1001).is_empty());
        assert!(finder.query(3, 1000, 1100).is_empty());
        assert!(finder.query(-1, 1000, 1100).is_empty());
        assert_eq!(finder.query(2, 100, 400), [bundle(1, BothReads)]);
    }

    #[test]
    fn nearby_pairs_go_to_the_loci_of_each_read_and_common_loci_get_both() {
        let finder = finder(&[
            (0, GenomicRegion::new(1, 1000, 2000)),
            (1, GenomicRegion::new(1, 1800, 2600)),
        ]);
        // Both reads in locus 0
        assert_eq!(
            finder.query_pair(1, 1100, 1200, 1, 1500, 1600),
            [bundle(0, BothReads)]
        );
        // The read in locus 0 only, its mate in locus 1 only
        assert_eq!(
            finder.query_pair(1, 1100, 1200, 1, 2000, 2100),
            [bundle(0, ReadOnly), bundle(1, MateOnly)]
        );
        // The read in both loci, its mate in neither
        assert_eq!(
            finder.query_pair(1, 1900, 2000, 1, 2550, 2650),
            [bundle(0, ReadOnly), bundle(1, ReadOnly)]
        );
        assert!(finder.query_pair(1, 3000, 3100, 1, 2550, 2650).is_empty());
    }

    #[test]
    fn faraway_pairs_go_to_every_locus_of_either_read_with_both_reads() {
        let finder = finder(&[
            (0, GenomicRegion::new(1, 1000, 2000)),
            (1, GenomicRegion::new(2, 100, 400)),
            (0, GenomicRegion::new(3, 100, 400)),
        ]);
        assert_eq!(
            finder.query_pair(1, 1100, 1200, 2, 200, 300),
            [bundle(0, BothReads), bundle(1, BothReads)]
        );
        assert_eq!(
            finder.query_pair(3, 200, 300, 1, 1100, 1200),
            [bundle(0, BothReads)]
        );
        assert_eq!(
            finder.query_pair(2, 200, 300, 1, 5000, 5100),
            [bundle(1, BothReads)]
        );
    }

    #[test]
    fn the_common_bundle_filter_keeps_the_cpp_size_shortcut() {
        // The read is in two regions of locus 0, the mate in locus 0 and locus 1. Both read bundles match, so there are
        // as many common bundles as mate bundles and C++ clears the mate's, dropping locus 1.
        let finder = finder(&[
            (0, GenomicRegion::new(1, 1000, 2000)),
            (0, GenomicRegion::new(1, 1000, 1500)),
            (0, GenomicRegion::new(4, 100, 900)),
            (1, GenomicRegion::new(4, 100, 800)),
        ]);
        assert_eq!(
            finder.query_pair(1, 1100, 1200, 4, 200, 300),
            [bundle(0, BothReads), bundle(0, BothReads)]
        );
    }

    #[test]
    fn large_trees_find_the_same_loci_as_a_linear_scan() {
        // 200 overlapping intervals split the tree into several levels
        let regions: Vec<_> = (0..200_i64)
            .map(|index| {
                let start = (index * 37) % 1000 * 10;
                let region = GenomicRegion::new(0, start, start + 50 + (index * 53) % 400);
                (index as usize, region)
            })
            .collect();
        let finder = finder(&regions);
        let tree = finder.interval_trees.get(&0).unwrap();
        assert!(tree.left.is_some() && tree.right.is_some());

        for (start, end) in [
            (0, 10),
            (4990, 5010),
            (2500, 2600),
            (9000, 9100),
            (0, 20000),
        ] {
            let mut found: Vec<usize> = finder
                .query(0, start, end)
                .iter()
                .map(|bundle| bundle.locus_index)
                .collect();
            found.sort_unstable();
            let expected: Vec<usize> = regions
                .iter()
                .filter(|(_, region)| region.start <= start && end <= region.end)
                .map(|(locus_index, _)| *locus_index)
                .collect();
            assert_eq!(found, expected);
        }
    }

    /// The C++ traversal (`visit_near` then the overlap filter, `IntervalTree.h:165-197`), which scans every interval of
    /// a node it enters
    fn overlapping_by_full_scan(
        tree: &IntervalTree,
        start: u64,
        stop: u64,
        found: &mut Vec<usize>,
    ) {
        if tree
            .intervals
            .first()
            .is_some_and(|first| stop >= first.start)
        {
            for interval in &tree.intervals {
                if interval.stop >= start && interval.start <= stop {
                    found.push(interval.value.locus_index);
                }
            }
        }
        if let Some(left) = tree.left.as_deref().filter(|_| start <= tree.center) {
            overlapping_by_full_scan(left, start, stop, found);
        }
        if let Some(right) = tree.right.as_deref().filter(|_| stop >= tree.center) {
            overlapping_by_full_scan(right, start, stop, found);
        }
    }

    #[test]
    fn overlapping_intervals_come_in_the_order_of_the_full_scan() {
        let mut rng = Rng(11);
        let intervals: Vec<Interval> = (0..5000)
            .map(|locus_index| {
                let start = rng.integer(0, 999_999);
                let end = start + rng.integer(0, 2999);
                Interval::new(start, end, AnalyzerBundle::new(locus_index))
            })
            .collect();
        let tree = IntervalTree::new(intervals);
        for _ in 0..2000 {
            let start = rng.integer(0, 999_999) as u64;
            let stop = start + rng.integer(0, 499) as u64;
            let mut expected = Vec::new();
            overlapping_by_full_scan(&tree, start, stop, &mut expected);
            let mut found = Vec::new();
            tree.visit_overlapping(start, stop, &mut |interval| {
                found.push(interval.value.locus_index)
            });
            assert_eq!(expected, found);
        }
    }

    #[test]
    fn a_pair_belongs_to_a_locus_exactly_when_a_read_is_in_a_region() {
        const READ_LENGTH: i64 = 150;
        let mut rng = Rng(12);
        // The regions cover about half of contigs 0 and 1; contig 2 has none
        let regions: Vec<_> = (0..10_000)
            .map(|locus_index| {
                let start = rng.integer(0, 9_999_999);
                let end = start + rng.integer(0, 2999);
                let contig_index = rng.int32(0, 1);
                (locus_index, GenomicRegion::new(contig_index, start, end))
            })
            .collect();
        let loci = finder(&regions);
        let mut num_pairs_at_loci = 0;
        for _ in 0..20_000 {
            // A read anywhere (-1: no position), or one that starts or ends within 1 base of a region's edge
            let mut random_read = || {
                let region = regions[rng.integer(0, 9999) as usize].1;
                match rng.integer(0, 3) {
                    0 => (region.contig_index, region.start + rng.integer(-1, 1)),
                    1 => (
                        region.contig_index,
                        region.end - READ_LENGTH + rng.integer(-1, 1),
                    ),
                    _ => (rng.int32(0, 2), rng.integer(-1, 9_999_999)),
                }
            };
            let ((read_contig, read_start), (mate_contig, mate_start)) =
                (random_read(), random_read());
            let (read_end, mate_end) = (read_start + READ_LENGTH, mate_start + READ_LENGTH);
            let is_at_a_locus = !loci
                .query_pair(
                    read_contig,
                    read_start,
                    read_end,
                    mate_contig,
                    mate_start,
                    mate_end,
                )
                .is_empty();
            assert_eq!(
                loci.is_in_any_region(read_contig, read_start, read_end)
                    || loci.is_in_any_region(mate_contig, mate_start, mate_end),
                is_at_a_locus,
                "{read_contig}:{read_start} {mate_contig}:{mate_start}"
            );
            num_pairs_at_loci += i32::from(is_at_a_locus);
        }
        assert!((5_000..19_000).contains(&num_pairs_at_loci));
        // Without a position the read is at no locus, even where a region starts at 0
        let at_contig_start = finder(&[(0, GenomicRegion::new(0, 0, 2000))]);
        assert!(at_contig_start.is_in_any_region(0, 0, READ_LENGTH));
        assert!(!at_contig_start.is_in_any_region(0, -1, READ_LENGTH - 1));
    }
}
