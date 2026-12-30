//! The read pairs collected for one locus in optimized-streaming mode, capped by `--max-depth` with reservoir sampling
//! (port of `LocusCache`, `sample/HtsLowMemStreamingHelpers.hh:64-230`).

use std::sync::Arc;

use crate::core::genomic_region::GenomicRegion;
use crate::core::read::{FragmentId, FullReadPair, LinearAlignmentStats};
use crate::util::LookupMap;

/// 64-bit FNV-1a of a string, the seed of a locus's reservoir random number generator: the LocusId is the same under
/// any catalog subset or thread count, so the sample is too (`fnv1a64`, `sample/HtsLowMemStreamingHelpers.hh:67-72`).
pub fn fnv1a64(text: &str) -> u64 {
    text.bytes().fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// Whether the read is flagged as a duplicate (0x400) or as failing quality checks (0x200); past the `--max-depth` cap
/// such pairs give way to unflagged ones (`isFlaggedAsDuplicateOrFailingQualityChecks`,
/// `sample/HtsLowMemStreamingHelpers.hh:77-80`).
pub fn is_flagged_as_duplicate_or_failing_quality_checks(stats: &LinearAlignmentStats) -> bool {
    stats.is_flagged_as_duplicate || stats.is_flagged_as_failing_quality_checks
}

/// The read pairs of one locus (`LocusCache`, `sample/HtsLowMemStreamingHelpers.hh:83-230`). The loci a fragment
/// belongs to share one [`FullReadPair`].
#[derive(Debug)]
pub struct LocusCache {
    /// In the order they were kept (stream order below the cap; replacements take their slot's place)
    pub read_pairs: Vec<Arc<FullReadPair>>,
    /// The fragments offered so far, to admit each fragment once (see [`Self::admit_fragment`])
    seen_fragment_ids: LookupMap<FragmentId, ()>,
    offered_count: u64,
    offered_flagged_count: u64,
    /// Indexes into `read_pairs` of the slots holding flagged pairs
    slots_holding_flagged_pairs: Vec<usize>,
    rng_state: u64,
    /// 0: no cap
    max_read_pairs: usize,
}

impl LocusCache {
    /// A cache for the locus whose window (reference regions with flanks) is `locus_window`. The cap bounds the average
    /// base-level depth over the window to `max_depth`: reads of length L overlap a window of width W if they start in a
    /// span of W + L bases, so depth D takes about D·(W + L)/L reads, which is halved because each entry is a pair. A
    /// `max_depth` of 0 or less disables the cap. Port of the constructor (`sample/HtsLowMemStreamingHelpers.hh:90-101`).
    pub fn new(
        locus_window: &GenomicRegion,
        locus_id: &str,
        max_depth: i32,
        typical_read_length: i32,
    ) -> Self {
        let max_read_pairs = if max_depth <= 0 {
            0
        } else {
            let read_length = i64::from(typical_read_length).max(1);
            let cap_reads =
                i64::from(max_depth) * (locus_window.length() + read_length) / read_length;
            (cap_reads / 2).max(1) as usize
        };
        Self {
            read_pairs: Vec::new(),
            seen_fragment_ids: LookupMap::new(),
            offered_count: 0,
            offered_flagged_count: 0,
            slots_holding_flagged_pairs: Vec::new(),
            rng_state: fnv1a64(locus_id),
            max_read_pairs,
        }
    }

    /// Whether a fragment should be offered to the locus: true for a fragment not seen before. Once the cap is reached,
    /// a fragment seen before is still refused, but new fragments are recorded only when they are unflagged pairs
    /// offered while flagged slots remain (at most one per flagged slot), so the record stays bounded at loci with
    /// pathological depth. A far-away pair whose ends both land in the window, and whose first end arrives past the cap
    /// unrecorded, may therefore be offered twice. Without a cap every fragment is recorded. Port of `admitFragment`
    /// (`sample/HtsLowMemStreamingHelpers.hh:129-144`).
    pub fn admit_fragment(&mut self, fragment_id: &str, is_flagged_pair: bool) -> bool {
        if self.max_read_pairs == 0 || self.read_pairs.len() < self.max_read_pairs {
            return self
                .seen_fragment_ids
                .insert(fragment_id.to_owned(), ())
                .is_none();
        }
        if self.seen_fragment_ids.contains_key(fragment_id) {
            return false;
        }
        if !is_flagged_pair && !self.slots_holding_flagged_pairs.is_empty() {
            self.seen_fragment_ids.insert(fragment_id.to_owned(), ());
        }
        true
    }

    /// Adds an admitted read pair, keeping at most the cap. Below the cap it is appended, so a locus that never reaches
    /// the cap keeps every pair in stream order. Past it, an unflagged pair takes the slot of a random flagged pair while
    /// any remain; otherwise each group (flagged, unflagged) keeps a uniform sample of its pairs (Algorithm R): an
    /// unflagged pair replaces a random slot with probability cap / (unflagged pairs offered), a flagged one a random
    /// flagged slot with probability (flagged slots) / (flagged pairs offered). The random numbers come from the locus's
    /// own generator, and a flagged pair draws one even when no flagged slot is left. Port of `offerReadPair`
    /// (`sample/HtsLowMemStreamingHelpers.hh:157-194`).
    pub fn offer_read_pair(&mut self, read_pair: Arc<FullReadPair>, is_flagged_pair: bool) {
        // The pairs of this pair's group offered before it
        let offered_count_in_group = if is_flagged_pair {
            self.offered_flagged_count
        } else {
            self.offered_count - self.offered_flagged_count
        };
        self.offered_count += 1;
        if is_flagged_pair {
            self.offered_flagged_count += 1;
        }

        if self.max_read_pairs == 0 || self.read_pairs.len() < self.max_read_pairs {
            if is_flagged_pair {
                self.slots_holding_flagged_pairs.push(self.read_pairs.len());
            }
            self.read_pairs.push(read_pair);
        } else if !is_flagged_pair && !self.slots_holding_flagged_pairs.is_empty() {
            let k = self.next_random(self.slots_holding_flagged_pairs.len() as u64) as usize;
            self.read_pairs[self.slots_holding_flagged_pairs[k]] = read_pair;
            self.slots_holding_flagged_pairs.swap_remove(k);
        } else {
            let group_slot_count = if is_flagged_pair {
                self.slots_holding_flagged_pairs.len() as u64
            } else {
                self.max_read_pairs as u64
            };
            // Uniform in [0, offered_count_in_group]
            let j = self.next_random(offered_count_in_group + 1);
            if j < group_slot_count {
                let slot = if is_flagged_pair {
                    self.slots_holding_flagged_pairs[j as usize]
                } else {
                    j as usize
                };
                self.read_pairs[slot] = read_pair;
            }
        }
    }

    /// The cap in read pairs; 0 means none (`maxReadPairs`, `sample/HtsLowMemStreamingHelpers.hh:197`).
    pub fn max_read_pairs(&self) -> usize {
        self.max_read_pairs
    }

    /// Whether more pairs were offered than the cap, so the kept pairs are a sample (`reservoirSampled`,
    /// `sample/HtsLowMemStreamingHelpers.hh:202`).
    pub fn reservoir_sampled(&self) -> bool {
        self.max_read_pairs != 0 && self.offered_count > self.max_read_pairs as u64
    }

    /// The pairs offered so far, kept or not (`offeredCount`, `sample/HtsLowMemStreamingHelpers.hh:206`).
    pub fn offered_count(&self) -> u64 {
        self.offered_count
    }

    /// splitmix64, reduced modulo `bound`, which must be positive (`nextRandom`,
    /// `sample/HtsLowMemStreamingHelpers.hh:221-229`).
    fn next_random(&mut self, bound: u64) -> u64 {
        self.rng_state = self.rng_state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.rng_state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        z % bound
    }
}

#[cfg(test)]
mod tests {
    use graphtools::test_support::Rng;

    use super::*;
    use crate::core::read::{FullRead, MateNumber, Read, ReadId};

    // HtsLowMemStreamingHelpersTest.cpp, the LocusCache cases

    /// A pair holding read 1 only, flagged as a duplicate when `is_flagged_as_duplicate`
    fn make_read_pair(fragment_id: &str, is_flagged_as_duplicate: bool) -> Arc<FullReadPair> {
        let stats = LinearAlignmentStats {
            is_mapped: true,
            is_flagged_as_duplicate,
            ..LinearAlignmentStats::default()
        };
        let read = Read::new(
            ReadId::new(fragment_id.to_string(), MateNumber::FirstMate).unwrap(),
            "ACGT".to_string(),
            false,
        )
        .unwrap();
        Arc::new(FullReadPair {
            first_mate: Some(FullRead { r: read, s: stats }),
            second_mate: None,
        })
    }

    fn first_mate(read_pair: &FullReadPair) -> &FullRead {
        read_pair.first_mate.as_ref().unwrap()
    }

    /// Offers a pair the way the streaming loop does: admit, then offer if admitted
    fn offer(locus_cache: &mut LocusCache, read_pair: Arc<FullReadPair>) {
        let is_flagged_pair =
            is_flagged_as_duplicate_or_failing_quality_checks(&first_mate(&read_pair).s);
        if locus_cache.admit_fragment(first_mate(&read_pair).r.fragment_id(), is_flagged_pair) {
            locus_cache.offer_read_pair(read_pair, is_flagged_pair);
        }
    }

    fn count_flagged(locus_cache: &LocusCache) -> usize {
        locus_cache
            .read_pairs
            .iter()
            .filter(|pair| first_mate(pair).s.is_flagged_as_duplicate)
            .count()
    }

    fn sorted_fragment_ids(locus_cache: &LocusCache) -> Vec<String> {
        let mut ids: Vec<String> = locus_cache
            .read_pairs
            .iter()
            .map(|pair| first_mate(pair).r.fragment_id().to_string())
            .collect();
        ids.sort();
        ids
    }

    /// Depth 10 over a 50 bp window with 50 bp reads is 10 * (50 + 50) / 50 = 20 reads, a cap of 10 pairs
    fn locus_cache_with_cap_of_10() -> LocusCache {
        LocusCache::new(&GenomicRegion::new(0, 0, 50), "LOCUS", 10, 50)
    }

    #[test]
    fn unflagged_read_pairs_displace_flagged_read_pairs_past_the_cap() {
        let mut locus_cache = locus_cache_with_cap_of_10();
        assert_eq!(locus_cache.max_read_pairs(), 10);
        let mut unflagged_count = 0;
        for i in 0..100 {
            let is_flagged = i % 13 != 0;
            unflagged_count += usize::from(!is_flagged);
            offer(
                &mut locus_cache,
                make_read_pair(&format!("fragment{i}"), is_flagged),
            );
        }
        assert_eq!(unflagged_count, 8);
        assert_eq!(locus_cache.read_pairs.len(), 10);
        assert_eq!(count_flagged(&locus_cache), 2);
        assert!(locus_cache.reservoir_sampled());
        assert_eq!(locus_cache.offered_count(), 100);
    }

    #[test]
    fn flagged_read_pairs_are_dropped_when_there_are_enough_unflagged_read_pairs() {
        let mut locus_cache = locus_cache_with_cap_of_10();
        for i in 0..100 {
            offer(
                &mut locus_cache,
                make_read_pair(&format!("fragment{i}"), i % 3 != 0),
            );
        }
        assert_eq!(count_flagged(&locus_cache), 0);
        let mut ids = sorted_fragment_ids(&locus_cache);
        assert_eq!(ids.len(), 10);
        ids.dedup();
        assert_eq!(ids.len(), 10);
    }

    #[test]
    fn without_flagged_read_pairs_the_sample_is_plain_reservoir_sampling() {
        let mut locus_cache = locus_cache_with_cap_of_10();
        let mut rng = Rng(fnv1a64("LOCUS"));
        let mut expected: Vec<String> = Vec::new();
        for i in 0..200u64 {
            let fragment_id = format!("fragment{i}");
            offer(&mut locus_cache, make_read_pair(&fragment_id, false));
            if expected.len() < 10 {
                expected.push(fragment_id);
            } else {
                let j = rng.next_u64() % (i + 1);
                if j < 10 {
                    expected[j as usize] = fragment_id;
                }
            }
        }
        expected.sort();
        assert_eq!(sorted_fragment_ids(&locus_cache), expected);
    }

    #[test]
    fn a_fragment_that_displaced_a_flagged_read_pair_is_not_admitted_again() {
        let mut locus_cache = locus_cache_with_cap_of_10();
        for i in 0..10 {
            offer(
                &mut locus_cache,
                make_read_pair(&format!("flagged{i}"), true),
            );
        }
        offer(&mut locus_cache, make_read_pair("unflagged", false));
        assert_eq!(count_flagged(&locus_cache), 9);
        assert!(!locus_cache.admit_fragment("unflagged", false));
    }

    #[test]
    fn a_fragment_offered_below_the_cap_is_not_admitted_again_past_it() {
        let mut locus_cache = locus_cache_with_cap_of_10();
        for i in 0..20 {
            offer(
                &mut locus_cache,
                make_read_pair(&format!("fragment{i}"), false),
            );
        }
        assert!(!locus_cache.admit_fragment("fragment0", false));
        assert!(locus_cache.admit_fragment("fragment20", false));
        assert_eq!(locus_cache.offered_count(), 20);
    }

    // Rust-only tests

    #[test]
    fn the_seed_is_fnv1a_of_the_locus_id() {
        // Reference values of 64-bit FNV-1a
        assert_eq!(fnv1a64(""), 0xcbf2_9ce4_8422_2325);
        assert_eq!(fnv1a64("a"), 0xaf63_dc4c_8601_ec8c);
        assert_eq!(fnv1a64("foobar"), 0x8594_4171_f739_67e8);
    }

    /// The exact slots (in order) that a mixed stream of flagged and unflagged pairs leaves, replayed with an
    /// independent model of the C++ algorithm: the flagged pair past the cap with no flagged slot left still draws a
    /// random number, which shifts every later draw.
    #[test]
    fn the_random_stream_matches_the_cpp_algorithm_draw_for_draw() {
        for (max_depth, flag_period) in [(10, 3), (6, 2), (20, 5), (4, 1)] {
            let window = GenomicRegion::new(0, 1000, 1100);
            let mut locus_cache = LocusCache::new(&window, "CHR1_CAG", max_depth, 100);
            let cap = locus_cache.max_read_pairs();
            assert_eq!(cap, ((max_depth as usize * 2) / 2).max(1));

            // The model: slots of (id, flagged), the flagged slot list, the counters and the generator
            let mut slots: Vec<(String, bool)> = Vec::new();
            let mut flagged_slots: Vec<usize> = Vec::new();
            let (mut offered, mut offered_flagged) = (0u64, 0u64);
            let mut rng = Rng(fnv1a64("CHR1_CAG"));
            for i in 0..300u64 {
                let is_flagged = i % flag_period == 0;
                let id = format!("f{i:03}");
                offer(&mut locus_cache, make_read_pair(&id, is_flagged));

                let in_group = if is_flagged {
                    offered_flagged
                } else {
                    offered - offered_flagged
                };
                offered += 1;
                offered_flagged += u64::from(is_flagged);
                if slots.len() < cap {
                    if is_flagged {
                        flagged_slots.push(slots.len());
                    }
                    slots.push((id, is_flagged));
                } else if !is_flagged && !flagged_slots.is_empty() {
                    let k = (rng.next_u64() % flagged_slots.len() as u64) as usize;
                    slots[flagged_slots[k]] = (id, false);
                    let last = flagged_slots.pop().unwrap();
                    if k < flagged_slots.len() {
                        flagged_slots[k] = last;
                    }
                } else {
                    let group_slots = if is_flagged { flagged_slots.len() } else { cap } as u64;
                    let j = rng.next_u64() % (in_group + 1);
                    if j < group_slots {
                        let slot = if is_flagged {
                            flagged_slots[j as usize]
                        } else {
                            j as usize
                        };
                        slots[slot] = (id, is_flagged);
                    }
                }
            }
            let kept: Vec<(String, bool)> = locus_cache
                .read_pairs
                .iter()
                .map(|pair| {
                    let read = first_mate(pair);
                    (
                        read.r.fragment_id().to_string(),
                        read.s.is_flagged_as_duplicate,
                    )
                })
                .collect();
            assert_eq!(
                kept, slots,
                "max_depth {max_depth}, flag period {flag_period}"
            );
            assert!(locus_cache.reservoir_sampled());
        }
    }

    #[test]
    fn a_max_depth_of_zero_or_less_keeps_every_distinct_fragment() {
        for max_depth in [0, -5] {
            let mut locus_cache =
                LocusCache::new(&GenomicRegion::new(0, 0, 50), "L", max_depth, 50);
            assert_eq!(locus_cache.max_read_pairs(), 0);
            for i in 0..1000 {
                offer(
                    &mut locus_cache,
                    make_read_pair(&format!("fragment{}", i % 700), i % 2 == 0),
                );
            }
            assert_eq!(locus_cache.read_pairs.len(), 700);
            assert_eq!(locus_cache.offered_count(), 700);
            assert!(!locus_cache.reservoir_sampled());
        }
    }

    #[test]
    fn the_cap_scales_with_the_window_and_is_at_least_one_pair() {
        // 150 * (2100 + 150) / 150 = 2250 reads, 1125 pairs
        let wide = LocusCache::new(&GenomicRegion::new(0, 0, 2100), "L", 150, 150);
        assert_eq!(wide.max_read_pairs(), 1125);
        // 1 * (1 + 150) / 150 = 1 read, which halves to 0 and is raised to 1 pair
        let narrow = LocusCache::new(&GenomicRegion::new(0, 0, 1), "L", 1, 150);
        assert_eq!(narrow.max_read_pairs(), 1);
        // A read length below 1 counts as 1
        let no_reads = LocusCache::new(&GenomicRegion::new(0, 0, 9), "L", 2, 0);
        assert_eq!(no_reads.max_read_pairs(), 10);
    }
}
