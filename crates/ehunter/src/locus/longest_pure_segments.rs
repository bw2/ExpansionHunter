//! Longest pure segments (LPS) of each motif in each allele of a repeat, estimated from the allele's consensus sequence
//! and the repeat's motif composition (port of `locus/LongestPureSegments.{hh,cpp}`).
//!
//! A pure segment of a motif is a run of consecutive repeat units that all equal the motif exactly, so a single-base
//! difference (such as a CAA unit inside a CAG stretch) ends the segment. The two inputs complement each other:
//! - the consensus sequence shows where interruptions are, but its positions are only reliable within a read length of
//!   the flanks, where reads that reach into a flank fix where they sit. Further in, positions come from in-repeat
//!   reads, whose placement along the allele is arbitrary, so an interruption there would not line up across reads and
//!   would be outvoted;
//! - the motif composition counts carry no positions, but they cover the whole allele, including its middle.
//!
//! At full-genotyper calls, the reads' own pure runs (the motif composition's read-run evidence) refine the estimate.

use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::locus::motif_composition::{
    MotifComposition, MotifCompositionCounts, MotifReadRunEvidence,
};

/// A consensus base is trusted only if at least this many reads agree with it; an insertion in the reads ends a pure
/// segment only if at least this many reads carry it (`locus/LongestPureSegments.hh:30-32`).
pub const LONGEST_PURE_SEGMENT_MIN_READS_SUPPORTING_EACH_CONSENSUS_BASE: i32 = 2;

/// A motif that is no allele's main motif is written only if, in an allele whose counts or trusted consensus units
/// contain it, its LPS is at least this many repeat units (`locus/LongestPureSegments.hh:34-36`).
pub const LONGEST_PURE_SEGMENT_MIN_LPS_TO_OUTPUT_OTHER_MOTIFS: i32 = 3;

/// An insertion or deletion within a repeat whose length is not a whole number of repeat units, represented by its
/// equivalence interval [leftmost_pos, rightmost_pos] in consensus coordinates (0 <= leftmost_pos <= rightmost_pos <=
/// repeat length), obtained by sliding the indel as far left and right as the repeat sequence allows
/// (`locus/LongestPureSegments.hh:38-73`, where the interval can't reach an edge of the repeat). Only a deletion's
/// interval can reach an edge, and only one of the two edges:
/// - for an insertion, `deleted_length` is 0 and the valid insertion points are all x in [leftmost_pos, rightmost_pos];
/// - for a deletion, `deleted_length` > 0 and the valid deleted spans are [x, x + deleted_length) for x in
///   [leftmost_pos, rightmost_pos - deleted_length].
///
/// Across all equivalent placements, an indel forces a break in a consensus span [span_start, span_end) iff
/// span_start < leftmost_end() && rightmost_start() < span_end. Ordered by leftmost position, then rightmost position,
/// then deleted length.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct InterruptingIndel {
    pub leftmost_pos: i32,
    pub rightmost_pos: i32,
    pub deleted_length: i32,
}

impl InterruptingIndel {
    /// `locus/LongestPureSegments.hh:52`
    pub fn leftmost_end(&self) -> i32 {
        self.leftmost_pos + self.deleted_length
    }

    /// `locus/LongestPureSegments.hh:53`
    pub fn rightmost_start(&self) -> i32 {
        self.rightmost_pos - self.deleted_length
    }
}

/// The parts of an allele that its consensus sequence leaves out, as known to the genotyper that built the consensus
/// (`locus/LongestPureSegments.hh:75-101`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PartsOfAlleleMissingFromConsensus {
    /// Optimized-streaming quick genotyper: whole-motif insertions that the aligner placed just outside the locus are
    /// counted in a read's allele size but are not part of its repeat tract, so the consensus is short of this many
    /// units at its left or right edge
    pub units_missing_at_the_left_edge: i32,
    pub units_missing_at_the_right_edge: i32,
    /// Of those, the units next to the consensus that the reads show continuing the repeat's period exactly, so that a
    /// pure run at that edge of the consensus continues into them. Only these extend the LPS; all the missing units can
    /// extend the highest LPS.
    pub units_missing_at_the_left_edge_that_continue_the_period: i32,
    pub units_missing_at_the_right_edge_that_continue_the_period: i32,
    /// Full genotyper: insertions and deletions whose length is not a whole number of repeat units and that most anchor
    /// reads covering them support
    pub interrupting_indels: Vec<InterruptingIndel>,
}

/// One motif's longest pure segment in one allele, in repeat units (`AlleleLongestPureSegment`,
/// `locus/LongestPureSegments.hh:103-112`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct AlleleLongestPureSegment {
    /// Unknown when the allele has units but no trusted base, unless its counts hold a single motif or, at a
    /// full-genotyper call, the reads' pure runs give an estimate
    pub lps: Option<i32>,
    /// The range of lengths the consensus and the counts allow (not a statistical confidence interval)
    pub lowest_lps: i32,
    pub highest_lps: i32,
}

/// One motif's longest pure segments (`MotifLongestPureSegments`, `locus/LongestPureSegments.hh:114-118`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MotifLongestPureSegments {
    pub motif: String,
    /// One per allele, in the order of the genotype
    pub alleles: Vec<AlleleLongestPureSegment>,
}

/// Stands in for an untrusted base in a copy of the consensus (`kUntrustedBase`, `locus/LongestPureSegments.cpp:13-14`)
const UNTRUSTED_BASE: u8 = b'.';

/// A read needs this many bases of flank to fix where it sits on the allele, so a consensus base is trusted only within
/// the read length minus this many bases of one end of the allele or the other (`locus/LongestPureSegments.cpp:16-19`)
const MIN_FLANK_BASES_TO_POSITION_A_READ: i32 = 10;

/// The counts show that a consensus misses part of its allele when they hold a motif, seen at least this many times in
/// at least this many reads, that the consensus does not contain in any frame (`locus/LongestPureSegments.cpp:21-24`)
const MIN_OCCURRENCES_OF_A_MOTIF_MISSING_FROM_CONSENSUS: i32 = 10;
const MIN_READS_WITH_A_MOTIF_MISSING_FROM_CONSENSUS: i32 = 3;

/// A motif missing from the consensus may take its LPS past the upper end of the allele's confidence interval only
/// with read-end-truncated pure runs of at least this many units (`locus/LongestPureSegments.cpp:804`)
const MIN_TRUNCATED_RUNS_TO_BYPASS_CI_CAP: i32 = 5;

/// One whole repeat unit of the consensus in one frame (`ConsensusUnit`, `locus/LongestPureSegments.cpp:26-35`)
#[derive(Debug, Clone, Copy, Default)]
struct ConsensusUnit {
    /// Position of its first base in the consensus
    start: i32,
    is_fully_trusted: bool,
    is_wholly_untrusted: bool,
    /// An interrupting indel forces a break strictly inside this unit across all equivalent placements, so it is not an
    /// intact unit of any motif
    contains_an_interrupting_indel: bool,
}

/// Whether a consensus unit is a given motif, from the worst match to the best: not the motif, could be the motif (a
/// unit with untrusted bases whose trusted bases all agree with the motif), is the motif (`UnitMatch`,
/// `locus/LongestPureSegments.cpp:37-44`)
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum UnitMatch {
    Mismatch,
    Possible,
    Exact,
}

/// Where unseen units, which stand for the parts of an allele its consensus does not show and could each be the motif,
/// are added to the consensus's units: some at each edge, and some in the middle, just before the unit at
/// `middle_position` (the number of units when they go after the last one) (`LayoutOfUnseenUnits`,
/// `locus/LongestPureSegments.cpp:46-55`)
#[derive(Debug, Clone, Copy, Default)]
struct LayoutOfUnseenUnits {
    at_the_left_edge: i32,
    in_the_middle: i32,
    middle_position: usize,
    at_the_right_edge: i32,
}

/// The consensus's whole units in one frame, and the layouts of its unseen units: one for the LPS, and those for the
/// upper end of its range, which also allow for an allele longer than the called one (`ConsensusFrame`,
/// `locus/LongestPureSegments.cpp:57-69`)
struct ConsensusFrame {
    units: Vec<ConsensusUnit>,
    layout_for_the_lps: LayoutOfUnseenUnits,
    layouts_for_the_highest_lps: Vec<LayoutOfUnseenUnits>,
    /// The marked bases of each unit that the units missing at the left (right) edge and continuing the period add in
    /// this frame: they repeat the motif-length window at that edge of the consensus, so in this frame each is that
    /// window rotated to the frame's phase (empty for a consensus shorter than a unit)
    unit_continuing_the_left_edge: Vec<u8>,
    unit_continuing_the_right_edge: Vec<u8>,
}

/// One allele's segments (`AlleleResult`, `locus/LongestPureSegments.cpp:71-76`)
#[derive(Debug, Clone)]
struct AlleleResult {
    /// In the order of the locus motifs
    segment_by_locus_motif: Vec<AlleleLongestPureSegment>,
    /// In the allele's counts or in one of its trusted consensus units
    is_seen_by_locus_motif: Vec<bool>,
    /// None when the allele shows none of the locus motifs
    main_locus_motif_index: Option<usize>,
}

/// The inputs that describe one allele (`AlleleInputs`, `locus/LongestPureSegments.cpp:78-87`)
struct AlleleInputs<'a> {
    consensus: &'a str,
    read_support: &'a str,
    parts_missing_from_consensus: &'a PartsOfAlleleMissingFromConsensus,
    /// The allele's own counts, or the whole locus's
    counts: &'a MotifCompositionCounts,
    allele_size: i32,
    confidence_interval_upper_end: i32,
}

/// `locus/LongestPureSegments.cpp:89`
fn divide_rounding_up(numerator: i64, denominator: i64) -> i64 {
    (numerator + denominator - 1) / denominator
}

/// The consensus with `UNTRUSTED_BASE` in place of each untrusted base: an N, a base that fewer than
/// [`LONGEST_PURE_SEGMENT_MIN_READS_SUPPORTING_EACH_CONSENSUS_BASE`] reads agree with, or a base farther than
/// `trusted_bases_from_each_end` from both ends (`markUntrustedBases`, `locus/LongestPureSegments.cpp:91-109`). The
/// read support digit is read as a C++ (signed) `char`.
fn mark_untrusted_bases(
    consensus: &[u8],
    read_support: &[u8],
    trusted_bases_from_each_end: i32,
) -> Vec<u8> {
    let length = consensus.len() as i32;
    consensus
        .iter()
        .zip(read_support)
        .enumerate()
        .map(|(position, (&base, &support))| {
            let position = position as i32;
            let is_far_from_both_ends = trusted_bases_from_each_end <= position
                && position < length - trusted_bases_from_each_end;
            if base == b'N'
                || i32::from(support as i8) - i32::from(b'0')
                    < LONGEST_PURE_SEGMENT_MIN_READS_SUPPORTING_EACH_CONSENSUS_BASE
                || is_far_from_both_ends
            {
                UNTRUSTED_BASE
            } else {
                base
            }
        })
        .collect()
}

/// Cuts the marked consensus into whole units starting at `offset` (a partial unit at either end is dropped);
/// `trusted_indels` hold the interrupting indels whose equivalence intervals sit between trusted bases, or between one
/// and an edge of the consensus (`splitIntoUnits`, `locus/LongestPureSegments.cpp:111-143`).
fn split_into_units(
    marked_bases: &[u8],
    offset: i32,
    motif_size: i32,
    trusted_indels: &[InterruptingIndel],
) -> Vec<ConsensusUnit> {
    let length = marked_bases.len() as i32;
    let mut units = Vec::new();
    let mut start = offset;
    while start + motif_size <= length {
        let end = start + motif_size;
        let untrusted_bases = marked_bases[start as usize..end as usize]
            .iter()
            .filter(|&&base| base == UNTRUSTED_BASE)
            .count() as i32;
        units.push(ConsensusUnit {
            start,
            is_fully_trusted: untrusted_bases == 0,
            is_wholly_untrusted: untrusted_bases == motif_size,
            contains_an_interrupting_indel: trusted_indels
                .iter()
                .any(|indel| start < indel.leftmost_end() && indel.rightmost_start() < end),
        });
        start = end;
    }
    units
}

/// How well the unit of the marked consensus is the motif, which has the unit's length (`matchUnit`,
/// `locus/LongestPureSegments.cpp:145-164`)
fn match_unit(marked_bases: &[u8], unit: &ConsensusUnit, motif: &[u8]) -> UnitMatch {
    if unit.contains_an_interrupting_indel {
        return UnitMatch::Mismatch;
    }
    let start = unit.start as usize;
    let bases = &marked_bases[start..start + motif.len()];
    if unit.is_fully_trusted {
        return if bases == motif {
            UnitMatch::Exact
        } else {
            UnitMatch::Mismatch
        };
    }
    if bases
        .iter()
        .zip(motif)
        .all(|(&base, &motif_base)| base == UNTRUSTED_BASE || base == motif_base)
    {
        UnitMatch::Possible
    } else {
        UnitMatch::Mismatch
    }
}

/// Whether the marked bases of a unit not in the consensus (see [`ConsensusFrame`]) are the motif
/// (`matchUnitOutsideTheConsensus`, `locus/LongestPureSegments.cpp:166-176`)
fn match_unit_outside_the_consensus(marked_unit_bases: &[u8], motif: &[u8]) -> UnitMatch {
    if marked_unit_bases.len() != motif.len() {
        return UnitMatch::Mismatch;
    }
    let unit = ConsensusUnit {
        is_fully_trusted: !marked_unit_bases.contains(&UNTRUSTED_BASE),
        ..ConsensusUnit::default()
    };
    match_unit(marked_unit_bases, &unit, motif)
}

/// Where a layout's unseen units join a run
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum UnseenUnitsAt {
    LeftEdge,
    Middle,
    RightEdge,
}

/// The run that [`compute_longest_run`] extends unit by unit, with the longest run so far
#[derive(Debug, Default)]
struct Run {
    length: i32,
    longest: i32,
    left_unseen: i32,
    middle_unseen: i32,
    has_consensus_unit: bool,
    first_unit_index: usize,
}

impl Run {
    /// Ends the run (`resetRun`, `locus/LongestPureSegments.cpp:193-200`)
    fn reset(&mut self) {
        *self = Run {
            longest: self.longest,
            ..Run::default()
        };
    }

    /// `addUnseenUnits`, `locus/LongestPureSegments.cpp:202-217`
    fn add_unseen_units(&mut self, count: i32, place: UnseenUnitsAt) {
        if count > 0 {
            self.length += count;
            match place {
                UnseenUnitsAt::LeftEdge => self.left_unseen += count,
                UnseenUnitsAt::Middle => self.middle_unseen += count,
                UnseenUnitsAt::RightEdge => {}
            }
            self.longest = self.longest.max(self.length);
        }
    }
}

/// The length of the longest run of units that match the motif at least as well as `min_match` without spanning any
/// trusted interrupting indel, with the unseen units of the layout, at the edges and in the middle, counted as the
/// motif (`computeLongestRun`, `locus/LongestPureSegments.cpp:178-282`)
fn compute_longest_run(
    matches: &[UnitMatch],
    units: &[ConsensusUnit],
    trusted_indels: &[InterruptingIndel],
    motif_size: i32,
    min_match: UnitMatch,
    layout: &LayoutOfUnseenUnits,
) -> i32 {
    let mut run = Run::default();
    run.add_unseen_units(layout.at_the_left_edge, UnseenUnitsAt::LeftEdge);
    for (index, &unit_match) in matches.iter().enumerate() {
        if index == layout.middle_position {
            run.add_unseen_units(layout.in_the_middle, UnseenUnitsAt::Middle);
        }
        if unit_match < min_match {
            run.reset();
            continue;
        }
        if !trusted_indels.is_empty() {
            let unit_end = units[index].start + motif_size;
            let min_allowed_start = trusted_indels
                .iter()
                .filter(|indel| indel.rightmost_start() < unit_end)
                .map(InterruptingIndel::leftmost_end)
                .fold(0, i32::max);
            if min_allowed_start > 0 {
                if run.left_unseen > 0 {
                    run.length -= run.left_unseen;
                    run.left_unseen = 0;
                }
                if run.has_consensus_unit && units[run.first_unit_index].start < min_allowed_start {
                    while run.first_unit_index < index
                        && units[run.first_unit_index].start < min_allowed_start
                    {
                        run.first_unit_index += 1;
                    }
                    let keep_middle = run.middle_unseen > 0
                        && run.first_unit_index <= layout.middle_position
                        && layout.middle_position <= index;
                    if !keep_middle {
                        run.middle_unseen = 0;
                    }
                    run.has_consensus_unit = run.first_unit_index < index;
                    run.length = (index - run.first_unit_index) as i32 + run.middle_unseen;
                }
            }
        }
        if !run.has_consensus_unit {
            run.has_consensus_unit = true;
            run.first_unit_index = index;
        }
        run.length += 1;
        run.longest = run.longest.max(run.length);
    }
    if layout.middle_position == matches.len() {
        run.add_unseen_units(layout.in_the_middle, UnseenUnitsAt::Middle);
    }
    run.add_unseen_units(layout.at_the_right_edge, UnseenUnitsAt::RightEdge);
    run.longest
}

/// The positions (indexes between units) where unseen units added to the middle can sit and give different runs: the
/// center, and, within the run of units with untrusted bases around it, that run's two ends and each side of a unit
/// with some trusted bases (anywhere inside a stretch of wholly untrusted units gives the same runs)
/// (`findPositionsForUnseenUnitsInTheMiddle`, `locus/LongestPureSegments.cpp:284-312`)
fn find_positions_for_unseen_units_in_the_middle(units: &[ConsensusUnit]) -> Vec<usize> {
    let middle = units.len() / 2;
    let mut start = middle;
    let mut end = middle;
    while start > 0 && !units[start - 1].is_fully_trusted {
        start -= 1;
    }
    while end < units.len() && !units[end].is_fully_trusted {
        end += 1;
    }
    let mut positions = vec![middle, start, end];
    for (index, unit) in units.iter().enumerate().take(end).skip(start) {
        if !unit.is_wholly_untrusted {
            positions.push(index);
            positions.push(index + 1);
        }
    }
    positions.sort_unstable();
    positions.dedup();
    positions
}

/// Whether the trusted units of the consensus already show all the units of other motifs that the counts predict for
/// the whole allele, to within half a unit, so that nothing but `motif` is left for the allele's unseen middle. The
/// counts must consist mostly of the motif.
fn trusted_units_hold_all_the_other_motifs(
    frames: &[ConsensusFrame],
    marked_bases: &[u8],
    motif: &[u8],
    counts_of_the_motif: i32,
    inputs: &AlleleInputs,
) -> bool {
    let all_counts: i32 = inputs
        .counts
        .motifs
        .values()
        .map(|&(occurrences, _)| occurrences)
        .sum();
    if counts_of_the_motif * 2 < all_counts || counts_of_the_motif == 0 {
        return false;
    }
    // The units of other motifs in the motif's own frame: the one with the most trusted units equal to it
    let units_of_other_motifs = frames
        .iter()
        .map(|frame| {
            let count = |kind: UnitMatch| {
                frame
                    .units
                    .iter()
                    .filter(|unit| match_unit(marked_bases, unit, motif) == kind)
                    .count()
            };
            (count(UnitMatch::Exact), count(UnitMatch::Mismatch))
        })
        .max()
        .map_or(0, |(_, mismatches)| mismatches);
    f64::from(inputs.allele_size) * f64::from(all_counts - counts_of_the_motif)
        / f64::from(all_counts)
        <= units_of_other_motifs as f64 + 0.5
}

/// Scores every locus motif in one allele's consensus (`computeAlleleResult`, `locus/LongestPureSegments.cpp:314-536`).
///
/// Each motif is scored in every frame (unit start offset), so that a motif whose units sit in a different frame from
/// the allele's other motifs is still found: its LPS, and each end of its range, is the largest over the frames. A
/// trusted unit counts as the motif only if it equals it. Untrusted units, and the unseen units that stand for the parts
/// of the allele the consensus leaves out, either end runs (for the lowest LPS) or, where their trusted bases agree with
/// the motif, count as the motif (for the highest). When part of the allele is unseen (units are missing, or a base in
/// the motif-length window at the center of the consensus is untrusted, decided once for all frames), the highest LPS
/// also allows for the allele being as long as the upper end of its confidence interval, by adding that many more
/// unseen units to the unseen part. Unseen units in the middle are then tried at each position in the untrusted run
/// around the center, since a partly trusted unit there can rule out the motif on one side of the midpoint but not the
/// other.
///
/// When the motif is the only one in the allele's counts, the untrusted and unseen units are taken to be the motif, so
/// the LPS is the longest run with them counted as the motif at the called allele size. At a full-genotyper call with
/// an unseen middle, the same is done when the trusted units already show all the units of other motifs that the counts
/// predict ([`trusted_units_hold_all_the_other_motifs`]; not in C++). Otherwise the LPS counts as the motif only its
/// trusted units and the units missing at an edge that continue the period of a trusted edge unit equal to the motif,
/// while the lowest LPS leaves out every missing unit, so the LPS can exceed the lowest LPS. When the counts hold a
/// single other motif, the untrusted and unseen units are taken to be that motif, so the highest LPS is the LPS.
///
/// For a fast-path call, whose consensus can be longer than the allele, each LPS and lowest LPS is capped at the
/// allele's size and each highest LPS at the upper end of its confidence interval.
fn compute_allele_result(
    inputs: &AlleleInputs,
    motifs: &[String],
    locus_motif_ids: &[i32],
    motif_size: i32,
    read_length: i32,
    is_fast_path_call: bool,
) -> AlleleResult {
    let parts_missing = inputs.parts_missing_from_consensus;
    let length = inputs.consensus.len() as i32;
    let marked_bases = mark_untrusted_bases(
        inputs.consensus.as_bytes(),
        inputs.read_support.as_bytes(),
        read_length - MIN_FLANK_BASES_TO_POSITION_A_READ,
    );

    // An interrupting indel ends runs only when its equivalence interval sits between trusted bases, as base
    // interruptions in the consensus do. The interval may reach an edge of the consensus: an allele that ends in a
    // partial unit is called at the next whole unit, so its reads delete the rest of that unit (the sum is taken in 64
    // bits, where C++ would overflow for an absurd deleted length)
    let trusted_indels: Vec<InterruptingIndel> = parts_missing
        .interrupting_indels
        .iter()
        .copied()
        .filter(|indel| {
            0 <= indel.leftmost_pos
                && indel.leftmost_pos <= indel.rightmost_pos
                && indel.rightmost_pos <= length
                && indel.deleted_length >= 0
                && i64::from(indel.leftmost_pos) + i64::from(indel.deleted_length)
                    <= i64::from(indel.rightmost_pos)
                && (indel.leftmost_pos == 0
                    || marked_bases[(indel.leftmost_pos - 1) as usize] != UNTRUSTED_BASE)
                && (indel.rightmost_pos == length
                    || marked_bases[indel.rightmost_pos as usize] != UNTRUSTED_BASE)
        })
        .collect();

    // An empty consensus with no unseen units is a 0-unit allele, whose LPS of 0 is known
    let has_unseen_units = parts_missing.units_missing_at_the_left_edge > 0
        || parts_missing.units_missing_at_the_right_edge > 0;
    let has_no_trusted_base =
        marked_bases.iter().all(|&base| base == UNTRUSTED_BASE) && (length > 0 || has_unseen_units);

    // Whether the allele's middle is unseen is a property of its bases, so it is decided once, from the motif-length
    // window at the center of the consensus, and not from each frame's own center unit
    let center_start = 0.max((length - motif_size) / 2);
    let has_an_unseen_middle = marked_bases[center_start as usize..]
        .iter()
        .take(motif_size as usize)
        .any(|&base| base == UNTRUSTED_BASE);
    // The units by which the allele may be longer than called go to its unseen middle, or else to the edge with missing
    // units (either edge, when both have them). An allele that the consensus shows whole gets none.
    let units_the_allele_may_be_longer =
        0.max(inputs.confidence_interval_upper_end - inputs.allele_size);
    let unseen_units_in_the_middle_for_the_highest_lps = if has_an_unseen_middle {
        units_the_allele_may_be_longer
    } else {
        0
    };
    let mut extra_unseen_units_at_the_left_and_right_edges = Vec::new();
    if !has_an_unseen_middle {
        if parts_missing.units_missing_at_the_left_edge > 0 {
            extra_unseen_units_at_the_left_and_right_edges
                .push((units_the_allele_may_be_longer, 0));
        }
        if parts_missing.units_missing_at_the_right_edge > 0 {
            extra_unseen_units_at_the_left_and_right_edges
                .push((0, units_the_allele_may_be_longer));
        }
    }
    if extra_unseen_units_at_the_left_and_right_edges.is_empty() {
        extra_unseen_units_at_the_left_and_right_edges.push((0, 0));
    }

    let frames: Vec<ConsensusFrame> = (0..motif_size)
        .map(|offset| {
            let units = split_into_units(&marked_bases, offset, motif_size, &trusted_indels);
            let middle = units.len() / 2;
            // Units missing at an edge extend the LPS only as far as the reads show them continuing the repeat's
            // period
            let layout_for_the_lps = LayoutOfUnseenUnits {
                at_the_left_edge: parts_missing
                    .units_missing_at_the_left_edge_that_continue_the_period,
                in_the_middle: 0,
                middle_position: middle,
                at_the_right_edge: parts_missing
                    .units_missing_at_the_right_edge_that_continue_the_period,
            };
            let mut unit_continuing_the_left_edge = Vec::new();
            let mut unit_continuing_the_right_edge = Vec::new();
            if length >= motif_size {
                // Left of the consensus, the frame's units start offset bases into the window; right of it, they start
                // where the frame's last whole unit ends, (length - offset) % motif_size bases before the consensus end
                unit_continuing_the_left_edge = marked_bases[..motif_size as usize].to_vec();
                unit_continuing_the_left_edge.rotate_left(offset as usize);
                unit_continuing_the_right_edge =
                    marked_bases[(length - motif_size) as usize..].to_vec();
                unit_continuing_the_right_edge.rotate_left(
                    ((motif_size - (length - offset) % motif_size) % motif_size) as usize,
                );
            }
            let middle_positions = if unseen_units_in_the_middle_for_the_highest_lps > 0 {
                find_positions_for_unseen_units_in_the_middle(&units)
            } else {
                vec![middle]
            };
            let layouts_for_the_highest_lps = middle_positions
                .iter()
                .flat_map(|&middle_position| {
                    extra_unseen_units_at_the_left_and_right_edges.iter().map(
                        move |&(extra_at_the_left_edge, extra_at_the_right_edge)| {
                            LayoutOfUnseenUnits {
                                at_the_left_edge: parts_missing.units_missing_at_the_left_edge
                                    + extra_at_the_left_edge,
                                in_the_middle: unseen_units_in_the_middle_for_the_highest_lps,
                                middle_position,
                                at_the_right_edge: parts_missing.units_missing_at_the_right_edge
                                    + extra_at_the_right_edge,
                            }
                        },
                    )
                })
                .collect();
            ConsensusFrame {
                units,
                layout_for_the_lps,
                layouts_for_the_highest_lps,
                unit_continuing_the_left_edge,
                unit_continuing_the_right_edge,
            }
        })
        .collect();

    let motifs_in_counts = &inputs.counts.motifs;
    let counts_hold_one_motif = motifs_in_counts.len() == 1;

    let mut result = AlleleResult {
        segment_by_locus_motif: Vec::with_capacity(locus_motif_ids.len()),
        is_seen_by_locus_motif: Vec::with_capacity(locus_motif_ids.len()),
        main_locus_motif_index: None,
    };
    // The main motif is the most common one in the counts, or, without counts, the one with the most trusted units in
    // a frame. A strictly higher score is needed to replace the current one, so ties go to the motif with the lowest
    // ID.
    let mut main_motif_score = 0;
    let mut matches = Vec::new();
    for &motif_id in locus_motif_ids {
        let motif = motifs[motif_id as usize - 1].as_bytes();
        // Motif composition counts only motifs of the repeat unit's length, so no unit is a motif of another length
        let has_the_length_of_a_unit = motif.len() == motif_size as usize;
        let motif_counts = motifs_in_counts.get(&motif_id);
        let unseen_units_are_this_motif = (counts_hold_one_motif && motif_counts.is_some())
            || (has_an_unseen_middle
                && !is_fast_path_call
                && has_the_length_of_a_unit
                && trusted_units_hold_all_the_other_motifs(
                    &frames,
                    &marked_bases,
                    motif,
                    motif_counts.map_or(0, |&(occurrences, _)| occurrences),
                    inputs,
                ));
        // The LPS, lowest LPS and highest LPS, each the largest over the frames
        let mut lps = 0;
        let mut lowest_lps = 0;
        let mut highest_lps = 0;
        let mut most_units_of_the_motif_in_a_frame = 0;
        for frame in &frames {
            matches.clear();
            matches.extend(frame.units.iter().map(|unit| {
                if has_the_length_of_a_unit {
                    match_unit(&marked_bases, unit, motif)
                } else {
                    UnitMatch::Mismatch
                }
            }));
            let units_of_the_motif = matches
                .iter()
                .filter(|&&unit_match| unit_match == UnitMatch::Exact)
                .count() as i32;
            most_units_of_the_motif_in_a_frame =
                most_units_of_the_motif_in_a_frame.max(units_of_the_motif);
            // The units continuing the period at an edge are read bases repeating the consensus's edge unit, so they
            // extend the LPS only where, in this frame, that unit matches the motif at least as well as min_match
            let layout_with_the_edge_units_that_match = |min_match: UnitMatch| {
                let mut layout = frame.layout_for_the_lps;
                if match_unit_outside_the_consensus(&frame.unit_continuing_the_left_edge, motif)
                    < min_match
                {
                    layout.at_the_left_edge = 0;
                }
                if match_unit_outside_the_consensus(&frame.unit_continuing_the_right_edge, motif)
                    < min_match
                {
                    layout.at_the_right_edge = 0;
                }
                layout
            };
            let longest_run = |min_match: UnitMatch, layout: &LayoutOfUnseenUnits| {
                compute_longest_run(
                    &matches,
                    &frame.units,
                    &trusted_indels,
                    motif_size,
                    min_match,
                    layout,
                )
            };
            let frame_lowest_lps = longest_run(UnitMatch::Exact, &LayoutOfUnseenUnits::default());
            let frame_highest_lps = frame
                .layouts_for_the_highest_lps
                .iter()
                .map(|layout| longest_run(UnitMatch::Possible, layout))
                .fold(0, i32::max);
            lowest_lps = lowest_lps.max(frame_lowest_lps);
            if unseen_units_are_this_motif {
                lps = lps.max(longest_run(
                    UnitMatch::Possible,
                    &layout_with_the_edge_units_that_match(UnitMatch::Possible),
                ));
                highest_lps = highest_lps.max(frame_highest_lps);
            } else {
                // Untrusted and unseen units are not taken to be the motif, but units continuing the period at an
                // edge are, when the edge unit they repeat is trusted and is the motif
                let frame_lps = longest_run(
                    UnitMatch::Exact,
                    &layout_with_the_edge_units_that_match(UnitMatch::Exact),
                );
                lps = lps.max(frame_lps);
                // With a single other motif in the counts, the untrusted units are taken to be that motif
                highest_lps = highest_lps.max(if counts_hold_one_motif {
                    frame_lps
                } else {
                    frame_highest_lps
                });
            }
        }
        if is_fast_path_call {
            lps = lps.min(inputs.allele_size);
            lowest_lps = lowest_lps.min(inputs.allele_size);
            highest_lps = highest_lps.min(inputs.confidence_interval_upper_end);
        }

        // With no trusted base, the LPS would be the lowest LPS, 0, which would read as "no pure segment"; it is only
        // known when the counts hold a single motif, which fills in every unit (as this motif or another)
        let segment = AlleleLongestPureSegment {
            lps: (!has_no_trusted_base || counts_hold_one_motif).then_some(lps),
            lowest_lps,
            highest_lps,
        };
        let score = if motifs_in_counts.is_empty() {
            most_units_of_the_motif_in_a_frame
        } else {
            motif_counts.map_or(0, |&(occurrences, _)| occurrences)
        };
        if score > main_motif_score {
            main_motif_score = score;
            result.main_locus_motif_index = Some(result.segment_by_locus_motif.len());
        }
        result.segment_by_locus_motif.push(segment);
        result
            .is_seen_by_locus_motif
            .push(motif_counts.is_some() || most_units_of_the_motif_in_a_frame > 0);
    }
    result
}

/// True if `motif_id` appears at least `MIN_OCCURRENCES_OF_A_MOTIF_MISSING_FROM_CONSENSUS` times in at least
/// `MIN_READS_WITH_A_MOTIF_MISSING_FROM_CONSENSUS` reads in `counts`, yet none of the consensuses the counts cover
/// contains `motif` (in any frame) (`isCountedMotifMissingFromConsensus`, `locus/LongestPureSegments.cpp:538-559`).
fn is_counted_motif_missing_from_consensus(
    counts: &MotifCompositionCounts,
    motif_id: i32,
    motif: &str,
    consensuses_the_counts_cover: &[&str],
) -> bool {
    let Some(&(occurrences, reads)) = counts.motifs.get(&motif_id) else {
        return false;
    };
    if occurrences < MIN_OCCURRENCES_OF_A_MOTIF_MISSING_FROM_CONSENSUS
        || reads < MIN_READS_WITH_A_MOTIF_MISSING_FROM_CONSENSUS
    {
        return false;
    }
    !consensuses_the_counts_cover
        .iter()
        .any(|consensus| consensus.contains(motif))
}

/// True if the counts hold any motif seen at least `MIN_OCCURRENCES_OF_A_MOTIF_MISSING_FROM_CONSENSUS` times in at least
/// `MIN_READS_WITH_A_MOTIF_MISSING_FROM_CONSENSUS` reads that none of the consensuses the counts cover contains (in any
/// frame): a consensus then misses part of its allele. Counts pooled over both alleles of a call are checked against
/// both consensuses, since a motif of one allele is not expected in the other's (`hasCountedMotifMissingFromConsensus`,
/// `locus/LongestPureSegments.cpp:561-578`).
fn has_counted_motif_missing_from_consensus(
    counts: &MotifCompositionCounts,
    motifs: &[String],
    consensuses_the_counts_cover: &[&str],
) -> bool {
    counts.motifs.keys().any(|&motif_id| {
        is_counted_motif_missing_from_consensus(
            counts,
            motif_id,
            &motifs[motif_id as usize - 1],
            consensuses_the_counts_cover,
        )
    })
}

/// A motif's occurrences in one group of counts, and the counts of the motif pairs that start with it
/// (`MotifOccurrences`, `locus/LongestPureSegments.cpp:580-588`)
#[derive(Debug, Clone, Copy, Default)]
struct MotifOccurrences {
    occurrences_of_the_motif: i64,
    occurrences_of_all_motifs: i64,
    pairs_of_same_motif: i64,
    pairs_into_other_motifs: i64,
    pairs_into_gap: i64,
}

/// `countMotifOccurrences`, `locus/LongestPureSegments.cpp:590-621`
fn count_motif_occurrences(counts: &MotifCompositionCounts, motif_id: i32) -> MotifOccurrences {
    let mut occurrences = MotifOccurrences::default();
    for (&id, &(motif_occurrences, _)) in &counts.motifs {
        occurrences.occurrences_of_all_motifs += i64::from(motif_occurrences);
        if id == motif_id {
            occurrences.occurrences_of_the_motif = i64::from(motif_occurrences);
        }
    }
    // The pairs are ordered by their first motif's ID, and motif IDs start at 1
    for (&(_, next_motif_id), &(pair_occurrences, _)) in counts
        .motif_pairs
        .range((motif_id, 0)..)
        .take_while(|(&(first_motif_id, _), _)| first_motif_id == motif_id)
    {
        if next_motif_id == motif_id {
            occurrences.pairs_of_same_motif += i64::from(pair_occurrences);
        } else {
            occurrences.pairs_into_other_motifs += i64::from(pair_occurrences);
        }
    }
    if let Some(&pairs_into_gap) = counts.pairs_into_gap.get(&motif_id) {
        occurrences.pairs_into_gap = i64::from(pairs_into_gap);
    }
    occurrences
}

/// Adjusts the range for an allele whose consensus misses part of it: the consensus then tends to show the motif purer
/// than it is, and the allele can be longer than called. The lowest LPS drops to at most 1, and the highest LPS is
/// replaced (so it can also go down) by the motif's share f of the counted units times the upper end U of the allele's
/// confidence interval, plus 2 (no run is longer than the motif's units), but no less than the LPS (when it is known)
/// and no more than U (`adjustRangeForAnIncompleteConsensus`, `locus/LongestPureSegments.cpp:623-646`).
fn adjust_range_for_an_incomplete_consensus(
    segment: &mut AlleleLongestPureSegment,
    occurrences: &MotifOccurrences,
    confidence_interval_upper_end: i32,
) {
    let mut highest_lps = (divide_rounding_up(
        occurrences.occurrences_of_the_motif * i64::from(confidence_interval_upper_end),
        occurrences.occurrences_of_all_motifs,
    ) + 2)
        .min(i64::from(confidence_interval_upper_end)) as i32;
    if let Some(lps) = segment.lps {
        highest_lps = highest_lps.max(lps);
    }
    segment.lowest_lps = segment.lowest_lps.min(1);
    segment.highest_lps = highest_lps;
}

/// Widens a full-genotyper range by what the counts allow, since a full-genotyper consensus can miss interruptions and
/// be built for a wrongly sized allele even when the counts show no motif it lacks. With T = f x the called size (f
/// being the motif's share of the counted units) and r = max(1, T x (1 - c)) runs of the motif, where c is the fraction
/// of the counted pairs starting with the motif that continue into another unit of it (1 when there are none), the
/// lowest LPS drops to at most T / r (the average run length, rounded down) and the highest LPS rises to at least f x U
/// (rounded up), U being the upper end of the allele's confidence interval (`widenRangeByWhatTheCountsAllow`,
/// `locus/LongestPureSegments.cpp:648-677`).
fn widen_range_by_what_the_counts_allow(
    segment: &mut AlleleLongestPureSegment,
    occurrences: &MotifOccurrences,
    allele_size: i32,
    confidence_interval_upper_end: i32,
) {
    let occurrences_of_the_motif = occurrences.occurrences_of_the_motif;
    let occurrences_of_all_motifs = occurrences.occurrences_of_all_motifs;
    let pairs_of_different_motifs =
        occurrences.pairs_into_other_motifs + occurrences.pairs_into_gap;
    let pairs = occurrences.pairs_of_same_motif + pairs_of_different_motifs;
    let allele_size = i64::from(allele_size);
    // T / r is computed exactly: it is T when r is 1 (T x (1 - c) <= 1), and otherwise 1 / (1 - c)
    let mut average_run_length = 0;
    if occurrences_of_the_motif > 0 && allele_size > 0 {
        let is_a_single_run = pairs == 0
            || occurrences_of_the_motif * allele_size * pairs_of_different_motifs
                <= occurrences_of_all_motifs * pairs;
        average_run_length = if is_a_single_run {
            occurrences_of_the_motif * allele_size / occurrences_of_all_motifs
        } else {
            pairs / pairs_of_different_motifs
        };
    }
    let highest_lps_the_counts_allow = if occurrences_of_all_motifs > 0 {
        divide_rounding_up(
            occurrences_of_the_motif * i64::from(confidence_interval_upper_end),
            occurrences_of_all_motifs,
        )
    } else {
        0
    };
    segment.lowest_lps = i64::from(segment.lowest_lps).min(average_run_length) as i32;
    segment.highest_lps = i64::from(segment.highest_lps).max(highest_lps_the_counts_allow) as i32;
}

/// The k-th largest run, 0 when fewer runs than k are non-zero, or None when there are fewer than k reads
/// (`kthLargestRun`, `locus/LongestPureSegments.cpp:679-686`)
fn kth_largest_run(sorted_desc_runs: &[i32], total_reads: i32, k: i32) -> Option<i32> {
    if total_reads < k || k <= 0 {
        return None;
    }
    Some(sorted_desc_runs.get(k as usize - 1).copied().unwrap_or(0))
}

/// Stutter-resistant read-support rank for mixed (spanning + partial) pools: at least 2 reads and at least 5% of reads
/// (`stutterResistantRank`, `locus/LongestPureSegments.cpp:688-689`)
fn stutter_resistant_rank(total_reads: i32) -> i32 {
    2.max((total_reads + 19) / 20)
}

/// Upper-tertile rank (about the 67th percentile, at least 2) for clean flank-to-flank spanning read pools
/// (`spanningReadRank`, `locus/LongestPureSegments.cpp:691-692`)
fn spanning_read_rank(total_spanning_reads: i32) -> i32 {
    2.max((total_spanning_reads + 2) / 3)
}

/// What [`refine_full_genotyper_segment_from_raw_reads`] knows about the call besides the reads' pure runs
struct RawReadRefinementInputs {
    has_allele_blocks: bool,
    has_unincorporated_boundary_insertions: bool,
    counts_hold_only_this_motif: bool,
    pairs_into_gap: i64,
    motif_size: i32,
    read_length: i32,
    allele_size: i32,
    confidence_interval_upper_end: i32,
    has_incomplete_consensus: bool,
    this_motif_missing_from_consensus: bool,
    is_homozygous: bool,
    is_short_allele: bool,
}

/// Refines a full-genotyper allele's LPS and LPS range using direct pure-run observations from the motif composition's
/// raw read tracts (spanning, flanking and inside), separating complete flank-to-flank spanning tracts from
/// partial tracts and guarding against read-length truncation (`refineFullGenotyperSegmentFromRawReads`,
/// `locus/LongestPureSegments.cpp:694-866`). `locus_evidence` is the motif's evidence over the locus's reads, and
/// `allele_evidence` over the allele's own reads when the composition has allele blocks.
fn refine_full_genotyper_segment_from_raw_reads(
    segment: &mut AlleleLongestPureSegment,
    locus_evidence: Option<&MotifReadRunEvidence>,
    allele_evidence: Option<&MotifReadRunEvidence>,
    call: &RawReadRefinementInputs,
) {
    let Some(locus_evidence) = locus_evidence else {
        return;
    };
    if locus_evidence.total_reads_in_group == 0 || call.has_unincorporated_boundary_insertions {
        return;
    }
    // If the consensus is already consistent, single-motif, gap-free, and zero-width (every base trusted with no
    // uncertainty or break in the counts), raw tracts have nothing to refine and could only trim edge units
    if !call.has_incomplete_consensus
        && call.counts_hold_only_this_motif
        && call.pairs_into_gap == 0
        && segment.lps == Some(segment.lowest_lps)
        && segment.lowest_lps == segment.highest_lps
    {
        return;
    }
    let num_locus_reads = locus_evidence.total_reads_in_group;
    let locus_k = kth_largest_run(
        &locus_evidence.max_run_per_read,
        num_locus_reads,
        stutter_resistant_rank(num_locus_reads),
    );
    let locus_max = locus_evidence
        .max_run_per_read
        .first()
        .copied()
        .unwrap_or(0);

    // The allele-specific estimate comes from the locus's reads at a homozygous call or when the locus's spanning
    // reads show a single allele, and from the allele's own reads otherwise. The first of these rules that applies to
    // the group of reads gives it (C++ starts with rule 2):
    //   1. spanning reads that show a single allele: the longest run in their majority sequence, which is free of most
    //      sequencing errors, and of in-repeat reads from expansions elsewhere;
    //   2. at least 3 complete spanning reads that are at least half of the group: the spanning reads' rank (about the
    //      67th percentile);
    //   3. at least 4 reads: the stutter-resistant rank over all tracts (never below a clean spanning read), since a
    //      minority of spanning reads on an expanded allele is contraction-biased;
    //   4. 2 spanning reads (in a group of 2 or 3 reads): the spanning reads' rank.
    // Any other group gives no estimate.
    let pool = if call.is_homozygous || locus_evidence.run_in_spanning_consensus.is_some() {
        Some(locus_evidence)
    } else {
        allele_evidence
    };
    let reads_of_this_allele = pool.filter(|pool| pool.total_reads_in_group > 0);
    // When the reads are split by allele, a long allele with an unknown consensus and no reads of its own must not
    // have its highest LPS capped by the short allele's reads in the locus's evidence. Unphased calls (no allele
    // blocks) pool both alleles into the locus's evidence, and any allele with a known consensus LPS is still capped by
    // the locus's observed pure runs when those reads are not read-end-truncated.
    let locus_evidence_may_exclude_unknown_long_allele = call.has_allele_blocks
        && !call.is_homozygous
        && reads_of_this_allele.is_none()
        && !call.is_short_allele
        && segment.lps.is_none();
    let censor_evidence = reads_of_this_allele.unwrap_or(locus_evidence);
    let num_reads_used = censor_evidence.total_reads_in_group;
    let num_spanning_reads_used = censor_evidence.total_spanning_reads_in_group;
    let allele_truncated_k2 = censor_evidence
        .max_truncated_run_per_read
        .get(1)
        .copied()
        .unwrap_or(0);
    let best_single_span = censor_evidence
        .spanning_max_run_per_read
        .first()
        .copied()
        .unwrap_or(0);
    // The stutter-resistant run of the reads the estimate comes from: the allele's own reads when it has enough of them
    // for the rank, so that the other allele's reads cannot pull this allele's lower end down
    let mut group_k = locus_k;
    // The longest run of an allele that has reads of its own, but too few for the stutter-resistant rank
    let mut lone_read_run = None;
    let mut allele_estimate = None;
    if let Some(pool) = reads_of_this_allele {
        let num_reads = pool.total_reads_in_group;
        let num_spanning_reads = pool.total_spanning_reads_in_group;
        let spanning_k = kth_largest_run(
            &pool.spanning_max_run_per_read,
            num_spanning_reads,
            spanning_read_rank(num_spanning_reads),
        );
        let all_k = kth_largest_run(
            &pool.max_run_per_read,
            num_reads,
            stutter_resistant_rank(num_reads),
        );
        // A single read is too few for that rank, so the locus's value is kept (one read is used to tell whether the
        // allele is cut off by read ends, below, and, if it spans the allele, its run is in best_single_span)
        if all_k.is_some() {
            group_k = all_k;
        } else {
            lone_read_run = Some(pool.max_run_per_read.first().copied().unwrap_or(0));
        }
        allele_estimate = pool
            .run_in_spanning_consensus
            .or(match (spanning_k, all_k) {
                (Some(spanning_k), _)
                    if num_spanning_reads >= 3 && num_spanning_reads * 2 >= num_reads =>
                {
                    Some(spanning_k)
                }
                (_, Some(all_k)) if num_reads >= 4 => Some(all_k.max(best_single_span)),
                (Some(spanning_k), _) if num_spanning_reads >= 2 => Some(spanning_k),
                _ => None,
            });
    }

    // Raw reads cannot upper-bound a pure segment when the runs supporting the estimate are cut off by read ends:
    //   1. without a spanning majority, at least half of the reads reaching `reference_run` touch an unanchored read
    //      end;
    //   2. at least 2 reads are read-end-truncated near the read length;
    //   3. an unspanned single-motif expansion longer than a read has at least 2 truncated runs spanning at least half
    //      a read.
    let count_at_least = |desc_runs: &[i32], threshold: i32| {
        desc_runs.partition_point(|&run| run >= threshold) as i32
    };
    let reference_run = allele_estimate.or(lone_read_run).or(group_k).unwrap_or(0);
    let num_runs_at_reference = if reference_run > 0 {
        count_at_least(&censor_evidence.max_run_per_read, reference_run)
    } else {
        0
    };
    let num_truncated_at_reference = if reference_run > 0 {
        count_at_least(&censor_evidence.max_truncated_run_per_read, reference_run)
    } else {
        0
    };
    let majority_top_runs_truncated = num_spanning_reads_used * 2 < num_reads_used
        && num_runs_at_reference > 0
        && num_truncated_at_reference * 2 >= num_runs_at_reference;
    let is_unspanned_single_motif_expansion = call.counts_hold_only_this_motif
        && num_spanning_reads_used < 2
        && call.allele_size * call.motif_size > call.read_length
        && allele_truncated_k2 >= 3
        && (allele_truncated_k2 + 1) * call.motif_size >= call.read_length / 2;
    let is_truncated_near_read_length = allele_truncated_k2 >= 2
        && (allele_truncated_k2 + 1) * call.motif_size
            >= call.read_length - 2 * MIN_FLANK_BASES_TO_POSITION_A_READ;
    let is_read_end_truncated = majority_top_runs_truncated
        || is_unspanned_single_motif_expansion
        || is_truncated_near_read_length;

    // The LPS is capped at the upper end of the confidence interval, and at the called size on the short allele of a
    // heterozygous call, so that the long allele's reads cannot inflate it. A motif missing from the consensus (e.g. an
    // unspanned non-reference motif expansion under-called by graph genotyping) may bypass the cap only on a homozygous
    // or long allele, when at least 2 reads carry read-end-truncated pure runs of at least
    // MIN_TRUNCATED_RUNS_TO_BYPASS_CI_CAP units spanning at least half a read.
    let is_het_short_allele = !call.is_homozygous && call.is_short_allele;
    let lps_cap = if is_het_short_allele {
        call.allele_size.min(call.confidence_interval_upper_end)
    } else {
        call.confidence_interval_upper_end
    };
    let can_bypass_ci_cap = !is_het_short_allele
        && call.this_motif_missing_from_consensus
        && num_truncated_at_reference >= 2
        && allele_truncated_k2 >= MIN_TRUNCATED_RUNS_TO_BYPASS_CI_CAP
        && (allele_truncated_k2 + 1) * call.motif_size >= call.read_length / 2;

    if is_read_end_truncated {
        let mut lower_bound = allele_estimate.or(if call.is_homozygous { locus_k } else { None });
        if !can_bypass_ci_cap {
            lower_bound = lower_bound.map(|bound| bound.min(lps_cap));
        }
        if let Some(bound) = lower_bound {
            if segment.lps.map_or(bound > 0, |lps| bound > lps) {
                segment.lps = Some(bound);
                segment.highest_lps = segment.highest_lps.max(bound);
            }
        }
        return;
    }

    // The allele's own estimate, or else the current LPS lowered to the stutter-resistant run (never below a clean
    // spanning read)
    let new_lps = allele_estimate
        .or_else(|| {
            segment
                .lps
                .map(|lps| group_k.map_or(lps, |group_k| lps.min(group_k.max(best_single_span))))
        })
        .map(|lps| lps.min(lps_cap));

    let mut new_lowest = segment.lowest_lps;
    let mut new_highest = segment.highest_lps;
    if let Some(group_k) = group_k {
        new_lowest = new_lowest.min(group_k);
    }
    if let Some(locus_k) = locus_k {
        if num_locus_reads >= 6 && !locus_evidence_may_exclude_unknown_long_allele {
            new_highest = new_highest.min((locus_k + 2).max(locus_max).max(best_single_span));
        }
    }
    if let Some(new_lps) = new_lps {
        new_lowest = new_lowest.min(new_lps);
        new_highest = new_highest.max(new_lps);
        segment.lps = Some(new_lps);
    }
    new_highest = new_highest.min(call.confidence_interval_upper_end);
    segment.lowest_lps = new_lowest.min(new_highest);
    segment.highest_lps = new_highest;
}

/// Estimates the LPS of the repeat's motifs (those in the locus's motif composition counts, in motif ID order) in each
/// allele (`estimateLongestPureSegments`, `locus/LongestPureSegments.cpp:870-1024`). Only the motifs worth writing are
/// returned: each allele's main motif (the most common one in its counts, or, when it has no counts, the one with the
/// most trusted consensus units), and any other motif an allele's counts or trusted units contain whose LPS there is at
/// least [`LONGEST_PURE_SEGMENT_MIN_LPS_TO_OUTPUT_OTHER_MOTIFS`].
///
/// `consensus_sequences`, `consensus_read_support` and `parts_missing_from_consensus` hold one entry per allele of the
/// genotype, in its order (read support as digits capped at 9, as written to the JSON). `read_length` is the locus's
/// mean read length. `is_fast_path_call` says the genotype and consensus come from the optimized-streaming quick
/// genotyper, whose consensus is the spanning reads' repeat tract and can be longer than the allele. Returns nothing if
/// the per-allele inputs do not have one entry per allele or the counts hold no motif. At full-genotyper calls, the
/// motif composition's read-run evidence refines the estimate.
pub fn estimate_longest_pure_segments(
    consensus_sequences: &[String],
    consensus_read_support: &[String],
    parts_missing_from_consensus: &[PartsOfAlleleMissingFromConsensus],
    motif_composition: &MotifComposition,
    genotype: &RepeatGenotype,
    read_length: i32,
    is_fast_path_call: bool,
) -> Vec<MotifLongestPureSegments> {
    let num_alleles = genotype.num_alleles();
    if consensus_sequences.len() != num_alleles
        || consensus_read_support.len() != num_alleles
        || parts_missing_from_consensus.len() != num_alleles
        || motif_composition.locus.motifs.is_empty()
        || consensus_sequences
            .iter()
            .zip(consensus_read_support)
            .any(|(consensus, read_support)| read_support.len() != consensus.len())
    {
        return Vec::new();
    }

    let motifs = &motif_composition.motifs;
    let locus_motif_ids: Vec<i32> = motif_composition.locus.motifs.keys().copied().collect();
    // An allele's own counts cover only its consensus, and the whole locus's counts cover the consensus of every allele
    let all_consensuses: Vec<&str> = consensus_sequences.iter().map(String::as_str).collect();

    let mut allele_results: Vec<AlleleResult> = Vec::with_capacity(num_alleles);
    for allele in 0..num_alleles {
        let is_short_allele = allele == 0;
        let (allele_size, confidence_interval) = if is_short_allele {
            (
                genotype.short_allele_size_in_units(),
                genotype.short_allele_size_in_units_ci(),
            )
        } else {
            (
                genotype.long_allele_size_in_units(),
                genotype.long_allele_size_in_units_ci(),
            )
        };
        let inputs = AlleleInputs {
            consensus: &consensus_sequences[allele],
            read_support: &consensus_read_support[allele],
            parts_missing_from_consensus: &parts_missing_from_consensus[allele],
            counts: match (motif_composition.has_allele_blocks, is_short_allele) {
                (true, true) => &motif_composition.allele1,
                (true, false) => &motif_composition.allele2,
                (false, _) => &motif_composition.locus,
            },
            allele_size,
            confidence_interval_upper_end: confidence_interval.end,
        };

        // The second allele of a homozygous call repeats the first one's consensus and counts, so it gets the same
        // values unless its confidence interval ends elsewhere
        if !is_short_allele
            && !motif_composition.has_allele_blocks
            && inputs.consensus == consensus_sequences[0]
            && inputs.read_support == consensus_read_support[0]
            && *inputs.parts_missing_from_consensus == parts_missing_from_consensus[0]
            && inputs.allele_size == genotype.short_allele_size_in_units()
            && inputs.confidence_interval_upper_end == genotype.short_allele_size_in_units_ci().end
        {
            allele_results.push(allele_results[0].clone());
            continue;
        }

        let mut result = compute_allele_result(
            &inputs,
            motifs,
            &locus_motif_ids,
            genotype.repeat_unit_len(),
            read_length,
            is_fast_path_call,
        );
        let own_consensus = [inputs.consensus];
        let consensuses_the_counts_cover: &[&str] = if motif_composition.has_allele_blocks {
            &own_consensus
        } else {
            &all_consensuses
        };
        let has_incomplete_consensus = has_counted_motif_missing_from_consensus(
            inputs.counts,
            motifs,
            consensuses_the_counts_cover,
        );
        // A fast-path call whose consensus is complete keeps its range
        if has_incomplete_consensus || !is_fast_path_call {
            // An allele whose own counts are empty (no read was assigned to it) uses the locus's counts. Its consensus
            // is never incomplete, since that takes a motif in the allele's own counts.
            let effective_counts = if inputs.counts.motifs.is_empty() {
                &motif_composition.locus
            } else {
                inputs.counts
            };
            // Alleles of the same size that differ in sequence have allele blocks
            let is_homozygous = num_alleles == 1
                || (genotype.short_allele_size_in_units() == genotype.long_allele_size_in_units()
                    && !motif_composition.has_allele_blocks);
            let has_unincorporated_boundary_insertions = if is_homozygous {
                motif_composition
                    .locus
                    .has_unincorporated_boundary_insertions
            } else {
                effective_counts.has_unincorporated_boundary_insertions
            };
            for (segment, &motif_id) in result
                .segment_by_locus_motif
                .iter_mut()
                .zip(&locus_motif_ids)
            {
                let occurrences = count_motif_occurrences(effective_counts, motif_id);
                if has_incomplete_consensus {
                    adjust_range_for_an_incomplete_consensus(
                        segment,
                        &occurrences,
                        inputs.confidence_interval_upper_end,
                    );
                } else {
                    widen_range_by_what_the_counts_allow(
                        segment,
                        &occurrences,
                        inputs.allele_size,
                        inputs.confidence_interval_upper_end,
                    );
                }
                if is_fast_path_call || motif_composition.locus.read_run_evidence.is_empty() {
                    continue;
                }
                let allele_evidence = if motif_composition.has_allele_blocks {
                    inputs.counts.read_run_evidence.get(&motif_id)
                } else {
                    None
                };
                let call = RawReadRefinementInputs {
                    has_allele_blocks: motif_composition.has_allele_blocks,
                    has_unincorporated_boundary_insertions,
                    counts_hold_only_this_motif: effective_counts.motifs.len() == 1
                        && effective_counts.motifs.keys().next() == Some(&motif_id),
                    pairs_into_gap: occurrences.pairs_into_gap,
                    motif_size: genotype.repeat_unit_len(),
                    read_length,
                    allele_size: inputs.allele_size,
                    confidence_interval_upper_end: inputs.confidence_interval_upper_end,
                    has_incomplete_consensus,
                    this_motif_missing_from_consensus: is_counted_motif_missing_from_consensus(
                        inputs.counts,
                        motif_id,
                        &motifs[motif_id as usize - 1],
                        consensuses_the_counts_cover,
                    ),
                    is_homozygous,
                    is_short_allele,
                };
                refine_full_genotyper_segment_from_raw_reads(
                    segment,
                    motif_composition.locus.read_run_evidence.get(&motif_id),
                    allele_evidence,
                    &call,
                );
            }
        }
        allele_results.push(result);
    }

    // Which motifs are written is decided from the final LPS: the fast-path cap can lower it, and at full-genotyper
    // calls the raw-read refinement can replace it
    locus_motif_ids
        .iter()
        .enumerate()
        .filter(|&(index, _)| {
            allele_results.iter().any(|result| {
                result.main_locus_motif_index == Some(index)
                    || (result.is_seen_by_locus_motif[index]
                        && result.segment_by_locus_motif[index].lps.is_some_and(|lps| {
                            lps >= LONGEST_PURE_SEGMENT_MIN_LPS_TO_OUTPUT_OTHER_MOTIFS
                        }))
            })
        })
        .map(|(index, &motif_id)| MotifLongestPureSegments {
            motif: motifs[motif_id as usize - 1].clone(),
            alleles: allele_results
                .iter()
                .map(|result| result.segment_by_locus_motif[index])
                .collect(),
        })
        .collect()
}

#[cfg(test)]
#[path = "longest_pure_segments_tests.rs"]
mod tests;
