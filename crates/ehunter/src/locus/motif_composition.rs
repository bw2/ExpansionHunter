//! Motif composition of a repeat locus (`--output-motif-composition`; port of `locus/MotifComposition.{hh,cpp}`):
//! counts of each motif and of each pair of adjacent motifs in the reads' repeat sequence, for the whole locus and,
//! when the two alleles differ enough in length, for each allele. Counting uses the reads' original BAM/CRAM alignments
//! rather than their graph alignments, so reads made of a motif other than the catalog motif are kept.
//!
//! Sequences are handled as bytes: read bases keep their case, in which lower case marks a base quality of 20 or less.
//! Every C++ `unordered_map` and `unordered_set` of this file is a `BTreeMap` or `BTreeSet`: the C++ iterates them
//! only where the order cannot change the result, except for the sum of `expected_errors` in `accept_new_motifs`,
//! which follows the sorted motif order (oracle patch P5).

use std::collections::{BTreeMap, BTreeSet};

use graphtools::graphutils::base_matching::check_if_reference_base_matches_query_base;
use graphtools::graphutils::sequence_operations::{
    check_if_nucleotide_reference_sequence, reverse_complement,
};
use rust_htslib::htslib::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CIGAR_MASK, BAM_CIGAR_SHIFT, BAM_CINS, BAM_CMATCH,
    BAM_CREF_SKIP, BAM_CSOFT_CLIP,
};

use crate::core::common::ReadType;
use crate::core::read::{FullRead, FullReadPair};
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::locus::repeat_tract_edges::RepeatTractEdges;
use crate::reviewer::consensus::{count_high_quality_bases, PositionVotes};
use crate::util::boost_math::gamma_p;
use crate::{Error, Result};

/// Per-motif pure-run evidence from the raw reads, collected when [`compute_motif_composition`] is called with
/// `collect_read_run_evidence` (full-genotyper calls); never written to the JSON (`MotifReadRunEvidence`,
/// `locus/MotifComposition.hh:43-55`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MotifReadRunEvidence {
    /// Non-zero per-read longest consecutive exact pure runs of this motif, sorted descending
    pub max_run_per_read: Vec<i32>,
    /// The subset of `max_run_per_read` from complete flank-to-flank spanning tracts, sorted descending
    pub spanning_max_run_per_read: Vec<i32>,
    /// The subset of `max_run_per_read` whose longest pure run touched an unanchored tract end, sorted descending
    pub max_truncated_run_per_read: Vec<i32>,
    pub total_reads_in_group: i32,
    pub total_spanning_reads_in_group: i32,
    /// The longest consecutive exact pure run of this motif in the majority sequence of the complete spanning tracts,
    /// if they show a single allele ([`consensus_of_spanning_tracts`]; not in C++)
    pub run_in_spanning_consensus: Option<i32>,
}

/// The counts of one group of reads, the whole locus or the reads assigned to one allele
/// (`MotifCompositionCounts`, `locus/MotifComposition.hh:57-72`). Each value is (occurrences, reads): how many times
/// the motif or the pair was counted, and how many distinct reads hold at least one counted occurrence of it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MotifCompositionCounts {
    /// Motif ID -> (occurrences, reads)
    pub motifs: BTreeMap<i32, (i32, i32)>,
    /// (motif ID, next motif ID) -> (occurrences, reads)
    pub motif_pairs: BTreeMap<(i32, i32), (i32, i32)>,
    /// Not written to the JSON: motif ID -> transitions from this motif into a non-motif break (a gap or an
    /// unaccepted motif, excluding low-quality base drops and trailing partial repeat units)
    pub pairs_into_gap: BTreeMap<i32, i32>,
    /// Not written to the JSON: per-motif pure-run evidence for full-genotyper calls
    pub read_run_evidence: BTreeMap<i32, MotifReadRunEvidence>,
    /// Not written to the JSON: true if 2 or more spanning reads of this group had whole-motif insertions placed outside
    /// the reference repeat edges (counted in their allele length, left out of their tract)
    pub has_unincorporated_boundary_insertions: bool,
}

/// The motif composition of a repeat variant (`MotifComposition`, `locus/MotifComposition.hh:74-85`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MotifComposition {
    /// `motifs[i]` is the motif with ID i + 1. IDs are shared by every group at the locus and are numbered by
    /// locus-wide occurrences, highest first, with ties broken by motif sequence.
    pub motifs: Vec<String>,
    pub locus: MotifCompositionCounts,
    /// Set only when at least one read could be assigned to an allele, for heterozygous calls whose alleles differ by
    /// at least 2 repeat units, or by 1 when at least [`MIN_SPANNING_READS_TO_TELL_CLOSE_ALLELES_APART`] spanning reads
    /// have each allele's size, and for full-genotyper calls of 2 alleles with the same size but different sequences.
    /// `allele1` is the shorter allele, as in the Genotype field, or the one with the first consensus sequence.
    pub has_allele_blocks: bool,
    pub allele1: MotifCompositionCounts,
    pub allele2: MotifCompositionCounts,
}

/// Everything the calculation needs to know about one repeat variant, in 0-based half-open coordinates
/// (`MotifCompositionLocus`, `locus/MotifComposition.hh:87-110`).
#[derive(Debug, Clone)]
pub struct MotifCompositionLocus {
    pub contig_index: i32,
    /// S
    pub locus_start: i64,
    /// E
    pub locus_end: i64,
    /// May contain IUPAC codes (for example AARRG)
    pub catalog_motif: String,
    /// The reference sequence of [S, E), upper case
    pub reference_repeat_sequence: String,
    /// The catalog's KnownMotifs for the locus, as returned by [`validate_known_motifs`]
    pub known_motifs: Vec<String>,
    /// Up to 30 reference bases just before S, upper case; empty if unknown
    pub left_flank_sequence: String,
    /// Up to 30 reference bases just after E, upper case; empty if unknown
    pub right_flank_sequence: String,
    /// A mate counts as anchored only if it starts within this distance of the locus; 0 means unknown, in which case
    /// the flank length is used
    pub mean_fragment_length: i32,
}

impl Default for MotifCompositionLocus {
    fn default() -> Self {
        Self {
            contig_index: -1,
            locus_start: 0,
            locus_end: 0,
            catalog_motif: String::new(),
            reference_repeat_sequence: String::new(),
            known_motifs: Vec::new(),
            left_flank_sequence: String::new(),
            right_flank_sequence: String::new(),
            mean_fragment_length: 0,
        }
    }
}

/// Motif lengths the calculation supports: at least 2, and at most a third of the read length
/// (`isEligibleForMotifComposition`, `locus/MotifComposition.cpp:48-51`).
pub fn is_eligible_for_motif_composition(motif_size: i32, typical_read_length: i32) -> bool {
    motif_size >= 2 && 3 * motif_size <= typical_read_length
}

// Per-base error rate of high-quality bases, used to predict how often a sequencing error turns a common motif into a
// one-base variant of it (`MotifComposition.cpp:59-121` for these constants and their reasons).
const BASE_ERROR_RATE: f64 = 0.001;
// Target chance that sequencing errors alone add a false motif at a locus
const LOCUS_FALSE_POSITIVE_RATE: f64 = 1e-4;
// A new motif must be seen in at least this many read pairs, and in at least this fraction of the read pairs that have
// any repeat unit at the locus
const MIN_READ_PAIRS: i32 = 2;
const MIN_READ_PAIR_FRACTION: f64 = 0.005;
// A read counts as spanning only with at least this many aligned bases on each side of the locus
const MIN_FLANK_BASES: i64 = 10;
// Minimum fraction of bases that equal the base one period earlier, for an in-repeat read and for a kept soft clip
const MIN_INREPEAT_READ_PERIOD_SCORE: f64 = 0.75;
const MIN_SOFT_CLIP_PERIOD_SCORE: f64 = 0.75;
// Repeat sequence with a period of several motif lengths counts only if this fraction of its bases equal the base one
// motif length earlier
const MIN_MOTIF_LENGTH_SCORE_FOR_LONGER_PERIODS: f64 = 0.6;
// Periods of several motif lengths are tried only for motifs at least this long
const MIN_MOTIF_SIZE_FOR_LONGER_PERIODS: i32 = 3;
// The in-frame test allows at most this fraction of a motif candidate's bases (rounded down) to differ
const IN_FRAME_MAX_MISMATCH_FRACTION: f64 = 0.10;
// Repeats in a reference flank: a unit repeating back to back this many times, and a tract made of such units
const MIN_ADJACENT_REPEAT_COPIES: i32 = 3;
const MIN_ADJACENT_REPEAT_UNITS_IN_TRACT: i32 = 3;
const MIN_ADJACENT_REPEAT_UNIT_FRACTION: f64 = 0.9;

/// Bases with quality <= 20 are lower case; a no-call is never high quality, whatever its case
/// (`isHighQualityBase`, `MotifComposition.cpp:123-125`, which compares a signed `char`).
fn is_high_quality_base(base: u8) -> bool {
    (base as i8) < (b'a' as i8) && base != b'N'
}

/// Case-insensitive equality where N never matches (`basesMatch`, `MotifComposition.cpp:129-133`)
fn bases_match(left: u8, right: u8) -> bool {
    let left = left.to_ascii_uppercase();
    left == right.to_ascii_uppercase() && left != b'N'
}

/// Mismatches between the window starting at `window` and `motif`, which may contain IUPAC codes; counting stops once
/// it exceeds `limit` (`countMismatches`, `MotifComposition.cpp:142-155`).
fn count_mismatches(window: &[u8], motif: &[u8], limit: i32) -> i32 {
    let mut mismatches = 0;
    for (index, &motif_base) in motif.iter().enumerate() {
        if !check_if_reference_base_matches_query_base(motif_base, window[index]) {
            mismatches += 1;
            if mismatches > limit {
                break;
            }
        }
    }
    mismatches
}

/// `countFewestMismatches` (`MotifComposition.cpp:157-166`)
fn count_fewest_mismatches(
    window: &[u8],
    catalog_motif: &[u8],
    accepted_motifs: &[Vec<u8>],
    limit: i32,
) -> i32 {
    let mut fewest = count_mismatches(window, catalog_motif, limit);
    for motif in accepted_motifs {
        if fewest <= 0 {
            break;
        }
        fewest = fewest.min(count_mismatches(window, motif, fewest - 1));
    }
    fewest
}

/// True if the window matches the catalog motif (IUPAC codes allowed) or any accepted motif exactly
/// (`matchesMotifExactly`, `MotifComposition.cpp:168-176`).
fn matches_motif_exactly(window: &[u8], catalog_motif: &[u8], accepted_motifs: &[Vec<u8>]) -> bool {
    let motif_size = catalog_motif.len();
    count_mismatches(window, catalog_motif, 0) == 0
        || accepted_motifs
            .iter()
            .any(|motif| motif.as_slice() == &window[..motif_size])
}

/// The offset in [0, k) at which to tile motifs over the upper-case sequence: the most windows that match a motif
/// exactly, then the fewest mismatches over the other windows, then the smallest offset; every offset is scored over
/// the same number of whole windows (`computeRepeatFrameWithinSequence`, `MotifComposition.cpp:178-219`).
fn compute_repeat_frame_within_sequence(
    sequence: &[u8],
    catalog_motif: &[u8],
    accepted_motifs: &[Vec<u8>],
) -> i32 {
    let motif_size = catalog_motif.len() as i32;
    let length = sequence.len() as i32;
    if length < motif_size {
        return 0;
    }
    let window_count = 1.max((length - motif_size + 1) / motif_size);
    let last_offset = (motif_size - 1).min(length - window_count * motif_size);
    let mut best_offset = 0;
    let mut best_exact_windows = -1;
    let mut best_mismatches = i32::MAX;
    for offset in 0..=last_offset {
        let mut exact_windows = 0;
        let mut mismatches = 0;
        for window in 0..window_count {
            let window_start = &sequence[(offset + window * motif_size) as usize..];
            if matches_motif_exactly(window_start, catalog_motif, accepted_motifs) {
                exact_windows += 1;
            } else {
                mismatches += count_fewest_mismatches(
                    window_start,
                    catalog_motif,
                    accepted_motifs,
                    motif_size,
                );
            }
        }
        if exact_windows > best_exact_windows
            || (exact_windows == best_exact_windows && mismatches < best_mismatches)
        {
            best_exact_windows = exact_windows;
            best_mismatches = mismatches;
            best_offset = offset;
        }
    }
    best_offset
}

/// Whether a partial repeat unit at the start (`is_motif_prefix` false) or end (true) of a sequence matches the
/// repeat units next to it: it needs at least min(4, k - 1) and fewer than k bases, and may have one mismatch from 6
/// bases on (`partialRepeatUnitMatchesMotif`, `MotifComposition.cpp:221-259`).
fn partial_repeat_unit_matches_motif(
    partial_repeat_unit: &[u8],
    partial_repeat_unit_length: i32,
    is_motif_prefix: bool,
    catalog_motif: &[u8],
    accepted_motifs: &[Vec<u8>],
) -> bool {
    let motif_size = catalog_motif.len() as i32;
    if partial_repeat_unit_length <= 0
        || partial_repeat_unit_length >= motif_size
        || partial_repeat_unit_length < 4.min(motif_size - 1)
    {
        return false;
    }
    let allowed_mismatches = if partial_repeat_unit_length >= 6 {
        1
    } else {
        0
    };
    let motif_offset = if is_motif_prefix {
        0
    } else {
        motif_size - partial_repeat_unit_length
    };
    let matches = |motif: &[u8]| {
        count_mismatches(
            partial_repeat_unit,
            &motif[motif_offset as usize..][..partial_repeat_unit_length as usize],
            allowed_mismatches,
        ) <= allowed_mismatches
    };
    matches(catalog_motif) || accepted_motifs.iter().any(|motif| matches(motif))
}

/// A motif list with a fast membership test (`MotifList`, `MotifComposition.cpp:261-288`). Every motif has the catalog
/// motif's length.
struct MotifList {
    motifs: Vec<Vec<u8>>,
    members: BTreeSet<Vec<u8>>,
}

impl MotifList {
    /// Fails, as the C++ constructor throws `std::logic_error`, if a motif's length is not `motif_size`.
    fn new(motifs: Vec<Vec<u8>>, motif_size: usize) -> Result<Self> {
        if let Some(motif) = motifs.iter().find(|motif| motif.len() != motif_size) {
            return Err(Error::msg(format!(
                "Motif {} does not have the catalog motif's length {motif_size}",
                String::from_utf8_lossy(motif)
            )));
        }
        let members = motifs.iter().cloned().collect();
        Ok(Self { motifs, members })
    }

    /// A list of motifs that all have the catalog motif's length by construction
    fn of_motif_size(motifs: Vec<Vec<u8>>) -> Self {
        let members = motifs.iter().cloned().collect();
        Self { motifs, members }
    }

    fn contains(&self, motif: &[u8]) -> bool {
        self.members.contains(motif)
    }
}

/// True if `upper_sequence[start, start + motif_size)` is a single base repeated (`isHomopolymer`,
/// `MotifComposition.cpp:290-301`).
fn is_homopolymer(upper_sequence: &[u8], start: usize, motif_size: usize) -> bool {
    (1..motif_size).all(|index| upper_sequence[start + index] == upper_sequence[start])
}

/// Whether the upper-case, motif-sized window looks like an in-frame variant of a motif rather than an out-of-frame
/// window that an indel created (`passesInFrameTest`, `MotifComposition.cpp:303-339`).
fn passes_in_frame_test(window: &[u8], catalog_motif: &[u8], accepted_motifs: &[Vec<u8>]) -> bool {
    let motif_size = catalog_motif.len();
    // The small tolerance keeps a product that should be a whole number from rounding to just below it
    let max_mismatches = (IN_FRAME_MAX_MISMATCH_FRACTION * motif_size as f64 + 1e-9).floor() as i32;
    let in_frame_mismatches =
        count_fewest_mismatches(window, catalog_motif, accepted_motifs, max_mismatches);
    if in_frame_mismatches > max_mismatches {
        return false;
    }
    let rotation_is_as_close = |motif: &[u8]| {
        for shift in 1..motif_size {
            let mut mismatches = 0;
            let mut index = 0;
            while index != motif_size && mismatches <= in_frame_mismatches {
                mismatches += i32::from(!check_if_reference_base_matches_query_base(
                    motif[(shift + index) % motif_size],
                    window[index],
                ));
                index += 1;
            }
            if mismatches <= in_frame_mismatches {
                return true;
            }
        }
        false
    };
    !rotation_is_as_close(catalog_motif)
        && !accepted_motifs
            .iter()
            .any(|motif| rotation_is_as_close(motif))
}

/// `mergeAdjacentGaps` (`MotifComposition.cpp:341-358`)
fn merge_adjacent_gaps(sequence_substrings: &mut Vec<SequenceSubstring>) {
    sequence_substrings.dedup_by(|current, previous| {
        let are_both_gaps = current.substring_type == SequenceSubstringType::Gap
            && previous.substring_type == SequenceSubstringType::Gap;
        if are_both_gaps {
            previous.length += current.length;
        }
        are_both_gaps
    });
}

/// The lexicographically smallest rotation (`computeCanonicalRotation`, `MotifComposition.cpp:360-372`)
pub(crate) fn compute_canonical_rotation(motif: &[u8]) -> Vec<u8> {
    let mut rotation = motif.to_vec();
    let mut best = motif.to_vec();
    for _ in 1..motif.len() {
        rotation.rotate_left(1);
        if rotation < best {
            best.clone_from(&rotation);
        }
    }
    best
}

/// `computeCanonicalRotations` (`MotifComposition.cpp:374-382`)
fn compute_canonical_rotations<T: AsRef<[u8]>>(motifs: &[T]) -> BTreeSet<Vec<u8>> {
    motifs
        .iter()
        .map(|motif| compute_canonical_rotation(motif.as_ref()))
        .collect()
}

/// What a motif-sized window of a tract, or the run of bases between two of them, is
/// (`SequenceSubstringType`, `locus/MotifComposition.hh:181-187`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SequenceSubstringType {
    /// A motif from the list of accepted motifs
    AcceptedMotif,
    /// Matches the catalog motif via IUPAC codes, but is not on the list of accepted motifs
    CatalogMotifMatch,
    /// Matches neither; a possible new motif
    NewMotifCandidate,
    /// Not a repeat unit: an indel, a partial repeat unit, or a rejected motif candidate
    Gap,
}

/// One motif-sized window of a tract, or the run of bases between two of them (type Gap); the entries for a tract
/// cover it end to end (`SequenceSubstring`, `locus/MotifComposition.hh:189-196`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SequenceSubstring {
    pub offset_within_repeat_tract: i32,
    pub length: i32,
    pub substring_type: SequenceSubstringType,
}

impl SequenceSubstring {
    fn new(
        offset_within_repeat_tract: i32,
        length: i32,
        substring_type: SequenceSubstringType,
    ) -> Self {
        Self {
            offset_within_repeat_tract,
            length,
            substring_type,
        }
    }
}

/// How [`split_tract`] treats one tract: its trusted ends and where motif candidates may be kept for recurring.
struct TractSplitOptions<'a> {
    start_offset: i32,
    starts_at_edge_of_repeat_sequence: bool,
    ends_at_edge_of_repeat_sequence: bool,
    /// None for the reference repeat sequence itself, whose end needs no check
    reference_end_partial_repeat_unit: Option<&'a [u8]>,
    keep_recurring_motif_candidates_unanchored_on_the_left: bool,
    keep_recurring_motif_candidates_unanchored_on_the_right: bool,
}

/// Splits a tract into repeat units and gaps (see [`split_into_motifs`]); `tract_upper_cased` is `tract` in upper
/// case, while `tract` keeps the case that marks base quality. `known_motif_rotations` holds the canonical rotations
/// of the catalog's KnownMotifs, and `motif_candidates_that_recur_in_the_flanks` the motif-length sequences that the
/// recurrence rule never keeps. Returns the length of the partial repeat unit at the end of the tract
/// (`splitTract`, `MotifComposition.cpp:414-689`).
#[allow(clippy::too_many_arguments)]
fn split_tract(
    tract: &[u8],
    tract_upper_cased: &[u8],
    catalog_motif: &[u8],
    accepted_motifs: &MotifList,
    known_motif_rotations: &BTreeSet<Vec<u8>>,
    options: &TractSplitOptions,
    motif_candidates_that_recur_in_the_flanks: &BTreeSet<Vec<u8>>,
    sequence_substrings: &mut Vec<SequenceSubstring>,
) -> i32 {
    use SequenceSubstringType::{AcceptedMotif, CatalogMotifMatch, Gap, NewMotifCandidate};
    sequence_substrings.clear();
    let motif_size = catalog_motif.len() as i32;
    let k = catalog_motif.len();
    let length = tract.len() as i32;
    let ordered_motifs = &accepted_motifs.motifs;
    let window_at =
        |position: i32| &tract_upper_cased[position as usize..(position + motif_size) as usize];

    // The first repeat unit starts at start_offset, or at an exact repeat unit ahead of it
    let mut leading_partial_repeat_unit_length = options.start_offset.max(0).min(length);
    let mut candidate = 0;
    while candidate < leading_partial_repeat_unit_length && candidate + motif_size <= length {
        if accepted_motifs.contains(window_at(candidate))
            || count_mismatches(&tract[candidate as usize..], catalog_motif, 0) == 0
        {
            leading_partial_repeat_unit_length = candidate;
            break;
        }
        candidate += 1;
    }
    let mut position = leading_partial_repeat_unit_length;
    if position > 0 {
        sequence_substrings.push(SequenceSubstring::new(0, position, Gap));
    }

    while position + motif_size <= length {
        if accepted_motifs.contains(window_at(position)) {
            sequence_substrings.push(SequenceSubstring::new(position, motif_size, AcceptedMotif));
            position += motif_size;
            continue;
        }
        let window_start = &tract[position as usize..];
        if count_mismatches(window_start, catalog_motif, 0) == 0 {
            sequence_substrings.push(SequenceSubstring::new(
                position,
                motif_size,
                CatalogMotifMatch,
            ));
            position += motif_size;
            continue;
        }

        // Look up to one motif length ahead for where the frame resumes: the nearest shift whose window matches an
        // accepted motif or the catalog motif exactly, or else the shift whose window has the fewest mismatches
        let max_shift = (motif_size - 1).min(length - position - motif_size);
        let mut best_shift = 0;
        let mut shift = 1;
        while shift <= max_shift && best_shift == 0 {
            if accepted_motifs.contains(window_at(position + shift))
                || count_mismatches(&window_start[shift as usize..], catalog_motif, 0) == 0
            {
                best_shift = shift;
            }
            shift += 1;
        }
        if best_shift == 0 {
            let mut best_score =
                count_fewest_mismatches(window_start, catalog_motif, ordered_motifs, motif_size);
            let mut shift = 1;
            while shift <= max_shift && best_score > 0 {
                let score = count_fewest_mismatches(
                    &window_start[shift as usize..],
                    catalog_motif,
                    ordered_motifs,
                    best_score - 1,
                );
                if score < best_score {
                    best_score = score;
                    best_shift = shift;
                }
                shift += 1;
            }
        }

        if best_shift == 0 {
            // A repeat unit made of a single base is never a new motif
            let substring_type = if is_homopolymer(tract_upper_cased, position as usize, k) {
                Gap
            } else {
                NewMotifCandidate
            };
            sequence_substrings.push(SequenceSubstring::new(position, motif_size, substring_type));
            position += motif_size;
        } else {
            sequence_substrings.push(SequenceSubstring::new(position, best_shift, Gap));
            position += best_shift;
        }
    }
    let trailing_partial_repeat_unit_start = position;
    let trailing_partial_repeat_unit_length = length - position;
    if trailing_partial_repeat_unit_length > 0 {
        sequence_substrings.push(SequenceSubstring::new(
            position,
            trailing_partial_repeat_unit_length,
            Gap,
        ));
    }

    // Is the tract start (with the leading partial repeat unit) a trusted edge?
    let start_is_at_trusted_edge = options.starts_at_edge_of_repeat_sequence
        || partial_repeat_unit_matches_motif(
            tract,
            leading_partial_repeat_unit_length,
            false,
            catalog_motif,
            ordered_motifs,
        );

    // Is the tract end (with the trailing partial repeat unit) a trusted edge? At an end placed at the edge of the
    // repeat sequence, the partial repeat unit must be the reference repeat sequence's own partial last repeat unit
    let end_is_at_trusted_edge = match options.reference_end_partial_repeat_unit {
        None => true,
        Some(reference_end_partial_repeat_unit) if options.ends_at_edge_of_repeat_sequence => {
            let mut is_trusted = trailing_partial_repeat_unit_length
                == reference_end_partial_repeat_unit.len() as i32;
            if is_trusted && trailing_partial_repeat_unit_length > 0 {
                let partial = &tract[trailing_partial_repeat_unit_start as usize..];
                let partial_length = trailing_partial_repeat_unit_length as usize;
                let mismatches_vs_catalog_motif = count_mismatches(
                    partial,
                    &catalog_motif[..partial_length],
                    catalog_motif.len() as i32,
                ) as usize;
                let mismatches_vs_reference = (0..partial_length)
                    .filter(|&index| {
                        !bases_match(reference_end_partial_repeat_unit[index], partial[index])
                    })
                    .count();
                is_trusted = mismatches_vs_catalog_motif.min(mismatches_vs_reference) <= 1;
            }
            is_trusted
        }
        Some(_) => partial_repeat_unit_matches_motif(
            &tract[trailing_partial_repeat_unit_start as usize..],
            trailing_partial_repeat_unit_length,
            true,
            catalog_motif,
            ordered_motifs,
        ),
    };

    // A possible new motif is kept if, on each side, it touches another repeat unit or a trusted edge (the anchoring
    // rule), or else if it passes the in-frame test, or (where the catalog lists KnownMotifs) is a rotation of one of
    // them; or, where allowed, if it recurs periodically. Loop until nothing changes, since removing a motif candidate
    // can leave its neighbor unanchored (`MotifComposition.cpp:568-688`).
    let check_if_motif_candidate_recurs_periodically = |offset: i32| {
        let motif_candidate = window_at(offset);
        if motif_candidates_that_recur_in_the_flanks.contains(motif_candidate) {
            return false;
        }
        // Made of a shorter repeated unit
        for shorter_period in 1..k {
            if k % shorter_period == 0
                && motif_candidate[..k - shorter_period] == motif_candidate[shorter_period..]
            {
                return false;
            }
        }
        let matches_motif_candidate_at = |other_offset: i32| {
            if other_offset < 0 || other_offset + motif_size > length {
                return false;
            }
            (0..k).all(|index| {
                bases_match(
                    tract_upper_cased[other_offset as usize + index],
                    tract_upper_cased[offset as usize + index],
                )
            })
        };
        let mut period = motif_size;
        while 2 * period + motif_size <= length {
            let recurs_one_period_before = matches_motif_candidate_at(offset - period);
            let recurs_one_period_after = matches_motif_candidate_at(offset + period);
            if (recurs_one_period_before
                && (recurs_one_period_after || matches_motif_candidate_at(offset - 2 * period)))
                || (recurs_one_period_after && matches_motif_candidate_at(offset + 2 * period))
            {
                return true;
            }
            period += motif_size;
        }
        false
    };
    // By index in sequence_substrings: 1 or 0 once worked out, -1 before
    let mut motif_candidate_recurs_periodically = vec![-1i8; sequence_substrings.len()];
    let mut changed = true;
    while changed {
        changed = false;
        for index in 0..sequence_substrings.len() {
            let sequence_substring = sequence_substrings[index];
            if sequence_substring.substring_type != NewMotifCandidate {
                continue;
            }
            let left_side_is_anchored = (index > 0
                && sequence_substrings[index - 1].substring_type != Gap)
                || (sequence_substring.offset_within_repeat_tract
                    == leading_partial_repeat_unit_length
                    && start_is_at_trusted_edge);
            let right_side_is_anchored = (index + 1 < sequence_substrings.len()
                && sequence_substrings[index + 1].substring_type != Gap)
                || (sequence_substring.offset_within_repeat_tract + sequence_substring.length
                    == trailing_partial_repeat_unit_start
                    && end_is_at_trusted_edge);
            if left_side_is_anchored && right_side_is_anchored {
                continue;
            }
            let recurrence_is_allowed = (left_side_is_anchored
                || options.keep_recurring_motif_candidates_unanchored_on_the_left)
                && (right_side_is_anchored
                    || options.keep_recurring_motif_candidates_unanchored_on_the_right);
            if recurrence_is_allowed && motif_candidate_recurs_periodically[index] < 0 {
                motif_candidate_recurs_periodically[index] =
                    i8::from(check_if_motif_candidate_recurs_periodically(
                        sequence_substring.offset_within_repeat_tract,
                    ));
            }
            let motif_candidate = window_at(sequence_substring.offset_within_repeat_tract);
            let is_kept = (recurrence_is_allowed
                && motif_candidate_recurs_periodically[index] == 1)
                || if known_motif_rotations.is_empty() {
                    passes_in_frame_test(motif_candidate, catalog_motif, ordered_motifs)
                } else {
                    known_motif_rotations.contains(&compute_canonical_rotation(motif_candidate))
                };
            if !is_kept {
                sequence_substrings[index].substring_type = Gap;
                changed = true;
            }
        }
    }

    merge_adjacent_gaps(sequence_substrings);
    trailing_partial_repeat_unit_length
}

/// Positions at which two equally long sequences differ (`countDifferences`, `MotifComposition.cpp:691-699`)
fn count_differences(left: &[u8], right: &[u8]) -> i32 {
    left.iter()
        .zip(right)
        .filter(|(left_base, right_base)| left_base != right_base)
        .count() as i32
}

/// A read's repeat sequence (`RepeatTract`, `MotifComposition.cpp:705-743`).
#[derive(Debug, Clone)]
struct RepeatTract {
    /// Reference orientation; lower case marks low-quality bases
    bases: Vec<u8>,
    /// The read pair's position in the read pairs
    read_pair_index: usize,
    /// Judged from the read's BAM/CRAM alignment; Other marks a read not classified yet, which no kept tract has
    read_type: ReadType,
    /// For a spanning read, the allele length it shows; for a flanking read, the repeat bases it shows
    allele_length_supported_by_this_read: i32,
    starts_at_edge_of_repeat_sequence: bool,
    ends_at_edge_of_repeat_sequence: bool,
    /// Frame offset of the first repeat unit; -1 when it has to be found from the sequence
    start_offset: i32,
    /// Made of the repeat units of a repeat in a reference flank: used to find the locus's motifs, but not counted
    is_from_an_adjacent_repeat: bool,
    is_anchored_in_left_flank: bool,
    is_anchored_in_right_flank: bool,
    has_whole_motif_insertion_just_left_of_the_repeat: bool,
    has_whole_motif_insertion_just_right_of_the_repeat: bool,
    starts_with_edge_insertion: bool,
    ends_with_edge_insertion: bool,
    starts_at_left_flank_anchor: bool,
    ends_at_right_flank_anchor: bool,
}

impl RepeatTract {
    fn new(read_pair_index: usize, read_type: ReadType) -> Self {
        Self {
            bases: Vec::new(),
            read_pair_index,
            read_type,
            allele_length_supported_by_this_read: 0,
            starts_at_edge_of_repeat_sequence: false,
            ends_at_edge_of_repeat_sequence: false,
            start_offset: -1,
            is_from_an_adjacent_repeat: false,
            is_anchored_in_left_flank: false,
            is_anchored_in_right_flank: false,
            has_whole_motif_insertion_just_left_of_the_repeat: false,
            has_whole_motif_insertion_just_right_of_the_repeat: false,
            starts_with_edge_insertion: false,
            ends_with_edge_insertion: false,
            starts_at_left_flank_anchor: false,
            ends_at_right_flank_anchor: false,
        }
    }
}

/// What the read's CIGAR says about where it sits relative to the locus [S, E) (`AlignmentRelativeToLocus`,
/// `MotifComposition.cpp:745-773`).
#[derive(Debug, Clone)]
struct AlignmentRelativeToLocus {
    reference_start: i64,
    reference_end: i64,
    left_clip_length: i32,
    right_clip_length: i32,
    flank_bases_before: i64,
    flank_bases_after: i64,
    /// The tract edges and the assignment length, placed by the same rules as the fast path's size vote
    tract_edges: RepeatTractEdges,
}

/// `countOverlap` (`MotifComposition.cpp:775-778`)
fn count_overlap(start: i64, end: i64, other_start: i64, other_end: i64) -> i64 {
    0.max(end.min(other_end) - start.max(other_start))
}

/// `summarizeAlignment` (`MotifComposition.cpp:780-831`)
fn summarize_alignment(
    read: &FullRead,
    locus_start: i64,
    locus_end: i64,
    motif_size: i32,
) -> AlignmentRelativeToLocus {
    let mut reference_position = i64::from(read.s.pos);
    let mut summary = AlignmentRelativeToLocus {
        reference_start: reference_position,
        reference_end: reference_position,
        left_clip_length: 0,
        right_clip_length: 0,
        flank_bases_before: 0,
        flank_bases_after: 0,
        tract_edges: RepeatTractEdges::new(locus_start, locus_end, motif_size),
    };
    let mut read_position: i32 = 0;
    let mut reached_aligned_part = false;
    for &cigar_operation in &read.s.cigar {
        let operation = cigar_operation & BAM_CIGAR_MASK;
        let length = (cigar_operation >> BAM_CIGAR_SHIFT) as i32;
        summary
            .tract_edges
            .add_operation(operation, length, reference_position, read_position);
        match operation {
            BAM_CSOFT_CLIP => {
                if reached_aligned_part {
                    summary.right_clip_length += length;
                } else {
                    summary.left_clip_length += length;
                }
                read_position += length;
            }
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                reached_aligned_part = true;
                let operation_end = reference_position + i64::from(length);
                summary.flank_bases_before +=
                    count_overlap(reference_position, operation_end, i64::MIN, locus_start);
                summary.flank_bases_after +=
                    count_overlap(reference_position, operation_end, locus_end, i64::MAX);
                reference_position = operation_end;
                read_position += length;
            }
            BAM_CINS => read_position += length,
            BAM_CDEL | BAM_CREF_SKIP => {
                reached_aligned_part = true;
                reference_position += i64::from(length);
            }
            _ => {}
        }
    }
    summary.reference_end = reference_position;
    summary
}

/// The end on the reference of a read's alignment (`computeAlignedEnd`, `MotifComposition.cpp:833-846`)
pub(crate) fn compute_aligned_end(read: &FullRead) -> i64 {
    let mut end = i64::from(read.s.pos);
    for &cigar_operation in &read.s.cigar {
        let operation = cigar_operation & BAM_CIGAR_MASK;
        if matches!(
            operation,
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF | BAM_CDEL | BAM_CREF_SKIP
        ) {
            end += i64::from(cigar_operation >> BAM_CIGAR_SHIFT);
        }
    }
    end
}

/// `isUsableAlignment` (`MotifComposition.cpp:848-851`)
fn is_usable_alignment(read: &FullRead) -> bool {
    !read.s.is_secondary_alignment && !read.s.is_supplementary_alignment
}

/// The fast path's rule: ignore reads with MAPQ <= 3 at loci whose reads usually map well (`hasUnusuallyLowMapq`,
/// `MotifComposition.cpp:853-854`)
fn has_unusually_low_mapq(read: &FullRead, average_mapq: f64) -> bool {
    read.s.mapq <= 3 && average_mapq >= 20.0
}

/// The frame offset, in the tract, of the first repeat unit of a tract whose first base stands for
/// `reference_position`, given that repeat units start at S + f + j k in the reference
/// (`computeOffsetFromReferenceFrame`, `MotifComposition.cpp:856-863`).
fn compute_offset_from_reference_frame(
    reference_position: i64,
    locus: &MotifCompositionLocus,
    frame_offset: i32,
) -> i32 {
    let motif_size = locus.catalog_motif.len() as i64;
    let offset = (locus.locus_start + i64::from(frame_offset) - reference_position) % motif_size;
    (if offset < 0 {
        offset + motif_size
    } else {
        offset
    }) as i32
}

/// A 12-mer of reference flank close to the locus that differs from the repeat sequence, used to find where a read's
/// repeat sequence ends and the flank begins (`FlankAnchorSequence`, `MotifComposition.cpp:865-873`).
#[derive(Debug, Clone)]
struct FlankAnchorSequence {
    sequence: Vec<u8>,
    /// Flank bases between the edge of the repeat sequence and the anchor
    distance_from_locus: i32,
}

const FLANK_ANCHOR_LENGTH: i32 = 12;

/// True if the anchor matches the sequence at `position` with at most `max_mismatches` mismatches
/// (`matchesAnchorAt`, `MotifComposition.cpp:875-884`).
fn matches_anchor_at(
    sequence: &[u8],
    position: i32,
    anchor: &FlankAnchorSequence,
    max_mismatches: i32,
) -> bool {
    let mut mismatches = 0;
    let mut index = 0;
    while index != FLANK_ANCHOR_LENGTH && mismatches <= max_mismatches {
        mismatches += i32::from(!bases_match(
            sequence[(position + index) as usize],
            anchor.sequence[index as usize],
        ));
        index += 1;
    }
    mismatches <= max_mismatches
}

/// The anchor of the reference flank next to the locus: the 12-mer closest to the locus, within its first 30 bases,
/// with at least 3 mismatches against every rotation of the catalog motif and of the accepted motifs, that the
/// reference does not also match (with one mismatch) closer to the locus (`findFlankAnchorSequence`,
/// `MotifComposition.cpp:886-958`). The flank is read away from the locus when `is_right_flank`, toward it otherwise.
fn find_flank_anchor_sequence(
    flank_reference_sequence: &[u8],
    is_right_flank: bool,
    catalog_motif: &[u8],
    accepted_motifs: &[Vec<u8>],
    reference_repeat_sequence: &[u8],
) -> Option<FlankAnchorSequence> {
    const MAX_ANCHOR_DISTANCE: i32 = 30 - FLANK_ANCHOR_LENGTH;
    const MIN_MISMATCHES_VS_MOTIF_ROTATIONS: usize = 3;
    let motifs: Vec<&[u8]> = std::iter::once(catalog_motif)
        .chain(accepted_motifs.iter().map(Vec::as_slice))
        .collect();
    let flank_length = flank_reference_sequence.len() as i32;
    for distance in 0..=MAX_ANCHOR_DISTANCE.min(flank_length - FLANK_ANCHOR_LENGTH) {
        let start = if is_right_flank {
            distance
        } else {
            flank_length - FLANK_ANCHOR_LENGTH - distance
        };
        let window =
            &flank_reference_sequence[start as usize..(start + FLANK_ANCHOR_LENGTH) as usize];
        if window.contains(&b'N') {
            continue;
        }
        let differs_from_motif_rotations = motifs.iter().all(|motif| {
            (0..motif.len()).all(|rotation| {
                (0..window.len())
                    .filter(|&index| {
                        !check_if_reference_base_matches_query_base(
                            motif[(rotation + index) % motif.len()],
                            window[index],
                        )
                    })
                    .count()
                    >= MIN_MISMATCHES_VS_MOTIF_ROTATIONS
            })
        });
        if !differs_from_motif_rotations {
            continue;
        }
        // Nor may it match, even with one mismatch, anywhere in the reference closer to the locus than its own place
        let anchor = FlankAnchorSequence {
            sequence: window.to_vec(),
            distance_from_locus: distance,
        };
        let reference: Vec<u8> = if is_right_flank {
            [reference_repeat_sequence, flank_reference_sequence].concat()
        } else {
            [flank_reference_sequence, reference_repeat_sequence].concat()
        };
        let mut positions_closer_to_locus = if is_right_flank {
            0..reference_repeat_sequence.len() as i32 + start
        } else {
            start + 1..reference.len() as i32 - FLANK_ANCHOR_LENGTH + 1
        };
        if !positions_closer_to_locus
            .any(|position| matches_anchor_at(&reference, position, &anchor, 1))
        {
            return Some(anchor);
        }
    }
    None
}

/// The new end of the tract [start, end) of `sequence`: where the right flank begins, if its anchor is found exactly;
/// the match nearest the tract's edge wins, and a match wholly past the end leaves it (`cutAtRightAnchor`,
/// `MotifComposition.cpp:960-988`).
fn cut_at_right_anchor(sequence: &[u8], start: i32, end: i32, anchor: &FlankAnchorSequence) -> i32 {
    let last_position =
        (end + anchor.distance_from_locus).min(sequence.len() as i32 - FLANK_ANCHOR_LENGTH);
    let mut position = last_position;
    while position >= start {
        if matches_anchor_at(sequence, position, anchor, 0) {
            return if position >= end {
                end
            } else {
                start.max(position - anchor.distance_from_locus)
            };
        }
        position -= 1;
    }
    end
}

/// The new start of the tract [start, end) of `sequence`: just past the left flank, if its anchor is found
/// (`cutAtLeftAnchor`, `MotifComposition.cpp:990-1004`).
fn cut_at_left_anchor(sequence: &[u8], start: i32, end: i32, anchor: &FlankAnchorSequence) -> i32 {
    let first_position = 0.max(start - FLANK_ANCHOR_LENGTH - anchor.distance_from_locus);
    let mut position = first_position;
    while position + FLANK_ANCHOR_LENGTH <= end {
        if matches_anchor_at(sequence, position, anchor, 0) {
            return if position + FLANK_ANCHOR_LENGTH <= start {
                start
            } else {
                end.min(position + FLANK_ANCHOR_LENGTH + anchor.distance_from_locus)
            };
        }
        position += 1;
    }
    start
}

/// The cut at the right anchor for an in-repeat read: at the first match in the read, that is, the farthest from its
/// right end (`cutAtRightAnchorInnermost`, `MotifComposition.cpp:1006-1022`).
fn cut_at_right_anchor_innermost(sequence: &[u8], anchor: &FlankAnchorSequence) -> i32 {
    let end = sequence.len() as i32;
    let mut position = 0;
    while position + FLANK_ANCHOR_LENGTH <= end {
        if matches_anchor_at(sequence, position, anchor, 0) {
            return 0.max(position - anchor.distance_from_locus);
        }
        position += 1;
    }
    end
}

/// The cut at the left anchor for an in-repeat read that was cut to `end` at the right anchor: at the last match before
/// `end` (`cutAtLeftAnchorInnermost`, `MotifComposition.cpp:1024-1034`).
fn cut_at_left_anchor_innermost(sequence: &[u8], end: i32, anchor: &FlankAnchorSequence) -> i32 {
    let mut position = end - FLANK_ANCHOR_LENGTH;
    while position >= 0 {
        if matches_anchor_at(sequence, position, anchor, 0) {
            return end.min(position + FLANK_ANCHOR_LENGTH + anchor.distance_from_locus);
        }
        position -= 1;
    }
    0
}

/// `MotifStats` (`MotifComposition.cpp:1040-1046`)
#[derive(Debug, Clone, Default)]
struct MotifStats {
    occurrences: i32,
    /// Occurrences in reads that are counted, that is, not in reads from a repeat in a flank
    occurrences_in_counted_reads: i32,
    /// For each position in the motif, the observations with a high-quality base there
    high_quality_base_counts: Vec<i32>,
}

/// `RepeatUnitLocation` (`MotifComposition.cpp:1048-1052`)
#[derive(Debug, Clone, Copy)]
struct RepeatUnitLocation {
    tract_index: usize,
    offset_within_repeat_tract: i32,
}

/// Motifs ordered most common first, ties by motif sequence (`orderByOccurrences`, `MotifComposition.cpp:1054-1072`)
fn order_by_occurrences(stats: &BTreeMap<Vec<u8>, MotifStats>) -> Vec<Vec<u8>> {
    let mut motifs: Vec<&Vec<u8>> = stats.keys().collect();
    motifs.sort_by(|left, right| {
        stats[*right]
            .occurrences
            .cmp(&stats[*left].occurrences)
            .then_with(|| left.cmp(right))
    });
    motifs.into_iter().cloned().collect()
}

/// `isMoreCommon` (`MotifComposition.cpp:1074-1077`)
fn is_more_common(
    occurrences: i32,
    motif: &[u8],
    other_occurrences: i32,
    other_motif: &[u8],
) -> bool {
    if other_occurrences != occurrences {
        other_occurrences > occurrences
    } else {
        other_motif < motif
    }
}

/// Positions where `motif` differs from its nearest more common motifs (`findDistinguishingPositions`,
/// `MotifComposition.cpp:1079-1123`).
fn find_distinguishing_positions(
    motif: &[u8],
    occurrences: i32,
    stats_for_accepted_motifs: &BTreeMap<Vec<u8>, MotifStats>,
) -> Vec<usize> {
    let mut fewest_differences = i32::MAX;
    let mut nearest: Vec<&[u8]> = Vec::new();
    for (other, other_stats) in stats_for_accepted_motifs {
        if other.as_slice() == motif
            || !is_more_common(occurrences, motif, other_stats.occurrences, other)
        {
            continue;
        }
        let differences = count_differences(motif, other);
        if differences < fewest_differences {
            fewest_differences = differences;
            nearest.clear();
        }
        if differences == fewest_differences {
            nearest.push(other);
        }
    }
    (0..motif.len())
        .filter(|&index| nearest.iter().any(|other| motif[index] != other[index]))
        .collect()
}

/// `hasHighQualityBasesAt` (`MotifComposition.cpp:1125-1129`)
fn has_high_quality_bases_at(bases: &[u8], start: i32, positions: &[usize]) -> bool {
    positions
        .iter()
        .all(|&position| is_high_quality_base(bases[start as usize + position]))
}

/// Whether the `length` bases at `start` are whole repeat units that each equal one of the motifs at every
/// high-quality base (`isMadeOfMotifsAtTheirHighQualityBases`, `MotifComposition.cpp:1131-1166`).
fn is_made_of_motifs_at_their_high_quality_bases(
    bases: &[u8],
    start: i32,
    length: i32,
    motifs: &[Vec<u8>],
) -> bool {
    let Some(first_motif) = motifs.first() else {
        return false;
    };
    let motif_size = first_motif.len() as i32;
    if length == 0 || length % motif_size != 0 {
        return false;
    }
    let mut unit_start = start;
    while unit_start != start + length {
        let unit_matches_a_motif = motifs.iter().any(|motif| {
            (0..motif_size as usize).all(|index| {
                let base = bases[unit_start as usize + index];
                !is_high_quality_base(base) || base == motif[index]
            })
        });
        if !unit_matches_a_motif {
            return false;
        }
        unit_start += motif_size;
    }
    true
}

/// `AcceptanceTest` (`MotifComposition.cpp:1168-1173`)
#[derive(Debug, Clone, Copy)]
struct AcceptanceTest {
    error_rate: f64,
    /// alpha_locus / n
    p_value_threshold: f64,
    /// max(minReadPairs, ceil(minReadPairFraction * N))
    min_read_pairs: i32,
}

/// `addRepeatUnitOccurrence` (`MotifComposition.cpp:1175-1185`)
fn add_repeat_unit_occurrence(
    stats: &mut MotifStats,
    tract: &RepeatTract,
    offset_within_repeat_tract: i32,
) {
    stats.occurrences += 1;
    stats.occurrences_in_counted_reads += i32::from(!tract.is_from_an_adjacent_repeat);
    for (index, count) in stats.high_quality_base_counts.iter_mut().enumerate() {
        *count += i32::from(is_high_quality_base(
            tract.bases[offset_within_repeat_tract as usize + index],
        ));
    }
}

/// `tallyLocations` (`MotifComposition.cpp:1187-1199`)
fn tally_locations(
    locations: &[RepeatUnitLocation],
    tracts: &[RepeatTract],
    motif_size: usize,
) -> MotifStats {
    let mut stats = MotifStats {
        high_quality_base_counts: vec![0; motif_size],
        ..MotifStats::default()
    };
    for location in locations {
        add_repeat_unit_occurrence(
            &mut stats,
            &tracts[location.tract_index],
            location.offset_within_repeat_tract,
        );
    }
    stats
}

/// The number of distinct read pairs that show `motif` at `locations` with high-quality bases wherever it differs from
/// its nearest more common accepted motifs (`countSupportingReadPairs`, `MotifComposition.cpp:1201-1219`).
fn count_supporting_read_pairs(
    motif: &[u8],
    locations: &[RepeatUnitLocation],
    stats_for_accepted_motifs: &BTreeMap<Vec<u8>, MotifStats>,
    tracts: &[RepeatTract],
) -> i32 {
    let distinguishing_positions =
        find_distinguishing_positions(motif, locations.len() as i32, stats_for_accepted_motifs);
    let mut read_pairs = BTreeSet::new();
    for location in locations {
        let tract = &tracts[location.tract_index];
        if has_high_quality_bases_at(
            &tract.bases,
            location.offset_within_repeat_tract,
            &distinguishing_positions,
        ) {
            read_pairs.insert(tract.read_pair_index);
        }
    }
    read_pairs.len() as i32
}

/// Tests the motif candidates in decreasing order of occurrences and adds the accepted ones to the accepted motifs'
/// stats (`acceptNewMotifs`, `MotifComposition.cpp:1221-1282`). The expected numbers of errors are summed in the order
/// of the accepted motifs' sequences (C++ sums them in `unordered_map` order, oracle patch P5).
fn accept_new_motifs(
    motif_candidates: &BTreeMap<Vec<u8>, Vec<RepeatUnitLocation>>,
    stats_for_accepted_motifs: &mut BTreeMap<Vec<u8>, MotifStats>,
    tracts: &[RepeatTract],
    test: &AcceptanceTest,
) -> Vec<Vec<u8>> {
    let mut order: Vec<(&Vec<u8>, &Vec<RepeatUnitLocation>)> = motif_candidates
        .iter()
        .filter(|(motif, locations)| {
            locations.len() as i32 >= test.min_read_pairs
                && !stats_for_accepted_motifs.contains_key(*motif)
        })
        .collect();
    order.sort_by(|left, right| {
        right
            .1
            .len()
            .cmp(&left.1.len())
            .then_with(|| left.0.cmp(right.0))
    });

    let mut accepted = Vec::new();
    for (motif_candidate, locations) in order {
        let count = count_supporting_read_pairs(
            motif_candidate,
            locations,
            stats_for_accepted_motifs,
            tracts,
        );
        if count < test.min_read_pairs {
            continue;
        }

        // Expected number of read pairs showing this motif candidate through a single high-quality sequencing error of
        // an accepted motif one base away from it
        let mut expected_errors = 0.0;
        for (accepted_motif, accepted_stats) in stats_for_accepted_motifs.iter() {
            if count_differences(motif_candidate, accepted_motif) != 1 {
                continue;
            }
            for (index, &accepted_base) in accepted_motif.iter().enumerate() {
                if accepted_base != motif_candidate[index] {
                    expected_errors += test.error_rate / 3.0
                        * f64::from(accepted_stats.high_quality_base_counts[index]);
                }
            }
        }
        if compute_poisson_upper_tail(expected_errors, count) >= test.p_value_threshold {
            continue;
        }

        stats_for_accepted_motifs
            .entry(motif_candidate.clone())
            .or_insert_with(|| tally_locations(locations, tracts, motif_candidate.len()));
        accepted.push(motif_candidate.clone());
    }
    accepted
}

/// `Tally` (`MotifComposition.cpp:1288-1303`)
#[derive(Debug, Clone, Copy)]
struct Tally {
    occurrences: i32,
    reads: i32,
    last_tract_index: i64,
}

impl Default for Tally {
    fn default() -> Self {
        Self {
            occurrences: 0,
            reads: 0,
            last_tract_index: -1,
        }
    }
}

impl Tally {
    fn add(&mut self, tract_index: usize) {
        self.occurrences += 1;
        if self.last_tract_index != tract_index as i64 {
            self.reads += 1;
            self.last_tract_index = tract_index as i64;
        }
    }
}

/// `GroupTallies` (`MotifComposition.cpp:1305-1316`)
#[derive(Debug, Clone)]
struct GroupTallies {
    /// Indexed by position in the final motif list
    motifs: Vec<Tally>,
    motif_pairs: BTreeMap<(usize, usize), Tally>,
    /// Indexed by position in the final motif list
    pairs_into_gap: Vec<i32>,
}

impl GroupTallies {
    fn new(motif_count: usize) -> Self {
        Self {
            motifs: vec![Tally::default(); motif_count],
            motif_pairs: BTreeMap::new(),
            pairs_into_gap: vec![0; motif_count],
        }
    }
}

/// `encodeCounts` (`MotifComposition.cpp:1318-1340`)
fn encode_counts(tallies: &GroupTallies, motif_ids: &[i32]) -> MotifCompositionCounts {
    let mut counts = MotifCompositionCounts::default();
    for (index, tally) in tallies.motifs.iter().enumerate() {
        if tally.occurrences > 0 {
            counts
                .motifs
                .insert(motif_ids[index], (tally.occurrences, tally.reads));
            if tallies.pairs_into_gap[index] > 0 {
                counts
                    .pairs_into_gap
                    .insert(motif_ids[index], tallies.pairs_into_gap[index]);
            }
        }
    }
    for (&(first, second), tally) in &tallies.motif_pairs {
        counts.motif_pairs.insert(
            (motif_ids[first], motif_ids[second]),
            (tally.occurrences, tally.reads),
        );
    }
    counts
}

/// Alleles 1 repeat unit apart get their own counts only if at least this many spanning reads are assigned to each (in
/// C++, they never do)
const MIN_SPANNING_READS_TO_TELL_CLOSE_ALLELES_APART: usize = 3;

/// The haplotype (1 or 2) of a call of 2 alleles with the same size that a tract matches with fewer high-quality
/// mismatches, or 0 when it matches them equally well or isn't anchored in a flank. The tract is laid along the
/// haplotypes from the edge of the repeat it is anchored at. A spanning tract is laid from both edges, and the better
/// fit counts, since it is shorter than the called size when the allele ends in a partial unit. Not in C++.
fn assign_to_haplotype(tract: &RepeatTract, haplotypes: [&[u8]; 2]) -> i32 {
    let length = haplotypes[0].len();
    if tract.bases.len() > length {
        return 0;
    }
    let is_spanning = tract.read_type == ReadType::Spanning;
    let starts_at_the_left_edge =
        is_spanning || (tract.starts_at_edge_of_repeat_sequence && tract.is_anchored_in_left_flank);
    let ends_at_the_right_edge =
        is_spanning || (tract.ends_at_edge_of_repeat_sequence && tract.is_anchored_in_right_flank);
    let [mismatches1, mismatches2] = haplotypes.map(|haplotype| {
        [
            starts_at_the_left_edge.then_some(0),
            ends_at_the_right_edge.then_some(length - tract.bases.len()),
        ]
        .into_iter()
        .flatten()
        .map(|offset| {
            tract
                .bases
                .iter()
                .zip(&haplotype[offset..])
                .filter(|&(&base, &expected_base)| {
                    is_high_quality_base(base) && expected_base != b'N' && base != expected_base
                })
                .count()
        })
        .min()
    });
    match mismatches1.cmp(&mismatches2) {
        std::cmp::Ordering::Less => 1,
        std::cmp::Ordering::Greater => 2,
        std::cmp::Ordering::Equal => 0,
    }
}

/// 0 = not assigned, 1 = shorter allele, 2 = longer allele (`assignToAllele`, `MotifComposition.cpp:1342-1378`). A
/// spanning read's size is rounded as in the call: down for the quick genotyper, and to the nearest unit for the full
/// one, which may call an allele that ends in a partial unit at the next whole unit (C++ always rounds it down). If that
/// is equally far from both alleles, as 3 units are from 2 and 4, the read is assigned to the allele that is closer in
/// bp.
fn assign_to_allele(
    tract: &RepeatTract,
    short_allele: i32,
    long_allele: i32,
    motif_size: i32,
    is_quick_call: bool,
) -> i32 {
    match tract.read_type {
        ReadType::Spanning => {
            let length = tract.allele_length_supported_by_this_read;
            let rounding = if is_quick_call { 0 } else { motif_size / 2 };
            let units = (length + rounding) / motif_size;
            let distances_in_units_and_bp =
                |allele: i32| ((units - allele).abs(), (length - allele * motif_size).abs());
            let is_close_to = |allele: i32| {
                f64::from((units - allele).abs()) <= 1f64.max(0.1 * f64::from(allele))
            };
            match distances_in_units_and_bp(short_allele)
                .cmp(&distances_in_units_and_bp(long_allele))
            {
                std::cmp::Ordering::Less if is_close_to(short_allele) => 1,
                std::cmp::Ordering::Greater if is_close_to(long_allele) => 2,
                _ => 0,
            }
        }
        ReadType::Flanking => {
            let units = tract.allele_length_supported_by_this_read / motif_size;
            if f64::from(units) > f64::from(short_allele) + 1f64.max(0.1 * f64::from(short_allele))
            {
                2
            } else {
                0
            }
        }
        ReadType::Repeat => {
            // All of the read's repeat sequence lies inside one allele, so a tract longer than the short allele comes
            // from the long one
            let tract_length = tract.bases.len() as i64;
            if i64::from(long_allele) * i64::from(motif_size) >= tract_length
                && i64::from(short_allele) * i64::from(motif_size) < tract_length
            {
                2
            } else {
                0
            }
        }
        ReadType::Other => 0,
    }
}

/// The fraction of positions whose base equals the base `lag` positions earlier, case-insensitively, where N never
/// matches (`computePeriodScore`, `MotifComposition.cpp:1382-1394`).
pub fn compute_period_score(sequence: &[u8], lag: i32) -> f64 {
    if lag <= 0 || sequence.len() as i64 <= i64::from(lag) {
        return 0.0;
    }
    let lag = lag as usize;
    let matches = (lag..sequence.len())
        .filter(|&index| bases_match(sequence[index], sequence[index - lag]))
        .count();
    matches as f64 / (sequence.len() - lag) as f64
}

/// True if the sequence repeats with a period of `motif_size` or of a whole number of motif lengths, beating every
/// proper divisor of the period by at least 0.1 (`passesPeriodTest`, `MotifComposition.cpp:1396-1439`; see
/// `locus/MotifComposition.hh:155-162`).
pub fn passes_period_test(sequence: &[u8], motif_size: i32, min_score: f64) -> bool {
    // The small tolerance keeps a margin of exactly 0.1 from failing on rounding
    const MIN_MARGIN_OVER_DIVISORS: f64 = 0.1 - 1e-9;
    // Scores by lag, computed once each: the periods tried share divisors
    let mut scores_by_lag: Vec<f64> = Vec::new();
    let mut compute_score_at_lag = |lag: i32| {
        let lag_index = lag as usize;
        if scores_by_lag.len() <= lag_index {
            scores_by_lag.resize(lag_index + 1, -1.0);
        }
        if scores_by_lag[lag_index] < 0.0 {
            scores_by_lag[lag_index] = compute_period_score(sequence, lag);
        }
        scores_by_lag[lag_index]
    };
    let tries_longer_periods = motif_size >= MIN_MOTIF_SIZE_FOR_LONGER_PERIODS;
    let mut period = motif_size;
    while period == motif_size
        || (tries_longer_periods && 3 * i64::from(period) <= sequence.len() as i64)
    {
        if period != motif_size
            && compute_score_at_lag(motif_size) < MIN_MOTIF_LENGTH_SCORE_FOR_LONGER_PERIODS
        {
            break;
        }
        let score = compute_score_at_lag(period);
        if score >= min_score
            && (1..period).all(|divisor| {
                period % divisor != 0
                    || score - compute_score_at_lag(divisor) >= MIN_MARGIN_OVER_DIVISORS
            })
        {
            return true;
        }
        period += motif_size;
    }
    false
}

/// The offset in [0, motif length) at which tiling the motif over the sequence gives the most exactly matching
/// windows, then the fewest mismatches over the other windows, then the smallest offset
/// (`computeReferenceRepeatSequenceFrame`, `MotifComposition.cpp:1441-1444`).
pub fn compute_reference_repeat_sequence_frame(sequence: &[u8], motif: &[u8]) -> i32 {
    compute_repeat_frame_within_sequence(sequence, motif, &[])
}

/// The number of soft-clipped bases to keep as repeat sequence, walking away from the aligned part: `sequence` is the
/// read, the clip is [clip_start, clip_end), and the aligned repeat bases next to it are [tract_start, clip_start) for
/// a clip on the right or [clip_end, tract_end) for a clip on the left (`computeSoftClipBasesToKeep`,
/// `MotifComposition.cpp:1446-1543`; see `locus/MotifComposition.hh:169-179`).
#[allow(clippy::too_many_arguments)]
pub fn compute_soft_clip_bases_to_keep(
    sequence: &[u8],
    tract_start: i32,
    clip_start: i32,
    clip_end: i32,
    tract_end: i32,
    clip_on_right: bool,
    motif_size: i32,
    min_score: f64,
) -> i32 {
    let clip_length = clip_end - clip_start;
    if clip_length <= 0 {
        return 0;
    }
    // Whether the clip base at `step` (counted away from the tract) equals the base `lag` positions back toward the
    // tract; None if that base lies past the far end of the tract
    let compare_step = |step: i32, lag: i32| {
        let position = if clip_on_right {
            clip_start + step
        } else {
            clip_end - 1 - step
        };
        let earlier_position = if clip_on_right {
            position - lag
        } else {
            position + lag
        };
        let is_comparable = if clip_on_right {
            earlier_position >= tract_start
        } else {
            earlier_position < tract_end
        };
        is_comparable.then(|| {
            bases_match(
                sequence[position as usize],
                sequence[earlier_position as usize],
            )
        })
    };
    // The number of clip bases kept when each is compared with the base `period` positions back. Every period uses
    // the motif length's window
    let window_size = (2 * motif_size).max(12);
    let count_bases_kept_with_period = |period: i32| {
        let mut window = vec![false; window_size as usize];
        let mut window_head = 0usize;
        let mut comparisons = 0;
        let mut matches_in_window = 0;
        let mut bases_through_last_match = 0;
        for step in 0..clip_length {
            let Some(is_match) = compare_step(step, period) else {
                continue;
            };
            if comparisons == window_size {
                matches_in_window -= i32::from(window[window_head]);
            } else {
                comparisons += 1;
            }
            window[window_head] = is_match;
            matches_in_window += i32::from(is_match);
            window_head = (window_head + 1) % window_size as usize;
            if is_match {
                bases_through_last_match = step + 1;
            }
            if comparisons == window_size
                && f64::from(matches_in_window) < min_score * f64::from(window_size)
            {
                return bases_through_last_match;
            }
        }
        // A clip too short to fill the window: drop trailing bases that do not continue the repeat sequence
        if comparisons > 0 && f64::from(matches_in_window) < min_score * f64::from(comparisons) {
            return bases_through_last_match;
        }
        clip_length
    };

    // The fraction of the clip bases in steps [first_step, last_step) that equal the base one motif length back
    let compute_motif_length_score_of_clip_bases = |first_step: i32, last_step: i32| {
        let mut comparisons = 0;
        let mut matches = 0;
        for step in first_step..last_step {
            if let Some(is_match) = compare_step(step, motif_size) {
                comparisons += 1;
                matches += i32::from(is_match);
            }
        }
        if comparisons == 0 {
            0.0
        } else {
            f64::from(matches) / f64::from(comparisons)
        }
    };

    // A period of several motif lengths, at most a third of the read length, is used only when it keeps more of the
    // clip than every shorter period by at least a whole period and a whole window, and when the bases it adds resemble
    // repeat units of the motif length
    let mut bases_to_keep = count_bases_kept_with_period(motif_size);
    let tries_longer_periods = motif_size >= MIN_MOTIF_SIZE_FOR_LONGER_PERIODS;
    let mut period = 2 * motif_size;
    while tries_longer_periods
        && bases_to_keep < clip_length
        && 3 * i64::from(period) <= sequence.len() as i64
    {
        let bases_kept_with_period = count_bases_kept_with_period(period);
        if bases_kept_with_period >= bases_to_keep + period.max(window_size)
            && compute_motif_length_score_of_clip_bases(bases_to_keep, bases_kept_with_period)
                >= MIN_MOTIF_LENGTH_SCORE_FOR_LONGER_PERIODS
        {
            bases_to_keep = bases_kept_with_period;
        }
        period += motif_size;
    }
    bases_to_keep
}

/// Splits a tract into repeat units and gaps (`splitIntoMotifs`, `MotifComposition.cpp:1545-1558`; see
/// `locus/MotifComposition.hh:198-228` for the rules). `accepted_motifs` are concrete upper-case motifs of the catalog
/// motif's length (an error otherwise), ordered most common first; `known_motifs` are the catalog's KnownMotifs as
/// returned by [`validate_known_motifs`].
#[allow(clippy::too_many_arguments)]
pub fn split_into_motifs(
    tract: &[u8],
    catalog_motif: &[u8],
    accepted_motifs: &[Vec<u8>],
    start_offset: i32,
    starts_at_edge_of_repeat_sequence: bool,
    ends_at_edge_of_repeat_sequence: bool,
    reference_end_partial_repeat_unit: Option<&[u8]>,
    known_motifs: &[Vec<u8>],
    keep_recurring_motif_candidates_unanchored_on_the_left: bool,
    keep_recurring_motif_candidates_unanchored_on_the_right: bool,
) -> Result<Vec<SequenceSubstring>> {
    let accepted_motifs = MotifList::new(accepted_motifs.to_vec(), catalog_motif.len())?;
    let mut sequence_substrings = Vec::new();
    split_tract(
        tract,
        &tract.to_ascii_uppercase(),
        catalog_motif,
        &accepted_motifs,
        &compute_canonical_rotations(known_motifs),
        &TractSplitOptions {
            start_offset,
            starts_at_edge_of_repeat_sequence,
            ends_at_edge_of_repeat_sequence,
            reference_end_partial_repeat_unit,
            keep_recurring_motif_candidates_unanchored_on_the_left,
            keep_recurring_motif_candidates_unanchored_on_the_right,
        },
        &BTreeSet::new(),
        &mut sequence_substrings,
    );
    Ok(sequence_substrings)
}

/// P(X >= count) for X ~ Poisson(mean), the regularized lower incomplete gamma function P(count, mean)
/// (`computePoissonUpperTail`, `MotifComposition.cpp:1560-1573`).
pub fn compute_poisson_upper_tail(mean: f64, count: i32) -> f64 {
    if count <= 0 {
        return 1.0;
    }
    if mean <= 0.0 {
        return 0.0;
    }
    gamma_p(f64::from(count), mean)
}

/// The repeat units of a repeat in a reference flank next to the locus: upper-case motif-length sequences that repeat
/// back to back at least 3 times, other than homopolymers, rotations of the catalog motif (via IUPAC codes) and
/// rotations of the catalog's KnownMotifs (`findAdjacentRepeatUnits`, `MotifComposition.cpp:1575-1610`).
pub fn find_adjacent_repeat_units<T: AsRef<[u8]>>(
    flank_sequence: &[u8],
    catalog_motif: &[u8],
    known_motifs: &[T],
) -> BTreeSet<Vec<u8>> {
    let motif_size = catalog_motif.len();
    let known_motif_rotations = compute_canonical_rotations(known_motifs);
    let catalog_motif_rotations: Vec<Vec<u8>> = (0..motif_size)
        .map(|rotation| [&catalog_motif[rotation..], &catalog_motif[..rotation]].concat())
        .collect();
    let is_a_rotation_of_the_catalog_motif = |unit: &[u8]| {
        catalog_motif_rotations
            .iter()
            .any(|rotation| count_mismatches(unit, rotation, 0) == 0)
    };

    let mut adjacent_repeat_units = BTreeSet::new();
    let upper_cased_flank = flank_sequence.to_ascii_uppercase();
    let flank_length = upper_cased_flank.len();
    let copies = MIN_ADJACENT_REPEAT_COPIES as usize;
    let mut offset = 0;
    while offset + copies * motif_size <= flank_length {
        let unit = &upper_cased_flank[offset..offset + motif_size];
        let repeats_back_to_back = !unit.contains(&b'N')
            && (1..copies)
                .all(|copy| &upper_cased_flank[offset + copy * motif_size..][..motif_size] == unit);
        if repeats_back_to_back
            && !is_homopolymer(unit, 0, motif_size)
            && !is_a_rotation_of_the_catalog_motif(unit)
            && !known_motif_rotations.contains(&compute_canonical_rotation(unit))
        {
            adjacent_repeat_units.insert(unit.to_vec());
        }
        offset += 1;
    }
    adjacent_repeat_units
}

/// True if, in some frame, at least 90% of the tract's whole motif-sized units made of high-quality bases (and at
/// least 3 of them) are adjacent repeat units (`isMadeOfAdjacentRepeatUnits`, `MotifComposition.cpp:1612-1639`).
pub fn is_made_of_adjacent_repeat_units(
    tract: &[u8],
    motif_size: i32,
    adjacent_repeat_units: &BTreeSet<Vec<u8>>,
) -> bool {
    if adjacent_repeat_units.is_empty() {
        return false;
    }
    let motif_size = motif_size as usize;
    for offset in 0..motif_size {
        let mut high_quality_unit_count = 0;
        let mut adjacent_repeat_unit_count = 0;
        let mut start = offset;
        while start + motif_size <= tract.len() {
            let unit = &tract[start..start + motif_size];
            if unit.iter().all(|&base| is_high_quality_base(base)) {
                high_quality_unit_count += 1;
                adjacent_repeat_unit_count += i32::from(adjacent_repeat_units.contains(unit));
            }
            start += motif_size;
        }
        if high_quality_unit_count >= MIN_ADJACENT_REPEAT_UNITS_IN_TRACT
            && f64::from(adjacent_repeat_unit_count)
                >= MIN_ADJACENT_REPEAT_UNIT_FRACTION * f64::from(high_quality_unit_count)
        {
            return true;
        }
    }
    false
}

/// The longest consecutive exact run of `motif` in any frame of `upper_tract`, and whether that run touches an
/// unanchored tract end (not `starts_at_edge` on the left, not `ends_at_edge` on the right)
/// (`findLongestPureRunInTract`, `MotifComposition.cpp:1641-1690`).
pub fn find_longest_pure_run_in_tract(
    upper_tract: &[u8],
    motif: &[u8],
    starts_at_edge: bool,
    ends_at_edge: bool,
) -> (i32, bool) {
    let n = upper_tract.len();
    let ms = motif.len();
    if n < ms || ms == 0 {
        return (0, false);
    }
    let mut best = 0;
    let mut best_trunc = false;
    for offset in 0..ms {
        let mut cur = 0;
        let mut cur_start = offset;
        let mut pos = offset;
        while pos + ms <= n {
            if &upper_tract[pos..pos + ms] == motif {
                if cur == 0 {
                    cur_start = pos;
                }
                cur += 1;
                // The run may continue past an untrusted tract end only if the fewer than ms bases between them could
                // be part of another copy of the motif: a suffix of the motif on the left, a prefix on the right
                let bases_after_run = n - (pos + ms);
                let touches_untrusted_left = !starts_at_edge
                    && cur_start < ms
                    && upper_tract[..cur_start] == motif[ms - cur_start..];
                let touches_untrusted_right = !ends_at_edge
                    && bases_after_run < ms
                    && upper_tract[pos + ms..] == motif[..bases_after_run];
                let trunc = touches_untrusted_left || touches_untrusted_right;
                if cur > best {
                    best = cur;
                    best_trunc = trunc;
                } else if cur == best {
                    best_trunc = best_trunc || trunc;
                }
            } else {
                cur = 0;
            }
            pos += ms;
        }
    }
    (best, best_trunc)
}

/// The catalog's KnownMotifs for a locus, in upper case and in the catalog's order, without the entries the
/// calculation cannot use: motifs whose length differs from the catalog motif's, motifs with bases other than A, C, G
/// and T, and repeats of an earlier entry, including rotations of it; each dropped entry is logged as a warning
/// (`validateKnownMotifs`, `MotifComposition.cpp:1696-1731`).
pub fn validate_known_motifs(
    known_motifs: &[String],
    motif_size: i32,
    locus_id: &str,
) -> Vec<String> {
    let mut selected = Vec::new();
    // Canonical rotation -> the entry as written in the catalog
    let mut selected_rotations: BTreeMap<Vec<u8>, &str> = BTreeMap::new();
    for known_motif in known_motifs {
        let motif = known_motif.to_ascii_uppercase();
        let problem = if motif.len() as i64 != i64::from(motif_size) {
            Some("its length differs from the LocusStructure motif's".to_string())
        } else if motif
            .bytes()
            .any(|base| !matches!(base, b'A' | b'C' | b'G' | b'T'))
        {
            Some("it has bases other than A, C, G and T".to_string())
        } else {
            match selected_rotations.entry(compute_canonical_rotation(motif.as_bytes())) {
                std::collections::btree_map::Entry::Occupied(entry) => {
                    Some(format!("it's already listed as '{}'", entry.get()))
                }
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(known_motif);
                    None
                }
            }
        };
        if let Some(problem) = problem {
            log::warn!(
                "Skipping KnownMotifs entry '{known_motif}' of locus {locus_id} because {problem}"
            );
            continue;
        }
        selected.push(motif);
    }
    selected
}

/// The fixed inputs of the tract splits in [`compute_motif_composition`].
struct SplitContext<'a> {
    catalog_motif: &'a [u8],
    reference_repeat_sequence: &'a [u8],
    frame_offset: i32,
    known_motif_rotations: &'a BTreeSet<Vec<u8>>,
    tracts: &'a [RepeatTract],
    tracts_upper_cased: &'a [Vec<u8>],
    /// The tracts of reads mapped to the locus come first; the in-repeat reads' tracts follow
    mapped_tract_count: usize,
    has_left_anchor: bool,
    has_right_anchor: bool,
    motif_candidates_that_recur_in_the_flanks: &'a BTreeSet<Vec<u8>>,
}

impl SplitContext<'_> {
    /// Splits the reference repeat sequence, both of whose ends are trusted, with the given motif list; returns the
    /// length of its trailing partial repeat unit.
    fn split_reference_repeat_sequence(
        &self,
        accepted_motifs: &MotifList,
        sequence_substrings: &mut Vec<SequenceSubstring>,
    ) -> i32 {
        split_tract(
            self.reference_repeat_sequence,
            self.reference_repeat_sequence,
            self.catalog_motif,
            accepted_motifs,
            self.known_motif_rotations,
            &TractSplitOptions {
                start_offset: self.frame_offset,
                starts_at_edge_of_repeat_sequence: true,
                ends_at_edge_of_repeat_sequence: true,
                reference_end_partial_repeat_unit: None,
                keep_recurring_motif_candidates_unanchored_on_the_left: true,
                keep_recurring_motif_candidates_unanchored_on_the_right: true,
            },
            &BTreeSet::new(),
            sequence_substrings,
        )
    }

    /// The partial repeat unit the reference repeat sequence ends with when split with the given motif list, which a
    /// read's tract ending at E should also end with (`computeReferenceEndPartialRepeatUnit`,
    /// `MotifComposition.cpp:1790-1802`)
    fn reference_end_partial_repeat_unit(&self, accepted_motifs: &MotifList) -> Vec<u8> {
        let mut reference_repeat_units = Vec::new();
        let partial_repeat_unit_length = self
            .split_reference_repeat_sequence(accepted_motifs, &mut reference_repeat_units)
            as usize;
        self.reference_repeat_sequence
            [self.reference_repeat_sequence.len() - partial_repeat_unit_length..]
            .to_vec()
    }

    /// The frame offset of a tract's first repeat unit (`startOffsetOf`, `MotifComposition.cpp:2208-2214`)
    fn start_offset_of(&self, tract_index: usize, motifs: &[Vec<u8>]) -> i32 {
        let tract = &self.tracts[tract_index];
        if tract.start_offset >= 0 {
            tract.start_offset
        } else {
            compute_repeat_frame_within_sequence(
                &self.tracts_upper_cased[tract_index],
                self.catalog_motif,
                motifs,
            )
        }
    }

    /// Splits a read's tract; motif candidates may be kept for recurring periodically only in reads mapped to the
    /// locus, toward a flank that has an anchor (`MotifComposition.cpp:2171-2176`)
    fn split_read_tract(
        &self,
        tract_index: usize,
        accepted_motifs: &MotifList,
        reference_end_partial_repeat_unit: &[u8],
        sequence_substrings: &mut Vec<SequenceSubstring>,
    ) -> i32 {
        let tract = &self.tracts[tract_index];
        let is_mapped_to_locus = tract_index < self.mapped_tract_count;
        split_tract(
            &tract.bases,
            &self.tracts_upper_cased[tract_index],
            self.catalog_motif,
            accepted_motifs,
            self.known_motif_rotations,
            &TractSplitOptions {
                start_offset: self.start_offset_of(tract_index, &accepted_motifs.motifs),
                starts_at_edge_of_repeat_sequence: tract.starts_at_edge_of_repeat_sequence,
                ends_at_edge_of_repeat_sequence: tract.ends_at_edge_of_repeat_sequence,
                reference_end_partial_repeat_unit: Some(reference_end_partial_repeat_unit),
                keep_recurring_motif_candidates_unanchored_on_the_left: is_mapped_to_locus
                    && self.has_left_anchor,
                keep_recurring_motif_candidates_unanchored_on_the_right: is_mapped_to_locus
                    && self.has_right_anchor,
            },
            self.motif_candidates_that_recur_in_the_flanks,
            sequence_substrings,
        )
    }
}

/// What motif discovery accumulates over the parses of [`compute_motif_composition`].
struct DiscoveryState {
    stats_for_accepted_motifs: BTreeMap<Vec<u8>, MotifStats>,
    motif_candidates: BTreeMap<Vec<u8>, Vec<RepeatUnitLocation>>,
    read_pair_has_repeat_units: Vec<bool>,
    read_pairs_with_repeat_units: i32,
    /// The canonical rotations of the KnownMotifs that neither the reference repeat sequence nor the reads have shown
    canonical_rotations_of_not_yet_seen_known_motifs: BTreeSet<Vec<u8>>,
    /// The KnownMotifs trusted from the reads, in the rotation the reads show
    known_motifs_in_reads: BTreeSet<Vec<u8>>,
    motif_count_for_bonferroni_correction: i32,
    motif_size: i32,
}

impl DiscoveryState {
    /// `makeAcceptanceTest` (`MotifComposition.cpp:2276-2286`)
    fn make_acceptance_test(&self) -> AcceptanceTest {
        AcceptanceTest {
            error_rate: BASE_ERROR_RATE,
            p_value_threshold: LOCUS_FALSE_POSITIVE_RATE
                / (3.0
                    * f64::from(self.motif_size)
                    * f64::from(self.motif_count_for_bonferroni_correction)),
            min_read_pairs: MIN_READ_PAIRS.max(
                (MIN_READ_PAIR_FRACTION * f64::from(self.read_pairs_with_repeat_units)).ceil()
                    as i32,
            ),
        }
    }

    /// Parses the tracts [first_tract, last_tract) with the given motif list and collects motif candidates
    /// (`parseForDiscovery`, `MotifComposition.cpp:2220-2258`)
    fn parse_for_discovery(
        &mut self,
        context: &SplitContext,
        first_tract: usize,
        last_tract: usize,
        motif_list: &MotifList,
        sequence_substrings: &mut Vec<SequenceSubstring>,
    ) {
        let reference_end_partial_repeat_unit =
            context.reference_end_partial_repeat_unit(motif_list);
        for tract_index in first_tract..last_tract {
            let tract = &context.tracts[tract_index];
            context.split_read_tract(
                tract_index,
                motif_list,
                &reference_end_partial_repeat_unit,
                sequence_substrings,
            );
            for sequence_substring in sequence_substrings.iter() {
                if sequence_substring.substring_type == SequenceSubstringType::Gap {
                    continue;
                }
                if !self.read_pair_has_repeat_units[tract.read_pair_index] {
                    self.read_pair_has_repeat_units[tract.read_pair_index] = true;
                    self.read_pairs_with_repeat_units += 1;
                }
                let offset = sequence_substring.offset_within_repeat_tract as usize;
                let motif = &context.tracts_upper_cased[tract_index]
                    [offset..offset + sequence_substring.length as usize];
                if sequence_substring.substring_type == SequenceSubstringType::AcceptedMotif {
                    // Every motif of the list has its stats
                    let stats = self
                        .stats_for_accepted_motifs
                        .entry(motif.to_vec())
                        .or_default();
                    add_repeat_unit_occurrence(
                        stats,
                        tract,
                        sequence_substring.offset_within_repeat_tract,
                    );
                } else {
                    self.motif_candidates
                        .entry(motif.to_vec())
                        .or_default()
                        .push(RepeatUnitLocation {
                            tract_index,
                            offset_within_repeat_tract: sequence_substring
                                .offset_within_repeat_tract,
                        });
                }
            }
        }
    }

    /// For each KnownMotif not seen yet, trusts the motif candidate among its rotations seen most often (ties: the
    /// alphabetically first) once it has the minimum read-pair support of a new motif
    /// (`trustMotifCandidatesThatMatchKnownMotifs`, `MotifComposition.cpp:2288-2327`)
    fn trust_motif_candidates_that_match_known_motifs(&mut self, tracts: &[RepeatTract]) {
        // Canonical rotation -> motif candidate
        let mut best: BTreeMap<Vec<u8>, &Vec<u8>> = BTreeMap::new();
        for (motif, locations) in &self.motif_candidates {
            let canonical = compute_canonical_rotation(motif);
            if !self
                .canonical_rotations_of_not_yet_seen_known_motifs
                .contains(&canonical)
            {
                continue;
            }
            match best.entry(canonical) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(motif);
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    let count = locations.len();
                    let best_count = self.motif_candidates[*entry.get()].len();
                    if count > best_count || (count == best_count && motif < *entry.get()) {
                        entry.insert(motif);
                    }
                }
            }
        }
        let best: Vec<(Vec<u8>, Vec<u8>)> = best
            .into_iter()
            .map(|(canonical, motif)| (canonical, motif.clone()))
            .collect();
        let min_read_pairs = self.make_acceptance_test().min_read_pairs;
        for (canonical, motif) in best {
            let locations = &self.motif_candidates[&motif];
            if count_supporting_read_pairs(
                &motif,
                locations,
                &self.stats_for_accepted_motifs,
                tracts,
            ) < min_read_pairs
            {
                continue;
            }
            // C++ `emplace`: a motif accepted as a new motif in pass 1 keeps its stats
            let stats = tally_locations(locations, tracts, self.motif_size as usize);
            self.stats_for_accepted_motifs
                .entry(motif.clone())
                .or_insert(stats);
            self.canonical_rotations_of_not_yet_seen_known_motifs
                .remove(&canonical);
            self.motif_candidates.remove(&motif);
            self.known_motifs_in_reads.insert(motif);
        }
    }
}

/// Computes the motif composition of one repeat variant from the reads EH holds for its locus; the reads are only
/// read. When `only_loci_with_non_ref_motifs` is set, returns None unless some counted motif does not occur in the
/// reference repeat sequence. `flank_length` is how far from the locus its reads were collected
/// (`--region-extension-length`). `haplotypes` are the consensus sequences of a full-genotyper call of 2 alleles with
/// the same size when they differ, and `is_quick_call` says whether the genotype is from the quick genotyper
/// (`computeMotifComposition`, `MotifComposition.cpp:1733-2729`, except that C++ also takes the read pairs of the
/// locus's off-target regions; see `locus/MotifComposition.hh:122-146`).
#[allow(clippy::too_many_arguments)]
pub fn compute_motif_composition(
    locus: &MotifCompositionLocus,
    flank_length: i64,
    read_pairs: &[&FullReadPair],
    genotype: Option<&RepeatGenotype>,
    only_loci_with_non_ref_motifs: bool,
    collect_read_run_evidence: bool,
    haplotypes: Option<[&[u8]; 2]>,
    is_quick_call: bool,
) -> Option<MotifComposition> {
    let catalog_motif = locus.catalog_motif.as_bytes();
    let motif_size = catalog_motif.len() as i32;
    let locus_start = locus.locus_start;
    let locus_end = locus.locus_end;
    let reference_repeat_sequence = locus.reference_repeat_sequence.as_bytes();
    let left_flank_sequence = locus.left_flank_sequence.as_bytes();
    let right_flank_sequence = locus.right_flank_sequence.as_bytes();
    let catalog_motif_is_concrete = check_if_nucleotide_reference_sequence(&locus.catalog_motif);
    let known_motif_rotations = compute_canonical_rotations(&locus.known_motifs);

    // --- Motifs from the reference repeat sequence: parse it, both of whose ends are trusted
    let frame_offset =
        compute_reference_repeat_sequence_frame(reference_repeat_sequence, catalog_motif);
    let mut stats_for_accepted_motifs: BTreeMap<Vec<u8>, MotifStats> = BTreeMap::new();
    let mut sequence_substrings = Vec::new();
    {
        let seed_motifs = if catalog_motif_is_concrete {
            vec![catalog_motif.to_vec()]
        } else {
            Vec::new()
        };
        let context = SplitContext {
            catalog_motif,
            reference_repeat_sequence,
            frame_offset,
            known_motif_rotations: &known_motif_rotations,
            tracts: &[],
            tracts_upper_cased: &[],
            mapped_tract_count: 0,
            has_left_anchor: false,
            has_right_anchor: false,
            motif_candidates_that_recur_in_the_flanks: &BTreeSet::new(),
        };
        context.split_reference_repeat_sequence(
            &MotifList::of_motif_size(seed_motifs),
            &mut sequence_substrings,
        );
        for sequence_substring in &sequence_substrings {
            if sequence_substring.substring_type != SequenceSubstringType::Gap {
                let offset = sequence_substring.offset_within_repeat_tract as usize;
                let motif =
                    &reference_repeat_sequence[offset..offset + sequence_substring.length as usize];
                stats_for_accepted_motifs
                    .entry(motif.to_vec())
                    .or_default()
                    .occurrences += 1;
            }
        }
        if catalog_motif_is_concrete {
            stats_for_accepted_motifs
                .entry(catalog_motif.to_vec())
                .or_default();
        }
    }
    // The set R' of motifs from the reference repeat sequence, and the same motifs sorted by how often the reference
    // repeat sequence has them, most common first. Those counts only set the order; the acceptance test's counts come
    // from the reads, so they are reset here.
    let mut motifs_from_reference_repeat_sequence: BTreeSet<Vec<u8>> = BTreeSet::new();
    let reference_motifs_sorted_by_frequency = order_by_occurrences(&stats_for_accepted_motifs);
    for (motif, stats) in stats_for_accepted_motifs.iter_mut() {
        motifs_from_reference_repeat_sequence.insert(motif.clone());
        stats.occurrences = 0;
        stats.high_quality_base_counts = vec![0; motif_size as usize];
    }

    let left_anchor = find_flank_anchor_sequence(
        left_flank_sequence,
        false,
        catalog_motif,
        &reference_motifs_sorted_by_frequency,
        reference_repeat_sequence,
    );
    let right_anchor = find_flank_anchor_sequence(
        right_flank_sequence,
        true,
        catalog_motif,
        &reference_motifs_sorted_by_frequency,
        reference_repeat_sequence,
    );

    // Repeat units of a repeat in each reference flank. A read anchored in one flank is judged against that flank's
    // units only; any other read, against the units of both.
    let left_flank_repeat_units =
        find_adjacent_repeat_units(left_flank_sequence, catalog_motif, &locus.known_motifs);
    let right_flank_repeat_units =
        find_adjacent_repeat_units(right_flank_sequence, catalog_motif, &locus.known_motifs);
    let both_flanks_repeat_units: BTreeSet<Vec<u8>> = left_flank_repeat_units
        .union(&right_flank_repeat_units)
        .cloned()
        .collect();
    let is_from_an_adjacent_repeat =
        |tract_bases: &[u8], is_anchored_in_left_flank: bool, is_anchored_in_right_flank: bool| {
            let units = if is_anchored_in_left_flank == is_anchored_in_right_flank {
                &both_flanks_repeat_units
            } else if is_anchored_in_left_flank {
                &left_flank_repeat_units
            } else {
                &right_flank_repeat_units
            };
            is_made_of_adjacent_repeat_units(tract_bases, motif_size, units)
        };

    // --- Collect the tracts: reads mapped to the locus first, then in-repeat reads
    let mut average_mapq = 0.0;
    let mut mapped_read_count = 0;
    for read_pair in read_pairs {
        for mate in [&read_pair.first_mate, &read_pair.second_mate]
            .into_iter()
            .flatten()
        {
            if mate.s.is_mapped {
                average_mapq += f64::from(mate.s.mapq);
                mapped_read_count += 1;
            }
        }
    }
    if mapped_read_count > 0 {
        average_mapq /= f64::from(mapped_read_count);
    }

    let anchor_distance = if locus.mean_fragment_length > 0 {
        i64::from(locus.mean_fragment_length)
    } else {
        flank_length
    };
    // True if the mate is on the forward strand and starts in the left flank, or on the reverse strand and ends in the
    // right flank, within anchor_distance of the locus, so that the pair's other read lies over the locus
    let is_mate_in_flank_with_partner_over_locus = |mate: &FullRead| {
        if !mate.s.is_mapped || mate.s.chrom_id != locus.contig_index || !is_usable_alignment(mate)
        {
            return false;
        }
        let mate_start = i64::from(mate.s.pos);
        let mate_end = compute_aligned_end(mate);
        if !mate.r.is_reversed() {
            return mate_start < locus_start
                && mate_end <= locus_end
                && locus_start - mate_start <= anchor_distance;
        }
        mate_end > locus_end && mate_start >= locus_start && mate_end - locus_end <= anchor_distance
    };

    // An in-repeat read can still hold some flank at either end: cuts the tract's bases at the first right anchor
    // match, then at the last left anchor match before it; false when nothing is left
    let cut_inrepeat_tract_at_flank_anchors = |tract_bases: &mut Vec<u8>| {
        let mut start = 0;
        let mut end = tract_bases.len() as i32;
        if let Some(anchor) = &right_anchor {
            end = cut_at_right_anchor_innermost(tract_bases, anchor);
        }
        if let Some(anchor) = &left_anchor {
            if end > start {
                start = cut_at_left_anchor_innermost(tract_bases, end, anchor);
            }
        }
        if end <= start {
            return false;
        }
        *tract_bases = tract_bases[start as usize..end as usize].to_vec();
        true
    };

    let mut tracts: Vec<RepeatTract> = Vec::new();
    let mut inrepeat_tracts: Vec<RepeatTract> = Vec::new();
    for (pair_index, read_pair) in read_pairs.iter().enumerate() {
        let first_mate = read_pair.first_mate.as_ref();
        let second_mate = read_pair.second_mate.as_ref();
        for (read, mate) in [(first_mate, second_mate), (second_mate, first_mate)] {
            let Some(read) = read else {
                continue;
            };
            if !is_usable_alignment(read) {
                continue;
            }
            let bases = read.r.sequence().as_bytes();
            let read_length = bases.len() as i32;
            let mate_is_anchored = mate.is_some_and(is_mate_in_flank_with_partner_over_locus);

            let mut tract = RepeatTract::new(pair_index, ReadType::Other);
            let mut tract_start = 0;
            let mut tract_end = 0;
            // True for a read that overlaps the locus or is soft-clipped toward it; such a read is never an in-repeat
            // read, even if it holds no repeat bases
            let mut is_placed_at_locus = false;

            if read.s.is_mapped && read.s.chrom_id == locus.contig_index && !read.s.cigar.is_empty()
            {
                let alignment = summarize_alignment(read, locus_start, locus_end, motif_size);
                let overlaps_locus =
                    alignment.reference_start < locus_end && alignment.reference_end > locus_start;
                if overlaps_locus {
                    is_placed_at_locus = true;
                    let tract_edges = &alignment.tract_edges;
                    // A soft clip may hold repeat sequence also when the alignment stops less than a repeat unit past
                    // the locus edge. The read is then not anchored in that flank.
                    let left_clip_may_be_repeat_sequence = alignment.left_clip_length > 0
                        && alignment.reference_start > locus_start - i64::from(motif_size);
                    let right_clip_may_be_repeat_sequence = alignment.right_clip_length > 0
                        && alignment.reference_end < locus_end + i64::from(motif_size);
                    if !left_clip_may_be_repeat_sequence && tract_edges.start >= 0 {
                        tract_start = tract_edges.start;
                        tract.starts_at_edge_of_repeat_sequence =
                            !tract_edges.starts_with_edge_insertion;
                        tract.starts_with_edge_insertion = tract_edges.starts_with_edge_insertion;
                        tract.start_offset = compute_offset_from_reference_frame(
                            tract_edges.reference_position_at_start,
                            locus,
                            frame_offset,
                        );
                    } else {
                        tract_start = alignment.left_clip_length;
                    }
                    if !right_clip_may_be_repeat_sequence && tract_edges.end >= 0 {
                        tract_end = tract_edges.end;
                        tract.ends_at_edge_of_repeat_sequence =
                            !tract_edges.ends_with_edge_insertion;
                        tract.ends_with_edge_insertion = tract_edges.ends_with_edge_insertion;
                    } else {
                        tract_end = read_length - alignment.right_clip_length;
                    }
                    if left_clip_may_be_repeat_sequence {
                        tract_start -= compute_soft_clip_bases_to_keep(
                            bases,
                            0,
                            0,
                            alignment.left_clip_length,
                            tract_end,
                            false,
                            motif_size,
                            MIN_SOFT_CLIP_PERIOD_SCORE,
                        );
                    }
                    if right_clip_may_be_repeat_sequence {
                        tract_end += compute_soft_clip_bases_to_keep(
                            bases,
                            tract_start,
                            tract_end,
                            read_length,
                            0,
                            true,
                            motif_size,
                            MIN_SOFT_CLIP_PERIOD_SCORE,
                        );
                    }

                    tract.is_anchored_in_left_flank = alignment.reference_start < locus_start
                        && !left_clip_may_be_repeat_sequence;
                    tract.is_anchored_in_right_flank =
                        alignment.reference_end > locus_end && !right_clip_may_be_repeat_sequence;
                    // A read whose clip may continue the repeat isn't anchored on that side, so it doesn't span the
                    // repeat even when it aligns 10 or more bases into that flank
                    let is_spanning = tract.is_anchored_in_left_flank
                        && tract.is_anchored_in_right_flank
                        && alignment.flank_bases_before >= MIN_FLANK_BASES
                        && alignment.flank_bases_after >= MIN_FLANK_BASES;
                    let is_inside =
                        !tract.is_anchored_in_left_flank && !tract.is_anchored_in_right_flank;
                    tract.read_type = if is_spanning {
                        ReadType::Spanning
                    } else if is_inside {
                        ReadType::Repeat
                    } else {
                        ReadType::Flanking
                    };
                    // a flanking read's length is set once its tract is cut at the flank anchors
                    if is_spanning {
                        tract.allele_length_supported_by_this_read = tract_edges.allele_length;
                    }
                    tract.has_whole_motif_insertion_just_left_of_the_repeat =
                        is_spanning && tract_edges.whole_motif_inserted_bases_left_of_tract > 0;
                    tract.has_whole_motif_insertion_just_right_of_the_repeat =
                        is_spanning && tract_edges.whole_motif_inserted_bases_right_of_tract > 0;
                } else if alignment.right_clip_length > 0
                    && alignment.reference_end <= locus_start
                    && alignment.reference_end > locus_start - i64::from(motif_size)
                {
                    // The aligned part ends in the left flank within k bases of the locus and is followed by a soft
                    // clip: skip the clip bases that stand for the rest of the flank, so the tract starts at S
                    is_placed_at_locus = true;
                    tract.is_anchored_in_left_flank = true;
                    tract_start = read_length - alignment.right_clip_length
                        + (locus_start - alignment.reference_end) as i32;
                    if tract_start < read_length {
                        tract_end = tract_start
                            + compute_soft_clip_bases_to_keep(
                                bases,
                                tract_start,
                                tract_start,
                                read_length,
                                0,
                                true,
                                motif_size,
                                MIN_SOFT_CLIP_PERIOD_SCORE,
                            );
                        tract.starts_at_edge_of_repeat_sequence = true;
                        tract.start_offset = frame_offset;
                        tract.read_type = ReadType::Flanking;
                    }
                } else if alignment.left_clip_length > 0
                    && alignment.reference_start >= locus_end
                    && alignment.reference_start < locus_end + i64::from(motif_size)
                {
                    // The mirror image: the aligned part starts in the right flank within k bases of E
                    is_placed_at_locus = true;
                    tract.is_anchored_in_right_flank = true;
                    tract_end =
                        alignment.left_clip_length - (alignment.reference_start - locus_end) as i32;
                    if tract_end > 0 {
                        tract_start = tract_end
                            - compute_soft_clip_bases_to_keep(
                                bases,
                                0,
                                0,
                                tract_end,
                                tract_end,
                                false,
                                motif_size,
                                MIN_SOFT_CLIP_PERIOD_SCORE,
                            );
                        tract.ends_at_edge_of_repeat_sequence = true;
                        tract.read_type = ReadType::Flanking;
                    }
                }
            }

            if is_placed_at_locus {
                // A tract can run past the locus into the flank; cut it where the flank's anchor appears. The cut is not
                // a trusted edge for new motifs.
                if let Some(anchor) = &right_anchor {
                    if tract_end > tract_start {
                        let cut_end = cut_at_right_anchor(bases, tract_start, tract_end, anchor);
                        if cut_end != tract_end {
                            tract_end = cut_end;
                            tract.ends_at_edge_of_repeat_sequence = false;
                            tract.ends_with_edge_insertion = false;
                            tract.ends_at_right_flank_anchor = true;
                        }
                    }
                }
                if let Some(anchor) = &left_anchor {
                    if tract_end > tract_start {
                        let cut_start = cut_at_left_anchor(bases, tract_start, tract_end, anchor);
                        if cut_start != tract_start {
                            tract_start = cut_start;
                            tract.starts_at_edge_of_repeat_sequence = false;
                            tract.starts_with_edge_insertion = false;
                            tract.starts_at_left_flank_anchor = true;
                            tract.start_offset = -1;
                        }
                    }
                }
                if tract.read_type == ReadType::Flanking {
                    tract.allele_length_supported_by_this_read = 0.max(tract_end - tract_start);
                }
                if tract_end <= tract_start {
                    // No repeat bases, for example an alignment that deletes the whole locus
                    continue;
                }
                // Low MAPQ is judged on the read itself, except for reads mapped inside the locus, whose placement is
                // ambiguous by nature: for those it is judged on an anchored mate, if there is one
                let mapq_read = if tract.read_type == ReadType::Repeat {
                    if mate_is_anchored {
                        mate
                    } else {
                        None
                    }
                } else {
                    Some(read)
                };
                if mapq_read
                    .is_some_and(|mapq_read| has_unusually_low_mapq(mapq_read, average_mapq))
                {
                    continue;
                }
                tract.bases = bases[tract_start as usize..tract_end as usize].to_vec();
                // A spanning read's repeat sequence lies between the two flanks, so it is the allele's, whatever its
                // repeat units
                tract.is_from_an_adjacent_repeat = tract.read_type != ReadType::Spanning
                    && is_from_an_adjacent_repeat(
                        &tract.bases,
                        tract.is_anchored_in_left_flank,
                        tract.is_anchored_in_right_flank,
                    );
                tracts.push(tract);
                continue;
            }

            // A read that BWA placed confidently near the locus, but not in it, came from where it was placed; it is
            // not an in-repeat read of this locus
            if read.s.is_mapped
                && read.s.chrom_id == locus.contig_index
                && read.s.mapq > 3
                && i64::from(read.s.pos) < locus_end + flank_length
                && compute_aligned_end(read) > locus_start - flank_length
            {
                continue;
            }

            // In-repeat read: made of repeat sequence and placed anywhere else. Its orientation comes from the
            // anchored mate: in a forward-reverse pair it comes from the strand opposite the mate.
            let Some(mate) = mate.filter(|_| mate_is_anchored) else {
                continue;
            };
            if has_unusually_low_mapq(mate, average_mapq)
                || !passes_period_test(bases, motif_size, MIN_INREPEAT_READ_PERIOD_SCORE)
            {
                continue;
            }
            tract.read_type = ReadType::Repeat;
            tract.bases = if mate.r.is_reversed() == read.r.is_reversed() {
                reverse_complement(read.r.sequence()).into_bytes()
            } else {
                bases.to_vec()
            };
            if cut_inrepeat_tract_at_flank_anchors(&mut tract.bases) {
                tract.is_from_an_adjacent_repeat =
                    is_from_an_adjacent_repeat(&tract.bases, false, false);
                inrepeat_tracts.push(tract);
            }
        }
    }

    let mapped_tract_count = tracts.len();
    tracts.append(&mut inrepeat_tracts);

    // Motif candidates that the recurrence rule never keeps: motif-length sequences whose bases recur exactly one and two
    // periods away within a reference flank, for a period of a whole number of motif lengths
    let mut motif_candidates_that_recur_in_the_flanks: BTreeSet<Vec<u8>> = BTreeSet::new();
    let k = motif_size as usize;
    for flank in [left_flank_sequence, right_flank_sequence] {
        let flank_length = flank.len();
        let mut period = k;
        while 2 * period + k <= flank_length {
            let mut offset = 0;
            while offset + 2 * period + k <= flank_length {
                let unit = &flank[offset..offset + k];
                if unit == &flank[offset + period..offset + period + k]
                    && unit == &flank[offset + 2 * period..offset + 2 * period + k]
                {
                    motif_candidates_that_recur_in_the_flanks.insert(unit.to_vec());
                }
                offset += 1;
            }
            period += k;
        }
    }

    let assign_to_allele_of = |tract: &RepeatTract, genotype: &RepeatGenotype| {
        assign_to_allele(
            tract,
            genotype.short_allele_size_in_units(),
            genotype.long_allele_size_in_units(),
            motif_size,
            is_quick_call,
        )
    };
    let is_heterozygous_with_distinct_alleles = genotype.is_some_and(|genotype| {
        match genotype.long_allele_size_in_units() - genotype.short_allele_size_in_units() {
            0 => false,
            1 => [1, 2].iter().all(|&allele| {
                let spanning_reads = tracts.iter().filter(|tract| {
                    tract.read_type == ReadType::Spanning
                        && assign_to_allele_of(tract, genotype) == allele
                });
                spanning_reads.count() >= MIN_SPANNING_READS_TO_TELL_CLOSE_ALLELES_APART
            }),
            _ => true,
        }
    });

    // --- Parse with a given motif list and collect motif candidates
    let tracts_upper_cased: Vec<Vec<u8>> = tracts
        .iter()
        .map(|tract| tract.bases.to_ascii_uppercase())
        .collect();
    let context = SplitContext {
        catalog_motif,
        reference_repeat_sequence,
        frame_offset,
        known_motif_rotations: &known_motif_rotations,
        tracts: &tracts,
        tracts_upper_cased: &tracts_upper_cased,
        mapped_tract_count,
        has_left_anchor: left_anchor.is_some(),
        has_right_anchor: right_anchor.is_some(),
        motif_candidates_that_recur_in_the_flanks: &motif_candidates_that_recur_in_the_flanks,
    };

    // A listed KnownMotif is found once one of its rotations is accepted: a motif from the reference repeat sequence,
    // or a motif candidate trusted from the reads
    let mut canonical_rotations_of_not_yet_seen_known_motifs = known_motif_rotations.clone();
    for motif in &motifs_from_reference_repeat_sequence {
        canonical_rotations_of_not_yet_seen_known_motifs.remove(&compute_canonical_rotation(motif));
    }
    // Bonferroni correction over a family fixed before looking at the reads: the one-base variants of the motifs from
    // the reference repeat sequence and of the listed motifs that are not rotations of one
    let motif_count_for_bonferroni_correction = 1.max(
        (motifs_from_reference_repeat_sequence.len()
            + canonical_rotations_of_not_yet_seen_known_motifs.len()) as i32,
    );
    let mut discovery = DiscoveryState {
        stats_for_accepted_motifs,
        motif_candidates: BTreeMap::new(),
        read_pair_has_repeat_units: vec![false; read_pairs.len()],
        read_pairs_with_repeat_units: 0,
        canonical_rotations_of_not_yet_seen_known_motifs,
        known_motifs_in_reads: BTreeSet::new(),
        motif_count_for_bonferroni_correction,
        motif_size,
    };

    // Pass 1: reads mapped to the locus, with the motifs from the reference repeat sequence as the accepted motifs
    discovery.parse_for_discovery(
        &context,
        0,
        mapped_tract_count,
        &MotifList::of_motif_size(reference_motifs_sorted_by_frequency),
        &mut sequence_substrings,
    );
    discovery.trust_motif_candidates_that_match_known_motifs(&tracts);
    if only_loci_with_non_ref_motifs
        && discovery.motif_candidates.is_empty()
        && discovery.known_motifs_in_reads.is_empty()
        && mapped_tract_count == tracts.len()
    {
        // Every repeat unit is a motif from the reference repeat sequence and there are no in-repeat reads
        return None;
    }
    let test = discovery.make_acceptance_test();
    let mut new_motifs = accept_new_motifs(
        &discovery.motif_candidates,
        &mut discovery.stats_for_accepted_motifs,
        &tracts,
        &test,
    );

    // In-repeat reads, parsed with the motifs accepted so far; their motif candidates are pooled with pass 1's
    if mapped_tract_count != tracts.len() {
        let motif_list =
            MotifList::of_motif_size(order_by_occurrences(&discovery.stats_for_accepted_motifs));
        discovery.parse_for_discovery(
            &context,
            mapped_tract_count,
            tracts.len(),
            &motif_list,
            &mut sequence_substrings,
        );
        discovery.trust_motif_candidates_that_match_known_motifs(&tracts);
        let test = discovery.make_acceptance_test();
        let more_new_motifs = accept_new_motifs(
            &discovery.motif_candidates,
            &mut discovery.stats_for_accepted_motifs,
            &tracts,
            &test,
        );
        new_motifs.extend(more_new_motifs);
    }
    let DiscoveryState {
        mut stats_for_accepted_motifs,
        known_motifs_in_reads,
        ..
    } = discovery;

    // --- Final motif list: merge the rotations of each new motif into the one closest to the catalog motif, and drop
    // new motifs that are rotations of a motif from the reference repeat sequence or of a known motif found in the reads
    {
        let rotations_of_accepted_motifs: BTreeSet<Vec<u8>> = motifs_from_reference_repeat_sequence
            .iter()
            .chain(&known_motifs_in_reads)
            .map(|motif| compute_canonical_rotation(motif))
            .collect();
        // Canonical rotation -> kept new motif
        let mut kept_rotation: BTreeMap<Vec<u8>, Vec<u8>> = BTreeMap::new();
        for motif in &new_motifs {
            let canonical = compute_canonical_rotation(motif);
            if rotations_of_accepted_motifs.contains(&canonical) {
                continue;
            }
            match kept_rotation.entry(canonical) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(motif.clone());
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    let mismatches = count_mismatches(motif, catalog_motif, motif_size);
                    let kept_mismatches = count_mismatches(entry.get(), catalog_motif, motif_size);
                    if mismatches < kept_mismatches
                        || (mismatches == kept_mismatches && motif < entry.get())
                    {
                        entry.insert(motif.clone());
                    }
                }
            }
        }
        let kept_new_motifs: BTreeSet<Vec<u8>> = kept_rotation.into_values().collect();
        stats_for_accepted_motifs.retain(|motif, _| {
            motifs_from_reference_repeat_sequence.contains(motif)
                || known_motifs_in_reads.contains(motif)
                || kept_new_motifs.contains(motif)
        });
        if only_loci_with_non_ref_motifs
            && kept_new_motifs.is_empty()
            && known_motifs_in_reads.is_empty()
        {
            return None;
        }
    }

    let final_motif_list =
        MotifList::of_motif_size(order_by_occurrences(&stats_for_accepted_motifs));
    let final_motifs = &final_motif_list.motifs;
    let final_motif_index: BTreeMap<&[u8], usize> = final_motifs
        .iter()
        .enumerate()
        .map(|(index, motif)| (motif.as_slice(), index))
        .collect();
    // Which motif is more common, and so which bases of a repeat unit must be high quality for it to count, is judged
    // from the reads that are counted
    for stats in stats_for_accepted_motifs.values_mut() {
        stats.occurrences = stats.occurrences_in_counted_reads;
    }
    let distinguishing_positions: Vec<Vec<usize>> = final_motifs
        .iter()
        .map(|motif| {
            find_distinguishing_positions(
                motif,
                stats_for_accepted_motifs[motif].occurrences,
                &stats_for_accepted_motifs,
            )
        })
        .collect();

    // --- Final parse and counting. A repeat unit counts only if it is on the final list and its bases are high
    // quality where it differs from its nearest more common motifs; anything else becomes a gap, which breaks pairs.
    let mut locus_tallies = GroupTallies::new(final_motifs.len());
    let mut allele1_tallies = GroupTallies::new(final_motifs.len());
    let mut allele2_tallies = GroupTallies::new(final_motifs.len());
    let mut allele_of_tract = vec![
        0;
        if collect_read_run_evidence {
            tracts.len()
        } else {
            0
        }
    ];
    let mut any_read_assigned = false;
    let reference_end_partial_repeat_unit =
        context.reference_end_partial_repeat_unit(&final_motif_list);
    for (tract_index, tract) in tracts.iter().enumerate() {
        if tract.is_from_an_adjacent_repeat {
            continue;
        }
        let trailing_partial_repeat_unit_length = context.split_read_tract(
            tract_index,
            &final_motif_list,
            &reference_end_partial_repeat_unit,
            &mut sequence_substrings,
        );

        let mut allele = 0;
        if let Some(genotype) = genotype.filter(|_| is_heterozygous_with_distinct_alleles) {
            allele = assign_to_allele_of(tract, genotype);
        } else if let Some(haplotypes) = haplotypes {
            allele = assign_to_haplotype(tract, haplotypes);
        }
        any_read_assigned = any_read_assigned || allele != 0;
        if collect_read_run_evidence {
            allele_of_tract[tract_index] = allele;
        }
        if log::log_enabled!(log::Level::Debug) {
            // In-repeat reads come after the reads mapped to the locus
            let kind_name = match tract.read_type {
                ReadType::Spanning => "spanning",
                ReadType::Flanking => "flanking",
                _ if tract_index < mapped_tract_count => "inside",
                _ => "inrepeat",
            };
            let mut encoding = String::new();
            for sequence_substring in &sequence_substrings {
                let offset = sequence_substring.offset_within_repeat_tract as usize;
                let substring = String::from_utf8_lossy(
                    &tract.bases[offset..offset + sequence_substring.length as usize],
                );
                if sequence_substring.substring_type == SequenceSubstringType::AcceptedMotif {
                    encoding.push_str(&substring);
                } else {
                    encoding.push('(');
                    encoding.push_str(&substring);
                    encoding.push(')');
                }
                encoding.push(' ');
            }
            log::debug!(
                "MotifComposition {}:{}-{} read pair {} {} allele {}: {}",
                locus.contig_index,
                locus_start,
                locus_end,
                tract.read_pair_index,
                kind_name,
                allele,
                encoding
            );
        }

        let mut previous_motif: Option<usize> = None;
        let tract_length = tract.bases.len() as i32;
        for sequence_substring in &sequence_substrings {
            let mut motif = None;
            let mut is_low_quality_drop = false;
            let offset = sequence_substring.offset_within_repeat_tract as usize;
            if sequence_substring.substring_type == SequenceSubstringType::AcceptedMotif {
                let index = final_motif_index[&tracts_upper_cased[tract_index]
                    [offset..offset + sequence_substring.length as usize]];
                if has_high_quality_bases_at(
                    &tract.bases,
                    sequence_substring.offset_within_repeat_tract,
                    &distinguishing_positions[index],
                ) {
                    motif = Some(index);
                } else {
                    is_low_quality_drop = true;
                }
            } else {
                // Units that were not accepted only because of their low-quality bases are not a break either
                is_low_quality_drop = is_made_of_motifs_at_their_high_quality_bases(
                    &tract.bases,
                    sequence_substring.offset_within_repeat_tract,
                    sequence_substring.length,
                    final_motifs,
                );
            }
            let allele_tallies = match allele {
                1 => Some(&mut allele1_tallies),
                2 => Some(&mut allele2_tallies),
                _ => None,
            };
            let Some(motif) = motif else {
                // A trailing partial repeat unit at the end of a tract is normal, not a break in a pure repeat run
                let is_trailing_partial_repeat_unit = sequence_substring.substring_type
                    == SequenceSubstringType::Gap
                    && trailing_partial_repeat_unit_length > 0
                    && sequence_substring.offset_within_repeat_tract
                        == tract_length - trailing_partial_repeat_unit_length
                    && sequence_substring.length == trailing_partial_repeat_unit_length;
                if let Some(previous) = previous_motif {
                    if !is_low_quality_drop && !is_trailing_partial_repeat_unit {
                        locus_tallies.pairs_into_gap[previous] += 1;
                        if let Some(tallies) = allele_tallies {
                            tallies.pairs_into_gap[previous] += 1;
                        }
                    }
                }
                previous_motif = None;
                continue;
            };
            for tallies in std::iter::once(&mut locus_tallies).chain(allele_tallies) {
                tallies.motifs[motif].add(tract_index);
                if let Some(previous) = previous_motif {
                    tallies
                        .motif_pairs
                        .entry((previous, motif))
                        .or_default()
                        .add(tract_index);
                }
            }
            previous_motif = Some(motif);
        }
    }

    // --- Motif IDs: numbered from 1 by locus-wide occurrences, highest first (ties: motif sequence). Motifs never
    // counted get no ID.
    let mut counted_motifs: Vec<usize> = (0..final_motifs.len())
        .filter(|&index| locus_tallies.motifs[index].occurrences > 0)
        .collect();
    counted_motifs.sort_by(|&left, &right| {
        locus_tallies.motifs[right]
            .occurrences
            .cmp(&locus_tallies.motifs[left].occurrences)
            .then_with(|| final_motifs[left].cmp(&final_motifs[right]))
    });

    // Which motifs the reference repeat sequence has depends on the motif list the splitter uses, so split it again
    // with the final list: a motif found there is a motif from the reference repeat sequence, not a new motif
    context.split_reference_repeat_sequence(&final_motif_list, &mut sequence_substrings);
    for sequence_substring in &sequence_substrings {
        if sequence_substring.substring_type != SequenceSubstringType::Gap {
            let offset = sequence_substring.offset_within_repeat_tract as usize;
            motifs_from_reference_repeat_sequence.insert(
                reference_repeat_sequence[offset..offset + sequence_substring.length as usize]
                    .to_vec(),
            );
        }
    }

    let mut composition = MotifComposition::default();
    let mut motif_ids = vec![0; final_motifs.len()];
    let mut has_repeat_unit_not_in_reference_repeat_sequence = false;
    for (rank, &index) in counted_motifs.iter().enumerate() {
        let motif = &final_motifs[index];
        motif_ids[index] = rank as i32 + 1;
        composition
            .motifs
            .push(String::from_utf8_lossy(motif).into_owned());
        has_repeat_unit_not_in_reference_repeat_sequence =
            has_repeat_unit_not_in_reference_repeat_sequence
                || !motifs_from_reference_repeat_sequence.contains(motif);
    }
    if only_loci_with_non_ref_motifs && !has_repeat_unit_not_in_reference_repeat_sequence {
        return None;
    }

    composition.locus = encode_counts(&locus_tallies, &motif_ids);
    if any_read_assigned {
        composition.has_allele_blocks = true;
        composition.allele1 = encode_counts(&allele1_tallies, &motif_ids);
        composition.allele2 = encode_counts(&allele2_tallies, &motif_ids);
    }

    if collect_read_run_evidence {
        add_read_run_evidence(
            &mut composition,
            genotype,
            &tracts,
            &tracts_upper_cased,
            &allele_of_tract,
        );
    }
    Some(composition)
}

/// The most common base at each position of a group's complete spanning tracts (a low-quality base counts as 1/5 of a
/// vote), if they show a single allele: at least 80% of them, and at least 3, have the same length, which is less than
/// a repeat unit from each of the group's called sizes, and no position has a second high-quality base in at least 2 of
/// them and at least 25% (which would show two alleles of the same size). The group can have two called sizes because
/// the full genotyper may call one allele that ends in a partial unit as two alleles 1 unit apart. Not in C++.
fn consensus_of_spanning_tracts(
    tracts: &[&[u8]],
    called_sizes: [i32; 2],
    motif_size: i32,
) -> Option<Vec<u8>> {
    let mut tracts_by_length: BTreeMap<usize, Vec<&[u8]>> = BTreeMap::new();
    for tract in tracts {
        tracts_by_length.entry(tract.len()).or_default().push(tract);
    }
    let (length, tracts_of_the_length) = tracts_by_length
        .into_iter()
        .find(|(_, tracts_of_the_length)| tracts_of_the_length.len() * 5 >= tracts.len() * 4)?;
    let fits_the_call = called_sizes
        .iter()
        .all(|size| (length as i32 - size * motif_size).abs() < motif_size);
    if tracts_of_the_length.len() < 3 || !fits_the_call {
        return None;
    }
    let shows_two_alleles = |position: usize| {
        let (high_quality_bases, second_most_common) =
            count_high_quality_bases(tracts_of_the_length.iter().map(|tract| tract[position]));
        second_most_common >= 2 && second_most_common * 4 >= high_quality_bases
    };
    if (0..length).any(shows_two_alleles) {
        return None;
    }
    let consensus_base = |position: usize| {
        let mut votes = PositionVotes::default();
        for tract in &tracts_of_the_length {
            let base = tract[position];
            votes.add_vote(base, if base.is_ascii_uppercase() { 1.0 } else { 0.2 });
        }
        votes.consensus_base()
    };
    Some((0..length).map(consensus_base).collect())
}

/// The per-motif pure-run evidence of the groups of reads: the whole locus (0) and, when the alleles have their own
/// counts, each allele with a counted motif (1 and 2, numbered as in `allele_of_tract`)
/// (`MotifComposition.cpp:2604-2727`).
fn add_read_run_evidence(
    composition: &mut MotifComposition,
    genotype: Option<&RepeatGenotype>,
    tracts: &[RepeatTract],
    tracts_upper_cased: &[Vec<u8>],
    allele_of_tract: &[i32],
) {
    let has_group = [
        true,
        composition.has_allele_blocks && !composition.allele1.motifs.is_empty(),
        composition.has_allele_blocks && !composition.allele2.motifs.is_empty(),
    ];
    // The groups a tract's read belongs to: the locus, and its allele if it was assigned one
    let is_in_group = |tract_index: usize, group: usize| {
        group == 0 || group as i32 == allele_of_tract[tract_index]
    };
    #[derive(Default, Clone, Copy)]
    struct GroupReadCounts {
        reads: i32,
        spanning_reads: i32,
        reads_with_boundary_insertions: i32,
    }
    let mut read_counts_by_group = [GroupReadCounts::default(); 3];
    // A tract edge is a trusted end of a pure run only where it is an edge of the repeat sequence (with or without a
    // whole-motif insertion placed on it) next to a flank the read reaches into, or where the read shows the flank's
    // anchor, and no whole-motif insertion sits just outside that edge
    let mut tract_start_is_trusted = vec![false; tracts.len()];
    let mut tract_end_is_trusted = vec![false; tracts.len()];
    let mut tract_is_complete_spanning = vec![false; tracts.len()];
    for (tract_index, tract) in tracts.iter().enumerate() {
        if tract.is_from_an_adjacent_repeat {
            continue;
        }
        let has_boundary_insertions = tract.has_whole_motif_insertion_just_left_of_the_repeat
            || tract.has_whole_motif_insertion_just_right_of_the_repeat;
        tract_start_is_trusted[tract_index] = (((tract.starts_at_edge_of_repeat_sequence
            || tract.starts_with_edge_insertion)
            && tract.is_anchored_in_left_flank)
            || tract.starts_at_left_flank_anchor)
            && !tract.has_whole_motif_insertion_just_left_of_the_repeat;
        tract_end_is_trusted[tract_index] = (((tract.ends_at_edge_of_repeat_sequence
            || tract.ends_with_edge_insertion)
            && tract.is_anchored_in_right_flank)
            || tract.ends_at_right_flank_anchor)
            && !tract.has_whole_motif_insertion_just_right_of_the_repeat;
        // A flank's anchor in the read shows more flank bases than a spanning read needs, so a read cut at one spans
        // the allele even when its alignment put some of those flank bases on the locus
        let is_complete_spanning = (tract.read_type == ReadType::Spanning
            || tract.starts_at_left_flank_anchor
            || tract.ends_at_right_flank_anchor)
            && tract_start_is_trusted[tract_index]
            && tract_end_is_trusted[tract_index];
        tract_is_complete_spanning[tract_index] = is_complete_spanning;
        for (group, counts) in read_counts_by_group.iter_mut().enumerate() {
            if is_in_group(tract_index, group) {
                counts.reads += 1;
                counts.spanning_reads += i32::from(is_complete_spanning);
                counts.reads_with_boundary_insertions += i32::from(has_boundary_insertions);
            }
        }
    }
    for group in 0..3 {
        if has_group[group] {
            counts_of_group(composition, group).has_unincorporated_boundary_insertions =
                read_counts_by_group[group].reads_with_boundary_insertions >= 2;
        }
    }

    // The reads of a locus with allele blocks don't show a single allele
    let spanning_consensus_by_group = [0, 1, 2].map(|group| {
        let genotype = genotype
            .filter(|_| has_group[group] && (group == 0) != composition.has_allele_blocks)?;
        let short_allele = genotype.short_allele_size_in_units();
        let long_allele = genotype.long_allele_size_in_units();
        let spanning_tracts: Vec<&[u8]> = tracts
            .iter()
            .enumerate()
            .filter(|&(index, _)| tract_is_complete_spanning[index] && is_in_group(index, group))
            .map(|(_, tract)| tract.bases.as_slice())
            .collect();
        consensus_of_spanning_tracts(
            &spanning_tracts,
            match group {
                0 => [short_allele, long_allele],
                1 => [short_allele; 2],
                _ => [long_allele; 2],
            },
            genotype.repeat_unit_len(),
        )
    });

    for rank in 0..composition.motifs.len() {
        let motif_id = rank as i32 + 1;
        let motif = composition.motifs[rank].as_bytes().to_vec();
        let mut evidence_by_group: [Option<MotifReadRunEvidence>; 3] = Default::default();
        for group in 0..3 {
            if has_group[group] {
                evidence_by_group[group] = Some(MotifReadRunEvidence {
                    total_reads_in_group: read_counts_by_group[group].reads,
                    total_spanning_reads_in_group: read_counts_by_group[group].spanning_reads,
                    run_in_spanning_consensus: spanning_consensus_by_group[group].as_ref().map(
                        |consensus| find_longest_pure_run_in_tract(consensus, &motif, true, true).0,
                    ),
                    ..MotifReadRunEvidence::default()
                });
            }
        }
        for (tract_index, tract) in tracts.iter().enumerate() {
            if tract.is_from_an_adjacent_repeat {
                continue;
            }
            let (run, is_truncated) = find_longest_pure_run_in_tract(
                &tracts_upper_cased[tract_index],
                &motif,
                tract_start_is_trusted[tract_index],
                tract_end_is_trusted[tract_index],
            );
            if run <= 0 {
                continue;
            }
            for (group, evidence) in evidence_by_group.iter_mut().enumerate() {
                let Some(evidence) = evidence
                    .as_mut()
                    .filter(|_| is_in_group(tract_index, group))
                else {
                    continue;
                };
                evidence.max_run_per_read.push(run);
                if tract_is_complete_spanning[tract_index] {
                    evidence.spanning_max_run_per_read.push(run);
                }
                if is_truncated {
                    evidence.max_truncated_run_per_read.push(run);
                }
            }
        }
        for (group, evidence) in evidence_by_group.into_iter().enumerate() {
            let Some(mut evidence) = evidence else {
                continue;
            };
            evidence
                .max_run_per_read
                .sort_by(|left, right| right.cmp(left));
            evidence
                .spanning_max_run_per_read
                .sort_by(|left, right| right.cmp(left));
            evidence
                .max_truncated_run_per_read
                .sort_by(|left, right| right.cmp(left));
            counts_of_group(composition, group)
                .read_run_evidence
                .insert(motif_id, evidence);
        }
    }
}

/// The counts of a group: the locus (0), allele 1 (1) or allele 2 (2)
fn counts_of_group(
    composition: &mut MotifComposition,
    group: usize,
) -> &mut MotifCompositionCounts {
    match group {
        0 => &mut composition.locus,
        1 => &mut composition.allele1,
        _ => &mut composition.allele2,
    }
}

#[cfg(test)]
#[path = "motif_composition_tests.rs"]
mod tests;
