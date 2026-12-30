//! SNVs and indels in the flanks of a locus, phased with the repeat alleles by the reads themselves (port of
//! `reviewer/FlankingVariantsByAllele.{hh,cpp}`).
//!
//! A read pair shows the allele of a variant (REF, ALT or another one) that either of its reads shows, so overlapping
//! reads of one pair count once; a pair whose reads show different alleles isn't counted. C++ doesn't look for another
//! allele, so there such a pair counts for the REF or ALT allele that one of its reads shows.
//!
//! REViewer picks a path by fragment length for the read pairs that score equally well on both paths, which include
//! pairs that lie entirely in a flank and pairs with one read in each flank. That pick is not used, because it is close
//! to random when the two alleles differ by less than the spread of fragment lengths. Instead, these pairs are phased by
//! the alleles (REF or ALT) that they show of variants that are on only one of the two haplotypes, and are left out if
//! they show none. When all repeats are homozygous or hemizygous there is only one haplotype and every read pair counts.
//!
//! C++ merges SNVs that are further apart, doesn't phase these pairs, has no minimum percentage of read pairs that show
//! the ALT allele, treats reads with many variants like the others, compares only one base to tell whether an indel at
//! the edge of a flank could be in the repeat, and doesn't look for variants at loci with several repeats.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use graphtools::graphutils::base_matching::check_if_reference_base_matches_query_base;
use graphtools::{Graph, GraphAlignment, NodeId, Operation, OperationType, Path};

use crate::core::genomic_region::GenomicRegion;
use crate::locus::flanking_variants::{
    AlleleFlankingVariants, FlankingVariant, FlankingVariantReadCounts,
};
use crate::reviewer::aligns::{FragAssignment, FragById, FragPathAlignsById, ReadWithAlign};

/// A variant is listed when at least this many read pairs (fragments) of one haplotype show its ALT allele, and they are
/// at least [`MIN_PERCENT_ALT_FRAGMENTS`] of the haplotype's read pairs that show an allele there or have a read over it
/// with more than [`MAX_VARIANTS_OF_READ`]. Overlapping mates of the same fragment are counted once so a single fragment
/// with a PCR/library error cannot pass the threshold by itself, and overlapping mates that show different alleles
/// aren't counted (`reviewer/FlankingVariantsByAllele.hh:54`).
pub const MIN_ALT_FRAGMENTS_TO_LIST_FLANKING_VARIANT: i32 = 2;

/// See [`MIN_ALT_FRAGMENTS_TO_LIST_FLANKING_VARIANT`]
const MIN_PERCENT_ALT_FRAGMENTS: i32 = 50;

/// The same where the only haplotype stands for two with the same repeat alleles: a variant on one of them is in about
/// half of the read pairs
const MIN_PERCENT_ALT_FRAGMENTS_OF_TWO_HAPLOTYPES: i32 = 25;

/// A read with more variants than this in the flanks can be from another copy of the sequence, or be misaligned at a
/// large indel. It isn't used to find or phase variants and isn't in their read counts, but makes it harder for each
/// variant that it covers to be listed, like a read that shows another allele: next to a large indel, the few reads
/// whose ends are misaligned in the same way would otherwise be enough for a variant.
const MAX_VARIANTS_OF_READ: usize = 3;

/// A variant is used to phase read pairs if at least this many pairs of one haplotype show its ALT allele, at least as
/// many of the other one its REF allele, and there are this many times fewer pairs that show anything else
const MIN_FRAGMENTS_OF_EACH_HAPLOTYPE_TO_PHASE_BY_VARIANT: i32 = 2;
const MIN_RATIO_OF_FRAGMENTS_TO_PHASE_BY_VARIANT: i32 = 10;

/// The haplotype region extends to the outermost flank positions covered by at least this many fragments of the
/// haplotype (`reviewer/FlankingVariantsByAllele.hh:57`).
pub const MIN_FRAGMENTS_TO_COVER_FLANK_POSITION: i32 = 2;

/// A read's differences from the reference that are less than this many bases apart (2 SNVs at offsets 10 and 14 are 4
/// bases apart) are merged into one variant: the reference stretch they cover with the read's sequence in its place
/// (`reviewer/FlankingVariantsByAllele.hh:63`). SNVs without an indel next to them are merged only if they are at most
/// [`MAX_DISTANCE_BETWEEN_MERGED_SNVS`] bases apart.
pub const MERGE_DIFFERENCES_CLOSER_THAN: i32 = 5;

/// See [`MERGE_DIFFERENCES_CLOSER_THAN`]
const MAX_DISTANCE_BETWEEN_MERGED_SNVS: i32 = 2;

/// Recorded at the repeat position next to a flank when a read aligns across the boundary between that flank and the
/// repeat, so that an insertion at the boundary can be checked against reads that cross it. It is never a REF base.
const BASE_ALIGNED_OUTSIDE_FLANK: u8 = b'*';

fn is_upper_case_nucleotide(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

fn are_all_upper_case_nucleotides(bases: &[u8]) -> bool {
    !bases.is_empty() && bases.iter().all(|&base| is_upper_case_nucleotide(base))
}

/// Bytes of upper-case nucleotides as a string
fn to_string(bases: &[u8]) -> String {
    String::from_utf8_lossy(bases).into_owned()
}

/// `std::string::substr(pos, len)` with the length clamped to the end
fn substr(bytes: &[u8], pos: usize, len: usize) -> &[u8] {
    &bytes[pos..pos + len.min(bytes.len() - pos)]
}

/// `reviewer/FlankingVariantsByAllele.cpp:49-58`
struct Flank {
    node: NodeId,
    /// Reference sequence of the flank, upper case
    sequence: Vec<u8>,
    region: GenomicRegion,
    is_right_flank: bool,
    /// The reference base just before the flank; 'N' when unknown, as it always is for the left flank
    reference_base_before_flank: u8,
    /// The motif of the repeat next to the flank
    repeat_motif: Vec<u8>,
}

/// The positions a read must align, with nothing inserted between them, to show a variant's REF allele, and the
/// reference bases it must have there (`PositionsShowingRefAllele`, `reviewer/FlankingVariantsByAllele.cpp:67-73`).
#[derive(Debug, Clone)]
struct PositionsShowingRefAllele {
    first: i64,
    last: i64,
    /// The reference bases the read must have, from `reference_bases_start` on; empty for an indel
    reference_bases: Vec<u8>,
    reference_bases_start: i64,
    /// Whether a read with bases inserted just before `first` or just after `last` still shows the REF allele. It
    /// doesn't for a deletion, since it could have more copies of the deleted bases (C++ counts it as REF). The other
    /// variants that change the length include the base on each side in the positions instead.
    allows_insertions_at_either_end: bool,
}

impl PositionsShowingRefAllele {
    /// The reference base the read must have at a position, if it must have one there
    fn reference_base_at(&self, position: i64) -> Option<u8> {
        let index = usize::try_from(position - self.reference_bases_start).ok()?;
        self.reference_bases.get(index).copied()
    }
}

/// One difference between a read and a flank's reference sequence, at flank offsets `[start, end)`
/// (`FlankDifference`, `reviewer/FlankingVariantsByAllele.cpp:83-89`).
#[derive(Debug, Clone)]
struct FlankDifference {
    start: i32,
    end: i32,
    alt_bases: Vec<u8>,
    /// An indel that could equally well be placed in the repeat
    can_shift_into_repeat: bool,
}

/// What one read shows in the two flanks, in genomic coordinates (`ReadFlankObservations`,
/// `reviewer/FlankingVariantsByAllele.cpp:92-103`).
#[derive(Debug, Default)]
struct ReadFlankObservations {
    /// The read's base at each flank position it aligns with a match or mismatch (lower case when low quality), plus
    /// `BASE_ALIGNED_OUTSIDE_FLANK` at the repeat position next to a flank when the read aligns across that boundary
    aligned_base_by_position: BTreeMap<i64, u8>,
    /// Flank positions that are deleted in the read
    deleted_positions: BTreeSet<i64>,
    /// Positions that an insertion in the read sits just before
    positions_with_insertion_before: BTreeSet<i64>,
    /// Those of them whose insertion gives no variant because it has a low-quality base or is in the repeat
    positions_with_unclear_insertion_before: BTreeSet<i64>,
    variants: BTreeSet<FlankingVariant>,
    /// Whether the read has more than [`MAX_VARIANTS_OF_READ`]. If so, `variants` is empty and the extents are unset.
    has_too_many_variants: bool,
    /// First and last offsets the read covers on each flank node (matches, mismatches and deletions)
    extent_on_left_flank: Option<(i32, i32)>,
    extent_on_right_flank: Option<(i32, i32)>,
}

type PositionsByVariant = BTreeMap<FlankingVariant, PositionsShowingRefAllele>;

/// `shiftDeletionRight`, `reviewer/FlankingVariantsByAllele.cpp:105-113`
fn shift_deletion_right(reference: &[u8], mut start: i32, mut end: i32) -> i32 {
    while end < reference.len() as i32 && reference[start as usize] == reference[end as usize] {
        start += 1;
        end += 1;
    }
    start
}

/// Shifts a deletion of `reference[start, end)` left for as long as the deleted bases rotated by one base still match
/// the reference, which gives the leftmost of the equivalent positions; returns the new start
/// (`shiftDeletionLeft`, `reviewer/FlankingVariantsByAllele.cpp:670-678`).
pub fn shift_deletion_left(reference: &[u8], mut start: i32, mut end: i32) -> i32 {
    while start > 0
        && end <= reference.len() as i32
        && reference[start as usize - 1] == reference[end as usize - 1]
    {
        start -= 1;
        end -= 1;
    }
    start
}

/// Shifts an insertion of `inserted_bases` placed just before `reference[start]` left in the same way; returns the new
/// start and the inserted bases as they read at that position (`shiftInsertionLeft`,
/// `reviewer/FlankingVariantsByAllele.cpp:680-689`).
pub fn shift_insertion_left(
    reference: &[u8],
    mut start: i32,
    mut inserted_bases: Vec<u8>,
) -> (i32, Vec<u8>) {
    while start > 0
        && !inserted_bases.is_empty()
        && start <= reference.len() as i32
        && reference[start as usize - 1] == inserted_bases[inserted_bases.len() - 1]
    {
        inserted_bases.rotate_right(1);
        start -= 1;
    }
    (start, inserted_bases)
}

/// The mirror image of [`shift_insertion_left`] (`shiftInsertionRight`, `reviewer/FlankingVariantsByAllele.cpp:117-125`)
fn shift_insertion_right(
    reference: &[u8],
    mut start: i32,
    mut inserted_bases: Vec<u8>,
) -> (i32, Vec<u8>) {
    while start < reference.len() as i32 && reference[start as usize] == inserted_bases[0] {
        inserted_bases.rotate_left(1);
        start += 1;
    }
    (start, inserted_bases)
}

/// The VCF anchor base for an indel whose leftmost position is just before flank offset `start`, with the anchor's
/// genomic position. `None` for an indel at the very start of the left flank, at the very start of the right flank
/// when the base before it is unknown, or next to an N in the reference (`getAnchorBase`,
/// `reviewer/FlankingVariantsByAllele.cpp:130-146`).
fn get_anchor_base(flank: &Flank, start: i32) -> Option<(i64, u8)> {
    if start > 0 {
        let base = flank.sequence[start as usize - 1];
        if !is_upper_case_nucleotide(base) {
            return None;
        }
        return Some((flank.region.start + i64::from(start) - 1, base));
    }
    is_upper_case_nucleotide(flank.reference_base_before_flank)
        .then(|| (flank.region.start - 1, flank.reference_base_before_flank))
}

/// Whether the bases of an indel at the flank's edge next to the repeat are the same as those of the repeat next to
/// that edge, so that the indel could equally well be in the repeat (C++ compares only one base)
fn fit_in_repeat(flank: &Flank, bases: &[u8]) -> bool {
    let motif_length = flank.repeat_motif.len();
    // The last motif of the repeat ends at the right flank
    let first_motif_base = if flank.is_right_flank {
        (motif_length - bases.len() % motif_length) % motif_length
    } else {
        0
    };
    bases
        .iter()
        .zip(flank.repeat_motif.iter().cycle().skip(first_motif_base))
        .all(|(&base, &motif_base)| check_if_reference_base_matches_query_base(motif_base, base))
}

/// Whether a deletion of `flank.sequence[start, end)` could equally well be placed in the repeat: it shifts to the
/// flank's edge next to the repeat, and its bases there fit in the repeat (`deletionCanShiftIntoRepeat`,
/// `reviewer/FlankingVariantsByAllele.cpp:150-159`).
fn deletion_can_shift_into_repeat(flank: &Flank, start: i32, end: i32) -> bool {
    let length = end - start;
    let leftmost_start = shift_deletion_left(&flank.sequence, start, end);
    let rightmost_start =
        shift_deletion_right(&flank.sequence, leftmost_start, leftmost_start + length);
    if flank.is_right_flank {
        leftmost_start == 0 && fit_in_repeat(flank, &flank.sequence[..length as usize])
    } else {
        rightmost_start + length == flank.sequence.len() as i32
            && fit_in_repeat(flank, &flank.sequence[rightmost_start as usize..])
    }
}

/// Records a deletion of `flank.sequence[start, end)`, together with the positions that show its REF allele. A deletion
/// that could equally well be placed in the repeat is not recorded when the read has no other difference between it
/// and the repeat (`addDeletion`, `reviewer/FlankingVariantsByAllele.cpp:166-192`).
fn add_deletion(
    flank: &Flank,
    start: i32,
    end: i32,
    no_difference_between_it_and_repeat: bool,
    observations: &mut ReadFlankObservations,
    positions_by_variant: &mut PositionsByVariant,
) {
    let length = end - start;
    let leftmost_start = shift_deletion_left(&flank.sequence, start, end);
    let rightmost_start =
        shift_deletion_right(&flank.sequence, leftmost_start, leftmost_start + length);
    let anchor = get_anchor_base(flank, leftmost_start);
    let deleted_bases = substr(&flank.sequence, leftmost_start as usize, length as usize);
    let Some((anchor_position, anchor_base)) = anchor else {
        return;
    };
    if (no_difference_between_it_and_repeat && deletion_can_shift_into_repeat(flank, start, end))
        || !are_all_upper_case_nucleotides(deleted_bases)
    {
        return;
    }

    let mut ref_allele = vec![anchor_base];
    ref_allele.extend_from_slice(deleted_bases);
    let variant = FlankingVariant {
        position: anchor_position,
        ref_allele: to_string(&ref_allele),
        alt_allele: to_string(&[anchor_base]),
    };
    observations.variants.insert(variant.clone());
    positions_by_variant
        .entry(variant)
        .or_insert(PositionsShowingRefAllele {
            first: flank.region.start + i64::from(leftmost_start),
            last: flank.region.start + i64::from(rightmost_start + length - 1),
            reference_bases: Vec::new(),
            reference_bases_start: 0,
            allows_insertions_at_either_end: false,
        });
}

/// Whether an insertion of `inserted_bases` (not empty) just before `flank.sequence[start]` could equally well be placed
/// in the repeat: it shifts to the flank's edge next to the repeat, and its bases there fit in the repeat
/// (`insertionCanShiftIntoRepeat`, `reviewer/FlankingVariantsByAllele.cpp:196-207`).
fn insertion_can_shift_into_repeat(flank: &Flank, start: i32, inserted_bases: &[u8]) -> bool {
    if flank.is_right_flank {
        let (leftmost_start, bases) =
            shift_insertion_left(&flank.sequence, start, inserted_bases.to_vec());
        return leftmost_start == 0 && fit_in_repeat(flank, &bases);
    }
    let (rightmost_start, bases) =
        shift_insertion_right(&flank.sequence, start, inserted_bases.to_vec());
    rightmost_start == flank.sequence.len() as i32 && fit_in_repeat(flank, &bases)
}

/// Records an insertion of `inserted_bases` just before `flank.sequence[start]`, together with the positions that show
/// its REF allele; like a deletion, it is not recorded when it could equally well be placed in the repeat and the read
/// has no other difference between it and the repeat (`addInsertion`, `reviewer/FlankingVariantsByAllele.cpp:212-237`).
fn add_insertion(
    flank: &Flank,
    start: i32,
    inserted_bases: &[u8],
    no_difference_between_it_and_repeat: bool,
    observations: &mut ReadFlankObservations,
    positions_by_variant: &mut PositionsByVariant,
) {
    if !are_all_upper_case_nucleotides(inserted_bases) {
        return;
    }
    let (leftmost_start, leftmost_bases) =
        shift_insertion_left(&flank.sequence, start, inserted_bases.to_vec());
    let rightmost_start =
        shift_insertion_right(&flank.sequence, leftmost_start, leftmost_bases.clone()).0;
    let anchor = get_anchor_base(flank, leftmost_start);
    if no_difference_between_it_and_repeat
        && insertion_can_shift_into_repeat(flank, start, inserted_bases)
    {
        return;
    }
    let Some((anchor_position, anchor_base)) = anchor else {
        return;
    };

    let mut alt_allele = vec![anchor_base];
    alt_allele.extend_from_slice(&leftmost_bases);
    let variant = FlankingVariant {
        position: anchor_position,
        ref_allele: to_string(&[anchor_base]),
        alt_allele: to_string(&alt_allele),
    };
    observations.variants.insert(variant.clone());
    positions_by_variant
        .entry(variant)
        .or_insert(PositionsShowingRefAllele {
            first: flank.region.start + i64::from(leftmost_start) - 1,
            last: flank.region.start + i64::from(rightmost_start),
            reference_bases: Vec::new(),
            reference_bases_start: 0,
            allows_insertions_at_either_end: true,
        });
}

/// Records a substitution of `flank.sequence[start, start + ref_allele.len())` by `alt_allele`: an SNV when both are one
/// base long (`addSubstitution`, `reviewer/FlankingVariantsByAllele.cpp:241-259`).
fn add_substitution(
    flank: &Flank,
    start: i32,
    ref_allele: &[u8],
    alt_allele: &[u8],
    observations: &mut ReadFlankObservations,
    positions_by_variant: &mut PositionsByVariant,
) {
    if !are_all_upper_case_nucleotides(ref_allele) || !are_all_upper_case_nucleotides(alt_allele) {
        return;
    }
    let position = flank.region.start + i64::from(start);
    let variant = FlankingVariant {
        position,
        ref_allele: to_string(ref_allele),
        alt_allele: to_string(alt_allele),
    };
    observations.variants.insert(variant.clone());
    let base_on_each_side = i64::from(ref_allele.len() != alt_allele.len());
    positions_by_variant
        .entry(variant)
        .or_insert(PositionsShowingRefAllele {
            first: position - base_on_each_side,
            last: position + ref_allele.len() as i64 - 1 + base_on_each_side,
            reference_bases: ref_allele.to_vec(),
            reference_bases_start: position,
            allows_insertions_at_either_end: true,
        });
}

/// Records the variant that a group of nearby differences adds up to: the reference stretch they cover with the read's
/// sequence in its place, trimmed of the bases the two share at either end (`addVariantFromDifferences`,
/// `reviewer/FlankingVariantsByAllele.cpp:265-324`).
fn add_variant_from_differences(
    flank: &Flank,
    differences: &[FlankDifference],
    no_difference_between_them_and_repeat: bool,
    observations: &mut ReadFlankObservations,
    positions_by_variant: &mut PositionsByVariant,
) {
    // The differences are in reference order and don't overlap, so the read's sequence over [start, end) is the
    // reference between them with each one's bases in its place
    let start = differences[0].start;
    let end = differences[differences.len() - 1].end;
    if end > flank.sequence.len() as i32 {
        return;
    }
    let mut alt_allele = Vec::new();
    let mut cursor = start;
    for difference in differences {
        // std::string::append(str, pos, n): a negative n converts to a huge count, which takes the rest of the string
        alt_allele.extend_from_slice(substr(
            &flank.sequence,
            cursor as usize,
            difference.start.wrapping_sub(cursor) as usize,
        ));
        alt_allele.extend_from_slice(&difference.alt_bases);
        cursor = difference.end;
    }
    let mut ref_allele = substr(&flank.sequence, start as usize, (end - start) as usize).to_vec();

    // Trim the bases REF and ALT share at the end, then at the start
    while !ref_allele.is_empty() && !alt_allele.is_empty() && ref_allele.last() == alt_allele.last()
    {
        ref_allele.pop();
        alt_allele.pop();
    }
    let shared_start = ref_allele
        .iter()
        .zip(&alt_allele)
        .take_while(|(ref_base, alt_base)| ref_base == alt_base)
        .count();
    ref_allele.drain(..shared_start);
    alt_allele.drain(..shared_start);
    let trimmed_start = start + shared_start as i32;

    if ref_allele.is_empty() && alt_allele.is_empty() {
        return;
    }
    if ref_allele.is_empty() {
        add_insertion(
            flank,
            trimmed_start,
            &alt_allele,
            no_difference_between_them_and_repeat,
            observations,
            positions_by_variant,
        );
    } else if alt_allele.is_empty() {
        add_deletion(
            flank,
            trimmed_start,
            trimmed_start + ref_allele.len() as i32,
            no_difference_between_them_and_repeat,
            observations,
            positions_by_variant,
        );
    } else {
        add_substitution(
            flank,
            trimmed_start,
            &ref_allele,
            &alt_allele,
            observations,
            positions_by_variant,
        );
    }
}

/// Records the variants that a read's differences on one flank, in reference order, add up to. An indel that could
/// equally well be placed in the repeat is left out when the read has no other difference between it and the repeat.
/// The other differences are split into groups of differences less than [`MERGE_DIFFERENCES_CLOSER_THAN`] bases
/// apart, with no group spanning a break (given by the number of differences before it). A group of only SNVs is split
/// further wherever they are more than [`MAX_DISTANCE_BETWEEN_MERGED_SNVS`] bases apart. Each group gives a variant
/// (`addVariantsFromDifferences`, `reviewer/FlankingVariantsByAllele.cpp:331-365`).
fn add_variants_from_differences(
    flank: &Flank,
    differences: &[FlankDifference],
    breaks: &BTreeSet<usize>,
    observations: &mut ReadFlankObservations,
    positions_by_variant: &mut PositionsByVariant,
) {
    // The indels left out are those before the first difference that can't be placed in the repeat on the right flank,
    // or after the last one on the left flank
    let (first, last) = if flank.is_right_flank {
        let first = differences
            .iter()
            .position(|difference| !difference.can_shift_into_repeat)
            .unwrap_or(differences.len());
        (first, differences.len())
    } else {
        let last = differences
            .iter()
            .rposition(|difference| !difference.can_shift_into_repeat)
            .map_or(0, |index| index + 1);
        (0, last)
    };

    let is_snv = |difference: &FlankDifference| {
        difference.end - difference.start == 1 && difference.alt_bases.len() == 1
    };
    let mut group_start = first;
    while group_start < last {
        let mut group_end = group_start + 1;
        let mut group_end_offset = differences[group_start].end;
        // The distance from the group's last reference base to the next difference, so that 2 SNVs at offsets 10 and
        // 14 are 4 bases apart
        while group_end < last
            && !breaks.contains(&group_end)
            && differences[group_end].start - group_end_offset + 1 < MERGE_DIFFERENCES_CLOSER_THAN
        {
            group_end_offset = group_end_offset.max(differences[group_end].end);
            group_end += 1;
        }
        // Different reads can align a change that has an indel as different SNVs and indels, so only groups without
        // one are split
        if differences[group_start..group_end].iter().all(is_snv) {
            group_end = (group_start + 1..group_end)
                .find(|&index| {
                    differences[index].start - differences[index - 1].start
                        > MAX_DISTANCE_BETWEEN_MERGED_SNVS
                })
                .unwrap_or(group_end);
        }
        // Only the group nearest the repeat has no other difference between it and the repeat
        let is_nearest_to_repeat = if flank.is_right_flank {
            group_start == first
        } else {
            group_end == last
        };
        add_variant_from_differences(
            flank,
            &differences[group_start..group_end],
            is_nearest_to_repeat,
            observations,
            positions_by_variant,
        );
        group_start = group_end;
    }
}

/// `extendExtent`, `reviewer/FlankingVariantsByAllele.cpp:367-376`
fn extend_extent(extent: &mut Option<(i32, i32)>, offset: i32) {
    *extent = Some(match *extent {
        None => (offset, offset),
        Some((first, last)) => (first.min(offset), last.max(offset)),
    });
}

/// `isMatchOrMismatch`, `reviewer/FlankingVariantsByAllele.cpp:378-382`
fn is_match_or_mismatch(operation: &Operation) -> bool {
    matches!(
        operation.op_type(),
        OperationType::Match | OperationType::Mismatch
    )
}

/// Records how a read crosses the boundary between a flank and the repeat: `operation_next_to_flank` is the operation of
/// the repeat-side node that touches the flank, `position_outside_flank` the repeat position next to the flank, and
/// `position_after_boundary` the position just right of the boundary (`recordBoundaryWithRepeat`,
/// `reviewer/FlankingVariantsByAllele.cpp:387-402`).
fn record_boundary_with_repeat(
    operation_next_to_flank: &Operation,
    position_outside_flank: i64,
    position_after_boundary: i64,
    observations: &mut ReadFlankObservations,
) {
    if is_match_or_mismatch(operation_next_to_flank) {
        observations
            .aligned_base_by_position
            .entry(position_outside_flank)
            .or_insert(BASE_ALIGNED_OUTSIDE_FLANK);
    } else if operation_next_to_flank.op_type() == OperationType::InsertionToRef {
        // An insertion placed on the repeat's side of the boundary. Recorded so that this read doesn't count as showing
        // the REF allele of an insertion at the boundary. The insertion itself is not reported, since it is in the
        // repeat.
        observations
            .positions_with_insertion_before
            .insert(position_after_boundary);
        observations
            .positions_with_unclear_insertion_before
            .insert(position_after_boundary);
    }
}

/// What a read shows in the two flanks: its bases there, its insertions, its variants and the extent it covers, without
/// the last two if it has too many variants (`observeReadInFlanks`, `reviewer/FlankingVariantsByAllele.cpp:404-522`).
fn observe_read_in_flanks(
    read_bases: &[u8],
    alignment: &GraphAlignment,
    left_flank: &Flank,
    right_flank: &Flank,
    positions_by_variant: &mut PositionsByVariant,
) -> ReadFlankObservations {
    let mut observations = ReadFlankObservations::default();
    let node_ids = alignment.path().node_ids();
    let node_alignments = alignment.alignments();
    let num_read_bases = read_bases.len() as i32;

    let mut query_position = 0i32;
    for (node_index, node_alignment) in node_alignments.iter().enumerate() {
        let is_left_flank = node_ids[node_index] == left_flank.node;
        let is_right_flank = node_ids[node_index] == right_flank.node;
        if !is_left_flank && !is_right_flank {
            query_position = query_position.wrapping_add(node_alignment.query_length() as i32);
            continue;
        }

        let flank = if is_left_flank {
            left_flank
        } else {
            right_flank
        };
        let flank_length = flank.sequence.len() as i32;

        if is_right_flank && node_index > 0 {
            if let Some(operation) = node_alignments[node_index - 1].operations().last() {
                record_boundary_with_repeat(
                    operation,
                    flank.region.start - 1,
                    flank.region.start,
                    &mut observations,
                );
            }
        }

        let mut differences: Vec<FlankDifference> = Vec::new();
        // Where the read differs from the reference by a low-quality or N base, or a deletion past the flank's end,
        // given by the number of differences before it. No variant merges the differences on either side of one, which
        // would put the reference sequence in its place in the merged ALT allele.
        let mut breaks: BTreeSet<usize> = BTreeSet::new();
        let mut extent = if is_left_flank {
            observations.extent_on_left_flank
        } else {
            observations.extent_on_right_flank
        };
        let mut offset = node_alignment.reference_start() as i32;
        for operation in node_alignment.operations() {
            let length = operation.length() as i32;
            match operation.op_type() {
                OperationType::Match | OperationType::Mismatch => {
                    for _ in 0..length {
                        if offset < flank_length && query_position < num_read_bases {
                            let read_base = read_bases[query_position as usize];
                            let reference_base = flank.sequence[offset as usize];
                            observations
                                .aligned_base_by_position
                                .insert(flank.region.start + i64::from(offset), read_base);
                            if is_upper_case_nucleotide(read_base)
                                && is_upper_case_nucleotide(reference_base)
                                && read_base != reference_base
                            {
                                differences.push(FlankDifference {
                                    start: offset,
                                    end: offset + 1,
                                    alt_bases: vec![read_base],
                                    can_shift_into_repeat: false,
                                });
                            } else if !is_upper_case_nucleotide(read_base)
                                && read_base.to_ascii_uppercase() != reference_base
                            {
                                breaks.insert(differences.len());
                            }
                            extend_extent(&mut extent, offset);
                        }
                        offset += 1;
                        query_position += 1;
                    }
                }
                OperationType::InsertionToRef => {
                    let inserted_bases = if query_position < num_read_bases {
                        substr(read_bases, query_position as usize, length as usize)
                    } else {
                        &[]
                    };
                    observations
                        .positions_with_insertion_before
                        .insert(flank.region.start + i64::from(offset));
                    if are_all_upper_case_nucleotides(inserted_bases) {
                        differences.push(FlankDifference {
                            start: offset,
                            end: offset,
                            alt_bases: inserted_bases.to_vec(),
                            can_shift_into_repeat: insertion_can_shift_into_repeat(
                                flank,
                                offset,
                                inserted_bases,
                            ),
                        });
                    } else {
                        observations
                            .positions_with_unclear_insertion_before
                            .insert(flank.region.start + i64::from(offset));
                        breaks.insert(differences.len());
                    }
                    query_position += length;
                }
                OperationType::DeletionFromRef => {
                    let deletion_start = flank.region.start + i64::from(offset);
                    observations
                        .deleted_positions
                        .extend(deletion_start..deletion_start + i64::from(length));
                    if offset + length <= flank_length {
                        differences.push(FlankDifference {
                            start: offset,
                            end: offset + length,
                            alt_bases: Vec::new(),
                            can_shift_into_repeat: deletion_can_shift_into_repeat(
                                flank,
                                offset,
                                offset + length,
                            ),
                        });
                    } else {
                        breaks.insert(differences.len());
                    }
                    extend_extent(&mut extent, offset);
                    extend_extent(&mut extent, (offset + length).min(flank_length) - 1);
                    offset += length;
                }
                OperationType::Softclip => query_position += length,
                OperationType::MissingBases => {
                    query_position += length;
                    offset += length;
                }
            }
        }
        if is_left_flank {
            observations.extent_on_left_flank = extent;
        } else {
            observations.extent_on_right_flank = extent;
        }
        add_variants_from_differences(
            flank,
            &differences,
            &breaks,
            &mut observations,
            positions_by_variant,
        );

        if is_left_flank && offset == flank_length {
            if let Some(operation) = node_alignments
                .get(node_index + 1)
                .and_then(|next_alignment| next_alignment.operations().first())
            {
                record_boundary_with_repeat(
                    operation,
                    flank.region.end,
                    flank.region.end,
                    &mut observations,
                );
            }
        }
    }
    if observations.variants.len() > MAX_VARIANTS_OF_READ {
        observations.has_too_many_variants = true;
        observations.variants.clear();
        observations.extent_on_left_flank = None;
        observations.extent_on_right_flank = None;
    }
    observations
}

/// Whether the read aligns every position of `positions` with nothing inserted between them (or next to them, where that
/// matters) and the required reference bases (`showsRefAllele`, `reviewer/FlankingVariantsByAllele.cpp:524-545`).
fn shows_ref_allele(
    observations: &ReadFlankObservations,
    positions: &PositionsShowingRefAllele,
) -> bool {
    let has_insertion_before = |position: i64| {
        observations
            .positions_with_insertion_before
            .contains(&position)
    };
    if !positions.allows_insertions_at_either_end
        && (has_insertion_before(positions.first) || has_insertion_before(positions.last + 1))
    {
        return false;
    }
    for position in positions.first..=positions.last {
        let Some(&aligned_base) = observations.aligned_base_by_position.get(&position) else {
            return false;
        };
        if position > positions.first && has_insertion_before(position) {
            return false;
        }
        if positions
            .reference_base_at(position)
            .is_some_and(|reference_base| aligned_base != reference_base)
        {
            return false;
        }
    }
    true
}

/// Whether the read, which shows neither the REF nor the ALT allele of the variant with these `positions`, shows
/// another allele: it has another variant there, and aligns through (or deletes) every position without an unclear
/// insertion between them or a low-quality base where the REF allele needs a reference base. The other variant can be a
/// longer one that includes this one's change.
fn shows_another_allele(
    observations: &ReadFlankObservations,
    positions: &PositionsShowingRefAllele,
    positions_by_variant: &PositionsByVariant,
) -> bool {
    let has_another_variant = observations.variants.iter().any(|other_variant| {
        let other_positions = &positions_by_variant[other_variant];
        other_positions.first <= positions.last && positions.first <= other_positions.last
    });
    has_another_variant
        && (positions.first..=positions.last).all(|position| {
            if position > positions.first
                && observations
                    .positions_with_unclear_insertion_before
                    .contains(&position)
            {
                return false;
            }
            match observations.aligned_base_by_position.get(&position) {
                Some(&base) => {
                    is_upper_case_nucleotide(base)
                        || positions.reference_base_at(position).is_none()
                }
                None => observations.deleted_positions.contains(&position),
            }
        })
}

/// What both mates of one fragment show in the two flanks (`FragFlankObservations`,
/// `reviewer/FlankingVariantsByAllele.cpp:550-554`).
struct FragFlankObservations {
    read: ReadFlankObservations,
    mate: ReadFlankObservations,
    /// The haplotype it is from, or None if that isn't known
    haplotype: Option<usize>,
}

/// `FragAlleleObservation`, `reviewer/FlankingVariantsByAllele.cpp:556-561`
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AlleleObservation {
    /// The read or fragment doesn't cover the variant or is unclear, or the reads of the fragment show different alleles
    Unclear,
    Ref,
    Alt,
    /// An allele other than REF and ALT, which C++ doesn't tell apart from `Unclear`
    Other,
    /// Not known, because the read has more than [`MAX_VARIANTS_OF_READ`]
    TooManyVariants,
}

/// Which allele of a variant one read shows
fn classify_read_for_variant(
    read: &ReadFlankObservations,
    variant: &FlankingVariant,
    positions_by_variant: &PositionsByVariant,
) -> AlleleObservation {
    let positions = &positions_by_variant[variant];
    if read.has_too_many_variants {
        let covers_variant = (positions.first..=positions.last).all(|position| {
            read.aligned_base_by_position.contains_key(&position)
                || read.deleted_positions.contains(&position)
        });
        return if covers_variant {
            AlleleObservation::TooManyVariants
        } else {
            AlleleObservation::Unclear
        };
    }
    if read.variants.contains(variant) {
        AlleleObservation::Alt
    } else if shows_ref_allele(read, positions) {
        AlleleObservation::Ref
    } else if shows_another_allele(read, positions, positions_by_variant) {
        AlleleObservation::Other
    } else {
        AlleleObservation::Unclear
    }
}

/// Which allele of a variant a fragment shows (`classifyFragmentForVariant`,
/// `reviewer/FlankingVariantsByAllele.cpp:563-583`)
fn classify_fragment_for_variant(
    frag: &FragFlankObservations,
    variant: &FlankingVariant,
    positions_by_variant: &PositionsByVariant,
) -> AlleleObservation {
    let read = classify_read_for_variant(&frag.read, variant, positions_by_variant);
    let mate = classify_read_for_variant(&frag.mate, variant, positions_by_variant);
    match (read, mate) {
        (AlleleObservation::Unclear, observation) | (observation, AlleleObservation::Unclear) => {
            observation
        }
        (AlleleObservation::TooManyVariants, observation)
        | (observation, AlleleObservation::TooManyVariants) => observation,
        _ if read == mate => read,
        _ => AlleleObservation::Unclear,
    }
}

/// The variants whose ALT allele is shown by at least [`MIN_ALT_FRAGMENTS_TO_LIST_FLANKING_VARIANT`] fragments of one
/// haplotype
fn find_variants_with_enough_fragments(
    frags: &[FragFlankObservations],
    positions_by_variant: &PositionsByVariant,
) -> Vec<FlankingVariant> {
    let mut alt_frags_by_variant: BTreeMap<(&FlankingVariant, usize), i32> = BTreeMap::new();
    for frag in frags {
        let Some(haplotype) = frag.haplotype else {
            continue;
        };
        for variant in frag.read.variants.union(&frag.mate.variants) {
            if classify_fragment_for_variant(frag, variant, positions_by_variant)
                == AlleleObservation::Alt
            {
                *alt_frags_by_variant
                    .entry((variant, haplotype))
                    .or_default() += 1;
            }
        }
    }
    let mut variants: Vec<FlankingVariant> = alt_frags_by_variant
        .into_iter()
        .filter(|&(_, alt_frags)| alt_frags >= MIN_ALT_FRAGMENTS_TO_LIST_FLANKING_VARIANT)
        .map(|((variant, _), _)| variant.clone())
        .collect();
    variants.dedup();
    variants
}

/// How many fragments of a haplotype show each allele of a variant, and how many cover it but have too many variants
fn count_fragments_by_allele(
    frags: &[FragFlankObservations],
    haplotype: usize,
    variant: &FlankingVariant,
    positions_by_variant: &PositionsByVariant,
) -> (FlankingVariantReadCounts, i32) {
    let mut frags_with_too_many_variants = 0;
    let mut counts = FlankingVariantReadCounts {
        variant: variant.clone(),
        ref_reads: 0,
        alt_reads: 0,
        other_reads: 0,
    };
    for frag in frags {
        if frag.haplotype != Some(haplotype) {
            continue;
        }
        match classify_fragment_for_variant(frag, variant, positions_by_variant) {
            AlleleObservation::Alt => counts.alt_reads += 1,
            AlleleObservation::Ref => counts.ref_reads += 1,
            AlleleObservation::Other => counts.other_reads += 1,
            AlleleObservation::TooManyVariants => frags_with_too_many_variants += 1,
            AlleleObservation::Unclear => {}
        }
    }
    (counts, frags_with_too_many_variants)
}

/// Finds the haplotype of the fragments that fit both haplotypes equally well, from the variants that are on only one
/// of the two: a fragment is from a haplotype if it shows an allele of that haplotype at one or more of these variants,
/// and at none of them the allele of the other. The fragments phased in this way can show further variants of this kind
/// that the others don't reach, so this is repeated for as long as it finds the haplotype of more fragments.
fn phase_fragments_by_variants(
    frags: &mut [FragFlankObservations],
    positions_by_variant: &PositionsByVariant,
) {
    let are_enough = |supporting_frags: i32, contradicting_frags: i32| {
        supporting_frags >= MIN_FRAGMENTS_OF_EACH_HAPLOTYPE_TO_PHASE_BY_VARIANT
            && supporting_frags >= MIN_RATIO_OF_FRAGMENTS_TO_PHASE_BY_VARIANT * contradicting_frags
    };
    loop {
        // Each variant with the haplotype that has its ALT allele
        let mut variants_on_one_haplotype = Vec::new();
        for variant in find_variants_with_enough_fragments(frags, positions_by_variant) {
            let counts = [0, 1].map(|haplotype| {
                count_fragments_by_allele(frags, haplotype, &variant, positions_by_variant).0
            });
            let has_alt = |counts: &FlankingVariantReadCounts| {
                are_enough(counts.alt_reads, counts.ref_reads + counts.other_reads)
            };
            let has_ref = |counts: &FlankingVariantReadCounts| {
                are_enough(counts.ref_reads, counts.alt_reads + counts.other_reads)
            };
            if has_alt(&counts[0]) && has_ref(&counts[1]) {
                variants_on_one_haplotype.push((variant, 0));
            } else if has_alt(&counts[1]) && has_ref(&counts[0]) {
                variants_on_one_haplotype.push((variant, 1));
            }
        }

        let mut has_phased_frags = false;
        for frag in frags.iter_mut().filter(|frag| frag.haplotype.is_none()) {
            let mut shows_haplotype = [false, false];
            for (variant, haplotype_with_alt) in &variants_on_one_haplotype {
                match classify_fragment_for_variant(frag, variant, positions_by_variant) {
                    AlleleObservation::Alt => shows_haplotype[*haplotype_with_alt] = true,
                    AlleleObservation::Ref => shows_haplotype[1 - haplotype_with_alt] = true,
                    AlleleObservation::Other
                    | AlleleObservation::TooManyVariants
                    | AlleleObservation::Unclear => {}
                }
            }
            if shows_haplotype[0] != shows_haplotype[1] {
                frag.haplotype = Some(usize::from(shows_haplotype[1]));
                has_phased_frags = true;
            }
        }
        if !has_phased_frags {
            return;
        }
    }
}

/// The region from the outermost left-flank position to the outermost right-flank position covered by at least
/// [`MIN_FRAGMENTS_TO_COVER_FLANK_POSITION`] fragments of the haplotype (`computeHaplotypeRegion`,
/// `reviewer/FlankingVariantsByAllele.cpp:587-658`).
fn compute_haplotype_region(
    frags: &[FragFlankObservations],
    haplotype: usize,
    left_flank: &Flank,
    right_flank: &Flank,
) -> Option<GenomicRegion> {
    // Fragment depth at each offset of a flank, merging overlapping mate extents so each fragment contributes at most 1
    // to every flank position. An extent outside the flank (possible only with a zero-length deletion) is ignored.
    let compute_depth = |flank: &Flank| -> Vec<i32> {
        let flank_length = flank.sequence.len();
        let mut depth_change = vec![0i32; flank_length + 1];
        let mut add_extent = |(first, last): (i32, i32)| {
            if 0 <= first && first <= last && (last as usize) < flank_length {
                depth_change[first as usize] += 1;
                depth_change[last as usize + 1] -= 1;
            }
        };
        for frag in frags {
            if frag.haplotype != Some(haplotype) {
                continue;
            }
            let (read_extent, mate_extent) = if flank.is_right_flank {
                (
                    frag.read.extent_on_right_flank,
                    frag.mate.extent_on_right_flank,
                )
            } else {
                (
                    frag.read.extent_on_left_flank,
                    frag.mate.extent_on_left_flank,
                )
            };
            if let (Some(read_extent), Some(mate_extent)) = (read_extent, mate_extent) {
                if read_extent.0.max(mate_extent.0) <= read_extent.1.min(mate_extent.1) {
                    add_extent((
                        read_extent.0.min(mate_extent.0),
                        read_extent.1.max(mate_extent.1),
                    ));
                    continue;
                }
            }
            read_extent
                .into_iter()
                .chain(mate_extent)
                .for_each(&mut add_extent);
        }
        let mut running_depth = 0;
        depth_change[..flank_length]
            .iter()
            .map(|change| {
                running_depth += change;
                running_depth
            })
            .collect()
    };

    let left_flank_depth = compute_depth(left_flank);
    let right_flank_depth = compute_depth(right_flank);
    let is_covered = |depth: &i32| *depth >= MIN_FRAGMENTS_TO_COVER_FLANK_POSITION;
    let leftmost_covered_offset = left_flank_depth.iter().position(is_covered);
    let rightmost_covered_offset = right_flank_depth.iter().rposition(is_covered);

    if leftmost_covered_offset.is_none() && rightmost_covered_offset.is_none() {
        return None;
    }
    let start = leftmost_covered_offset.map_or(left_flank.region.end, |offset| {
        left_flank.region.start + offset as i64
    });
    let end = rightmost_covered_offset.map_or(right_flank.region.start, |offset| {
        right_flank.region.start + offset as i64 + 1
    });
    Some(GenomicRegion::new(
        left_flank.region.contig_index,
        start,
        end,
    ))
}

/// Finds SNVs and indels in the two flanks of a locus and counts, for each haplotype, the read pairs that show each
/// variant's REF allele, its ALT allele or another allele. A read with more than [`MAX_VARIANTS_OF_READ`] shows none of
/// them, so its read pair is only counted if the other read shows an allele.
///
/// The left flank is the graph's first node and the right flank its last node, and the nodes next to them are repeats.
/// Each read's differences from the flank's reference sequence are merged into variants as described for
/// [`MERGE_DIFFERENCES_CLOSER_THAN`]. Mismatched bases that are low quality (lower case) or N, and insertions that
/// contain one, are not differences, so they neither give a variant nor merge with one, and no variant merges the
/// differences on either side of one. A read shows the ALT allele of a variant when it carries that variant. It shows
/// the REF allele of an SNV or a longer substitution when it has the high-quality (upper case) reference bases there
/// (and, for a substitution that changes the length, aligns the base on each side with nothing inserted next to it), and
/// the REF allele of an indel when it aligns through every position the indel could be placed at without an insertion or
/// deletion there.
///
/// `reference_region_of_each_node` holds the reference region of each graph node, by node id;
/// `reference_base_before_right_flank` ('N' when unknown) is the VCF anchor base of an indel at the very start of the
/// right flank. `frag_ids_placed_on_one_path_by_alignment_score` are the read pairs whose alignment score is best on one
/// path alone; the haplotypes of the others are found by [`phase_fragments_by_variants`].
///
/// Returns one entry per distinct haplotype, in the order of their repeat sizes (of the first repeat, then of the next
/// one), or `None` when a flank has no reference region (`findFlankingVariantsByAllele`,
/// `reviewer/FlankingVariantsByAllele.cpp:691-827`).
#[allow(clippy::too_many_arguments)]
pub fn find_flanking_variants_by_allele(
    graph: &Graph,
    reference_region_of_each_node: &[GenomicRegion],
    reference_base_before_right_flank: u8,
    diplotype: &[Path],
    frag_by_id: &FragById,
    frag_path_aligns_by_id: &FragPathAlignsById,
    frag_assignment: &FragAssignment,
    frag_ids_placed_on_one_path_by_alignment_score: &BTreeSet<String>,
) -> Option<Vec<AlleleFlankingVariants>> {
    if graph.num_nodes() < 3 {
        return None;
    }
    let left_flank_node: NodeId = 0;
    let right_flank_node = graph.num_nodes() as NodeId - 1;
    let sequence_of = |node| graph.node_seq(node).as_bytes().to_ascii_uppercase();
    let left_flank = Flank {
        node: left_flank_node,
        sequence: sequence_of(left_flank_node),
        region: *reference_region_of_each_node.get(left_flank_node as usize)?,
        is_right_flank: false,
        reference_base_before_flank: b'N',
        repeat_motif: sequence_of(left_flank_node + 1),
    };
    let right_flank = Flank {
        node: right_flank_node,
        sequence: sequence_of(right_flank_node),
        region: *reference_region_of_each_node.get(right_flank_node as usize)?,
        is_right_flank: true,
        reference_base_before_flank: reference_base_before_right_flank,
        repeat_motif: sequence_of(right_flank_node - 1),
    };

    // The haplotype of each path. Two equal paths are one haplotype.
    let node_counts_on = |path: &Path| -> Vec<usize> {
        (left_flank_node..=right_flank_node)
            .map(|node| path.node_ids().iter().filter(|&&id| id == node).count())
            .collect()
    };
    let haplotype_of_path = match diplotype {
        [first, second] => match node_counts_on(first).cmp(&node_counts_on(second)) {
            Ordering::Less => vec![0, 1],
            Ordering::Equal => vec![0, 0],
            Ordering::Greater => vec![1, 0],
        },
        _ => vec![0; diplotype.len()],
    };
    let has_one_haplotype = !haplotype_of_path.contains(&1);
    let min_percent_alt_fragments = if has_one_haplotype && diplotype.len() == 2 {
        MIN_PERCENT_ALT_FRAGMENTS_OF_TWO_HAPLOTYPES
    } else {
        MIN_PERCENT_ALT_FRAGMENTS
    };

    let mut frags: Vec<FragFlankObservations> = Vec::new();
    let mut positions_by_variant = PositionsByVariant::new();
    for (frag_id, &align_index) in frag_assignment
        .frag_ids
        .iter()
        .zip(&frag_assignment.align_index_by_frag)
    {
        let (Some(frag_path_aligns), Some(frag)) =
            (frag_path_aligns_by_id.get(frag_id), frag_by_id.get(frag_id))
        else {
            continue;
        };
        let Some(frag_path_align) = frag_path_aligns.get(align_index) else {
            continue;
        };
        let mut observe = |read: &ReadWithAlign, alignment: &GraphAlignment| {
            observe_read_in_flanks(
                read.bases().as_bytes(),
                alignment,
                &left_flank,
                &right_flank,
                &mut positions_by_variant,
            )
        };
        frags.push(FragFlankObservations {
            read: observe(&frag.read, &frag_path_align.read_align.align),
            mate: observe(&frag.mate, &frag_path_align.mate_align.align),
            haplotype: (has_one_haplotype
                || frag_ids_placed_on_one_path_by_alignment_score.contains(frag_id))
            .then(|| haplotype_of_path[frag_path_align.read_align.path_index]),
        });
    }
    if !has_one_haplotype {
        phase_fragments_by_variants(&mut frags, &positions_by_variant);
    }

    let mut entries: Vec<AlleleFlankingVariants> = (0..if has_one_haplotype { 1 } else { 2 })
        .map(|haplotype| AlleleFlankingVariants {
            haplotype_region: compute_haplotype_region(
                &frags,
                haplotype,
                &left_flank,
                &right_flank,
            ),
            variants: Vec::new(),
        })
        .collect();
    for variant in find_variants_with_enough_fragments(&frags, &positions_by_variant) {
        let counts_by_haplotype: Vec<(FlankingVariantReadCounts, i32)> = (0..entries.len())
            .map(|haplotype| {
                count_fragments_by_allele(&frags, haplotype, &variant, &positions_by_variant)
            })
            .collect();
        let is_listed = counts_by_haplotype
            .iter()
            .any(|(counts, frags_with_too_many_variants)| {
                counts.alt_reads >= MIN_ALT_FRAGMENTS_TO_LIST_FLANKING_VARIANT
                    && 100 * counts.alt_reads
                        >= min_percent_alt_fragments
                            * (counts.ref_reads
                                + counts.alt_reads
                                + counts.other_reads
                                + frags_with_too_many_variants)
            });
        if is_listed {
            for (entry, (counts, _)) in entries.iter_mut().zip(counts_by_haplotype) {
                entry.variants.push(counts);
            }
        }
    }
    Some(entries)
}

#[cfg(test)]
#[path = "flanking_variants_by_allele_tests.rs"]
mod tests;
