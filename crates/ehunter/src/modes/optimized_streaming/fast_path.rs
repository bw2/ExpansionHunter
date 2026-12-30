//! The optimized-streaming quick genotyper (port of the quick-genotyping part of
//! `sample/HtsLowMemStreamingHelpers.{hh,cpp}`): it calls a single-repeat locus from the CIGARs of its reads' original
//! alignments, without aligning them to the locus graph, and declines the loci it can't resolve so that the full
//! genotyper takes them.
//!
//! # Contract of [`process_locus_fast`]
//!
//! The caller is `slice_analysis`'s `process_ready_loci`, once a locus has collected its read pairs (C++
//! `processReadyLoci`, `HtsLowMemStreamingSampleAnalysis.cpp:793-826`), for every `--genotyping-approach` except
//! `only-full`, and never for loci that list off-target regions or loci without reads (zero-coverage records):
//!
//! - `read_pairs`: the locus cache's pairs. A single-ended entry has only `first_mate`. Both mates of a pair are read
//!   wherever they are aligned, including placed unmapped mates. The outcome does not depend on the order of the pairs
//!   or of the two mates of a pair, except through the single-precision mean MAPQ when the MAPQs of the mapped reads
//!   sum past 2^24 (more than 65,000 reads at MAPQ 255).
//! - `reservoir_sampled`: whether `--max-depth` capped the locus's reads; it sets `ReservoirSampling`.
//! - `typical_read_length`: the run's typical read length (the in-repeat read exemption scans the reference in
//!   windows of that length).
//!
//! What the caller does with each [`FastPathOutcome`] (C++ `processLocusFast` returns false for `Declined` and true
//! otherwise, after writing the record itself):
//!
//! - [`FastPathOutcome::Declined`]: genotype the locus with the full genotyper; under `only-quick`, write a skipped
//!   record with reason `only_quick` instead. Under `only-quick` only the rules that always decline
//!   apply (more than one reference region, not exactly one repeat variant, soft-clipped or in-repeat reads showing a
//!   longer allele, no unit with 2 votes for one bp size); `--plot-all`, RFC1, an IUPAC motif and plot conditions
//!   decline only under `auto`. Unlike the full genotyper, the quick genotyper ignores `--min-locus-coverage`.
//! - [`FastPathOutcome::Record`]: run the motif-composition hook (`addMotifComposition`) on the findings with
//!   `read_pairs`, then write the JSON record and the VCF records of `locus_spec` and `locus_findings`. The spec was
//!   decoded without flanks (`extendFlanks = false`). Its repeat findings carry `QuickGenotype` and, when the reads
//!   were sampled, `ReservoirSampling`.
//! - [`FastPathOutcome::NoRecord`]: the locus was handled and gets no record: a hom-ref call under `--skip-hom-ref`.
//! - [`FastPathOutcome::DecodeFailed`]: under `only-quick`, the locus specification could not be decoded: log
//!   `Error while processing <LocusId>: <error>` at error level and write a skipped record with the error's reason,
//!   unless `--skip-missing-genotypes` leaves it out.
//!
//! In every case but `Declined` the locus is done (C++ checkpoints it for `--resume`). An `Err` is a failure the C++
//! code does not catch here (reading the reference around the locus).

use std::collections::BTreeMap;
use std::sync::Arc;

use rust_htslib::htslib::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CIGAR_MASK, BAM_CIGAR_SHIFT, BAM_CINS,
    BAM_CMATCH, BAM_CREF_SKIP, BAM_CSOFT_CLIP,
};

use crate::alignment::graph_variant_alignment_stats::MIN_BREAKPOINT_SPAN;
use crate::catalog::locus_description::{LocusDescription, VariantTypeFromUser};
use crate::catalog::spec_decoding::decode_locus_specification;
use crate::core::common::{determine_expected_allele_count, AlleleCount};
use crate::core::count_table::CountTable;
use crate::core::genomic_region::GenomicRegion;
use crate::core::locus_stats::LocusStatsCalculatorFromReadAlignments;
use crate::core::params::{GenotypingApproach, ProgramParameters};
use crate::core::read::{FullRead, FullReadPair};
use crate::core::reference::FastaReference;
use crate::core::repeat_purity::compute_repeat_sequence_purity;
use crate::core::weighted_purity::WeightedPurityCalculator;
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::locus::allele_quality_metrics::AlleleMetrics;
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::LocusSpecification;
use crate::locus::longest_pure_segments::PartsOfAlleleMissingFromConsensus;
use crate::locus::motif_composition::compute_aligned_end;
use crate::locus::repeat_tract_edges::RepeatTractEdges;
use crate::locus::variant_analyzer::has_insufficient_breakpoint_coverage;
use crate::locus::variant_findings::{GenotypeFilter, RepeatFindings, VariantFindings};
use crate::locus::variant_specification::VariantType;
use crate::modes::optimized_streaming::{thread_cpu_milliseconds_since, thread_cpu_time};
use crate::modes::{is_repeat_genotype_hom_ref, needs_consensus_sequences};
use crate::reviewer::consensus::{split_tracts_by_haplotype, AlleleConsensus, PositionVotes};
use crate::reviewer::metrics::compute_strand_bias_binomial_phred;
use crate::reviewer::workflow::should_plot_read_visualization;
use crate::{Error, Result};

/// The weighted-purity test IrrPairFinder uses to recognize in-repeat reads (`HtsLowMemStreamingHelpers.cpp:439-440`)
const MIN_WEIGHTED_PURITY_OF_IN_REPEAT_READ: f64 = 0.90;

/// A reference window at least this pure exempts a locus from the in-repeat read rule. Lower than
/// [`MIN_WEIGHTED_PURITY_OF_IN_REPEAT_READ`], because reads from an imperfect repeat score higher than its reference
/// (`HtsLowMemStreamingHelpers.cpp:482-485`).
const MIN_WEIGHTED_PURITY_OF_REFERENCE_STRETCH: f64 = 0.75;

/// The weight of every consensus vote: the full genotyper uses the same constant, so both reduce to a majority vote
/// (`HtsLowMemStreamingHelpers.cpp:1301-1303`)
const CONSENSUS_QUALITY_WEIGHT: f64 = 0.99;

/// What [`process_read`] finds in one read (`FastReadAnalysisResult`, `HtsLowMemStreamingHelpers.hh:26-58`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastReadAnalysisResult {
    /// The size vote: aligned bases in the locus plus whole-motif insertions at or near it
    /// ([`RepeatTractEdges::allele_length`]), plus the motif copies that its soft clips continue
    pub repeat_sequence_size_in_base_pairs: i32,
    pub overlaps_repeats: bool,
    pub is_spanning_read: bool,
    /// Aligned to at least [`MIN_BREAKPOINT_SPAN`] reference bases on each side of the locus start
    pub spans_left_breakpoint: bool,
    /// Aligned to at least [`MIN_BREAKPOINT_SPAN`] reference bases on each side of the locus end
    pub spans_right_breakpoint: bool,
    pub soft_clipped_bases_contain_repetitive_sequence: bool,
    /// Bases of insertions in the locus whose length is not a whole number of motifs
    pub inserted_bases_within_repeat: i32,
    /// Overlap with the locus of deletions whose length is not a whole number of motifs
    pub deleted_bases_within_repeat: i32,
    /// Read bases between the locus edges that match a perfect repeat of the motif (ReadRepeatPurity numerator)
    pub matched_bases_within_repeat: i32,
    /// Read bases between the locus edges (ReadRepeatPurity denominator)
    pub repeat_read_bases: i32,
    /// The read's repeat tract in read coordinates, for the consensus sequences; -1 when it is not usable (an edge no
    /// operation places, an empty tract, or one past the read's end)
    pub repeat_tract_start: i32,
    pub repeat_tract_length: i32,
    /// Bases of the whole-motif insertions just outside the locus that the size vote counts but the tract leaves out,
    /// before the locus start and after the locus end
    pub whole_motif_inserted_bases_left_of_repeat_tract: i32,
    pub whole_motif_inserted_bases_right_of_repeat_tract: i32,
}

impl Default for FastReadAnalysisResult {
    fn default() -> Self {
        Self {
            repeat_sequence_size_in_base_pairs: 0,
            overlaps_repeats: false,
            is_spanning_read: false,
            spans_left_breakpoint: false,
            spans_right_breakpoint: false,
            soft_clipped_bases_contain_repetitive_sequence: false,
            inserted_bases_within_repeat: 0,
            deleted_bases_within_repeat: 0,
            matched_bases_within_repeat: 0,
            repeat_read_bases: 0,
            repeat_tract_start: -1,
            repeat_tract_length: -1,
            whole_motif_inserted_bases_left_of_repeat_tract: 0,
            whole_motif_inserted_bases_right_of_repeat_tract: 0,
        }
    }
}

/// Whether `sequence` is a rotation of `motif`, which is when both have the same canonical motif, the rotation that
/// sorts first (`minimalMotifUnderShift` and `computeCanonicalMotif` without the reverse complement, the only way it is
/// called; `HtsLowMemStreamingHelpers.cpp:138-164`)
fn is_rotation_of(sequence: &[u8], motif: &[u8]) -> bool {
    sequence == motif
        || (sequence.len() == motif.len()
            && (1..motif.len()).any(|shift| {
                let (head, tail) = motif.split_at(shift);
                sequence.starts_with(tail) && sequence.ends_with(head)
            }))
}

/// The number of consecutive copies of `motif` at the start of `sequence`, or at its end when `from_end`. The comparison
/// is deliberately case-sensitive: a lowercase (low-quality) base ends the run, which works as a base-quality filter
/// (making it case-insensitive lost 1,018 exact calls on HG002 chr22) (`extendRepeatIntoSequence`,
/// `HtsLowMemStreamingHelpers.cpp:166-192`).
fn extend_repeat_into_sequence(motif: &[u8], sequence: &[u8], from_end: bool) -> i32 {
    let motif_length = motif.len();
    let mut num_pure_repeats = 0;
    let mut offset = 0;
    while offset + motif_length <= sequence.len() {
        let copy = if from_end {
            &sequence[sequence.len() - offset - motif_length..sequence.len() - offset]
        } else {
            &sequence[offset..offset + motif_length]
        };
        if copy != motif {
            break;
        }
        num_pure_repeats += 1;
        offset += motif_length;
    }
    num_pure_repeats
}

/// Counts the repeat copies that continue from the locus into the read's aligned flank and, when the flank left after
/// them is at most 2 motifs + 1 long, into the soft clip beyond it; returns the soft clip's copies and whether the read
/// still spans the locus on this side, which it doesn't when the flank, or what is left of it after its copies, is
/// shorter than a motif. `from_end` is true for the left side, whose flank and clip end next to the locus
/// (`extendRepeatsIntoFlank`, `HtsLowMemStreamingHelpers.cpp:194-238`).
fn extend_repeats_into_flank<'s>(
    locus_motif: &[u8],
    flanking_sequence: &'s [u8],
    soft_clip_sequence: &'s [u8],
    from_end: bool,
    mut is_spanning_read: bool,
) -> (i32, bool) {
    let locus_motif_size = locus_motif.len() as i32;
    let flanking_sequence_size = flanking_sequence.len() as i32;
    let soft_clip_sequence_size = soft_clip_sequence.len() as i32;
    let mut num_extra_repeats = 0;
    let mut num_flanking_repeats = 0;

    // The motif copy next to the locus, from the end of a left-side sequence or the start of a right-side one
    let motif_next_to_the_locus = |sequence: &'s [u8]| -> &'s [u8] {
        if from_end {
            &sequence[sequence.len() - locus_motif.len()..]
        } else {
            &sequence[..locus_motif.len()]
        }
    };

    if flanking_sequence_size >= locus_motif_size {
        let flanking_motif = motif_next_to_the_locus(flanking_sequence);
        if is_rotation_of(flanking_motif, locus_motif) {
            num_flanking_repeats =
                extend_repeat_into_sequence(flanking_motif, flanking_sequence, from_end);
        }
    }

    let flank_left_after_repeats = flanking_sequence_size - num_flanking_repeats * locus_motif_size;
    if flanking_sequence_size < locus_motif_size || flank_left_after_repeats < locus_motif_size {
        is_spanning_read = false;
    }

    if soft_clip_sequence_size >= locus_motif_size
        && flank_left_after_repeats <= 2 * locus_motif_size + 1
    {
        let soft_clip_motif = motif_next_to_the_locus(soft_clip_sequence);
        if is_rotation_of(soft_clip_motif, locus_motif) {
            num_extra_repeats +=
                extend_repeat_into_sequence(soft_clip_motif, soft_clip_sequence, from_end);
        }
    }

    (num_extra_repeats, is_spanning_read)
}

/// `std::string::substr(position, count)` of the read bases: at most `count` bases from `position`, where a negative
/// count (a huge `size_t` in C++) takes the rest. A position outside the bases, for which C++ throws `std::out_of_range`
/// and which only a CIGAR inconsistent with the read's length gives, yields no bases.
fn substr(bases: &[u8], position: i32, count: i64) -> &[u8] {
    if position < 0 || position as usize > bases.len() {
        return &[];
    }
    let start = position as usize;
    let end = if count < 0 {
        bases.len()
    } else {
        start.saturating_add(count as usize).min(bases.len())
    };
    &bases[start..end]
}

/// Analyzes one read against the repeat at [`locus_start`, `locus_end`) (0-based, half-open): whether it overlaps,
/// spans or supports a breakpoint of the repeat, its size vote, its impurity and purity counts, its repeat tract, and
/// whether its soft clips continue the repeat (`processRead`, `HtsLowMemStreamingHelpers.cpp:240-436`).
///
/// The CIGAR walk sets two independent flags, one when any alignment operation reaches 2 bp past the locus start on the
/// left and one when any reaches 2 bp past its end on the right; `extend_repeats_into_flank` then revokes spanning on a
/// side whose aligned flank holds less than a motif outside the repeat. As in C++, the read start and end are 32-bit
/// unsigned and the operation positions 32-bit signed (wrapping), which is exact for any real alignment.
pub fn process_read(
    read: &FullRead,
    locus_start: i64,
    locus_end: i64,
    locus_motif: &str,
) -> FastReadAnalysisResult {
    let mut result = FastReadAnalysisResult::default();
    let read_start = read.s.pos as u32;
    let read_end = compute_aligned_end(read) as u32;
    if i64::from(read_start) >= locus_end || i64::from(read_end) <= locus_start {
        return result;
    }
    result.overlaps_repeats = true;

    let motif_size = locus_motif.len() as i32;
    let mut spans_repeats_on_left = false;
    let mut spans_repeats_on_right = false;
    let mut length_of_left_soft_clips = 0;
    let mut length_of_right_soft_clips = 0;
    let mut ref_offset: i32 = 0;
    let mut read_position: i32 = 0;
    let mut read_position_at_locus_start: i32 = -1;
    let mut read_position_at_locus_end: i32 = -1;
    let mut tract_edges = RepeatTractEdges::new(locus_start, locus_end, motif_size);

    for &cigar_operation in &read.s.cigar {
        let op = cigar_operation & BAM_CIGAR_MASK;
        let op_length = (cigar_operation >> BAM_CIGAR_SHIFT) as i32;
        let op_ref_start = read_start.wrapping_add(ref_offset as u32) as i32;
        let op_ref_end = match op {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF | BAM_CDEL => op_ref_start.wrapping_add(op_length),
            BAM_CINS | BAM_CSOFT_CLIP => op_ref_start,
            _ => {
                if op == BAM_CREF_SKIP {
                    // Skipped reference bases (N) consume no read bases but move the later operations along the
                    // reference
                    ref_offset = ref_offset.wrapping_add(op_length);
                } else if op != BAM_CHARD_CLIP {
                    log::warn!(
                        "Unexpected CIGAR operation '{op}' in read {}",
                        read.r.read_id()
                    );
                }
                continue;
            }
        };
        let (op_ref_start, op_ref_end) = (i64::from(op_ref_start), i64::from(op_ref_end));

        const MIN_OVERHANG_FOR_SPANNING_READ: i64 = 2;
        if locus_start - op_ref_start >= MIN_OVERHANG_FOR_SPANNING_READ {
            spans_repeats_on_left = true;
        }
        if op_ref_end - locus_end >= MIN_OVERHANG_FOR_SPANNING_READ {
            spans_repeats_on_right = true;
        }

        // A deletion consumes no read bases, so a locus edge inside (or at the end of) one maps to the current read
        // position, the first read base after the deleted stretch
        for (locus_edge, read_position_at_edge) in [
            (locus_start, &mut read_position_at_locus_start),
            (locus_end, &mut read_position_at_locus_end),
        ] {
            if *read_position_at_edge == -1
                && op_ref_start <= locus_edge
                && op_ref_end >= locus_edge
            {
                let offset = if op == BAM_CDEL {
                    0
                } else {
                    locus_edge - op_ref_start
                };
                *read_position_at_edge = (i64::from(read_position) + offset) as i32;
            }
        }

        tract_edges.add_operation(op, op_length, op_ref_start, read_position);

        match op {
            // Impurity insertions only: whole-motif insertions are repeat-count changes the genotype captures
            BAM_CINS => {
                if op_ref_start >= locus_start
                    && op_ref_start <= locus_end
                    && op_length % motif_size != 0
                {
                    result.inserted_bases_within_repeat += op_length;
                }
            }
            BAM_CSOFT_CLIP => {
                if ref_offset == 0 {
                    length_of_left_soft_clips = op_length;
                } else {
                    length_of_right_soft_clips = op_length;
                }
            }
            // Impurity deletions only: the overlap with the locus of a deletion that is not a whole number of motifs
            BAM_CDEL => {
                if op_length % motif_size != 0 {
                    let overlap_start = op_ref_start.max(locus_start);
                    let overlap_end = op_ref_end.min(locus_end);
                    if overlap_end > overlap_start {
                        result.deleted_bases_within_repeat += (overlap_end - overlap_start) as i32;
                    }
                }
            }
            _ => {}
        }

        if matches!(op, BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF | BAM_CDEL) {
            ref_offset = ref_offset.wrapping_add(op_length);
        }
        if matches!(
            op,
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF | BAM_CINS | BAM_CSOFT_CLIP
        ) {
            read_position = read_position.wrapping_add(op_length);
        }
    }

    result.repeat_sequence_size_in_base_pairs = tract_edges.allele_length;
    result.whole_motif_inserted_bases_left_of_repeat_tract =
        tract_edges.whole_motif_inserted_bases_left_of_tract;
    result.whole_motif_inserted_bases_right_of_repeat_tract =
        tract_edges.whole_motif_inserted_bases_right_of_tract;

    result.is_spanning_read = spans_repeats_on_left && spans_repeats_on_right;
    // Breakpoint support follows the full genotyper's rule, which needs more aligned bases on each side than the
    // overhang that makes a read spanning
    let min_breakpoint_span = i64::from(MIN_BREAKPOINT_SPAN);
    let (read_start, read_end) = (i64::from(read_start), i64::from(read_end));
    result.spans_left_breakpoint = locus_start - read_start >= min_breakpoint_span
        && read_end - locus_start >= min_breakpoint_span;
    result.spans_right_breakpoint = read_end - locus_end >= min_breakpoint_span
        && locus_end - read_start >= min_breakpoint_span;

    let read_sequence = read.r.sequence();
    let bases = read_sequence.as_bytes();
    let read_sequence_length = bases.len() as i32;

    // ReadRepeatPurity: the read bases between the locus edges against a perfect repeat anchored at the locus start
    if read_position_at_locus_start >= 0
        && read_position_at_locus_end >= read_position_at_locus_start
        && read_position_at_locus_end <= read_sequence_length
    {
        let repeat_tract = &read_sequence
            [read_position_at_locus_start as usize..read_position_at_locus_end as usize];
        let purity = compute_repeat_sequence_purity(repeat_tract, locus_motif);
        result.matched_bases_within_repeat = purity.matched_bases as i32;
        result.repeat_read_bases = purity.total_bases as i32;
    }

    // The repeat tract for the consensus sequences, from the tract edges rather than the anchors above
    if tract_edges.start >= 0
        && tract_edges.end > tract_edges.start
        && tract_edges.end <= read_sequence_length
    {
        result.repeat_tract_start = tract_edges.start;
        result.repeat_tract_length = tract_edges.end - tract_edges.start;
    }

    let left_flank_bases: &[u8] = if read_position_at_locus_start > 0 {
        substr(
            bases,
            length_of_left_soft_clips,
            i64::from(read_position_at_locus_start - length_of_left_soft_clips),
        )
    } else {
        &[]
    };
    let right_flank_bases: &[u8] =
        if read_position_at_locus_end >= 0 && read_position_at_locus_end <= read_sequence_length {
            if length_of_right_soft_clips > 0 {
                let count = 0.max(
                    read_sequence_length - read_position_at_locus_end - length_of_right_soft_clips,
                );
                substr(bases, read_position_at_locus_end, i64::from(count))
            } else {
                substr(bases, read_position_at_locus_end, -1)
            }
        } else {
            &[]
        };
    let left_soft_clip_sequence: &[u8] = if length_of_left_soft_clips > 0 {
        substr(bases, 0, i64::from(length_of_left_soft_clips))
    } else {
        &[]
    };
    let right_soft_clip_sequence: &[u8] = if length_of_right_soft_clips > 0 {
        substr(bases, read_sequence_length - length_of_right_soft_clips, -1)
    } else {
        &[]
    };

    let motif = locus_motif.as_bytes();
    let (num_extra_repeats_left, is_spanning_read_left) = extend_repeats_into_flank(
        motif,
        left_flank_bases,
        left_soft_clip_sequence,
        true,
        result.is_spanning_read,
    );
    let (num_extra_repeats_right, is_spanning_read_right) = extend_repeats_into_flank(
        motif,
        right_flank_bases,
        right_soft_clip_sequence,
        false,
        result.is_spanning_read,
    );

    result.is_spanning_read = is_spanning_read_left && is_spanning_read_right;
    if num_extra_repeats_left > 0 || num_extra_repeats_right > 0 {
        result.soft_clipped_bases_contain_repetitive_sequence = true;
        result.repeat_sequence_size_in_base_pairs +=
            (num_extra_repeats_left + num_extra_repeats_right) * motif_size;
    }

    result
}

/// Whether at least two reads (both mates of every pair, wherever they are aligned, placed unmapped mates included) are
/// in-repeat reads for the motif (weighted purity at least 0.90), the evidence of an allele longer than a read, which
/// the quick genotyper can't size. Always false for a homopolymer: failed two-color reads are runs of G, which pass as
/// in-repeat reads at C and G homopolymers, and A and T homopolymers keep the same routing on purpose
/// (`hasEnoughInRepeatReadsForFullGenotyping`, `HtsLowMemStreamingHelpers.cpp:442-473`).
pub fn has_enough_in_repeat_reads_for_full_genotyping(
    read_pairs: &[Arc<FullReadPair>],
    locus_motif: &str,
) -> bool {
    if locus_motif.len() == 1 {
        return false;
    }
    // Two, so that a single read from another copy of the motif elsewhere in the genome isn't enough
    const MIN_IN_REPEAT_READS: i32 = 2;

    let purity_calculator = WeightedPurityCalculator::new(locus_motif);
    let mut num_in_repeat_reads = 0;
    for read in read_pairs
        .iter()
        .flat_map(|read_pair| [&read_pair.first_mate, &read_pair.second_mate])
        .flatten()
    {
        if purity_calculator.meets_min_purity(
            read.r.sequence().as_bytes(),
            MIN_WEIGHTED_PURITY_OF_IN_REPEAT_READ,
        ) {
            num_in_repeat_reads += 1;
            if num_in_repeat_reads >= MIN_IN_REPEAT_READS {
                return true;
            }
        }
    }
    false
}

/// Whether some read-length window of the reference sequence, scanned in steps of a tenth of a read, is nearly pure
/// repeat of the motif (weighted purity at least 0.75), in which case in-repeat reads at the locus are no evidence of an
/// expansion (`hasReadLengthStretchOfInRepeatSequence`, `HtsLowMemStreamingHelpers.cpp:476-497`).
pub fn has_read_length_stretch_of_in_repeat_sequence(
    reference_sequence: &str,
    locus_motif: &str,
    read_length: i32,
) -> bool {
    let sequence = reference_sequence.as_bytes();
    if read_length <= 0 || sequence.len() < read_length as usize {
        return false;
    }
    let read_length = read_length as usize;
    let purity_calculator = WeightedPurityCalculator::new(locus_motif);
    let step = 1.max(read_length / 10);
    (0..=sequence.len() - read_length)
        .step_by(step)
        .any(|start| {
            purity_calculator.meets_min_purity(
                &sequence[start..start + read_length],
                MIN_WEIGHTED_PURITY_OF_REFERENCE_STRETCH,
            )
        })
}

/// Read counts by repeat size in bp converted to counts by whole units (bp / motif size, rounded down), adding up the
/// sizes that round to the same number of units (`countReadsByRepeatSizeInUnits`,
/// `HtsLowMemStreamingHelpers.cpp:500-506`).
pub fn count_reads_by_repeat_size_in_units(
    read_counts_by_repeat_size_in_base_pairs: &BTreeMap<i32, i32>,
    motif_size: i32,
) -> CountTable {
    let mut read_counts_by_repeat_size_in_units = CountTable::new();
    for (&size, &count) in read_counts_by_repeat_size_in_base_pairs {
        read_counts_by_repeat_size_in_units.increment_count_of(size / motif_size, count);
    }
    read_counts_by_repeat_size_in_units
}

/// One spanning read's repeat tract, for the consensus sequences (`FastPathSpanningTract`,
/// `HtsLowMemStreamingHelpers.hh:269-283`). `bases` is the tract within the read's own bases (uppercase where the base
/// quality is above 20, lowercase at or below).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FastPathSpanningTract<'a> {
    pub bases: &'a [u8],
    /// The allele size in whole units the read voted for
    pub allele_units: i32,
    /// The units the read's vote counts but its tract leaves out, at the left and right edges
    pub units_left_of_tract: i32,
    pub units_right_of_tract: i32,
    pub is_reversed: bool,
    pub mapq: u8,
    /// Of those units, how many the read shows continuing the tract's period exactly
    pub units_left_of_tract_that_continue_the_period: i32,
    pub units_right_of_tract_that_continue_the_period: i32,
}

/// The number of whole repeat units, at most `max_units`, that the read's bases just before (`toward_the_left`) or just
/// after the repeat tract [`tract_start`, `tract_end`) show continuing the tract's period exactly, base by base: each
/// base must equal, ignoring case, the base one motif length further into the tract, and an N never does
/// (`countUnitsContinuingTheTractPeriod`, `HtsLowMemStreamingHelpers.cpp:509-541`).
pub fn count_units_continuing_the_tract_period(
    read_bases: &[u8],
    tract_start: i32,
    tract_end: i32,
    motif_size: i32,
    max_units: i32,
    toward_the_left: bool,
) -> i32 {
    let same_base = |first: u8, second: u8| {
        let upper_first = first.to_ascii_uppercase();
        upper_first != b'N' && upper_first == second.to_ascii_uppercase()
    };
    let max_bases = max_units * motif_size;
    let mut periodic_bases = 0;
    if toward_the_left {
        let mut position = tract_start - 1;
        while position >= 0
            && periodic_bases < max_bases
            && position + motif_size < tract_end
            && same_base(
                read_bases[position as usize],
                read_bases[(position + motif_size) as usize],
            )
        {
            periodic_bases += 1;
            position -= 1;
        }
    } else {
        let mut position = tract_end;
        while position < read_bases.len() as i32
            && periodic_bases < max_bases
            && position - motif_size >= tract_start
            && same_base(
                read_bases[position as usize],
                read_bases[(position - motif_size) as usize],
            )
        {
            periodic_bases += 1;
            position += 1;
        }
    }
    periodic_bases / motif_size
}

/// Whether the tracts' reads have a mean MAPQ of at least 20
fn has_sufficient_mean_mapq(tracts: &[&FastPathSpanningTract]) -> bool {
    let mapq_sum: i64 = tracts.iter().map(|tract| i64::from(tract.mapq)).sum();
    mapq_sum >= 20 * tracts.len() as i64
}

/// Splits the equal-length spanning tracts of a homozygous-size diploid call into two sequence haplotypes by
/// [`split_tracts_by_haplotype`], each of which must have a mean MAPQ of at least 20. Returns the two clusters, or None
/// (`trySplitHomozygousFastPathTracts`, `HtsLowMemStreamingHelpers.cpp:544-696`).
///
/// # Panics
///
/// If a tract is shorter than `tract_length`.
pub fn try_split_homozygous_fast_path_tracts<'t, 'a>(
    tracts: &[&'t FastPathSpanningTract<'a>],
    tract_length: i32,
) -> Option<(
    Vec<&'t FastPathSpanningTract<'a>>,
    Vec<&'t FastPathSpanningTract<'a>>,
)> {
    let bases_and_strands: Vec<(&[u8], bool)> = tracts
        .iter()
        .map(|tract| (tract.bases, tract.is_reversed))
        .collect();
    let [cluster0, cluster1] =
        split_tracts_by_haplotype(&bases_and_strands, tract_length as usize)?.map(|cluster| {
            cluster
                .into_iter()
                .map(|index| tracts[index])
                .collect::<Vec<_>>()
        });
    (has_sufficient_mean_mapq(&cluster0) && has_sufficient_mean_mapq(&cluster1))
        .then_some((cluster0, cluster1))
}

/// Splits the spanning tracts of a homozygous-size diploid call into two alleles that differ by less than a repeat
/// unit: exactly two tract lengths must have at least 3 reads and a 25% share of the call's tracts, and the reads of
/// each must be on both strands and have a mean MAPQ of at least 20. Tracts of the same size that differ by a unit or
/// more don't show two alleles: the aligner placed an inserted unit inside some and just outside the others. Returns the
/// tracts of the two lengths, or None (not in C++).
fn try_split_homozygous_fast_path_tracts_by_length<'t, 'a>(
    allele_units: i32,
    spanning_read_tracts: &'t [FastPathSpanningTract<'a>],
    motif_size: i32,
) -> Option<(
    Vec<&'t FastPathSpanningTract<'a>>,
    Vec<&'t FastPathSpanningTract<'a>>,
)> {
    let mut tracts_by_length: BTreeMap<usize, Vec<&FastPathSpanningTract>> = BTreeMap::new();
    for tract in spanning_read_tracts {
        if tract.allele_units == allele_units {
            tracts_by_length
                .entry(tract.bases.len())
                .or_default()
                .push(tract);
        }
    }
    let num_tracts: usize = tracts_by_length.values().map(Vec::len).sum();
    tracts_by_length.retain(|_, tracts| tracts.len() >= 3 && tracts.len() * 4 >= num_tracts);
    let [shorter, longer]: [Vec<&FastPathSpanningTract>; 2] = tracts_by_length
        .into_values()
        .collect::<Vec<_>>()
        .try_into()
        .ok()?;
    if longer[0].bases.len() - shorter[0].bases.len() >= motif_size as usize {
        return None;
    }
    let is_on_both_strands = |tracts: &[&FastPathSpanningTract]| {
        tracts.iter().any(|tract| tract.is_reversed)
            && tracts.iter().any(|tract| !tract.is_reversed)
    };
    [&shorter, &longer]
        .iter()
        .all(|tracts| is_on_both_strands(tracts) && has_sufficient_mean_mapq(tracts))
        .then_some((shorter, longer))
}

/// What [`process_locus_fast`] did with a locus; see the module documentation for what the caller does with each.
#[derive(Debug)]
pub enum FastPathOutcome {
    /// The quick genotyper can't call the locus: the full genotyper takes it
    Declined,
    /// The locus's record, to be written after the motif-composition hook
    Record {
        locus_spec: Box<LocusSpecification>,
        locus_findings: LocusFindings,
    },
    /// The locus is done and gets no record (a hom-ref call under `--skip-hom-ref`)
    NoRecord,
    /// Under `only-quick`, decoding the locus specification failed with this error
    DecodeFailed(Error),
}

/// The spanning reads of one size in bp, for the allele quality metrics (`SpanningReadStats`,
/// `HtsLowMemStreamingHelpers.cpp:855-862`)
#[derive(Debug, Clone, Copy, Default)]
struct SpanningReadStats {
    forward_reads: i32,
    reverse_reads: i32,
    inserted_bases: i64,
    deleted_bases: i64,
    /// ReadRepeatPurity numerator and denominator
    matched_repeat_read_bases: i64,
    total_repeat_read_bases: i64,
}

/// What the reads of a locus vote for (`HtsLowMemStreamingHelpers.cpp:849-975`)
#[derive(Debug, Default)]
struct ReadVotes<'a> {
    /// The size votes of the reads whose soft clips continue the repeat
    soft_clipped_read_repeat_sequence_sizes: Vec<i32>,
    /// Read counts by size in bp: spanning reads, and flanking reads (anchored on one side only, a lower bound)
    spanning: BTreeMap<i32, i32>,
    flanking: BTreeMap<i32, i32>,
    spanning_stats: BTreeMap<i32, SpanningReadStats>,
    spanning_read_tracts: Vec<FastPathSpanningTract<'a>>,
    num_reads_spanning_left_breakpoint: i32,
    num_reads_spanning_right_breakpoint: i32,
}

/// Runs [`process_read`] on every mapped primary read on the locus contig (skipping MAPQ <= 3 when the locus's mean
/// MAPQ is at least 20) and collects the votes of those that overlap the repeat (`HtsLowMemStreamingHelpers.cpp:891-975`)
fn collect_read_votes<'a>(
    read_pairs: &'a [Arc<FullReadPair>],
    locus_reference_region: &GenomicRegion,
    locus_motif: &str,
    average_mapq_at_locus: f32,
    build_consensus: bool,
) -> ReadVotes<'a> {
    let motif_size = locus_motif.len() as i32;
    let mut votes = ReadVotes::default();
    for read in read_pairs
        .iter()
        .flat_map(|read_pair| [&read_pair.first_mate, &read_pair.second_mate])
        .flatten()
    {
        if !read.s.is_mapped || read.s.is_supplementary_alignment || read.s.is_secondary_alignment {
            continue;
        }
        if read.s.chrom_id != locus_reference_region.contig_index {
            continue;
        }
        if read.s.mapq <= 3 && average_mapq_at_locus >= 20.0 {
            continue;
        }

        let analysis = process_read(
            read,
            locus_reference_region.start,
            locus_reference_region.end,
            locus_motif,
        );
        if !analysis.overlaps_repeats {
            continue;
        }
        if analysis.spans_left_breakpoint {
            votes.num_reads_spanning_left_breakpoint += 1;
        }
        if analysis.spans_right_breakpoint {
            votes.num_reads_spanning_right_breakpoint += 1;
        }

        let size = analysis.repeat_sequence_size_in_base_pairs;
        let soft_clips_continue_the_repeat =
            analysis.soft_clipped_bases_contain_repetitive_sequence;
        if analysis.is_spanning_read && !soft_clips_continue_the_repeat {
            *votes.spanning.entry(size).or_insert(0) += 1;
            let stats = votes.spanning_stats.entry(size).or_default();
            if read.r.is_reversed() {
                stats.reverse_reads += 1;
            } else {
                stats.forward_reads += 1;
            }
            stats.inserted_bases += i64::from(analysis.inserted_bases_within_repeat);
            stats.deleted_bases += i64::from(analysis.deleted_bases_within_repeat);
            stats.matched_repeat_read_bases += i64::from(analysis.matched_bases_within_repeat);
            stats.total_repeat_read_bases += i64::from(analysis.repeat_read_bases);
            if build_consensus && analysis.repeat_tract_length > 0 {
                let read_bases = read.r.sequence().as_bytes();
                let tract_start = analysis.repeat_tract_start;
                let tract_end = tract_start + analysis.repeat_tract_length;
                let units_left_of_tract =
                    analysis.whole_motif_inserted_bases_left_of_repeat_tract / motif_size;
                let units_right_of_tract =
                    analysis.whole_motif_inserted_bases_right_of_repeat_tract / motif_size;
                votes.spanning_read_tracts.push(FastPathSpanningTract {
                    bases: &read_bases[tract_start as usize..tract_end as usize],
                    allele_units: size / motif_size,
                    units_left_of_tract,
                    units_right_of_tract,
                    is_reversed: read.r.is_reversed(),
                    mapq: read.s.mapq.min(255) as u8,
                    units_left_of_tract_that_continue_the_period:
                        count_units_continuing_the_tract_period(
                            read_bases,
                            tract_start,
                            tract_end,
                            motif_size,
                            units_left_of_tract,
                            true,
                        ),
                    units_right_of_tract_that_continue_the_period:
                        count_units_continuing_the_tract_period(
                            read_bases,
                            tract_start,
                            tract_end,
                            motif_size,
                            units_right_of_tract,
                            false,
                        ),
                });
            }
        }
        if soft_clips_continue_the_repeat {
            votes.soft_clipped_read_repeat_sequence_sizes.push(size);
        }
        if !analysis.is_spanning_read && !soft_clips_continue_the_repeat {
            *votes.flanking.entry(size).or_insert(0) += 1;
        }
    }
    votes
}

/// The stutter-collapse threshold: a diploid call whose two alleles are 1 or 2 units apart keeps only the major allele
/// when the minor allele has fewer votes than this ratio of the major's; 0 (never) for other gaps and for motifs longer
/// than 6 bp (`HtsLowMemStreamingHelpers.cpp:1082-1106`)
fn stutter_vote_ratio_threshold(gap_units: i32, motif_size: i32) -> f64 {
    match (gap_units, motif_size) {
        (1, 1 | 2) => 0.30,
        (1, 3) => 0.28,
        (1, 4 | 5) => 0.25,
        (1, 6) => 0.21,
        (2, 1 | 2) => 0.25,
        (2, 3) => 0.21,
        (2, 4) => 0.19,
        (2, 5) => 0.18,
        (2, 6) => 0.12,
        _ => 0.0,
    }
}

/// Which spanning reads an allele's quality metrics count (`clusterTarget`, `HtsLowMemStreamingHelpers.cpp:1196-1198`)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ReadCluster {
    /// Every spanning read (a homozygous or hemizygous call)
    All,
    /// The reads nearer the short allele (ties to it) or the long allele
    NearerShortAllele,
    NearerLongAllele,
}

/// The quick-path quality metrics of one allele from its spanning reads, which are mapped, primary, MAPQ-screened and
/// size one allele each: depth as matched repeat bases / allele length, strand-bias phred, mean impurity indels and
/// read repeat purity; QD and the flank-normalized depths are left at 0 (`buildAlleleMetrics`,
/// `HtsLowMemStreamingHelpers.cpp:1199-1259`).
fn build_allele_metrics(
    allele_number: i32,
    allele_units: i32,
    cluster: ReadCluster,
    genotype: &RepeatGenotype,
    motif_size: i32,
    votes: &ReadVotes,
) -> AlleleMetrics {
    let short_allele_units = genotype.short_allele_size_in_units();
    let long_allele_units = genotype.long_allele_size_in_units();
    let mut depth = 0;
    let mut matched_repeat_bases = 0i64;
    let mut stats_sum = SpanningReadStats::default();
    for (&size, &count) in &votes.spanning {
        if cluster != ReadCluster::All {
            let units = size / motif_size;
            let nearer_short =
                (units - short_allele_units).abs() <= (units - long_allele_units).abs();
            if nearer_short != (cluster == ReadCluster::NearerShortAllele) {
                continue;
            }
        }
        depth += count;
        matched_repeat_bases += i64::from(size) * i64::from(count);
        if let Some(stats) = votes.spanning_stats.get(&size) {
            stats_sum.forward_reads += stats.forward_reads;
            stats_sum.reverse_reads += stats.reverse_reads;
            stats_sum.inserted_bases += stats.inserted_bases;
            stats_sum.deleted_bases += stats.deleted_bases;
            stats_sum.matched_repeat_read_bases += stats.matched_repeat_read_bases;
            stats_sum.total_repeat_read_bases += stats.total_repeat_read_bases;
        }
    }

    let mut allele = AlleleMetrics {
        allele_number,
        allele_size: allele_units,
        ..AlleleMetrics::default()
    };
    let allele_length_bp = i64::from(allele_units) * i64::from(motif_size);
    allele.depth = if allele_length_bp > 0 {
        matched_repeat_bases as f64 / allele_length_bp as f64
    } else {
        0.0
    };
    allele.high_quality_unambiguous_reads = depth;
    allele.strand_bias_binomial_phred =
        compute_strand_bias_binomial_phred(stats_sum.forward_reads, stats_sum.reverse_reads);
    if depth > 0 {
        allele.mean_inserted_bases_within_repeats =
            stats_sum.inserted_bases as f64 / f64::from(depth);
        allele.mean_deleted_bases_within_repeats =
            stats_sum.deleted_bases as f64 / f64::from(depth);
    }
    allele.read_repeat_purity = if stats_sum.total_repeat_read_bases > 0 {
        stats_sum.matched_repeat_read_bases as f64 / stats_sum.total_repeat_read_bases as f64
    } else {
        -1.0
    };
    allele
}

/// The key with the most reads, ties to the smallest key; the default key for an empty map
fn key_with_most_reads<K: Copy + Default>(reads_by_key: &BTreeMap<K, i32>) -> K {
    // `max_by_key` returns the last of equal maxima
    reads_by_key
        .iter()
        .rev()
        .max_by_key(|&(_, &reads)| reads)
        .map_or_else(K::default, |(&key, _)| key)
}

/// The consensus of equal-length tracts as a column-wise majority vote, with the parts of the allele it leaves out: the
/// units left and right of the tracts that most reads show (ties to the smaller numbers) and, of those reads, the units
/// that most of them show continuing the period. Without tracts the all-N consensus has the called allele's length
/// (`buildConsensusFromTractList`, `HtsLowMemStreamingHelpers.cpp:1304-1356`).
fn build_consensus_from_tract_list(
    allele_units: i32,
    tract_length: i32,
    tracts: &[&FastPathSpanningTract],
    motif_size: i32,
) -> (String, String, PartsOfAlleleMissingFromConsensus) {
    let mut consensus = AlleleConsensus {
        repeat_length: if tracts.is_empty() {
            allele_units * motif_size
        } else {
            tract_length
        },
        anchor_read_count: tracts.len() as i32,
        ..AlleleConsensus::default()
    };
    consensus.positions = vec![None; consensus.repeat_length.max(0) as usize];
    let mut reads_per_units_left_and_right_of_tract: BTreeMap<(i32, i32), i32> = BTreeMap::new();
    for tract in tracts {
        for (position, &base) in tract.bases.iter().enumerate() {
            consensus.positions[position]
                .get_or_insert_with(PositionVotes::default)
                .add_vote(base, CONSENSUS_QUALITY_WEIGHT);
        }
        *reads_per_units_left_and_right_of_tract
            .entry((tract.units_left_of_tract, tract.units_right_of_tract))
            .or_insert(0) += 1;
    }

    let units_left_and_right_of_tract =
        key_with_most_reads(&reads_per_units_left_and_right_of_tract);
    let mut reads_per_units_that_continue_the_period: BTreeMap<(i32, i32), i32> = BTreeMap::new();
    for tract in tracts {
        if (tract.units_left_of_tract, tract.units_right_of_tract) == units_left_and_right_of_tract
        {
            *reads_per_units_that_continue_the_period
                .entry((
                    tract.units_left_of_tract_that_continue_the_period,
                    tract.units_right_of_tract_that_continue_the_period,
                ))
                .or_insert(0) += 1;
        }
    }
    let units_that_continue_the_period =
        key_with_most_reads(&reads_per_units_that_continue_the_period);
    (
        consensus.to_string(),
        consensus.to_read_support_string(),
        PartsOfAlleleMissingFromConsensus {
            units_missing_at_the_left_edge: units_left_and_right_of_tract.0,
            units_missing_at_the_right_edge: units_left_and_right_of_tract.1,
            units_missing_at_the_left_edge_that_continue_the_period: units_that_continue_the_period
                .0,
            units_missing_at_the_right_edge_that_continue_the_period:
                units_that_continue_the_period.1,
            interrupting_indels: Vec::new(),
        },
    )
}

/// The tracts of the reads that voted for an allele, among them only those of the best-supported tract length (ties to
/// the shortest), which can be stacked column-wise; returns that length (0 without tracts) and the tracts
/// (`collectBestTractsForAllele`, `HtsLowMemStreamingHelpers.cpp:1357-1386`)
fn collect_best_tracts_for_allele<'t, 'a>(
    allele_units: i32,
    spanning_read_tracts: &'t [FastPathSpanningTract<'a>],
) -> (i32, Vec<&'t FastPathSpanningTract<'a>>) {
    let mut reads_per_tract_length: BTreeMap<i32, i32> = BTreeMap::new();
    for tract in spanning_read_tracts {
        if tract.allele_units == allele_units {
            *reads_per_tract_length
                .entry(tract.bases.len() as i32)
                .or_insert(0) += 1;
        }
    }
    let best_tract_length = key_with_most_reads(&reads_per_tract_length);
    let best_tracts = spanning_read_tracts
        .iter()
        .filter(|tract| {
            tract.allele_units == allele_units && tract.bases.len() as i32 == best_tract_length
        })
        .collect();
    (best_tract_length, best_tracts)
}

/// The consensus sequences of the called alleles, their read support and the parts of the alleles they leave out, from
/// the spanning reads that voted for each allele. A homozygous-size diploid call may be split into two alleles that
/// differ in sequence or, by less than a repeat unit, in length (ordered by length, then sequence); otherwise its one
/// consensus is repeated (`HtsLowMemStreamingHelpers.cpp:1294-1434`, which splits only by sequence).
fn consensus_sequences(
    genotype: &RepeatGenotype,
    spanning_read_tracts: &[FastPathSpanningTract],
    motif_size: i32,
) -> Vec<(String, String, PartsOfAlleleMissingFromConsensus)> {
    let short_allele_units = genotype.short_allele_size_in_units();
    let long_allele_units = genotype.long_allele_size_in_units();
    let build_allele_consensus = |allele_units: i32| {
        let (best_tract_length, best_tracts) =
            collect_best_tracts_for_allele(allele_units, spanning_read_tracts);
        build_consensus_from_tract_list(allele_units, best_tract_length, &best_tracts, motif_size)
    };

    if genotype.num_alleles() == 2 && short_allele_units == long_allele_units {
        let (best_tract_length, best_tracts) =
            collect_best_tracts_for_allele(short_allele_units, spanning_read_tracts);
        let clusters = try_split_homozygous_fast_path_tracts(&best_tracts, best_tract_length)
            .or_else(|| {
                try_split_homozygous_fast_path_tracts_by_length(
                    short_allele_units,
                    spanning_read_tracts,
                    motif_size,
                )
            });
        if let Some((tracts0, tracts1)) = clusters {
            // The clusters differ in length or at every heterozygous column, so their consensuses always differ
            let mut consensuses = [tracts0, tracts1].map(|tracts| {
                build_consensus_from_tract_list(
                    short_allele_units,
                    tracts[0].bases.len() as i32,
                    &tracts,
                    motif_size,
                )
            });
            consensuses.sort_by(|(first, ..), (second, ..)| {
                (first.len(), first).cmp(&(second.len(), second))
            });
            consensuses.into()
        } else {
            let consensus = build_consensus_from_tract_list(
                short_allele_units,
                best_tract_length,
                &best_tracts,
                motif_size,
            );
            vec![consensus.clone(), consensus]
        }
    } else {
        let mut consensuses = vec![build_allele_consensus(short_allele_units)];
        if genotype.num_alleles() == 2 {
            consensuses.push(build_allele_consensus(long_allele_units));
        }
        consensuses
    }
}

/// Marks findings as a quick genotype, records whether the reads were reservoir-sampled, and stops the genotyping clock
/// started under `--output-genotype-timing` (`annotateFastPathFindings`, `HtsLowMemStreamingHelpers.cpp:712-723`)
fn annotate_fast_path_findings(
    findings: &mut RepeatFindings,
    reservoir_sampled: bool,
    genotyping_start: Option<libc::timespec>,
) {
    findings.quick_genotype = true;
    findings.reservoir_sampling = reservoir_sampled;
    findings.genotyping_time_millis =
        genotyping_start.map(|start| thread_cpu_milliseconds_since(&start));
}

/// Quick-genotypes a locus from its cached read pairs, or declines it (`processLocusFast`,
/// `HtsLowMemStreamingHelpers.cpp:699-1449`); the module documentation gives the contract.
///
/// In order: under `auto`, decline `--plot-all` and RFC1 loci; always decline loci with more than one reference region
/// or anything but one Repeat or RareRepeat variant; decode without flanks (a failure declines under `auto`); under
/// `auto`, decline an IUPAC motif; estimate the locus statistics from the reads' linear alignments (at any depth:
/// `--min-locus-coverage` doesn't apply here); collect the votes of the mapped primary reads;
/// decline when 2 or more soft-clipped reads are longer than every spanning read, when 2 or more reads are in-repeat
/// reads (motifs of 2 bp or more) unless the reference near the locus has a read-length stretch of the repeat, or when
/// no unit has a bp size with 2 or more votes; assemble the genotype (top 1 or 2 units by votes, stutter collapse),
/// its LowDepth filter from the breakpoint-spanning reads and its CIs from the clusters of spanning sizes; return no
/// record for a hom-ref call under `--skip-hom-ref`; add the allele quality metrics and consensus sequences; under
/// `auto`, decline when a plot condition holds for the call.
pub fn process_locus_fast(
    params: &ProgramParameters,
    reference: &FastaReference,
    locus_description: &LocusDescription,
    read_pairs: &[Arc<FullReadPair>],
    reservoir_sampled: bool,
    typical_read_length: i32,
) -> Result<FastPathOutcome> {
    let genotyping_start = params.output_genotype_timing.then(thread_cpu_time);
    let only_quick = params.genotyping_approach == GenotypingApproach::OnlyQuick;

    // The quick genotyper neither draws read visualizations nor runs the RFC1 motif analysis, which both need the
    // reads' graph alignments; only-quick keeps the quick call instead of a skipped record
    if params.plot_all && !params.disable_all_plots && !only_quick {
        return Ok(FastPathOutcome::Declined);
    }
    if locus_description.use_rfc1_motif_analysis() && !only_quick {
        return Ok(FastPathOutcome::Declined);
    }
    if locus_description.num_reference_regions() != 1 {
        return Ok(FastPathOutcome::Declined);
    }
    let variant_types = locus_description.variant_types_from_user();
    if variant_types.len() != 1
        || !matches!(
            variant_types[0],
            VariantTypeFromUser::CommonRepeat | VariantTypeFromUser::RareRepeat
        )
    {
        return Ok(FastPathOutcome::Declined);
    }

    let locus_spec =
        match decode_locus_specification(locus_description, reference, &params.heuristics, false) {
            Ok(locus_spec) => locus_spec,
            Err(error) if only_quick => return Ok(FastPathOutcome::DecodeFailed(error)),
            Err(_) => return Ok(FastPathOutcome::Declined),
        };
    if locus_spec.variant_specs().len() != 1
        || locus_spec.variant_specs()[0].classification().variant_type != VariantType::Repeat
    {
        return Ok(FastPathOutcome::Declined);
    }
    let locus_reference_region = locus_description
        .reference_region(0)
        .ok_or_else(|| Error::msg("LocusDescription::referenceRegion index out of range"))?;
    let repeat_node_id = locus_spec.variant_specs()[0].nodes()[0];
    let locus_motif = locus_spec
        .region_graph()
        .node_seq(repeat_node_id)
        .to_string();
    let motif_size = locus_motif.len() as i32;
    // The soft-clip checks compare read bases with the motif literally, so they never match an IUPAC motif
    if locus_motif.bytes().any(|base| !b"ACGT".contains(&base)) && !only_quick {
        return Ok(FastPathOutcome::Declined);
    }

    // Coverage, ReadLength and FragmentLength over the reference flanks, as the full genotyper measures them
    let contig_size = reference
        .contig_info()
        .contig_size(locus_reference_region.contig_index);
    let mut stats_calculator = LocusStatsCalculatorFromReadAlignments::new(
        locus_description.chrom_type(),
        locus_reference_region,
        params.heuristics.region_extension_length,
        contig_size,
    );
    let mut mapped_read_count = 0;
    let mut average_mapq_at_locus: f32 = 0.0;
    for read_pair in read_pairs {
        for read in [&read_pair.first_mate, &read_pair.second_mate]
            .into_iter()
            .flatten()
        {
            if read.s.is_mapped {
                average_mapq_at_locus += read.s.mapq as f32;
                mapped_read_count += 1;
            }
        }
        stats_calculator.inspect(read_pair);
    }
    if mapped_read_count > 0 {
        average_mapq_at_locus /= mapped_read_count as f32;
    }
    let locus_stats = stats_calculator.estimate(params.sample.sex);
    let mut locus_findings = LocusFindings::new(locus_stats);
    let variant_id = locus_description.variant_id(0)?.to_string();

    // Unlike the full genotyper, the quick genotyper doesn't skip loci below --min-locus-coverage (or the catalog's
    // MinimalLocusCoverage): a locus it can call from its spanning reads is called at any depth

    let build_consensus = needs_consensus_sequences(params, &locus_spec);
    let votes = collect_read_votes(
        read_pairs,
        &locus_reference_region,
        &locus_motif,
        average_mapq_at_locus,
        build_consensus,
    );

    // A soft-clipped read votes for the one spanning size (any bin, even of one read) at least as long as it, if
    // there is exactly one; with none it supports an allele longer than any spanning read
    let mut soft_clipped_read_votes: BTreeMap<i32, i32> = BTreeMap::new();
    let mut num_soft_clipped_reads_supporting_larger_allele_than_any_spanning_read = 0;
    for &soft_clipped_size in &votes.soft_clipped_read_repeat_sequence_sizes {
        let mut consistent_sizes = votes
            .spanning
            .keys()
            .filter(|&&spanning_size| soft_clipped_size <= spanning_size);
        match (consistent_sizes.next(), consistent_sizes.next()) {
            (Some(&size), None) => *soft_clipped_read_votes.entry(size).or_insert(0) += 1,
            (None, _) => {
                num_soft_clipped_reads_supporting_larger_allele_than_any_spanning_read += 1
            }
            _ => {}
        }
    }
    if num_soft_clipped_reads_supporting_larger_allele_than_any_spanning_read >= 2 {
        return Ok(FastPathOutcome::Declined);
    }

    // The votes come only from reads anchored in a flank, so only in-repeat reads show an allele longer than a read;
    // they mean nothing where the reference near the locus is itself a read-length stretch of the repeat
    if has_enough_in_repeat_reads_for_full_genotyping(read_pairs, &locus_motif) {
        let extension = i64::from(params.heuristics.region_extension_length);
        let locus_with_flanks = GenomicRegion::new(
            locus_reference_region.contig_index,
            0.max(locus_reference_region.start - extension),
            contig_size.min(locus_reference_region.end + extension),
        );
        if !has_read_length_stretch_of_in_repeat_sequence(
            &reference.get_region_sequence(&locus_with_flanks)?,
            &locus_motif,
            typical_read_length,
        ) {
            return Ok(FastPathOutcome::Declined);
        }
    }

    // Spanning and soft-clipped votes by unit (bp / motif size, rounded down), keeping the units with a single bp size
    // of at least 2 votes, so that two unrelated partial-unit indels don't make an allele
    let mut allele_unit_votes: BTreeMap<i32, i32> = BTreeMap::new();
    let mut max_bp_votes_per_unit: BTreeMap<i32, i32> = BTreeMap::new();
    for (&size, &spanning_votes) in &votes.spanning {
        let units = size / motif_size;
        let size_votes = spanning_votes + soft_clipped_read_votes.get(&size).copied().unwrap_or(0);
        *allele_unit_votes.entry(units).or_insert(0) += size_votes;
        let max_votes = max_bp_votes_per_unit.entry(units).or_insert(0);
        *max_votes = (*max_votes).max(size_votes);
    }
    let mut allele_unit_votes_list: Vec<(i32, i32)> = allele_unit_votes
        .into_iter()
        .filter(|(units, _)| max_bp_votes_per_unit[units] >= 2)
        .collect();
    if allele_unit_votes_list.is_empty() {
        return Ok(FastPathOutcome::Declined);
    }
    // By votes (descending), then size (ascending)
    allele_unit_votes_list.sort_by(|left, right| right.1.cmp(&left.1).then(left.0.cmp(&right.0)));

    let allele_count =
        determine_expected_allele_count(locus_description.chrom_type(), params.sample.sex);
    let max_alleles = if allele_count == AlleleCount::One {
        1
    } else {
        2
    };
    // The top 2 are taken before the stutter collapse, so a 3rd allele is dropped when a stutter peak ranks 2nd
    let mut top_genotypes: Vec<(i32, i32)> = allele_unit_votes_list
        .into_iter()
        .take(max_alleles)
        .collect();
    if let [(major_units, major_votes), (minor_units, minor_votes)] = top_genotypes[..] {
        let threshold = stutter_vote_ratio_threshold((major_units - minor_units).abs(), motif_size);
        if f64::from(minor_votes) < threshold * f64::from(major_votes) {
            top_genotypes.truncate(1);
        }
    }

    let mut num_repeats: Vec<i32> = top_genotypes.iter().map(|&(units, _)| units).collect();
    num_repeats.sort_unstable();
    if num_repeats.len() == 1 && allele_count == AlleleCount::Two {
        num_repeats.push(num_repeats[0]);
    }

    let genotype_filter = if has_insufficient_breakpoint_coverage(
        locus_stats.allele_count(),
        locus_spec
            .genotyper_parameters()
            .min_breakpoint_spanning_reads,
        votes.num_reads_spanning_left_breakpoint,
        votes.num_reads_spanning_right_breakpoint,
    ) {
        GenotypeFilter::LowDepth
    } else {
        GenotypeFilter::Pass
    };

    let counts_of_spanning_reads = count_reads_by_repeat_size_in_units(&votes.spanning, motif_size);
    let counts_of_flanking_reads = count_reads_by_repeat_size_in_units(&votes.flanking, motif_size);

    // The CI of each allele spans the spanning sizes nearest it (ties to the short allele), one shared cluster for a
    // homozygous call; soft-clipped reads longer than the long allele extend its upper bound
    let mut genotype = RepeatGenotype::new(motif_size, &num_repeats)?;
    let short_allele_units = genotype.short_allele_size_in_units();
    let long_allele_units = genotype.long_allele_size_in_units();
    let (mut short_lo, mut short_hi) = (short_allele_units, short_allele_units);
    let (mut long_lo, mut long_hi) = (long_allele_units, long_allele_units);
    for &size in votes.spanning.keys() {
        let units = size / motif_size;
        if (units - short_allele_units).abs() <= (units - long_allele_units).abs() {
            short_lo = short_lo.min(units);
            short_hi = short_hi.max(units);
        } else {
            long_lo = long_lo.min(units);
            long_hi = long_hi.max(units);
        }
    }
    if short_allele_units == long_allele_units {
        long_lo = short_lo;
        long_hi = short_hi;
    }
    for &soft_clipped_size in &votes.soft_clipped_read_repeat_sequence_sizes {
        long_hi = long_hi.max(soft_clipped_size / motif_size);
    }
    genotype.set_short_allele_size_in_units_ci(short_lo, short_hi);
    genotype.set_long_allele_size_in_units_ci(long_lo, long_hi);

    // --skip-hom-ref before the findings are built (and before the plot conditions, so that such a locus is never
    // handed to the full genotyper)
    if params.skip_hom_ref
        && is_repeat_genotype_hom_ref(
            &genotype,
            locus_reference_region.length() / i64::from(motif_size),
        )
    {
        return Ok(FastPathOutcome::NoRecord);
    }

    let mut quality_metrics = None;
    if params.enable_allele_quality_metrics {
        let is_het = genotype.num_alleles() == 2 && short_allele_units != long_allele_units;
        let build = |allele_number, allele_units, cluster| {
            build_allele_metrics(
                allele_number,
                allele_units,
                cluster,
                &genotype,
                motif_size,
                &votes,
            )
        };
        let alleles = if is_het {
            vec![
                build(1, short_allele_units, ReadCluster::NearerShortAllele),
                build(2, long_allele_units, ReadCluster::NearerLongAllele),
            ]
        } else {
            vec![build(1, short_allele_units, ReadCluster::All)]
        };
        quality_metrics = Some(alleles);
    }

    let mut findings = RepeatFindings::new(
        counts_of_spanning_reads,
        counts_of_flanking_reads,
        CountTable::new(),
        locus_stats.allele_count(),
        Some(genotype),
        genotype_filter,
    );
    // The clock stops before the consensus sequences, which are output annotation, not genotyping
    annotate_fast_path_findings(&mut findings, reservoir_sampled, genotyping_start);
    findings.allele_quality_metrics = quality_metrics;
    let consensuses = match &findings.genotype {
        Some(genotype) if build_consensus && long_allele_units > 0 => {
            consensus_sequences(genotype, &votes.spanning_read_tracts, motif_size)
        }
        _ => Vec::new(),
    };
    for (sequence, read_support, parts_missing) in consensuses {
        findings.consensus_sequences.push(sequence);
        findings.consensus_read_support.push(read_support);
        findings
            .parts_of_alleles_missing_from_consensus
            .push(parts_missing);
    }
    locus_findings
        .findings_for_each_variant
        .insert(variant_id, VariantFindings::Repeat(Box::new(findings)));

    // A plot condition that holds needs a read visualization, which only the full genotyper draws
    if !params.disable_all_plots
        && !only_quick
        && should_plot_read_visualization(&locus_spec, &locus_findings.genotyped_repeats())
    {
        return Ok(FastPathOutcome::Declined);
    }

    Ok(FastPathOutcome::Record {
        locus_spec: Box::new(locus_spec),
        locus_findings,
    })
}

#[cfg(test)]
#[path = "fast_path_tests.rs"]
mod tests;
