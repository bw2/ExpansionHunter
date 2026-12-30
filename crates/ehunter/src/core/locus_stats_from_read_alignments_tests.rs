//! The 12 `LocusStatsCalculatorFromReadAlignments` cases of `tests/LocusStatsTest.cpp:68-360`. Its depth is the same
//! quantity `LocusStatsCalculator` reports: coverage of the two reference flanks from reads whose alignment starts in a
//! flank.

use rust_htslib::htslib::{BAM_CHARD_CLIP, BAM_CIGAR_SHIFT, BAM_CMATCH, BAM_CSOFT_CLIP};

use super::*;
use crate::core::read::{LinearAlignmentStats, MateNumber, Read, ReadId};

const TEST_CONTIG_INDEX: i32 = 0;
const TEST_EXTENSION_LENGTH: i32 = 100;

/// Repeat region [1000, 1030) with 100 bp flanks: left flank [900, 1000), right flank [1030, 1130)
fn test_repeat_region() -> GenomicRegion {
    GenomicRegion::new(TEST_CONTIG_INDEX, 1000, 1030)
}

fn calculator() -> LocusStatsCalculatorFromReadAlignments {
    LocusStatsCalculatorFromReadAlignments::new(
        ChromType::Autosome,
        test_repeat_region(),
        TEST_EXTENSION_LENGTH,
        0,
    )
}

fn cigar_op(length: u32, op: u32) -> u32 {
    (length << BAM_CIGAR_SHIFT) | op
}

fn make_full_read(
    fragment_id: &str,
    mate_number: MateNumber,
    read_length: usize,
    position: i32,
) -> FullRead {
    FullRead {
        r: Read::new(
            ReadId::new(fragment_id.to_string(), mate_number).unwrap(),
            "A".repeat(read_length),
            false,
        )
        .unwrap(),
        s: LinearAlignmentStats {
            chrom_id: TEST_CONTIG_INDEX,
            pos: position,
            is_mapped: true,
            ..Default::default()
        },
    }
}

fn make_read_pair(
    fragment_id: &str,
    read_length: usize,
    read_pos: i32,
    mate_pos: i32,
) -> FullReadPair {
    FullReadPair {
        first_mate: Some(make_full_read(
            fragment_id,
            MateNumber::FirstMate,
            read_length,
            read_pos,
        )),
        second_mate: Some(make_full_read(
            fragment_id,
            MateNumber::SecondMate,
            read_length,
            mate_pos,
        )),
    }
}

fn set_mate_cigar(read_pair: &mut FullReadPair, cigar: Vec<u32>) {
    read_pair.second_mate.as_mut().unwrap().s.cigar = cigar;
}

fn assert_near(expected: f64, actual: f64) {
    assert!(
        (expected - actual).abs() <= 1e-9,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn no_reads_given_stats_not_calculated() {
    assert_eq!(
        LocusStats::new(AlleleCount::Two, 0, 0, 0.0),
        calculator().estimate(Sex::Female)
    );
}

#[test]
fn reads_starting_on_flanks_depth_matches_flank_coverage() {
    let mut stats_calculator = calculator();
    // 10 pairs, one mate starting on each flank, all 50 bp. Both mates count, so the read count is 20 and the number of
    // start positions is 100 + 100 - 50, giving 50 * 20 / 150.
    for index in 0..10 {
        stats_calculator.inspect(&make_read_pair(&format!("frag{index}"), 50, 950, 1050));
    }
    let stats = stats_calculator.estimate(Sex::Female);
    assert_eq!(50, stats.mean_read_length());
    assert_near(50.0 * 20.0 / 150.0, stats.depth());
}

#[test]
fn reads_starting_inside_repeat_or_outside_flanks_not_counted() {
    let mut stats_calculator = calculator();
    stats_calculator.inspect(&make_read_pair("insideRepeat", 50, 1010, 1020));
    stats_calculator.inspect(&make_read_pair("beforeLeftFlank", 50, 899, 800));
    stats_calculator.inspect(&make_read_pair("afterRightFlank", 50, 1130, 1200));
    assert_eq!(
        LocusStats::new(AlleleCount::Two, 0, 0, 0.0),
        stats_calculator.estimate(Sex::Female)
    );
}

#[test]
fn flank_boundaries_are_half_open() {
    // The first base of each flank is inside it; the first base past each flank is not. The read starting at 1129 is
    // inside the right flank but runs to 1179, past the locus window's end at 1130, so it is not counted.
    let mut stats_calculator = calculator();
    stats_calculator.inspect(&make_read_pair("leftEdges", 50, 900, 999));
    stats_calculator.inspect(&make_read_pair("rightEdges", 50, 1030, 1129));
    assert_near(
        50.0 * 3.0 / 150.0,
        stats_calculator.estimate(Sex::Female).depth(),
    );

    // The repeat's own first base (1000) belongs to the repeat, not to the left flank
    let mut repeat_start_calculator = calculator();
    repeat_start_calculator.inspect(&make_read_pair("repeatFirstBase", 50, 1000, 1000));
    assert_eq!(
        LocusStats::new(AlleleCount::Two, 0, 0, 0.0),
        repeat_start_calculator.estimate(Sex::Female)
    );

    // ...while the base immediately before it is the last base of the left flank
    let mut last_left_flank_base_calculator = calculator();
    last_left_flank_base_calculator.inspect(&make_read_pair("lastLeftFlankBase", 50, 999, 999));
    assert_near(
        50.0 * 2.0 / 150.0,
        last_left_flank_base_calculator
            .estimate(Sex::Female)
            .depth(),
    );
}

#[test]
fn leading_soft_clip_read_placed_at_its_first_base() {
    // A read from an expanded allele: its first 30 bases are repeat sequence the aligner soft-clipped, so POS is 1040
    // (in the right flank) but its first base sits at 1010, inside the repeat
    let mut stats_calculator = calculator();
    let mut clipped_pair = make_read_pair("clippedIntoRepeat", 50, 950, 1040);
    set_mate_cigar(
        &mut clipped_pair,
        vec![cigar_op(30, BAM_CSOFT_CLIP), cigar_op(20, BAM_CMATCH)],
    );
    stats_calculator.inspect(&clipped_pair);
    assert_near(
        50.0 * 1.0 / 150.0,
        stats_calculator.estimate(Sex::Female).depth(),
    );

    // A hard clip before the soft clip does not change that, and a read whose soft-clipped bases still start in the
    // flank stays counted
    let mut flank_clip_calculator = calculator();
    let mut flank_clipped_pair = make_read_pair("clippedInFlank", 50, 950, 1060);
    set_mate_cigar(
        &mut flank_clipped_pair,
        vec![
            cigar_op(5, BAM_CHARD_CLIP),
            cigar_op(10, BAM_CSOFT_CLIP),
            cigar_op(40, BAM_CMATCH),
        ],
    );
    flank_clip_calculator.inspect(&flank_clipped_pair);
    assert_near(
        50.0 * 2.0 / 150.0,
        flank_clip_calculator.estimate(Sex::Female).depth(),
    );

    // A clip longer than the reference repeat: 45 clipped bases at POS 1040 put the first base at 995, before the
    // repeat's start. Only the started-in-the-repeat rule keeps it out of the left flank, so only its mate is counted
    // and the pair contributes no fragment length.
    let mut long_clip_calculator = calculator();
    let mut long_clipped_pair = make_read_pair("clippedAcrossRepeat", 50, 950, 1040);
    set_mate_cigar(
        &mut long_clipped_pair,
        vec![cigar_op(45, BAM_CSOFT_CLIP), cigar_op(5, BAM_CMATCH)],
    );
    long_clip_calculator.inspect(&long_clipped_pair);
    let long_clip_stats = long_clip_calculator.estimate(Sex::Female);
    assert_eq!(0, long_clip_stats.mean_frag_length());
    assert_near(50.0 * 1.0 / 150.0, long_clip_stats.depth());
}

#[test]
fn leading_soft_clip_window_fit_judged_from_pos() {
    // POS 1085 with a 20 bp leading clip: measured from POS the read ends at 1135, past the window end of 1130, so it is
    // not counted
    let mut overrunning_calculator = calculator();
    let mut overrunning_pair = make_read_pair("readFromPosOverrunsWindow", 50, 950, 1085);
    set_mate_cigar(
        &mut overrunning_pair,
        vec![cigar_op(20, BAM_CSOFT_CLIP), cigar_op(30, BAM_CMATCH)],
    );
    overrunning_calculator.inspect(&overrunning_pair);
    assert_near(
        50.0 * 1.0 / 150.0,
        overrunning_calculator.estimate(Sex::Female).depth(),
    );

    // Five bases to the left it ends exactly at the window end, so it is counted, and its first base at 1065 puts its
    // start in the right flank
    let mut fitting_calculator = calculator();
    let mut fitting_pair = make_read_pair("readFromPosEndsAtWindowEnd", 50, 950, 1080);
    set_mate_cigar(
        &mut fitting_pair,
        vec![cigar_op(20, BAM_CSOFT_CLIP), cigar_op(30, BAM_CMATCH)],
    );
    fitting_calculator.inspect(&fitting_pair);
    assert_near(
        50.0 * 2.0 / 150.0,
        fitting_calculator.estimate(Sex::Female).depth(),
    );
}

#[test]
fn reads_extending_past_the_locus_window_not_counted() {
    // 1081 + 50 = 1131 is one base past the window end of 1130
    let mut stats_calculator = calculator();
    stats_calculator.inspect(&make_read_pair("straddlesWindowEnd", 50, 950, 1081));
    let stats = stats_calculator.estimate(Sex::Female);
    assert_eq!(0, stats.mean_frag_length());
    assert_near(50.0 * 1.0 / 150.0, stats.depth());

    // The last start position that still fits inside the window is counted
    let mut ending_at_window_end_calculator = calculator();
    ending_at_window_end_calculator.inspect(&make_read_pair("endsAtWindowEnd", 50, 950, 1080));
    assert_near(
        50.0 * 2.0 / 150.0,
        ending_at_window_end_calculator
            .estimate(Sex::Female)
            .depth(),
    );
}

#[test]
fn unmapped_mate_or_wrong_contig_not_counted() {
    let mut stats_calculator = calculator();
    let mut read_pair = make_read_pair("halfMapped", 50, 950, 1050);
    read_pair.second_mate.as_mut().unwrap().s.is_mapped = false;
    stats_calculator.inspect(&read_pair);

    let mut other_contig_pair = make_read_pair("otherContig", 50, 950, 1050);
    other_contig_pair.first_mate.as_mut().unwrap().s.chrom_id = TEST_CONTIG_INDEX + 1;
    other_contig_pair.second_mate.as_mut().unwrap().s.chrom_id = TEST_CONTIG_INDEX + 1;
    stats_calculator.inspect(&other_contig_pair);

    // Only the mapped mate of the first pair contributes, and a pair with one countable mate records no fragment length
    let stats = stats_calculator.estimate(Sex::Female);
    assert_eq!(0, stats.mean_frag_length());
    assert_near(50.0 * 1.0 / 150.0, stats.depth());
}

#[test]
fn fragment_length_recorded_only_for_mates_on_the_same_flank() {
    // Both mates on the left flank: the fragment spans 950 to 980 + 50
    let mut same_flank_calculator = calculator();
    same_flank_calculator.inspect(&make_read_pair("sameFlank", 50, 950, 980));
    assert_eq!(
        80,
        same_flank_calculator
            .estimate(Sex::Female)
            .mean_frag_length()
    );

    // One mate per flank: the apparent span of a pair straddling the repeat depends on the allele size
    let mut opposite_flanks_calculator = calculator();
    opposite_flanks_calculator.inspect(&make_read_pair("oppositeFlanks", 50, 950, 1050));
    assert_eq!(
        0,
        opposite_flanks_calculator
            .estimate(Sex::Female)
            .mean_frag_length()
    );
}

#[test]
fn left_flank_clamped_at_contig_start() {
    // Repeat at [30, 60) with a 100 bp extension: the left flank is clamped to [0, 30), so the denominator is
    // 30 + 100 - 50
    let mut stats_calculator = LocusStatsCalculatorFromReadAlignments::new(
        ChromType::Autosome,
        GenomicRegion::new(TEST_CONTIG_INDEX, 30, 60),
        TEST_EXTENSION_LENGTH,
        0,
    );
    stats_calculator.inspect(&make_read_pair("clamped", 50, 10, 70));
    assert_near(
        50.0 * 2.0 / 80.0,
        stats_calculator.estimate(Sex::Female).depth(),
    );
}

#[test]
fn right_flank_clamped_at_contig_end() {
    // A contig only 1080 bases long: the right flank is clamped to [1030, 1080), so the denominator is 100 + 50 - 50
    let near_contig_end = || {
        LocusStatsCalculatorFromReadAlignments::new(
            ChromType::Autosome,
            test_repeat_region(),
            TEST_EXTENSION_LENGTH,
            1080,
        )
    };
    let mut stats_calculator = near_contig_end();
    stats_calculator.inspect(&make_read_pair("nearContigEnd", 50, 950, 1030));
    assert_near(
        50.0 * 2.0 / 100.0,
        stats_calculator.estimate(Sex::Female).depth(),
    );

    // A read that would fit in the unclamped flank but runs off the contig is not counted
    let mut past_contig_end_calculator = near_contig_end();
    past_contig_end_calculator.inspect(&make_read_pair("pastContigEnd", 50, 950, 1050));
    assert_near(
        50.0 * 1.0 / 100.0,
        past_contig_end_calculator.estimate(Sex::Female).depth(),
    );
}

#[test]
fn read_longer_than_both_flanks_depth_is_zero_not_negative() {
    // Flanks of 20 bp each with 50 bp reads leave no valid start positions
    let mut stats_calculator = LocusStatsCalculatorFromReadAlignments::new(
        ChromType::Autosome,
        test_repeat_region(),
        20,
        0,
    );
    stats_calculator.inspect(&make_read_pair("longReads", 50, 985, 1035));
    let stats = stats_calculator.estimate(Sex::Female);
    assert_eq!(50, stats.mean_read_length());
    assert_eq!(0.0, stats.depth());
}
