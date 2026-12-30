//! Tests of motif composition (port of `ehunter/tests/MotifCompositionTest.cpp`).

use std::cmp::Ordering;

use super::SequenceSubstringType::{AcceptedMotif, CatalogMotifMatch, Gap, NewMotifCandidate};
use super::*;
use crate::core::read::{LinearAlignmentStats, MateNumber, Read, ReadId};

fn cigar_op(length: i32, op: u32) -> u32 {
    ((length as u32) << BAM_CIGAR_SHIFT) | op
}

fn repeat_motif(motif: &str, count: usize) -> String {
    motif.repeat(count)
}

// A CAG x 10 locus at [100, 130) on contig 0, with non-repetitive flanks.
const LEFT_FLANK: &str = "ATCGATTGCATGCAATGCCG"; // reference [80, 100)
const RIGHT_FLANK: &str = "TTAGGCTAACGTTGACCTAG"; // reference [130, 150)
const REGION_EXTENSION_LENGTH: i64 = 1000;

fn make_cag_locus() -> MotifCompositionLocus {
    MotifCompositionLocus {
        contig_index: 0,
        locus_start: 100,
        locus_end: 130,
        catalog_motif: "CAG".to_string(),
        reference_repeat_sequence: repeat_motif("CAG", 10),
        mean_fragment_length: 300,
        ..Default::default()
    }
}

fn make_mapped_read(
    name: &str,
    mate_number: MateNumber,
    sequence: &str,
    pos: i64,
    cigar: Vec<u32>,
    is_reversed: bool,
    mapq: i32,
) -> FullRead {
    FullRead {
        r: Read::new(
            ReadId::new(name.to_string(), mate_number).unwrap(),
            sequence.to_string(),
            is_reversed,
        )
        .unwrap(),
        s: LinearAlignmentStats {
            chrom_id: 0,
            pos: pos as i32,
            mapq,
            is_paired: true,
            is_mapped: true,
            is_mate_mapped: true,
            cigar,
            ..Default::default()
        },
    }
}

fn make_unmapped_read(name: &str, mate_number: MateNumber, sequence: &str, pos: i64) -> FullRead {
    FullRead {
        r: Read::new(
            ReadId::new(name.to_string(), mate_number).unwrap(),
            sequence.to_string(),
            false,
        )
        .unwrap(),
        s: LinearAlignmentStats {
            chrom_id: 0,
            pos: pos as i32,
            mapq: 0,
            is_paired: true,
            is_mapped: false,
            is_mate_mapped: true,
            ..Default::default()
        },
    }
}

/// A forward read with MAPQ 60 whose mate is missing
fn make_unpaired_read(name: &str, sequence: &str, pos: i64, cigar: Vec<u32>) -> FullReadPair {
    FullReadPair {
        first_mate: Some(make_mapped_read(
            name,
            MateNumber::FirstMate,
            sequence,
            pos,
            cigar,
            false,
            60,
        )),
        second_mate: None,
    }
}

// A spanning read over the whole locus carrying `repeat` (any length) between the two 20 bp flanks. A repeat
// longer or shorter than the reference repeat sequence is represented as a whole-motif insertion or deletion at S.
fn make_spanning_read(name: &str, repeat: &str) -> FullReadPair {
    let length_change = repeat.len() as i32 - 30;
    let cigar = match length_change.cmp(&0) {
        Ordering::Greater => vec![
            cigar_op(20, BAM_CMATCH),
            cigar_op(length_change, BAM_CINS),
            cigar_op(50, BAM_CMATCH),
        ],
        Ordering::Less => vec![
            cigar_op(20, BAM_CMATCH),
            cigar_op(-length_change, BAM_CDEL),
            cigar_op(50 + length_change, BAM_CMATCH),
        ],
        Ordering::Equal => vec![cigar_op(70, BAM_CMATCH)],
    };
    make_unpaired_read(name, &[LEFT_FLANK, repeat, RIGHT_FLANK].concat(), 80, cigar)
}

// An in-repeat read pair: a forward 30 bp first mate mapped at `anchor_position` and an unmapped second mate carrying
// `repeat`, which was sequenced from the other strand and so is stored as its reverse complement.
fn make_anchored_inrepeat_read_pair(
    name: &str,
    repeat: &str,
    anchor_position: i64,
) -> FullReadPair {
    FullReadPair {
        first_mate: Some(make_mapped_read(
            name,
            MateNumber::FirstMate,
            &"T".repeat(30),
            anchor_position,
            vec![cigar_op(30, BAM_CMATCH)],
            false,
            60,
        )),
        second_mate: Some(make_unmapped_read(
            name,
            MateNumber::SecondMate,
            &reverse_complement(repeat),
            anchor_position,
        )),
    }
}

// The (occurrences, reads) counted for `motif`, which must be one of the composition's motifs
fn counts_of_motif(composition: &MotifComposition, motif: &str) -> (i32, i32) {
    let index = composition
        .motifs
        .iter()
        .position(|composition_motif| composition_motif == motif)
        .unwrap_or_else(|| panic!("{motif} is not one of the composition's motifs"));
    composition.locus.motifs[&(index as i32 + 1)]
}

#[derive(Default)]
struct ReadSet {
    pairs: Vec<FullReadPair>,
}

impl ReadSet {
    fn pointers(&self) -> Vec<&FullReadPair> {
        self.pairs.iter().collect()
    }
}

// CAG x 10 with a CAA as the third repeat unit.
const INTERRUPTED_REPEAT_SEQUENCE: &str = "CAGCAGCAACAGCAGCAGCAGCAGCAGCAG";

/// Motifs as the byte strings `split_into_motifs` takes.
fn motif_list(motifs: &[&str]) -> Vec<Vec<u8>> {
    motifs
        .iter()
        .map(|motif| motif.as_bytes().to_vec())
        .collect()
}

/// `splitIntoMotifs` with its C++ default arguments: no KnownMotifs, and recurring motif candidates kept on both sides.
fn split_with_defaults(
    tract: &str,
    catalog_motif: &str,
    accepted_motifs: &[&str],
    start_offset: i32,
    starts_at_edge_of_repeat_sequence: bool,
    ends_at_edge_of_repeat_sequence: bool,
    reference_end_partial_repeat_unit: Option<&str>,
) -> Vec<SequenceSubstring> {
    split_into_motifs(
        tract.as_bytes(),
        catalog_motif.as_bytes(),
        &motif_list(accepted_motifs),
        start_offset,
        starts_at_edge_of_repeat_sequence,
        ends_at_edge_of_repeat_sequence,
        reference_end_partial_repeat_unit.map(str::as_bytes),
        &[],
        true,
        true,
    )
    .unwrap()
}

// MotifCompositionEligibility

#[test]
fn motif_size_between_two_and_a_third_of_the_read_length() {
    assert!(!is_eligible_for_motif_composition(1, 150));
    assert!(is_eligible_for_motif_composition(2, 150));
    assert!(is_eligible_for_motif_composition(50, 150));
    assert!(!is_eligible_for_motif_composition(51, 150));
}

// MotifCompositionPeriod

#[test]
fn repeat_sequence_of_the_motif_size_passes() {
    assert_eq!(
        1.0,
        compute_period_score(repeat_motif("CAG", 10).as_bytes(), 3)
    );
    assert!(passes_period_test(
        repeat_motif("CAG", 10).as_bytes(),
        3,
        0.75
    ));
    // Low-quality (lower case) bases compare case-insensitively.
    assert!(passes_period_test(b"CAGcagCAGCAGCAGCAG", 3, 0.75));
}

#[test]
fn homopolymers_and_shorter_periods_are_rejected() {
    // A homopolymer scores 1.0 at lag 3 but also at lag 1.
    assert!(!passes_period_test("G".repeat(30).as_bytes(), 3, 0.75));
    // (CA)n scores 1.0 at lag 4 but also at lag 2.
    assert!(!passes_period_test(
        repeat_motif("CA", 15).as_bytes(),
        4,
        0.75
    ));
    assert!(passes_period_test(
        repeat_motif("CA", 15).as_bytes(),
        2,
        0.75
    ));
    // Sequence without the period.
    assert!(!passes_period_test(
        b"ATCGATTGCATGCAATGCCGTTAGGCTAACG",
        3,
        0.75
    ));
    // N never matches.
    assert_eq!(0.0, compute_period_score("N".repeat(12).as_bytes(), 3));
}

#[test]
fn repeat_sequence_with_a_period_of_several_motif_lengths_passes() {
    // GCCCCCGGGCCC repeats every 12 bases, two lengths of the GGCCCC motif. One motif length back, only 4 bases in 6
    // match.
    let composite_repeat_sequence = repeat_motif("GCCCCCGGGCCC", 3);
    assert_eq!(
        4.0 / 6.0,
        compute_period_score(composite_repeat_sequence.as_bytes(), 6)
    );
    assert!(passes_period_test(
        composite_repeat_sequence.as_bytes(),
        6,
        0.75
    ));
    // The period must fit in the sequence 3 times: 30 bases are too few for a period of 12.
    assert!(!passes_period_test(
        (repeat_motif("GCCCCCGGGCCC", 2) + "GCCCCC").as_bytes(),
        6,
        0.75
    ));
    // (CAG)n scores 1.0 at lags 6 and 12, but also at lag 3, a divisor of both.
    assert!(!passes_period_test(
        repeat_motif("CAG", 16).as_bytes(),
        6,
        0.75
    ));
    // (ACGTTGCAAGTC)n scores 1.0 at lag 12, and no divisor of 12 comes close, but one motif length back only 1 base in 6
    // matches, too few for its repeat units to resemble each other.
    let repeat_sequence_with_dissimilar_halves = repeat_motif("ACGTTGCAAGTC", 4);
    assert!(compute_period_score(repeat_sequence_with_dissimilar_halves.as_bytes(), 6) < 0.6);
    assert!(!passes_period_test(
        repeat_sequence_with_dissimilar_halves.as_bytes(),
        6,
        0.75
    ));
    // A 30 bp VNTR found next to a CCA locus (chr22:21183230) repeats every 10 motif lengths, but its 3-mers do not
    // resemble each other: one motif length back, fewer than half of its bases match.
    let vntr = repeat_motif("ACACGACATCGCTAACGAGGACGCCACACG", 5);
    assert!(compute_period_score(vntr.as_bytes(), 3) < 0.5);
    assert!(!passes_period_test(vntr.as_bytes(), 3, 0.75));
}

#[test]
fn two_base_motifs_use_only_their_own_length() {
    // (TATATG)n, as in the AT-rich arrays around many TA loci, repeats every 6 bases, and more than 60% of its bases
    // match two bases back, so with a 3 bp motif's rules it would pass at a TA locus.
    let tatatg_repeat_sequence = repeat_motif("TATATG", 6);
    assert!(compute_period_score(tatatg_repeat_sequence.as_bytes(), 2) > 0.6);
    assert_eq!(
        1.0,
        compute_period_score(tatatg_repeat_sequence.as_bytes(), 6)
    );
    assert!(!passes_period_test(
        tatatg_repeat_sequence.as_bytes(),
        2,
        0.75
    ));
}

// MotifCompositionFrame

#[test]
fn offset_of_the_best_tiling() {
    assert_eq!(
        0,
        compute_reference_repeat_sequence_frame(repeat_motif("CAG", 5).as_bytes(), b"CAG")
    );
    assert_eq!(
        1,
        compute_reference_repeat_sequence_frame(
            ["A", &repeat_motif("CAG", 5)].concat().as_bytes(),
            b"CAG"
        )
    );
    assert_eq!(
        2,
        compute_reference_repeat_sequence_frame(
            ["AG", &repeat_motif("CAG", 5)].concat().as_bytes(),
            b"CAG"
        )
    );
    // IUPAC catalog motif.
    assert_eq!(
        0,
        compute_reference_repeat_sequence_frame(repeat_motif("AAGGG", 4).as_bytes(), b"AARRG")
    );
}

// MotifCompositionSplitting

#[test]
fn interruption_and_deletion() {
    // A CAA interruption and a 1 bp deletion: CAG CAG CAA CAG | gap | CAG CAG.
    let sequence_substrings = split_with_defaults(
        "CAGCAGCAACAGCACAGCAG",
        "CAG",
        &["CAG"],
        0,
        true,
        true,
        Some(""),
    );
    assert_eq!(7, sequence_substrings.len());
    let starts = [0, 3, 6, 9, 12, 14, 17];
    let types = [
        AcceptedMotif,
        AcceptedMotif,
        NewMotifCandidate,
        AcceptedMotif,
        Gap,
        AcceptedMotif,
        AcceptedMotif,
    ];
    for (index, sequence_substring) in sequence_substrings.iter().enumerate() {
        assert_eq!(
            starts[index], sequence_substring.offset_within_repeat_tract,
            "{index}"
        );
        assert_eq!(types[index], sequence_substring.substring_type, "{index}");
    }
    assert_eq!(2, sequence_substrings[4].length);
}

#[test]
fn motif_candidate_next_to_a_gap_is_removed() {
    // "CAA" followed by a 1-base shift is a repeat unit cut out of frame, not a real motif.
    let sequence_substrings =
        split_with_defaults("CAGCAGCAAGCAGCAG", "CAG", &["CAG"], 0, true, true, Some(""));
    assert_eq!(5, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[2].substring_type);
    assert_eq!(6, sequence_substrings[2].offset_within_repeat_tract);
    assert_eq!(4, sequence_substrings[2].length);
}

#[test]
fn consecutive_motif_candidates_between_accepted_motifs_are_kept() {
    let sequence_substrings =
        split_with_defaults("CAGCAACAACAG", "CAG", &["CAG"], 0, true, true, Some(""));
    assert_eq!(4, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[1].substring_type);
    assert_eq!(NewMotifCandidate, sequence_substrings[2].substring_type);
}

#[test]
fn motif_candidate_at_a_read_end_needs_a_matching_partial_repeat_unit() {
    // Neither end is at the edge of the repeat sequence. The partial repeat unit "AG" before CAA matches the end of
    // CAG, so the read start is trusted.
    let mut sequence_substrings =
        split_with_defaults("AGCAACAGCAG", "CAG", &["CAG"], 2, false, false, Some(""));
    assert_eq!(4, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[1].substring_type);

    // "TG" does not match the end of CAG, so CAA could be a frame-shifted repeat unit and is removed.
    sequence_substrings =
        split_with_defaults("TGCAACAGCAG", "CAG", &["CAG"], 2, false, false, Some(""));
    assert_eq!(3, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[0].substring_type);
    assert_eq!(5, sequence_substrings[0].length);

    // No partial repeat unit at all at a start that is not at the edge of the repeat sequence.
    sequence_substrings =
        split_with_defaults("CAACAGCAG", "CAG", &["CAG"], 0, false, false, Some(""));
    assert_eq!(Gap, sequence_substrings[0].substring_type);
}

#[test]
fn partial_repeat_unit_may_have_one_mismatch_only_from_six_bases() {
    // A 5-base partial repeat unit must match the end of the motif exactly: CGTTG passes, CGTTA does not.
    let mut sequence_substrings = split_with_defaults(
        "CGTTGACCTTGACGTTG",
        "ACGTTG",
        &["ACGTTG"],
        5,
        false,
        false,
        Some(""),
    );
    assert_eq!(3, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[1].substring_type);

    sequence_substrings = split_with_defaults(
        "CGTTAACCTTGACGTTG",
        "ACGTTG",
        &["ACGTTG"],
        5,
        false,
        false,
        Some(""),
    );
    assert_eq!(2, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[0].substring_type);
    assert_eq!(11, sequence_substrings[0].length);

    // A 6-base partial repeat unit may have one mismatch: GTTGCT differs from the motif's end GTTGCA at one base.
    sequence_substrings = split_with_defaults(
        "GTTGCTACCTTGCAACGTTGCA",
        "ACGTTGCA",
        &["ACGTTGCA"],
        6,
        false,
        false,
        Some(""),
    );
    assert_eq!(3, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[1].substring_type);
}

#[test]
fn end_at_edge_of_repeat_sequence_must_carry_the_reference_partial_repeat_unit() {
    // Reference repeat sequence CAG x 3 + "CA": the partial last repeat unit is "CA".
    let mut sequence_substrings =
        split_with_defaults("CAGCAGCAACA", "CAG", &["CAG"], 0, true, true, Some("CA"));
    assert_eq!(4, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[2].substring_type);

    // A 1-base leftover instead of 2 shows a frame shift, so the last repeat unit is not trusted.
    sequence_substrings =
        split_with_defaults("CAGCAGCAAC", "CAG", &["CAG"], 0, true, true, Some("CA"));
    assert_eq!(Gap, sequence_substrings[2].substring_type);
}

#[test]
fn homopolymer_repeat_units_are_never_motif_candidates() {
    // GGG at a CAG locus is a homopolymer repeat unit.
    let mut sequence_substrings =
        split_with_defaults("CAGCAGGGGCAGCAG", "CAG", &["CAG"], 0, true, true, Some(""));
    assert_eq!(5, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[2].substring_type);
    // ATAT at an ATCT locus repeats a 2 bp repeat unit but is not a homopolymer, so it can be a new motif.
    sequence_substrings =
        split_with_defaults("ATCTATATATCT", "ATCT", &["ATCT"], 0, true, true, Some(""));
    assert_eq!(3, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[1].substring_type);
}

#[test]
fn iupac_catalog_motif_matches_are_recorded_as_their_own_bases() {
    let sequence_substrings =
        split_with_defaults("AAAAGAAGGGAAAAG", "AARRG", &["AAAAG"], 0, true, true, None);
    assert_eq!(3, sequence_substrings.len());
    assert_eq!(AcceptedMotif, sequence_substrings[0].substring_type);
    assert_eq!(CatalogMotifMatch, sequence_substrings[1].substring_type);
    assert_eq!(AcceptedMotif, sequence_substrings[2].substring_type);
}

#[test]
fn accepted_motif_of_another_length_is_rejected() {
    assert!(split_into_motifs(
        b"CAGCAGCAGCAG",
        b"CAG",
        &motif_list(&["CAG", "CAGCAG"]),
        0,
        true,
        true,
        Some(b""),
        &[],
        true,
        true
    )
    .is_err());
    assert!(split_into_motifs(
        b"CAGCAGCAGCAG",
        b"CAG",
        &motif_list(&["CA"]),
        0,
        true,
        true,
        Some(b""),
        &[],
        true,
        true
    )
    .is_err());
}

#[test]
fn unanchored_motif_candidate_that_passes_the_in_frame_test_is_kept() {
    // ACGTTGCAAT is 1 base from the 10 bp motif in frame and at least 7 from each of its rotations. It is followed
    // by a 2-base insertion, so its right side is not anchored.
    let motif = "ACGTTGCAAG";
    let tract = [motif, motif, "ACGTTGCAAT", "GG", motif, motif].concat();
    let mut sequence_substrings =
        split_with_defaults(&tract, motif, &[motif], 0, true, true, Some(""));
    assert_eq!(6, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[2].substring_type);
    assert_eq!(Gap, sequence_substrings[3].substring_type);

    // The closest motif in frame can be an accepted motif rather than the catalog motif.
    sequence_substrings =
        split_with_defaults(&tract, "TTGACCATGA", &[motif], 0, true, true, Some(""));
    assert_eq!(6, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[2].substring_type);

    // Neither side needs to be anchored: here both are untrusted read ends.
    sequence_substrings = split_with_defaults(
        &["ACGTTGCAAT", "TT"].concat(),
        motif,
        &[motif],
        0,
        false,
        false,
        Some(""),
    );
    assert_eq!(2, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[0].substring_type);

    // A motif candidate kept this way anchors its neighbors: ACCATGCAAG, 2 bases from the motif, fails the in-frame
    // test but touches an accepted motif on its left and the kept ACGTTGCAAT on its right.
    sequence_substrings = split_with_defaults(
        &[motif, motif, "ACCATGCAAG", "ACGTTGCAAT", "GG", motif, motif].concat(),
        motif,
        &[motif],
        0,
        true,
        true,
        Some(""),
    );
    assert_eq!(7, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[2].substring_type);
    assert_eq!(NewMotifCandidate, sequence_substrings[3].substring_type);
}

#[test]
fn unanchored_motif_candidate_that_fails_the_in_frame_test_is_removed() {
    // ACGTTGCATT is 2 bases from the 10 bp motif, and the in-frame test allows 1 at 10 bp.
    let motif = "ACGTTGCAAG";
    let mut sequence_substrings = split_with_defaults(
        &[motif, motif, "ACGTTGCATT", "GG", motif, motif].concat(),
        motif,
        &[motif],
        0,
        true,
        true,
        Some(""),
    );
    assert_eq!(5, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[2].substring_type);
    assert_eq!(12, sequence_substrings[2].length);

    // AGAGAGAGAG is 1 base from AGAGAGAGAC in frame, but also from its rotation AGAGAGACAG.
    let dinucleotide_like_motif = "AGAGAGAGAC";
    sequence_substrings = split_with_defaults(
        &[
            repeat_motif(dinucleotide_like_motif, 2).as_str(),
            "AGAGAGAGAG",
            "TT",
            &repeat_motif(dinucleotide_like_motif, 2),
        ]
        .concat(),
        dinucleotide_like_motif,
        &[dinucleotide_like_motif],
        0,
        true,
        true,
        Some(""),
    );
    assert_eq!(5, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[2].substring_type);
    assert_eq!(12, sequence_substrings[2].length);
}

#[test]
fn in_frame_test_never_keeps_a_motif_candidate_below_ten_bases() {
    // ACGTTGCAT is 1 base from the 9 bp motif in frame, but below 10 bp the in-frame test allows no mismatch.
    let motif = "ACGTTGCAG";
    let sequence_substrings = split_with_defaults(
        &[motif, motif, "ACGTTGCAT", "GG", motif, motif].concat(),
        motif,
        &[motif],
        0,
        true,
        true,
        Some(""),
    );
    assert_eq!(5, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[2].substring_type);
    assert_eq!(11, sequence_substrings[2].length);
}

#[test]
fn catalog_known_motifs_replace_the_in_frame_test() {
    // With a KnownMotifs list, a motif candidate the anchoring rule would remove is kept if it is a rotation of a
    // listed motif, even below 10 bp, where the in-frame test never keeps one.
    let motif = "ACGTTGCAG";
    let tract = [motif, motif, "ACGTTGCAT", "GG", motif, motif].concat();
    let mut sequence_substrings = split_into_motifs(
        tract.as_bytes(),
        motif.as_bytes(),
        &motif_list(&[motif]),
        0,
        true,
        true,
        Some(b""),
        &motif_list(&[motif, "ACGTTGCAT"]),
        true,
        true,
    )
    .unwrap();
    assert_eq!(6, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[2].substring_type);
    assert_eq!(Gap, sequence_substrings[3].substring_type);

    // The list may write the motif in any rotation: TACGTTGCA is ACGTTGCAT.
    sequence_substrings = split_into_motifs(
        tract.as_bytes(),
        motif.as_bytes(),
        &motif_list(&[motif]),
        0,
        true,
        true,
        Some(b""),
        &motif_list(&["TACGTTGCA"]),
        true,
        true,
    )
    .unwrap();
    assert_eq!(6, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[2].substring_type);

    // A motif candidate that is not listed is removed, even one the in-frame test would keep: ACGTTGCAAT is 1 base
    // from the 10 bp motif in frame.
    let longer_motif = "ACGTTGCAAG";
    sequence_substrings = split_into_motifs(
        [
            longer_motif,
            longer_motif,
            "ACGTTGCAAT",
            "GG",
            longer_motif,
            longer_motif,
        ]
        .concat()
        .as_bytes(),
        longer_motif.as_bytes(),
        &motif_list(&[longer_motif]),
        0,
        true,
        true,
        Some(b""),
        &motif_list(&[longer_motif]),
        true,
        true,
    )
    .unwrap();
    assert_eq!(5, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[2].substring_type);
    assert_eq!(12, sequence_substrings[2].length);

    // Motif candidates anchored on both sides are kept whether or not they are listed.
    sequence_substrings = split_into_motifs(
        b"CAGCAACAACAG",
        b"CAG",
        &motif_list(&["CAG"]),
        0,
        true,
        true,
        Some(b""),
        &motif_list(&["CAG"]),
        true,
        true,
    )
    .unwrap();
    assert_eq!(4, sequence_substrings.len());
    assert_eq!(NewMotifCandidate, sequence_substrings[1].substring_type);
    assert_eq!(NewMotifCandidate, sequence_substrings[2].substring_type);
}

#[test]
fn motif_candidate_that_recurs_one_and_two_periods_away_is_kept_at_an_untrusted_end() {
    // GCCCCC and GGGCCC alternate (a period of 12, two lengths of the GGCCCC motif) up to a read end that is not
    // trusted. The anchoring rule alone would remove them all, starting from that end.
    let mut sequence_substrings = split_with_defaults(
        &(repeat_motif("GCCCCCGGGCCC", 3) + "GCC"),
        "GGCCCC",
        &["GGCCCC"],
        0,
        true,
        false,
        Some(""),
    );
    assert_eq!(7, sequence_substrings.len());
    for (index, sequence_substring) in sequence_substrings[..6].iter().enumerate() {
        assert_eq!(
            NewMotifCandidate, sequence_substring.substring_type,
            "{index}"
        );
    }
    assert_eq!(Gap, sequence_substrings[6].substring_type);

    // A run of a single new motif has a period of one motif length.
    sequence_substrings = split_with_defaults(
        &["GGCCCC", &repeat_motif("GGGCCC", 3), "GG"].concat(),
        "GGCCCC",
        &["GGCCCC"],
        0,
        true,
        false,
        Some(""),
    );
    assert_eq!(5, sequence_substrings.len());
    for (index, sequence_substring) in sequence_substrings.iter().enumerate().take(4).skip(1) {
        assert_eq!(
            NewMotifCandidate, sequence_substring.substring_type,
            "{index}"
        );
    }

    // Two copies do not show a period: the second is removed for its untrusted end, then the first for touching the
    // gap left behind.
    sequence_substrings = split_with_defaults(
        &["GGCCCC", &repeat_motif("GGGCCC", 2), "GG"].concat(),
        "GGCCCC",
        &["GGCCCC"],
        0,
        true,
        false,
        Some(""),
    );
    assert_eq!(2, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[1].substring_type);
    assert_eq!(14, sequence_substrings[1].length);

    // GTGT recurs every 4 bases, but it is made of GT: a run of it is a dinucleotide repeat, such as one next to a
    // GTGC locus, not repeat units of the locus's motif length.
    sequence_substrings = split_with_defaults(
        &(repeat_motif("GTGT", 3) + "GTGCGTGC"),
        "GTGC",
        &["GTGC"],
        0,
        false,
        true,
        Some(""),
    );
    assert_eq!(3, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[0].substring_type);
    assert_eq!(12, sequence_substrings[0].length);

    // The rule is off for an in-repeat read placed away from the locus, which can come from another repeat nearby.
    sequence_substrings = split_into_motifs(
        ["GGCCCC", &repeat_motif("GGGCCC", 3), "GG"]
            .concat()
            .as_bytes(),
        b"GGCCCC",
        &motif_list(&["GGCCCC"]),
        0,
        true,
        false,
        Some(b""),
        &[],
        false,
        false,
    )
    .unwrap();
    assert_eq!(2, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[1].substring_type);

    // It is also off toward a flank with no anchor, such as a CCA repeat next to a CAG locus, which a soft clip can
    // carry into the tract. The CCA run sits at an untrusted start, cut as three CAC repeat units between a 1-base
    // and a 2-base gap.
    let tract_starting_in_a_repeat_like_flank = repeat_motif("CCA", 4) + &repeat_motif("CAG", 3);
    sequence_substrings = split_into_motifs(
        tract_starting_in_a_repeat_like_flank.as_bytes(),
        b"CAG",
        &motif_list(&["CAG"]),
        0,
        false,
        true,
        Some(b""),
        &[],
        false,
        true,
    )
    .unwrap();
    assert_eq!(4, sequence_substrings.len());
    assert_eq!(Gap, sequence_substrings[0].substring_type);
    assert_eq!(12, sequence_substrings[0].length);
    // With an anchor on the left, the three CAC repeat units are kept.
    sequence_substrings = split_into_motifs(
        tract_starting_in_a_repeat_like_flank.as_bytes(),
        b"CAG",
        &motif_list(&["CAG"]),
        0,
        false,
        true,
        Some(b""),
        &[],
        true,
        true,
    )
    .unwrap();
    assert_eq!(8, sequence_substrings.len());
    for (index, sequence_substring) in sequence_substrings.iter().enumerate().take(4).skip(1) {
        assert_eq!(
            NewMotifCandidate, sequence_substring.substring_type,
            "{index}"
        );
    }
}

// MotifCompositionSoftClip

#[test]
fn keeps_repeat_sequence_and_drops_what_follows_it() {
    // Aligned repeat "CAGCAGCAG", then a clip of 9 more repeat bases followed by 15 non-repeat bases.
    let read = ["CAGCAGCAG", "CAGCAGCAG", "TTGACCTAGGATCCA"].concat();
    let clip_start = 9;
    let kept = compute_soft_clip_bases_to_keep(
        read.as_bytes(),
        0,
        clip_start,
        read.len() as i32,
        0,
        true,
        3,
        0.75,
    );
    assert!(kept >= 9);
    assert!(kept <= 12);

    // All repeat: the whole clip is kept.
    let all_repeat_sequence = repeat_motif("CAG", 8);
    assert_eq!(
        15,
        compute_soft_clip_bases_to_keep(
            all_repeat_sequence.as_bytes(),
            0,
            9,
            all_repeat_sequence.len() as i32,
            0,
            true,
            3,
            0.75
        )
    );

    // A clip on the left, compared toward the aligned part on its right.
    let left_clipped = "TTGACCTAGGATCCA".to_string() + &repeat_motif("CAG", 6);
    let kept_on_left = compute_soft_clip_bases_to_keep(
        left_clipped.as_bytes(),
        0,
        0,
        24,
        left_clipped.len() as i32,
        false,
        3,
        0.75,
    );
    assert!(kept_on_left >= 9);
    assert!(kept_on_left <= 12);
}

#[test]
fn keeps_repeat_sequence_with_a_period_of_several_motif_lengths() {
    // Aligned "GCCCCCGGGCCC", then a clip of 36 more bases of it followed by 15 non-repeat bases. One motif length
    // back only 4 bases in 6 match, so the clip is kept by comparing it 12 bases back.
    let read = repeat_motif("GCCCCCGGGCCC", 4) + "TTGACCTAGGATCCA";
    let kept = compute_soft_clip_bases_to_keep(
        read.as_bytes(),
        0,
        12,
        read.len() as i32,
        0,
        true,
        6,
        0.75,
    );
    assert!(kept >= 36);
    assert!(kept < 36 + 15);
}

// MotifCompositionPoisson

#[test]
fn upper_tail() {
    assert_eq!(1.0, compute_poisson_upper_tail(2.0, 0));
    assert_eq!(0.0, compute_poisson_upper_tail(0.0, 1));
    // Values from scipy.stats.poisson.sf.
    assert!((3.2246e-5 - compute_poisson_upper_tail(0.58, 6)).abs() <= 1e-8);
    assert!((2.6429e-6 - compute_poisson_upper_tail(0.58, 7)).abs() <= 1e-9);
    assert!((1.10249e-3 - compute_poisson_upper_tail(3.0, 10)).abs() <= 1e-7);
    // A large mean with a much smaller count, where the tail's first term underflows to 0
    assert!((1.0 - compute_poisson_upper_tail(800.0, 5)).abs() <= 1e-12);
}

// MotifCompositionAdjacentRepeat

#[test]
fn units_of_a_repeat_in_a_flank() {
    // CNBP: a CAGG locus whose right flank starts with a CAGA repeat
    let no_known_motifs: &[&str] = &[];
    let units = find_adjacent_repeat_units(
        (repeat_motif("CAGA", 5) + "CACA").as_bytes(),
        b"CAGG",
        no_known_motifs,
    );
    assert_eq!(
        BTreeSet::from_iter(motif_list(&["CAGA", "AGAC", "GACA", "ACAG"])),
        units
    );
    assert!(
        find_adjacent_repeat_units(b"ATCGATTGCATGCAATGCCG", b"CAGG", no_known_motifs).is_empty()
    );
    // A flank that continues the catalog motif, matched via IUPAC codes, or repeats one of the catalog's KnownMotifs,
    // or a homopolymer gives no units
    assert!(find_adjacent_repeat_units(
        repeat_motif("AAGGG", 4).as_bytes(),
        b"AARRG",
        no_known_motifs
    )
    .is_empty());
    assert!(
        find_adjacent_repeat_units(repeat_motif("ACAGG", 4).as_bytes(), b"AAAAG", &["AGGAC"])
            .is_empty()
    );
    assert!(
        find_adjacent_repeat_units("A".repeat(20).as_bytes(), b"CAG", no_known_motifs).is_empty()
    );
    // Two copies are not enough
    assert!(find_adjacent_repeat_units(b"TTATTAGCCGATCG", b"CAG", no_known_motifs).is_empty());
}

#[test]
fn tract_made_of_the_units() {
    let units = BTreeSet::from_iter(motif_list(&["CAGA", "AGAC", "GACA", "ACAG"]));
    assert!(is_made_of_adjacent_repeat_units(
        repeat_motif("CAGA", 20).as_bytes(),
        4,
        &units
    ));
    assert!(is_made_of_adjacent_repeat_units(
        ["GA", &repeat_motif("CAGA", 19), "CAGG"]
            .concat()
            .as_bytes(),
        4,
        &units
    ));
    // CAGG repeat sequence with CAGA interruptions is the locus's own
    assert!(!is_made_of_adjacent_repeat_units(
        (repeat_motif("CAGG", 8) + &repeat_motif("CAGA", 7)).as_bytes(),
        4,
        &units
    ));
    assert!(!is_made_of_adjacent_repeat_units(
        repeat_motif("CAGA", 2).as_bytes(),
        4,
        &units
    ));
    assert!(!is_made_of_adjacent_repeat_units(
        repeat_motif("CAGA", 20).as_bytes(),
        4,
        &BTreeSet::new()
    ));
    // Units with a low-quality (lower-case) base are not judged, so a low-quality start does not keep the read in
    assert!(is_made_of_adjacent_repeat_units(
        ("gagacaaacacaggtt".to_string() + &repeat_motif("CAGA", 10)).as_bytes(),
        4,
        &units
    ));
    assert!(!is_made_of_adjacent_repeat_units(
        ("GAGACAAACACAGGTT".to_string() + &repeat_motif("CAGA", 10)).as_bytes(),
        4,
        &units
    ));
    assert!(!is_made_of_adjacent_repeat_units(
        b"cagacagacagacaga",
        4,
        &units
    ));
}

// MotifComposition

#[test]
fn reads_of_a_repeat_in_a_flank_are_not_counted_unless_they_span_the_locus() {
    // As at CNBP, the reference repeat sequence has a unit (CAA) that is also the unit of a repeat in the right flank
    let mut reads = ReadSet::default();
    for index in 0..4 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            INTERRUPTED_REPEAT_SEQUENCE,
        ));
    }
    // Spanning reads of an allele made of CAA: their repeat sequence lies between the flanks, so it is the allele's
    for index in 0..2 {
        reads.pairs.push(make_spanning_read(
            &format!("caa{index}"),
            &repeat_motif("CAA", 10),
        ));
    }
    // A spanning read whose last CAG has a low-quality (lower-case) third base, the base that tells CAG from CAA. The
    // unit counts only if CAG is more common than CAA, so that no more common motif differs from it there.
    reads.pairs.push(make_spanning_read(
        "lowQualityBase",
        &["CAGCAGCAA", &repeat_motif("CAG", 6), "CAg"].concat(),
    ));
    // In-repeat reads made of CAA, anchored by a mate in the left flank
    for index in 0..3 {
        reads.pairs.push(make_anchored_inrepeat_read_pair(
            &format!("irr{index}"),
            &repeat_motif("CAA", 20),
            40,
        ));
    }
    let mut locus = make_cag_locus();
    locus.reference_repeat_sequence = INTERRUPTED_REPEAT_SEQUENCE.to_string();

    // All reads are counted, so CAA (85 units) is more common than CAG (45), and the CAG with a low-quality third base
    // is not counted
    let without_the_flank_repeat = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(
        (5 + 2 * 10 + 3 * 20, 10),
        counts_of_motif(&without_the_flank_repeat, "CAA")
    );
    assert_eq!(
        (5 * 9 - 1, 5),
        counts_of_motif(&without_the_flank_repeat, "CAG")
    );

    // With a CAA repeat in the right flank, the in-repeat reads made of CAA come from it and are not counted. Among the
    // counted reads, CAG (45 units) is more common than CAA (25), so the CAG with a low-quality third base is counted.
    locus.left_flank_sequence = LEFT_FLANK.to_string();
    locus.right_flank_sequence = repeat_motif("CAA", 10);
    let with_the_flank_repeat = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(
        (5 + 2 * 10, 7),
        counts_of_motif(&with_the_flank_repeat, "CAA")
    );
    assert_eq!((5 * 9, 5), counts_of_motif(&with_the_flank_repeat, "CAG"));
}

#[test]
fn reads_of_a_repeat_in_a_flank_help_find_the_locus_motifs() {
    // A CAT repeat in the right flank. One spanning read has an allele ending in 3 CAT units, too few read pairs to find
    // CAT on its own. In-repeat reads of CAG (CAT)20 CAG, 20 of 22 units from the flank's repeat, supply the other read
    // pairs, though they are not counted. (Their CAG units keep the CAT units between them: a run of a new motif that
    // reaches the untrusted end of an in-repeat read is dropped.)
    let mut reads = ReadSet::default();
    for index in 0..4 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    reads.pairs.push(make_spanning_read(
        "cat",
        &(repeat_motif("CAG", 7) + &repeat_motif("CAT", 3)),
    ));
    for index in 0..3 {
        reads.pairs.push(make_anchored_inrepeat_read_pair(
            &format!("irr{index}"),
            &["CAG", &repeat_motif("CAT", 20), "CAG"].concat(),
            40,
        ));
    }
    let mut locus = make_cag_locus();
    locus.left_flank_sequence = LEFT_FLANK.to_string();
    locus.right_flank_sequence = repeat_motif("CAT", 10);

    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!((3, 1), counts_of_motif(&composition, "CAT"));
}

#[test]
fn flanking_reads_are_judged_only_against_the_repeat_in_the_flank_they_are_anchored_in() {
    // A CAA repeat in the right flank, as the CAGA repeat at CNBP
    let mut reads = ReadSet::default();
    for index in 0..4 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            INTERRUPTED_REPEAT_SEQUENCE,
        ));
    }
    // Reads anchored in the left flank that end inside the locus with (CAA)3 CAG C. In the frame that starts at their
    // third repeat base, their whole repeat units are 3 ACA, and the CAG is cut short, as with the (CAGA)3 CAGG CA reads
    // at CNBP. They are the allele's, not reads of the right flank's repeat.
    for index in 0..2 {
        reads.pairs.push(make_unpaired_read(
            &format!("left{index}"),
            &[LEFT_FLANK, "CAACAACAACAGC"].concat(),
            80,
            vec![cigar_op(33, BAM_CMATCH)],
        ));
    }
    // Reads anchored in the right flank whose repeat sequence is made of CAA: the right flank's repeat, longer in the
    // sample than in the reference, so not counted
    for index in 0..2 {
        reads.pairs.push(make_unpaired_read(
            &format!("right{index}"),
            &(repeat_motif("CAA", 4) + RIGHT_FLANK),
            118,
            vec![cigar_op(32, BAM_CMATCH)],
        ));
    }
    let mut locus = make_cag_locus();
    locus.reference_repeat_sequence = INTERRUPTED_REPEAT_SEQUENCE.to_string();
    locus.left_flank_sequence = LEFT_FLANK.to_string();
    locus.right_flank_sequence = repeat_motif("CAA", 10);

    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!((4 + 2 * 3, 6), counts_of_motif(&composition, "CAA"));
}

#[test]
fn reference_reads_give_one_motif() {
    let mut reads = ReadSet::default();
    for index in 0..10 {
        reads.pairs.push(make_spanning_read(
            &format!("read{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);
    assert_eq!((100, 10), composition.locus.motifs[&1]);
    assert_eq!((90, 10), composition.locus.motif_pairs[&(1, 1)]);
    assert!(!composition.has_allele_blocks);

    assert!(compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        true,
        false,
        None,
        false
    )
    .is_none());
}

#[test]
fn interruption_seen_in_several_reads_is_accepted() {
    let mut reads = ReadSet::default();
    for index in 0..10 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    for index in 0..6 {
        reads.pairs.push(make_spanning_read(
            &format!("alt{index}"),
            INTERRUPTED_REPEAT_SEQUENCE,
        ));
    }
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG", "CAA"], composition.motifs);
    assert_eq!((154, 16), composition.locus.motifs[&1]);
    assert_eq!((6, 6), composition.locus.motifs[&2]);
    assert_eq!((6, 6), composition.locus.motif_pairs[&(1, 2)]);
    assert_eq!((6, 6), composition.locus.motif_pairs[&(2, 1)]);
    assert_eq!((90 + 6 * 7, 16), composition.locus.motif_pairs[&(1, 1)]);

    assert!(compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        true,
        false,
        None,
        false
    )
    .is_some());
}

#[test]
fn single_read_with_an_interruption_is_treated_as_an_error() {
    let mut reads = ReadSet::default();
    for index in 0..10 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    reads
        .pairs
        .push(make_spanning_read("alt", INTERRUPTED_REPEAT_SEQUENCE));
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);
    // The rejected repeat unit becomes a gap: it is not counted as CAG, and it breaks the pairs on both sides.
    assert_eq!((109, 11), composition.locus.motifs[&1]);
    assert_eq!((90 + 7, 11), composition.locus.motif_pairs[&(1, 1)]);
}

/// 10 reads of CAG x 10 and 6 reads of `alternate_repeat`, which differs from it only at low-quality (lower case)
/// bases, give CAG alone, and a unit set apart from CAG only by a low-quality base does not break a run
fn assert_low_quality_differences_are_ignored(alternate_repeat: &str) {
    let mut reads = ReadSet::default();
    for index in 0..10 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    for index in 0..6 {
        reads
            .pairs
            .push(make_spanning_read(&format!("alt{index}"), alternate_repeat));
    }
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);
    assert!(composition.locus.pairs_into_gap.is_empty());
}

#[test]
fn interruption_with_a_low_quality_distinguishing_base_is_not_counted() {
    // The base that tells CAA from CAG is low quality in every read.
    assert_low_quality_differences_are_ignored(
        &("CAGCAGCAa".to_string() + &repeat_motif("CAG", 7)),
    );
}

#[test]
fn consecutive_units_with_only_low_quality_differences_do_not_break_a_run() {
    assert_low_quality_differences_are_ignored(
        &("CAGCAGcaacaacaa".to_string() + &repeat_motif("CAG", 5)),
    );
}

#[test]
fn heterozygous_alleles_get_their_own_counts() {
    let mut reads = ReadSet::default();
    for index in 0..5 {
        reads.pairs.push(make_spanning_read(
            &format!("short{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    let long_allele = "CAGCAGCAA".to_string() + &repeat_motif("CAG", 11);
    for index in 0..5 {
        reads
            .pairs
            .push(make_spanning_read(&format!("long{index}"), &long_allele));
    }
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 14]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG", "CAA"], composition.motifs);
    assert!(composition.has_allele_blocks);
    assert_eq!((50, 5), composition.allele1.motifs[&1]);
    assert!(!composition.allele1.motifs.contains_key(&2));
    assert_eq!((45, 5), composition.allele1.motif_pairs[&(1, 1)]);
    assert_eq!((65, 5), composition.allele2.motifs[&1]);
    assert_eq!((5, 5), composition.allele2.motifs[&2]);
    assert_eq!((55, 5), composition.allele2.motif_pairs[&(1, 1)]);
    assert_eq!((5, 5), composition.allele2.motif_pairs[&(1, 2)]);

    // Alleles one repeat unit apart, with no spanning read of the shorter one's size: only locus totals are written.
    let close_alleles = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[13, 14]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert!(!close_alleles.has_allele_blocks);
}

/// The composition of spanning reads with the given repeats, for a full-genotyper call of CAG alleles
fn compute_composition_of_spanning_reads(
    repeats: &[String],
    allele_sizes: &[i32],
    haplotypes: Option<[&[u8]; 2]>,
) -> MotifComposition {
    compute_composition_of_spanning_reads_of_call(repeats, allele_sizes, haplotypes, false)
}

/// The same for a call of the full or the quick genotyper
fn compute_composition_of_spanning_reads_of_call(
    repeats: &[String],
    allele_sizes: &[i32],
    haplotypes: Option<[&[u8]; 2]>,
    is_quick_call: bool,
) -> MotifComposition {
    let reads = ReadSet {
        pairs: repeats
            .iter()
            .enumerate()
            .map(|(index, repeat)| make_spanning_read(&format!("read{index}"), repeat))
            .collect(),
    };
    compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, allele_sizes).unwrap()),
        false,
        true,
        haplotypes,
        is_quick_call,
    )
    .unwrap()
}

// Not in the C++ tests
#[test]
fn alleles_one_unit_apart_get_their_own_counts_when_enough_spanning_reads_tell_them_apart() {
    let short_allele = "CAGCAGCAA".to_string() + &repeat_motif("CAG", 5);
    // 8 units and 2 more bases, which the full genotyper calls 9 units
    let long_allele = repeat_motif("CAG", 8) + "CA";
    let mut repeats = vec![short_allele.clone(); 3];
    repeats.extend(vec![long_allele.clone(); 3]);
    let composition = compute_composition_of_spanning_reads(&repeats, &[8, 9], None);
    assert!(composition.has_allele_blocks);
    assert_eq!((21, 3), composition.allele1.motifs[&1]);
    assert_eq!((3, 3), composition.allele1.motifs[&2]);
    assert_eq!((24, 3), composition.allele2.motifs[&1]);
    assert!(!composition.allele2.motifs.contains_key(&2));

    repeats.pop();
    assert!(!compute_composition_of_spanning_reads(&repeats, &[8, 9], None).has_allele_blocks);
}

// Not in the C++ tests
#[test]
fn spanning_reads_between_two_alleles_2_units_apart_are_assigned_to_the_closer_one() {
    // Between 8 and 10 units: 26 bp are closer to 8 units, 28 bp to 10, and 27 bp to neither
    let mut repeats = vec![repeat_motif("CAG", 8) + "CA"; 3];
    repeats.extend(vec![repeat_motif("CAG", 9) + "C"; 2]);
    repeats.push(repeat_motif("CAG", 9));
    let composition = compute_composition_of_spanning_reads(&repeats, &[8, 10], None);
    assert_eq!((51, 6), composition.locus.motifs[&1]);
    assert_eq!((24, 3), composition.allele1.motifs[&1]);
    assert_eq!((18, 2), composition.allele2.motifs[&1]);
}

// Not in the C++ tests
#[test]
fn spanning_reads_of_a_quick_call_are_assigned_by_whole_units_as_when_it_was_made() {
    // 26 bp are 8 whole units, and 27 and 28 bp are 9
    let mut repeats = vec![repeat_motif("CAG", 8) + "CA"; 3];
    repeats.extend(vec![repeat_motif("CAG", 9) + "C"; 2]);
    repeats.push(repeat_motif("CAG", 9));
    let compute = |is_quick_call| {
        compute_composition_of_spanning_reads_of_call(&repeats, &[8, 9], None, is_quick_call)
    };
    let composition = compute(true);
    assert_eq!((24, 3), composition.allele1.motifs[&1]);
    assert_eq!((27, 3), composition.allele2.motifs[&1]);
    // To the nearest unit, which is how the full genotyper calls them, all of them have 9 units
    assert!(!compute(false).has_allele_blocks);
}

// Not in the C++ tests
#[test]
fn spanning_reads_show_one_allele_when_at_least_80_percent_have_a_length_that_fits_the_call() {
    // Reads with 26 bp of repeat, and one with 27 bp
    let repeats = |reads_of_the_common_length| {
        let mut repeats = vec![repeat_motif("CAG", 8) + "CA"; reads_of_the_common_length];
        repeats.push(repeat_motif("CAG", 9));
        repeats
    };
    let show_one_allele = |repeats: &[String], allele_sizes: &[i32]| {
        compute_composition_of_spanning_reads(repeats, allele_sizes, None)
            .locus
            .read_run_evidence[&1]
            .run_in_spanning_consensus
            .is_some()
    };
    assert!(show_one_allele(&repeats(4), &[8, 9]));
    assert!(show_one_allele(&repeats(4), &[9, 9]));
    assert!(!show_one_allele(&repeats(3), &[8, 9]));
    // At least 3 spanning reads are needed
    assert!(show_one_allele(&repeats(3)[..3], &[8, 9]));
    assert!(!show_one_allele(&repeats(3)[..2], &[8, 9]));
    // The length has to be less than a unit from each called size
    assert!(!show_one_allele(&repeats(4), &[10, 10]));
    assert!(!show_one_allele(&repeats(4), &[8, 10]));
    // Reads with 8 whole units can be the shorter allele's, with too few of the longer one's to tell
    let shorter_allele = vec![repeat_motif("CAG", 8); 4];
    assert!(show_one_allele(&shorter_allele, &[8, 8]));
    assert!(!show_one_allele(&shorter_allele, &[8, 9]));
}

// Not in the C++ tests
#[test]
fn errors_in_single_spanning_reads_are_outvoted_in_their_majority_sequence() {
    let read = |units_before: usize, unit: &str| {
        repeat_motif("CAG", units_before) + unit + &repeat_motif("CAG", 9 - units_before)
    };
    let run_in_consensus = |repeats: &[String], allele_sizes: &[i32], allele: usize| {
        let composition = compute_composition_of_spanning_reads(repeats, allele_sizes, None);
        [
            &composition.locus,
            &composition.allele1,
            &composition.allele2,
        ][allele]
            .read_run_evidence[&1]
            .run_in_spanning_consensus
    };
    // No read shows more than 7 units in a row
    let reads_with_errors = vec![read(2, "CTG"), read(4, "CAT"), read(7, "GAG")];
    assert_eq!(Some(10), run_in_consensus(&reads_with_errors, &[10, 10], 0));
    // 1 high-quality base outvotes 4 low-quality ones
    let mut interrupted = vec![read(6, "CAa"); 4];
    interrupted.push(read(6, "CAG"));
    assert_eq!(Some(10), run_in_consensus(&interrupted, &[10, 10], 0));
    // An interruption that most reads show stays
    interrupted.extend(vec![read(6, "CAA"); 2]);
    assert_eq!(Some(6), run_in_consensus(&interrupted, &[10, 10], 0));

    // 1 of 4 reads can have an error, but 2 of 4 show a second allele of the same size
    let mut repeats = vec![read(2, "CAG"); 3];
    repeats.push(read(2, "CAA"));
    assert_eq!(Some(10), run_in_consensus(&repeats, &[10, 10], 0));
    repeats[0] = read(2, "CAA");
    assert_eq!(None, run_in_consensus(&repeats, &[10, 10], 0));
    // 2 of 9 reads are fewer than 25%
    repeats.extend(vec![read(2, "CAG"); 5]);
    assert_eq!(Some(10), run_in_consensus(&repeats, &[10, 10], 0));

    // Each allele has its own majority sequence, and the locus has none
    let mut two_alleles = reads_with_errors;
    two_alleles.extend(vec![repeat_motif("CAG", 5); 3]);
    assert_eq!(Some(5), run_in_consensus(&two_alleles, &[5, 10], 1));
    assert_eq!(Some(10), run_in_consensus(&two_alleles, &[5, 10], 2));
    assert_eq!(None, run_in_consensus(&two_alleles, &[5, 10], 0));
}

// Not in the C++ tests
#[test]
fn haplotypes_of_the_same_size_get_their_own_counts() {
    let pure = repeat_motif("CAG", 10);
    let interrupted = "CAGCAGCAA".to_string() + &repeat_motif("CAG", 7);
    // Its only difference from the pure haplotype is a low-quality base, so it matches both
    let ambiguous = "CAGCAGCAa".to_string() + &repeat_motif("CAG", 7);
    let mut repeats = vec![pure.clone(); 4];
    repeats.extend(vec![interrupted.clone(); 3]);
    repeats.push(ambiguous);
    let composition = compute_composition_of_spanning_reads(
        &repeats,
        &[10, 10],
        Some([interrupted.as_bytes(), pure.as_bytes()]),
    );
    assert_eq!(8, composition.locus.motifs[&1].1);
    assert!(composition.has_allele_blocks);
    assert_eq!((27, 3), composition.allele1.motifs[&1]);
    assert_eq!((3, 3), composition.allele1.motifs[&2]);
    assert_eq!((40, 4), composition.allele2.motifs[&1]);
    assert!(!composition.allele2.motifs.contains_key(&2));

    // Haplotypes called 9 units long, whose reads end in a partial unit
    let pure = repeat_motif("CAG", 8) + "CA";
    let interrupted = "CAGCAGCAA".to_string() + &repeat_motif("CAG", 5) + "CA";
    let mut repeats = vec![pure.clone(); 4];
    repeats.extend(vec![interrupted.clone(); 3]);
    let composition = compute_composition_of_spanning_reads(
        &repeats,
        &[9, 9],
        Some([(interrupted + "G").as_bytes(), (pure + "N").as_bytes()]),
    );
    assert_eq!((3, 3), composition.allele1.motifs[&2]);
    assert_eq!((32, 4), composition.allele2.motifs[&1]);
}

#[test]
fn inside_read_is_assigned_to_an_allele_by_the_repeat_sequence_it_keeps() {
    // Reads of the short allele (10 repeat units), plus a 48-base read mapped inside the locus whose last 30 bases
    // are soft-clipped flank sequence. Only its 18 aligned bases are repeat sequence, which fit in the short allele
    // as well as in the long one (60 repeat units), so the read is counted for the locus but for neither allele.
    let mut reads = ReadSet::default();
    for index in 0..5 {
        reads.pairs.push(make_spanning_read(
            &format!("short{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    reads.pairs.push(make_unpaired_read(
        "inside",
        &(repeat_motif("CAG", 6) + "TTAGGCTAACGTTGACCTAGATCGATTGCA"),
        106,
        vec![cigar_op(18, BAM_CMATCH), cigar_op(30, BAM_CSOFT_CLIP)],
    ));
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 60]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!((56, 6), composition.locus.motifs[&1]);
    assert!(composition.has_allele_blocks);
    assert_eq!((50, 5), composition.allele1.motifs[&1]);
    assert!(composition.allele2.motifs.is_empty());
}

#[test]
fn inrepeat_read_takes_its_orientation_from_the_anchored_mate() {
    let mut reads = ReadSet::default();
    for index in 0..4 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    // A forward mate anchored in the left flank; its unmapped mate was sequenced from the other strand, so it is
    // stored as the reverse complement of the repeat.
    for index in 0..3 {
        reads.pairs.push(make_anchored_inrepeat_read_pair(
            &format!("irr{index}"),
            &repeat_motif("CAG", 20),
            40,
        ));
    }
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);
    assert_eq!((4 * 10 + 3 * 20, 7), composition.locus.motifs[&1]);

    // Without an anchored mate the read is not used.
    for pair in &mut reads.pairs {
        if pair.second_mate.is_some() {
            pair.first_mate.as_mut().unwrap().s.pos = 2000;
        }
    }
    let unanchored = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!((4 * 10, 4), unanchored.locus.motifs[&1]);
}

#[test]
fn inrepeat_read_is_cut_at_the_innermost_flank_anchor_match() {
    // HG002's chr22:23881827-23881841 (AC x 7) lies in a tandem array of ~120bp units, each holding an AC repeat and
    // an AG repeat, so the locus's flanks recur one unit away, and every read there has MAPQ 0. A read placed in
    // the next unit is an in-repeat read; one that starts in an AG repeat and runs on through the AC repeat, the
    // right flank, the next AG repeat and the next AC repeat matches each flank's anchor twice. It is cut at its first
    // right anchor match, then at the last left anchor match before that, so that only the AC units between them are
    // counted and none of the neighbouring AG repeat; cut at the outermost matches it would hold a whole array unit.
    let left_flank = "TGAGAGAGACAGAGGCAGAGAGAGAGAGAA";
    let right_flank = "AGACACAGAGACAGAGAGATTGAGAGAGAC";
    let repeat = repeat_motif("AC", 7);
    let locus = MotifCompositionLocus {
        contig_index: 0,
        locus_start: 23881827,
        locus_end: 23881841,
        catalog_motif: "AC".to_string(),
        reference_repeat_sequence: repeat.clone(),
        left_flank_sequence: left_flank.to_string(),
        right_flank_sequence: right_flank.to_string(),
        mean_fragment_length: 300,
        ..Default::default()
    };
    let mut reads = ReadSet::default();
    for index in 0..4 {
        reads.pairs.push(make_unpaired_read(
            &format!("span{index}"),
            &[left_flank, &repeat, right_flank].concat(),
            locus.locus_start - 30,
            vec![cigar_op(74, BAM_CMATCH)],
        ));
    }
    let read_through_the_array_unit = [
        &left_flank[18..],
        &repeat,
        right_flank,
        "AGAGGCAGAGAGAGAGAA",
        &repeat,
        &right_flank[..12],
    ]
    .concat();
    for index in 0..3 {
        reads.pairs.push(make_anchored_inrepeat_read_pair(
            &format!("irr{index}"),
            &read_through_the_array_unit,
            locus.locus_start - 60,
        ));
    }
    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(2, &[7, 7]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["AC"], composition.motifs);
    assert_eq!((4 * 7 + 3 * 7, 7), composition.locus.motifs[&1]);
}

#[test]
fn no_call_in_a_flipped_inrepeat_read_is_not_high_quality() {
    // In-repeat reads carry CAN, where N is a low-quality no-call ('n'). Reverse-complementing the read to the
    // reference orientation turns 'n' into 'N', which must still not count as a high-quality distinguishing base.
    let mut reads = ReadSet::default();
    for index in 0..4 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    let reference_orientation = [&repeat_motif("CAG", 3), "CAN", &repeat_motif("CAG", 16)].concat();
    let stored_bases = reverse_complement(&reference_orientation).replace('N', "n");
    for index in 0..6 {
        reads.pairs.push(FullReadPair {
            first_mate: Some(make_mapped_read(
                &format!("irr{index}"),
                MateNumber::FirstMate,
                &"T".repeat(30),
                40,
                vec![cigar_op(30, BAM_CMATCH)],
                false,
                60,
            )),
            second_mate: Some(make_unmapped_read(
                &format!("irr{index}"),
                MateNumber::SecondMate,
                &stored_bases,
                40,
            )),
        });
    }
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);
}

#[test]
fn read_confidently_placed_near_the_locus_is_not_an_inrepeat_read() {
    // A repeat-like read that BWA placed with high MAPQ 300 bp to the right of the locus is flank sequence (for
    // example a neighbouring repeat), not an in-repeat read, even though its mate is on the forward strand in the
    // left flank, where the pair's other read would lie over the locus.
    let mut reads = ReadSet::default();
    for index in 0..4 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    reads.pairs.push(FullReadPair {
        first_mate: Some(make_mapped_read(
            "near",
            MateNumber::FirstMate,
            &"T".repeat(30),
            40,
            vec![cigar_op(30, BAM_CMATCH)],
            false,
            60,
        )),
        second_mate: Some(make_mapped_read(
            "near",
            MateNumber::SecondMate,
            &repeat_motif("CAG", 20),
            430,
            vec![cigar_op(60, BAM_CMATCH)],
            true,
            60,
        )),
    });
    let mut composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);
    assert_eq!((40, 4), composition.locus.motifs[&1]);

    // With low MAPQ, BWA could not place it, so it is used as an in-repeat read.
    reads
        .pairs
        .last_mut()
        .unwrap()
        .second_mate
        .as_mut()
        .unwrap()
        .s
        .mapq = 0;
    composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);
    assert_eq!((40 + 20, 5), composition.locus.motifs[&1]);
}

#[test]
fn new_repeat_unit_inserted_at_the_edge_of_repeat_sequence_is_not_trusted() {
    // Every read carries CAG x 10 followed by AAG, which the aligner wrote as a 3 bp insertion exactly at E. Where
    // the aligner put an edge insertion does not show whether it belongs to the repeat, so AAG is not reported.
    let mut inserted_at_edge = ReadSet::default();
    for index in 0..8 {
        inserted_at_edge.pairs.push(make_unpaired_read(
            &format!("ins{index}"),
            &[LEFT_FLANK, &repeat_motif("CAG", 10), "AAG", RIGHT_FLANK].concat(),
            80,
            vec![
                cigar_op(50, BAM_CMATCH),
                cigar_op(3, BAM_CINS),
                cigar_op(20, BAM_CMATCH),
            ],
        ));
    }
    let mut composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &inserted_at_edge.pointers(),
        Some(&RepeatGenotype::new(3, &[11, 11]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);

    // The same AAG as the repeat's own last repeat unit (a substitution, no insertion) is at an edge the alignment
    // placed, so it is reported.
    let mut substituted_last_repeat_unit = ReadSet::default();
    for index in 0..8 {
        substituted_last_repeat_unit.pairs.push(make_spanning_read(
            &format!("sub{index}"),
            &(repeat_motif("CAG", 9) + "AAG"),
        ));
    }
    composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &substituted_last_repeat_unit.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG", "AAG"], composition.motifs);
}

#[test]
fn end_at_edge_of_repeat_sequence_is_trusted_past_an_impurity_in_the_reference_repeat_sequence() {
    // The 19-base reference repeat sequence CAG CAG CAG C CAG CAG CAG has an extra C. The splitter shifts its frame by
    // one base there, so the sequence ends with no partial repeat unit, and so do reads ending at E. Their end is
    // therefore trusted, and a CAA in their last repeat unit is anchored on both sides.
    let reference_repeat_sequence = "CAGCAGCAGCCAGCAGCAG";
    let mut locus = make_cag_locus();
    locus.locus_end = 119;
    locus.reference_repeat_sequence = reference_repeat_sequence.to_string();
    let mut reads = ReadSet::default();
    for index in 0..8 {
        reads.pairs.push(make_unpaired_read(
            &format!("ref{index}"),
            &[LEFT_FLANK, reference_repeat_sequence, RIGHT_FLANK].concat(),
            80,
            vec![cigar_op(59, BAM_CMATCH)],
        ));
    }
    for index in 0..5 {
        reads.pairs.push(make_unpaired_read(
            &format!("alt{index}"),
            &[LEFT_FLANK, "CAGCAGCAGCCAGCAGCAA", RIGHT_FLANK].concat(),
            80,
            vec![cigar_op(59, BAM_CMATCH)],
        ));
    }
    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[6, 6]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG", "CAA"], composition.motifs);
    assert_eq!((5, 5), composition.locus.motifs[&2]);
}

#[test]
fn flank_bases_aligned_onto_the_locus_are_cut_at_the_flank_anchor() {
    // A right flank that starts out resembling the repeat. Reads from a CAG x 6 allele, aligned without the
    // deletion, put 12 bases of that flank on the reference repeat sequence. With the reference flanks known, the
    // right flank's anchor marks where the repeat sequence ends.
    let repeat_like_right_flank = "CAACAGCAT".to_string() + RIGHT_FLANK;
    let mut reads = ReadSet::default();
    for index in 0..8 {
        reads.pairs.push(make_unpaired_read(
            &format!("short{index}"),
            &[
                LEFT_FLANK,
                &repeat_motif("CAG", 6),
                &repeat_like_right_flank[..20],
            ]
            .concat(),
            80,
            vec![cigar_op(58, BAM_CMATCH)],
        ));
    }
    let mut locus = make_cag_locus();
    locus.left_flank_sequence = LEFT_FLANK.to_string();
    locus.right_flank_sequence = repeat_like_right_flank;
    let mut composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[6, 6]).unwrap()),
        false,
        true,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);
    assert_eq!((48, 8), composition.locus.motifs[&1]);
    // The reads reach the right flank's anchor, so their 6-unit runs span the allele and are not cut off by a read end
    let evidence = &composition.locus.read_run_evidence[&1];
    assert_eq!(vec![6; 8], evidence.max_run_per_read);
    assert_eq!(8, evidence.total_spanning_reads_in_group);
    assert!(evidence.max_truncated_run_per_read.is_empty());

    // Without the flanks, the flank bases are split into repeat units and reported as new motifs.
    composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[6, 6]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert!(composition.motifs.len() > 1);
}

#[test]
fn repeat_sequence_containing_the_flank_anchor_is_not_cut_there() {
    // HG002's chr22:16261470-16261537 (TGATTCCATT x 6.7 in the reference). Its 47bp allele contains the right
    // flank's anchor, AATGATGATTCC, 21 bases in, ahead of a TGATTCCATT and a CGATTCCATT unit. Reads of that allele,
    // aligned with the deletion, end their repeat sequence exactly where the flank begins; a cut at the inner anchor
    // match would drop those two units.
    let left_flank = "ATGATGATTCCACTCGATTCCATATGATAA";
    let reference_repeat_sequence =
        "TGATTCCATTTGATTCCACTCGATGATTCCATTTGATTCCATTCAATGGTTCCATTCGATTCCATTC";
    let right_flank = "AATGATGATTCCATTCGAGTTCATTGATTA";
    let short_allele = "TGATTCCATTTGATTCCATTCAATGATGATTCCATTCGATTCCATTC";
    let locus = MotifCompositionLocus {
        contig_index: 0,
        locus_start: 16261470,
        locus_end: 16261537,
        catalog_motif: "TGATTCCATT".to_string(),
        reference_repeat_sequence: reference_repeat_sequence.to_string(),
        left_flank_sequence: left_flank.to_string(),
        right_flank_sequence: right_flank.to_string(),
        mean_fragment_length: 300,
        ..Default::default()
    };
    let mut reads = ReadSet::default();
    for index in 0..8 {
        // 30 flank bases, the allele's first 25 bases, the 20bp deletion, its last 22 bases, 20 flank bases.
        reads.pairs.push(make_unpaired_read(
            &format!("short{index}"),
            &[left_flank, short_allele, &right_flank[..20]].concat(),
            locus.locus_start - 30,
            vec![
                cigar_op(55, BAM_CMATCH),
                cigar_op(20, BAM_CDEL),
                cigar_op(42, BAM_CMATCH),
            ],
        ));
    }
    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(10, &[5, 5]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    // Three TGATTCCATT units per read and the CGATTCCATT unit. Cut at the inner anchor match, a read kept a single
    // TGATTCCATT and no CGATTCCATT at all. The first unit also tests the frame: the reference repeat sequence's best
    // tiling is at offset 3 (its third and fourth units follow a 3-base shift), and a split that started there would
    // skip the exact unit at the tract's start.
    assert_eq!(vec!["TGATTCCATT", "CGATTCCATT"], composition.motifs);
    assert_eq!((24, 8), composition.locus.motifs[&1]);
    assert_eq!((8, 8), composition.locus.motifs[&2]);
}

#[test]
fn flank_anchor_found_outside_the_tract_does_not_move_its_edge() {
    // HG002's chr22:15864961-15864977 (AG x 8). The left flank ends in TATA repeats, so its anchor CATATGTATATA
    // sits 9 bases before the locus. A read with 4 of those TATA bases deleted still matches the anchor exactly,
    // 12 bases before its repeat sequence; placing the flank's edge 9 bases past the anchor would cut two AG units
    // that the alignment already put in the locus.
    let left_flank = "ACACACACACATATGTATATATATATATAT";
    let right_flank = "GAAAGTTTGAATTTACCTATATTAAAAGAT";
    let locus = MotifCompositionLocus {
        contig_index: 0,
        locus_start: 15864961,
        locus_end: 15864977,
        catalog_motif: "AG".to_string(),
        reference_repeat_sequence: repeat_motif("AG", 8),
        left_flank_sequence: left_flank.to_string(),
        right_flank_sequence: right_flank.to_string(),
        mean_fragment_length: 300,
        ..Default::default()
    };
    let mut reads = ReadSet::default();
    for index in 0..8 {
        // The flank's first 15 bases, the 4-base deletion, its last 11 bases, the repeat, 20 bases of right flank.
        reads.pairs.push(make_unpaired_read(
            &format!("deletion{index}"),
            &[
                &left_flank[..15],
                &left_flank[19..],
                &repeat_motif("AG", 8),
                &right_flank[..20],
            ]
            .concat(),
            locus.locus_start - 30,
            vec![
                cigar_op(15, BAM_CMATCH),
                cigar_op(4, BAM_CDEL),
                cigar_op(47, BAM_CMATCH),
            ],
        ));
    }
    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(2, &[8, 8]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["AG"], composition.motifs);
    assert_eq!((64, 8), composition.locus.motifs[&1]);
}

#[test]
fn repeat_units_next_to_a_repeat_like_flank_are_not_cut_off() {
    // A GATC locus (GATC GATC GATC T) whose right flank is ATCT repeats. Every 12-mer of that flank also occurs one
    // period closer to the locus, across the junction with the reference repeat sequence, so the flank gives no
    // anchor. Otherwise ATCTATCTATCT would be the anchor: reads with GATC GATC TATC T come within one mismatch of it
    // inside their repeat sequence, and reads with 8 extra bases at E (GATC GATC GATC TATC TATC T) match it exactly
    // inside their third GATC. All of their GATC repeat units are kept.
    let reference_repeat_sequence = "GATCGATCGATCT";
    let right_flank = repeat_motif("ATCT", 7) + "AT";
    let locus = MotifCompositionLocus {
        contig_index: 0,
        locus_start: 100,
        locus_end: 113,
        catalog_motif: "GATC".to_string(),
        reference_repeat_sequence: reference_repeat_sequence.to_string(),
        left_flank_sequence: LEFT_FLANK.to_string(),
        right_flank_sequence: right_flank.clone(),
        mean_fragment_length: 300,
        ..Default::default()
    };
    let mut reads = ReadSet::default();
    for index in 0..12 {
        let repeat_sequence = if index < 6 {
            reference_repeat_sequence
        } else {
            "GATCGATCTATCT"
        };
        reads.pairs.push(make_unpaired_read(
            &format!("read{index}"),
            &[LEFT_FLANK, repeat_sequence, &right_flank[..20]].concat(),
            80,
            vec![cigar_op(53, BAM_CMATCH)],
        ));
    }
    for index in 0..6 {
        reads.pairs.push(make_unpaired_read(
            &format!("insertion{index}"),
            &[LEFT_FLANK, "GATCGATCGATCTATCTATCT", &right_flank[..20]].concat(),
            80,
            vec![
                cigar_op(33, BAM_CMATCH),
                cigar_op(8, BAM_CINS),
                cigar_op(20, BAM_CMATCH),
            ],
        ));
    }
    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(4, &[3, 3]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["GATC", "TATC"], composition.motifs);
    assert_eq!((6 * 3 + 6 * 2 + 6 * 3, 18), composition.locus.motifs[&1]);
    assert_eq!((6 + 6 * 2, 12), composition.locus.motifs[&2]);
}

#[test]
fn soft_clipped_repeat_sequence_extends_a_flanking_read() {
    let mut reads = ReadSet::default();
    // Aligned through the left flank and 15 bases of repeat, then 15 more repeat bases soft-clipped.
    reads.pairs.push(make_unpaired_read(
        "clipped",
        &[LEFT_FLANK, &repeat_motif("CAG", 10)].concat(),
        80,
        vec![cigar_op(35, BAM_CMATCH), cigar_op(15, BAM_CSOFT_CLIP)],
    ));
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        None,
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!((10, 1), composition.locus.motifs[&1]);
}

#[test]
fn soft_clipped_repeat_sequence_is_kept_when_the_alignment_ends_just_past_the_locus() {
    // An expanded allele's read (20 CAG units) aligned through the reference repeat and 2 bases past its end, as an
    // aligner does when the first bases of the extra units happen to match the flank, with the other 28 bases clipped
    let mut reads = ReadSet::default();
    reads.pairs.push(make_unpaired_read(
        "clipped",
        &[LEFT_FLANK, &repeat_motif("CAG", 20)].concat(),
        80,
        vec![cigar_op(52, BAM_CMATCH), cigar_op(28, BAM_CSOFT_CLIP)],
    ));
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        None,
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!((20, 1), composition.locus.motifs[&1]);
}

/// The composition of a CAG locus with the given right flank from 10 spanning reads of CAG x 10 and 4 reads of CAACAT
/// (CAA and CAT alternating, each one base from CAG and from each other). CAACAT continues past the read ends, so none
/// of the 4 is trusted at both ends: each aligns through the left flank and soft-clips the repeat sequence.
fn compute_caacat_composition(right_flank: &str) -> MotifComposition {
    let mut reads = ReadSet::default();
    for index in 0..10 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    for index in 0..4 {
        reads.pairs.push(make_unpaired_read(
            &format!("alt{index}"),
            &[LEFT_FLANK, &repeat_motif("CAACAT", 6)].concat(),
            80,
            vec![cigar_op(20, BAM_CMATCH), cigar_op(36, BAM_CSOFT_CLIP)],
        ));
    }
    // Flanks with anchors, so that repeat units that recur at a read end can be kept.
    let mut locus = make_cag_locus();
    locus.left_flank_sequence = LEFT_FLANK.to_string();
    locus.right_flank_sequence = right_flank.to_string();
    compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        None,
        false,
        false,
        None,
        false,
    )
    .unwrap()
}

#[test]
fn motif_made_of_two_repeat_units_is_found_in_flanking_reads() {
    let composition = compute_caacat_composition(RIGHT_FLANK);
    assert_eq!(3, composition.motifs.len());
    assert_eq!("CAG", composition.motifs[0]);
    let mut new_motifs = composition.motifs[1..].to_vec();
    new_motifs.sort();
    assert_eq!(vec!["CAA", "CAT"], new_motifs);
    // 6 of each per read.
    assert_eq!((24, 4), composition.locus.motifs[&2]);
    assert_eq!((24, 4), composition.locus.motifs[&3]);
}

#[test]
fn motif_candidates_that_repeat_in_a_reference_flank_are_not_kept_at_an_untrusted_end() {
    // The same reads at a locus whose right flank has CAACAT units a few bases past its anchor: CAA and CAT at the
    // reads' untrusted ends can be that flank's repeat units.
    let composition =
        compute_caacat_composition(&["TTAGGCTA", &repeat_motif("CAACAT", 3), "ACGT"].concat());
    assert_eq!(vec!["CAG"], composition.motifs);
}

#[test]
fn no_reads_give_an_empty_composition() {
    let composition = compute_motif_composition(
        &make_cag_locus(),
        REGION_EXTENSION_LENGTH,
        &[],
        None,
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert!(composition.motifs.is_empty());
    assert!(composition.locus.motifs.is_empty());
}

// MotifCompositionCatalogKnownMotifs

#[test]
fn unusable_entries_are_skipped() {
    assert_eq!(
        vec!["CAA", "CAG", "CCG"],
        validate_known_motifs(
            &["caa", "CAG", "CAGG", "CNG", "CAA", "CcG", ""].map(String::from),
            3,
            "locus"
        )
    );
    assert!(validate_known_motifs(&[], 3, "locus").is_empty());
    // AAC and ACA are CAA written from other starting bases, so they repeat it.
    assert_eq!(
        vec!["AAC", "GCA"],
        validate_known_motifs(&["AAC", "GCA", "ACA", "CAA"].map(String::from), 3, "locus")
    );
}

// MotifComposition

#[test]
fn catalog_known_motif_in_two_read_pairs_is_counted() {
    let mut reads = ReadSet::default();
    for index in 0..10 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    reads
        .pairs
        .push(make_spanning_read("alt0", INTERRUPTED_REPEAT_SEQUENCE));
    let mut locus = make_cag_locus();
    // CAT is never seen, so it gets no ID.
    locus.known_motifs = ["CAG", "CAA", "CAT"].map(String::from).into();

    // One read pair is not enough, even for a listed motif: it could be a sequencing error.
    let mut composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);

    // Two are: without the catalog list, two CAA read pairs among ten CAG ones still fail the error test.
    reads
        .pairs
        .push(make_spanning_read("alt1", INTERRUPTED_REPEAT_SEQUENCE));
    locus.known_motifs.clear();
    composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);

    locus.known_motifs = ["CAG", "CAA", "CAT"].map(String::from).into();
    composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG", "CAA"], composition.motifs);
    assert_eq!((118, 12), composition.locus.motifs[&1]);
    assert_eq!((2, 2), composition.locus.motifs[&2]);
    assert_eq!((90 + 2 * 7, 12), composition.locus.motif_pairs[&(1, 1)]);
    assert_eq!((2, 2), composition.locus.motif_pairs[&(1, 2)]);
    assert_eq!((2, 2), composition.locus.motif_pairs[&(2, 1)]);

    // CAA is not in the reference repeat sequence, so it counts as a motif not in the reference repeat sequence.
    assert!(compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        true,
        false,
        None,
        false
    )
    .is_some());
}

#[test]
fn catalog_known_motif_is_matched_in_the_rotation_the_reads_show() {
    let mut reads = ReadSet::default();
    for index in 0..10 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    reads
        .pairs
        .push(make_spanning_read("alt0", INTERRUPTED_REPEAT_SEQUENCE));
    reads
        .pairs
        .push(make_spanning_read("alt1", INTERRUPTED_REPEAT_SEQUENCE));
    let mut locus = make_cag_locus();
    // ACA is CAA written from another starting base; the reads are cut in line with CAG, so they show CAA.
    locus.known_motifs = vec!["ACA".to_string()];
    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG", "CAA"], composition.motifs);
    assert_eq!((2, 2), composition.locus.motifs[&2]);
}

#[test]
fn catalog_known_motif_next_to_an_insertion_is_counted() {
    // Two read pairs carry CAA as the third repeat unit, followed by a 2 bp insertion, so CAA touches a motif on one
    // side only.
    let mut reads = ReadSet::default();
    for index in 0..10 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    for index in 0..2 {
        reads.pairs.push(make_unpaired_read(
            &format!("alt{index}"),
            &[
                LEFT_FLANK,
                "CAGCAGCAA",
                "GG",
                &repeat_motif("CAG", 7),
                RIGHT_FLANK,
            ]
            .concat(),
            80,
            vec![
                cigar_op(29, BAM_CMATCH),
                cigar_op(2, BAM_CINS),
                cigar_op(41, BAM_CMATCH),
            ],
        ));
    }
    let mut locus = make_cag_locus();

    // With CAA listed, the list keeps it as a motif candidate, and it is trusted like any listed motif seen in two read
    // pairs. Otherwise the anchoring rule would remove it before it could be trusted, since the in-frame test never
    // keeps a motif candidate below 10 bp.
    locus.known_motifs = ["CAG", "CAA"].map(String::from).into();
    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG", "CAA"], composition.motifs);
    assert_eq!((2, 2), composition.locus.motifs[&2]);
}

#[test]
fn unseen_catalog_known_motif_is_not_counted() {
    let mut reads = ReadSet::default();
    for index in 0..10 {
        reads.pairs.push(make_spanning_read(
            &format!("ref{index}"),
            &repeat_motif("CAG", 10),
        ));
    }
    let mut locus = make_cag_locus();
    locus.known_motifs = vec!["CAA".to_string()];
    let composition = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], composition.motifs);

    assert!(compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        true,
        false,
        None,
        false
    )
    .is_none());
}

#[test]
fn trailing_partial_repeat_unit_is_not_counted_as_pairs_into_gap() {
    // A pure repeat locus whose length is not a whole multiple of the motif length (10 CAG + trailing "CA", 32 bp)
    // must not count the trailing partial repeat unit as a break in pairs_into_gap.
    let mut locus = make_cag_locus();
    locus.locus_end = 132;
    locus.reference_repeat_sequence = repeat_motif("CAG", 10) + "CA";

    let mut pure_reads = ReadSet::default();
    for index in 0..6 {
        pure_reads.pairs.push(make_unpaired_read(
            &format!("pure{index}"),
            &[LEFT_FLANK, &locus.reference_repeat_sequence, RIGHT_FLANK].concat(),
            80,
            vec![cigar_op(72, BAM_CMATCH)],
        ));
    }
    let pure_comp = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &pure_reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], pure_comp.motifs);
    assert!(pure_comp.locus.pairs_into_gap.is_empty());

    // By contrast, an interior 2bp frame-shift interruption ("TT") inside the same locus IS counted in pairs_into_gap
    // (once per read, for the CAG -> TT transition, while the trailing "CA" is still skipped).
    let mut interrupted_reads = ReadSet::default();
    for index in 0..6 {
        interrupted_reads.pairs.push(make_unpaired_read(
            &format!("int{index}"),
            &[
                LEFT_FLANK,
                &repeat_motif("CAG", 4),
                "TT",
                &repeat_motif("CAG", 6),
                "CA",
                RIGHT_FLANK,
            ]
            .concat(),
            80,
            vec![
                cigar_op(32, BAM_CMATCH),
                cigar_op(2, BAM_CINS),
                cigar_op(40, BAM_CMATCH),
            ],
        ));
    }
    let interrupted_comp = compute_motif_composition(
        &locus,
        REGION_EXTENSION_LENGTH,
        &interrupted_reads.pointers(),
        Some(&RepeatGenotype::new(3, &[10, 10]).unwrap()),
        false,
        false,
        None,
        false,
    )
    .unwrap();
    assert_eq!(vec!["CAG"], interrupted_comp.motifs);
    assert!(interrupted_comp.locus.pairs_into_gap.contains_key(&1));
    assert_eq!(6, interrupted_comp.locus.pairs_into_gap[&1]);
}

#[test]
fn find_longest_pure_run_in_tract_detects_any_frame_and_read_end_truncation() {
    // Pure run in frame 1 (offset 1) of a spanning tract -> not truncated
    assert_eq!(
        (4, false),
        find_longest_pure_run_in_tract(b"XCAGCAGCAGCAGY", b"CAG", true, true)
    );
    // Same run touching an unanchored right end -> truncated
    assert_eq!(
        (4, true),
        find_longest_pure_run_in_tract(b"XCAGCAGCAGCAG", b"CAG", true, false)
    );
    // Run separated from the unanchored right end by a non-matching unit -> not truncated
    assert_eq!(
        (4, false),
        find_longest_pure_run_in_tract(b"XCAGCAGCAGCAGTGG", b"CAG", true, false)
    );
    // A partial unit at an unanchored end continues the run only if it could be part of another copy of the motif
    assert_eq!(
        (2, false),
        find_longest_pure_run_in_tract(b"TGCCGCC", b"GCC", false, true)
    );
    assert_eq!(
        (2, true),
        find_longest_pure_run_in_tract(b"CGCCGCC", b"GCC", false, true)
    );
    assert_eq!(
        (2, false),
        find_longest_pure_run_in_tract(b"GCCGCCT", b"GCC", true, false)
    );
    assert_eq!(
        (2, true),
        find_longest_pure_run_in_tract(b"GCCGCCG", b"GCC", true, false)
    );
}
