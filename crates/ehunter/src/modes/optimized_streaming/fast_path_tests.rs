//! The quick-genotyper cases of `tests/HtsLowMemStreamingHelpersTest.cpp`: ProcessRead (21),
//! HasEnoughInRepeatReadsForFullGenotyping (4), HasReadLengthStretchOfInRepeatSequence (3),
//! CountReadsByRepeatSizeInUnits (1), FastPathHaplotypeSplit (3) and FastPathUnitsContinuingTheTractPeriod (1). Its 5
//! RepeatTractEdges cases are in `locus::repeat_tract_edges`, and its 5 LocusCache cases belong to the streaming
//! engine's read cache.

use rust_htslib::htslib::{BAM_CDEL, BAM_CINS, BAM_CMATCH, BAM_CREF_SKIP, BAM_CSOFT_CLIP};

use super::*;
use crate::core::read::{LinearAlignmentStats, MateNumber, Read, ReadId};

/// One CIGAR operation in htslib's packed representation
fn cigar_op(length: usize, op: u32) -> u32 {
    ((length as u32) << BAM_CIGAR_SHIFT) | op
}

/// A read with only the fields `process_read` reads: bases, 0-based alignment start and CIGAR
fn make_read(sequence: &str, pos: i64, cigar: Vec<u32>) -> FullRead {
    FullRead {
        r: Read::new(
            ReadId::new("frag".to_string(), MateNumber::FirstMate).unwrap(),
            sequence.to_string(),
            false,
        )
        .unwrap(),
        s: LinearAlignmentStats {
            chrom_id: 0,
            pos: pos as i32,
            is_mapped: true,
            cigar,
            ..Default::default()
        },
    }
}

fn t(count: usize) -> String {
    "T".repeat(count)
}

// ProcessRead

#[test]
fn process_read_spanning_read_counts_exact_repeat_bases() {
    // Read [90, 120), locus [100, 105): 5 repeat bases; 'T' never matches CAG, so no extension
    let read = make_read(&t(30), 90, vec![cigar_op(30, BAM_CMATCH)]);
    let result = process_read(&read, 100, 105, "CAG");
    assert!(result.overlaps_repeats);
    assert_eq!(5, result.repeat_sequence_size_in_base_pairs);
    assert!(result.is_spanning_read);
    assert!(!result.soft_clipped_bases_contain_repetitive_sequence);
}

#[test]
fn process_read_soft_clipped_repeat_bases_are_counted() {
    // 20M9S at 90, locus [100, 130): 10 bp in the repeat plus 3 motif copies in the soft clip
    let sequence = t(20) + "CAGCAGCAG";
    let read = make_read(
        &sequence,
        90,
        vec![cigar_op(20, BAM_CMATCH), cigar_op(9, BAM_CSOFT_CLIP)],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.overlaps_repeats);
    assert_eq!(19, result.repeat_sequence_size_in_base_pairs);
    assert!(!result.is_spanning_read);
    assert!(result.soft_clipped_bases_contain_repetitive_sequence);
}

#[test]
fn process_read_insertion_at_locus_boundary_is_counted() {
    // 40M6I10M at 90: 30 bp in the locus plus the whole-motif insertion at its end
    let read = make_read(
        &t(56),
        90,
        vec![
            cigar_op(40, BAM_CMATCH),
            cigar_op(6, BAM_CINS),
            cigar_op(10, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.overlaps_repeats);
    assert_eq!(36, result.repeat_sequence_size_in_base_pairs);
    assert!(result.is_spanning_read);
    assert!(!result.soft_clipped_bases_contain_repetitive_sequence);
}

#[test]
fn process_read_insertion_just_beyond_padding_is_not_counted() {
    // 44M6I6M at 90 puts the insertion at 134, one past the padded right bound 133
    let read = make_read(
        &t(56),
        90,
        vec![
            cigar_op(44, BAM_CMATCH),
            cigar_op(6, BAM_CINS),
            cigar_op(6, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.overlaps_repeats);
    assert_eq!(30, result.repeat_sequence_size_in_base_pairs);
    assert!(!result.soft_clipped_bases_contain_repetitive_sequence);
}

#[test]
fn process_read_pure_spanning_read_repeat_purity_is_one() {
    let sequence = t(10) + "CAGCAG" + &t(14);
    let read = make_read(&sequence, 90, vec![cigar_op(30, BAM_CMATCH)]);
    let result = process_read(&read, 100, 106, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(6, result.repeat_read_bases);
    assert_eq!(6, result.matched_bases_within_repeat);
}

#[test]
fn process_read_impure_spanning_read_repeat_purity_counts_mismatch() {
    let sequence = t(10) + "CAGCTG" + &t(14);
    let read = make_read(&sequence, 90, vec![cigar_op(30, BAM_CMATCH)]);
    let result = process_read(&read, 100, 106, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(6, result.repeat_read_bases);
    assert_eq!(5, result.matched_bases_within_repeat);
}

#[test]
fn process_read_spanning_read_repeat_purity_matches_iupac_motif() {
    // PHOX2B's GCN: every base matches the N
    let sequence = t(10) + "GCAGCCGCG" + &t(11);
    let read = make_read(&sequence, 90, vec![cigar_op(30, BAM_CMATCH)]);
    let result = process_read(&read, 100, 109, "GCN");
    assert_eq!(9, result.repeat_read_bases);
    assert_eq!(9, result.matched_bases_within_repeat);
}

#[test]
fn process_read_spanning_read_exports_repeat_tract() {
    let sequence = t(10) + &"C".repeat(10) + &t(30);
    let read = make_read(&sequence, 90, vec![cigar_op(50, BAM_CMATCH)]);
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(30, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(10, result.repeat_tract_start);
    assert_eq!(30, result.repeat_tract_length);
    assert_eq!(
        &sequence[10..40],
        &sequence[result.repeat_tract_start as usize
            ..(result.repeat_tract_start + result.repeat_tract_length) as usize]
    );
}

#[test]
fn process_read_skipped_reference_operation_shifts_later_operations() {
    // 5M10N45M at 80 places the 45M at [95, 140)
    let read = make_read(
        &t(50),
        80,
        vec![
            cigar_op(5, BAM_CMATCH),
            cigar_op(10, BAM_CREF_SKIP),
            cigar_op(45, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(30, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(10, result.repeat_tract_start);
    assert_eq!(30, result.repeat_tract_length);
}

#[test]
fn process_read_repeat_tract_swallows_a_whole_motif_insertion_at_the_right_locus_edge() {
    let read = make_read(
        &t(56),
        90,
        vec![
            cigar_op(40, BAM_CMATCH),
            cigar_op(6, BAM_CINS),
            cigar_op(10, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(36, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(10, result.repeat_tract_start);
    assert_eq!(36, result.repeat_tract_length);
}

#[test]
fn process_read_repeat_tract_swallows_a_whole_motif_insertion_at_the_left_locus_edge() {
    let read = make_read(
        &t(56),
        90,
        vec![
            cigar_op(10, BAM_CMATCH),
            cigar_op(6, BAM_CINS),
            cigar_op(40, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(36, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(10, result.repeat_tract_start);
    assert_eq!(36, result.repeat_tract_length);
}

#[test]
fn process_read_repeat_tract_ignores_a_non_whole_motif_insertion_at_the_locus_edge() {
    let read = make_read(
        &t(51),
        90,
        vec![
            cigar_op(40, BAM_CMATCH),
            cigar_op(1, BAM_CINS),
            cigar_op(10, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(30, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(30, result.repeat_tract_length);
}

#[test]
fn process_read_whole_motif_insertions_just_outside_the_locus_are_reported_on_their_side_of_the_tract(
) {
    let sequence = t(63);
    let read_with_an_insertion_on_the_left = make_read(
        &sequence,
        90,
        vec![
            cigar_op(8, BAM_CMATCH),
            cigar_op(3, BAM_CINS),
            cigar_op(52, BAM_CMATCH),
        ],
    );
    let result = process_read(&read_with_an_insertion_on_the_left, 100, 130, "CAG");
    assert_eq!(33, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(30, result.repeat_tract_length);
    assert_eq!(3, result.whole_motif_inserted_bases_left_of_repeat_tract);
    assert_eq!(0, result.whole_motif_inserted_bases_right_of_repeat_tract);

    let read_with_an_insertion_on_the_right = make_read(
        &sequence,
        90,
        vec![
            cigar_op(41, BAM_CMATCH),
            cigar_op(3, BAM_CINS),
            cigar_op(19, BAM_CMATCH),
        ],
    );
    let result = process_read(&read_with_an_insertion_on_the_right, 100, 130, "CAG");
    assert_eq!(33, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(30, result.repeat_tract_length);
    assert_eq!(0, result.whole_motif_inserted_bases_left_of_repeat_tract);
    assert_eq!(3, result.whole_motif_inserted_bases_right_of_repeat_tract);

    // An insertion at the locus edge lies inside the tract
    let read_with_an_insertion_at_the_edge = make_read(
        &t(56),
        90,
        vec![
            cigar_op(40, BAM_CMATCH),
            cigar_op(6, BAM_CINS),
            cigar_op(10, BAM_CMATCH),
        ],
    );
    let result = process_read(&read_with_an_insertion_at_the_edge, 100, 130, "CAG");
    assert_eq!(36, result.repeat_tract_length);
    assert_eq!(0, result.whole_motif_inserted_bases_left_of_repeat_tract);
    assert_eq!(0, result.whole_motif_inserted_bases_right_of_repeat_tract);
}

#[test]
fn process_read_repeat_tract_survives_a_deletion_straddling_the_locus_start() {
    // 8M6D42M at 90 deletes [98, 104)
    let read = make_read(
        &t(50),
        90,
        vec![
            cigar_op(8, BAM_CMATCH),
            cigar_op(6, BAM_CDEL),
            cigar_op(42, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(26, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(8, result.repeat_tract_start);
    assert_eq!(26, result.repeat_tract_length);
}

#[test]
fn process_read_repeat_tract_survives_a_deletion_straddling_the_locus_end() {
    // 38M6D12M at 90 deletes [128, 134)
    let read = make_read(
        &t(50),
        90,
        vec![
            cigar_op(38, BAM_CMATCH),
            cigar_op(6, BAM_CDEL),
            cigar_op(12, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(28, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(10, result.repeat_tract_start);
    assert_eq!(28, result.repeat_tract_length);
}

#[test]
fn process_read_deletion_ending_at_locus_start_does_not_suppress_the_tract() {
    // 93M1D55M: the deletion covers [11347679, 11347680), entirely before the locus [11347680, 11347687)
    let sequence = "A".repeat(93) + "CCCCCCC" + &"A".repeat(48);
    let read = make_read(
        &sequence,
        11347586,
        vec![
            cigar_op(93, BAM_CMATCH),
            cigar_op(1, BAM_CDEL),
            cigar_op(55, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 11347680, 11347687, "C");
    assert!(result.is_spanning_read);
    assert_eq!(93, result.repeat_tract_start);
    assert_eq!(7, result.repeat_tract_length);
    assert_eq!("CCCCCCC", &sequence[93..100]);
    // The ReadRepeatPurity slice starts at the same read base, so it holds all 7 repeat bases
    assert_eq!(7, result.repeat_read_bases);
    assert_eq!(7, result.matched_bases_within_repeat);
}

#[test]
fn process_read_repeat_purity_slice_starts_after_a_deletion_straddling_the_locus_start() {
    let repeat = "CAGCAGCAGCAGCAGCAGCAGCAGCA"; // 26 bases
    let sequence = t(8) + repeat + &t(16);
    let read = make_read(
        &sequence,
        90,
        vec![
            cigar_op(8, BAM_CMATCH),
            cigar_op(6, BAM_CDEL),
            cigar_op(42, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(26, result.repeat_read_bases);
    assert_eq!(26, result.matched_bases_within_repeat);
}

#[test]
fn process_read_repeat_purity_slice_ends_at_a_deletion_straddling_the_locus_end() {
    let repeat = "CAGCAGCAGCAGCAGCAGCAGCAGCAGC"; // 28 bases
    let sequence = t(10) + repeat + &t(12);
    let read = make_read(
        &sequence,
        90,
        vec![
            cigar_op(38, BAM_CMATCH),
            cigar_op(6, BAM_CDEL),
            cigar_op(12, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(28, result.repeat_read_bases);
    assert_eq!(28, result.matched_bases_within_repeat);
}

#[test]
fn process_read_repeat_purity_slice_includes_an_insertion_at_the_locus_start() {
    let sequence = t(10) + "TTT" + "CAGCAG" + &t(14);
    let read = make_read(
        &sequence,
        90,
        vec![
            cigar_op(10, BAM_CMATCH),
            cigar_op(3, BAM_CINS),
            cigar_op(20, BAM_CMATCH),
        ],
    );
    let result = process_read(&read, 100, 106, "CAG");
    assert!(result.is_spanning_read);
    assert_eq!(9, result.repeat_read_bases);
    assert_eq!(6, result.matched_bases_within_repeat);
}

#[test]
fn process_read_repeat_tract_keeps_the_remainder_when_locus_is_not_a_whole_number_of_motifs() {
    // An 11 bp CA locus: the tract is the full 11 bp, not the 10 bp of 5 whole units
    let sequence = t(10) + "CACACACACAC" + &t(9);
    let read = make_read(&sequence, 90, vec![cigar_op(30, BAM_CMATCH)]);
    let result = process_read(&read, 100, 111, "CA");
    assert!(result.is_spanning_read);
    assert_eq!(11, result.repeat_sequence_size_in_base_pairs);
    assert_eq!(10, result.repeat_tract_start);
    assert_eq!(11, result.repeat_tract_length);
    assert_ne!(
        result.repeat_tract_length,
        (result.repeat_sequence_size_in_base_pairs / 2) * 2
    );
}

#[test]
fn process_read_repeat_tract_is_unusable_when_locus_end_is_not_reached() {
    let sequence = t(20) + "CAGCAGCAG";
    let read = make_read(
        &sequence,
        90,
        vec![cigar_op(20, BAM_CMATCH), cigar_op(9, BAM_CSOFT_CLIP)],
    );
    let result = process_read(&read, 100, 130, "CAG");
    assert!(!result.is_spanning_read);
    assert_eq!(-1, result.repeat_tract_length);
}

#[test]
fn process_read_breakpoint_spanning_flags_need_ten_aligned_bases_on_each_side_of_the_breakpoint() {
    // Locus [100, 115)
    let analyze_read = |pos: i64, length: usize| {
        process_read(
            &make_read(&t(length), pos, vec![cigar_op(length, BAM_CMATCH)]),
            100,
            115,
            "CAG",
        )
    };
    // [85, 125): 15 bases left of the repeat and 10 right of it
    let result = analyze_read(85, 40);
    assert!(result.spans_left_breakpoint);
    assert!(result.spans_right_breakpoint);
    assert!(result.is_spanning_read);
    // [90, 120): a spanning read with only 5 bases right of the repeat
    let result = analyze_read(90, 30);
    assert!(result.spans_left_breakpoint);
    assert!(!result.spans_right_breakpoint);
    assert!(result.is_spanning_read);
    // [80, 110): 20 bases left of the repeat and 10 in it
    let result = analyze_read(80, 30);
    assert!(result.spans_left_breakpoint);
    assert!(!result.spans_right_breakpoint);
    assert!(!result.is_spanning_read);
    // [80, 105): only 5 bases in the repeat
    let result = analyze_read(80, 25);
    assert!(!result.spans_left_breakpoint);
    assert!(!result.spans_right_breakpoint);
    // [105, 135): 10 bases in the repeat and 20 right of it
    let result = analyze_read(105, 30);
    assert!(!result.spans_left_breakpoint);
    assert!(result.spans_right_breakpoint);
    assert!(!result.is_spanning_read);
    // [102, 112): inside the repeat
    let result = analyze_read(102, 10);
    assert!(!result.spans_left_breakpoint);
    assert!(!result.spans_right_breakpoint);
}

// HasEnoughInRepeatReadsForFullGenotyping and HasReadLengthStretchOfInRepeatSequence

const FLANK: &str = "ACGTTGCAAGTCCATGGTACCTTAGACGTACGATCGGATCCTAGCTAGGTACCATGGTTAACG";

/// Read 1 at 100 and, unless its sequence is empty, read 2 at 400, each aligned without gaps
fn make_read_pairs(sequences: &[(&str, &str)]) -> Vec<Arc<FullReadPair>> {
    sequences
        .iter()
        .map(|&(first_mate_sequence, second_mate_sequence)| {
            let full_read = |sequence: &str, pos| {
                make_read(sequence, pos, vec![cigar_op(sequence.len(), BAM_CMATCH)])
            };
            Arc::new(FullReadPair {
                first_mate: Some(full_read(first_mate_sequence, 100)),
                second_mate: (!second_mate_sequence.is_empty())
                    .then(|| full_read(second_mate_sequence, 400)),
            })
        })
        .collect()
}

#[test]
fn two_in_repeat_reads_are_enough() {
    // The second is on the other strand (CTG for a CAG locus) and starts mid-motif
    let reverse_strand_read = "TG".to_string() + &"CTG".repeat(49) + "C";
    let read_pairs = make_read_pairs(&[
        (FLANK, &"CAG".repeat(50)),
        (FLANK, &reverse_strand_read),
        (FLANK, FLANK),
    ]);
    assert!(has_enough_in_repeat_reads_for_full_genotyping(
        &read_pairs,
        "CAG"
    ));
}

#[test]
fn homopolymers_never_qualify() {
    let read_pairs = make_read_pairs(&[(FLANK, &"G".repeat(150)), (FLANK, &"G".repeat(150))]);
    assert!(!has_enough_in_repeat_reads_for_full_genotyping(
        &read_pairs,
        "G"
    ));
    assert!(!has_enough_in_repeat_reads_for_full_genotyping(
        &read_pairs,
        "C"
    ));
}

#[test]
fn one_in_repeat_read_is_not_enough() {
    let read_pairs = make_read_pairs(&[(FLANK, &"CAG".repeat(50)), (FLANK, FLANK), (FLANK, "")]);
    assert!(!has_enough_in_repeat_reads_for_full_genotyping(
        &read_pairs,
        "CAG"
    ));
}

#[test]
fn long_reference_repeat_is_found() {
    let reference = FLANK.to_string() + &"ACC".repeat(70) + FLANK;
    assert!(has_read_length_stretch_of_in_repeat_sequence(
        &reference, "CCA", 150
    ));
}

#[test]
fn imperfect_reference_repeat_is_found() {
    // ACC with an ATCACT every 21 bases, like the VNTR at chr22:20,162,000-20,164,800
    let reference = FLANK.to_string() + &"ACCACCACCACCACCATCACT".repeat(12) + FLANK;
    assert!(has_read_length_stretch_of_in_repeat_sequence(
        &reference, "ACC", 150
    ));
}

#[test]
fn short_reference_repeat_is_not_found() {
    let reference = FLANK.repeat(2) + &"CAG".repeat(10) + &FLANK.repeat(2);
    assert!(!has_read_length_stretch_of_in_repeat_sequence(
        &reference, "CAG", 150
    ));
    assert!(!has_read_length_stretch_of_in_repeat_sequence(
        &"CAG".repeat(10),
        "CAG",
        150
    ));
}

#[test]
fn reads_with_flanks_are_not_in_repeat_reads() {
    let read_pairs = make_read_pairs(&[
        (
            &(FLANK.to_string() + &"CAG".repeat(20)),
            &("CAG".repeat(20) + FLANK),
        ),
        (
            &(FLANK.to_string() + &"CAG".repeat(25)),
            &("CAG".repeat(25) + FLANK),
        ),
    ]);
    assert!(!has_enough_in_repeat_reads_for_full_genotyping(
        &read_pairs,
        "CAG"
    ));
}

// CountReadsByRepeatSizeInUnits

#[test]
fn counts_of_sizes_in_the_same_unit_add_up() {
    // With a 12 bp motif, 24, 30 and 35 bp all count toward 2 units
    let counts = count_reads_by_repeat_size_in_units(
        &BTreeMap::from([(24, 28), (30, 2), (35, 1), (36, 4)]),
        12,
    );
    assert_eq!(31, counts.count_of(2));
    assert_eq!(4, counts.count_of(3));
    assert_eq!(vec![2, 3], counts.elements_with_nonzero_counts());
}

// FastPathHaplotypeSplit

fn tract(bases: &str, is_reversed: bool, mapq: u8) -> FastPathSpanningTract<'_> {
    FastPathSpanningTract {
        bases: bases.as_bytes(),
        allele_units: 5,
        units_left_of_tract: 0,
        units_right_of_tract: 0,
        is_reversed,
        mapq,
        units_left_of_tract_that_continue_the_period: 0,
        units_right_of_tract_that_continue_the_period: 0,
    }
}

fn split<'t, 'a>(
    storage: &'t [FastPathSpanningTract<'a>],
    tract_length: i32,
) -> Option<(
    Vec<&'t FastPathSpanningTract<'a>>,
    Vec<&'t FastPathSpanningTract<'a>>,
)> {
    let tracts: Vec<&FastPathSpanningTract> = storage.iter().collect();
    try_split_homozygous_fast_path_tracts(&tracts, tract_length)
}

#[test]
fn splits_clean_sequence_heterozygous_homozygous_size_call() {
    let seq_a = "CAGCAGCAGCAGCAG";
    let seq_b = "CAGCAGCAACAGCAG";
    let mut storage = Vec::new();
    for i in 0..6 {
        storage.push(tract(seq_a, i % 2 == 1, 60));
        storage.push(tract(seq_b, i % 2 == 1, 60));
    }
    let (c0, c1) = split(&storage, seq_a.len() as i32).unwrap();
    assert_eq!(6, c0.len());
    assert_eq!(6, c1.len());
    // One cluster holds the seqA tracts and the other the seqB tracts
    let holds_only = |cluster: &[&FastPathSpanningTract], seq: &str| {
        cluster
            .iter()
            .all(|tract| std::ptr::eq(tract.bases.as_ptr(), seq.as_ptr()))
    };
    assert!(
        (holds_only(&c0, seq_a) && holds_only(&c1, seq_b))
            || (holds_only(&c0, seq_b) && holds_only(&c1, seq_a))
    );
}

// Not in the C++ tests
#[test]
fn splits_a_homozygous_size_call_by_tract_length() {
    // 15 and 17 bp both count as 5 units
    let genotype = RepeatGenotype::new(3, &[5, 5]).unwrap();
    let consensuses = |strands_of_the_shorter: &[bool], strands_of_the_longer: &[bool]| {
        let mut tracts: Vec<FastPathSpanningTract> = strands_of_the_shorter
            .iter()
            .map(|&is_reversed| tract("CAGCAGCAGCAGCAG", is_reversed, 60))
            .collect();
        tracts.extend(
            strands_of_the_longer
                .iter()
                .map(|&is_reversed| tract("CACAGCAGCAGCAGCAG", is_reversed, 60)),
        );
        consensus_sequences(&genotype, &tracts, 3)
            .into_iter()
            .map(|(sequence, ..)| sequence)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        vec!["CAGCAGCAGCAGCAG", "CACAGCAGCAGCAGCAG"],
        consensuses(&[true, false, true], &[false, true, false, true])
    );
    // Too few reads of the shorter length, and reads of one strand only
    let one_consensus = vec!["CACAGCAGCAGCAGCAG"; 2];
    assert_eq!(
        one_consensus,
        consensuses(&[true, false], &[false, true, false, true])
    );
    assert_eq!(
        one_consensus,
        consensuses(&[true, true, true], &[false, true, false, true])
    );
}

// Not in the C++ tests
#[test]
fn does_not_split_a_homozygous_size_call_by_where_whole_units_are_inserted() {
    // An inserted unit is part of the 18 bp tracts, and just outside the 15 bp ones
    let genotype = RepeatGenotype::new(3, &[6, 6]).unwrap();
    let mut tracts = Vec::new();
    for is_reversed in [true, false, true, false] {
        tracts.push(FastPathSpanningTract {
            allele_units: 6,
            ..tract("CAGCAGCAGCAGCAGCAG", is_reversed, 60)
        });
        tracts.push(FastPathSpanningTract {
            allele_units: 6,
            units_left_of_tract: 1,
            ..tract("CAGCAGCAGCAGCAG", is_reversed, 60)
        });
    }
    let consensuses = consensus_sequences(&genotype, &tracts, 3);
    assert_eq!(consensuses[0].0, consensuses[1].0);
}

#[test]
fn ignores_low_quality_bases_when_finding_het_columns() {
    // 4 of the tracts (2 of each) have a lowercase a at column 2 where the others have an uppercase G: counting those
    // as A would make column 2 a het column, leave 8 of 12 tracts in the top 2 clusters and reject the split
    let seq_a = "CAGCAGCAGCAGCAG";
    let seq_b = "CAGCAGCAACAGCAG";
    let seq_a_low_quality = "CAaCAGCAGCAGCAG";
    let seq_b_low_quality = "CAaCAGCAACAGCAG";
    let mut storage = Vec::new();
    for i in 0..6 {
        let has_low_quality_base = i < 2;
        storage.push(tract(
            if has_low_quality_base {
                seq_a_low_quality
            } else {
                seq_a
            },
            i % 2 == 1,
            60,
        ));
        storage.push(tract(
            if has_low_quality_base {
                seq_b_low_quality
            } else {
                seq_b
            },
            i % 2 == 1,
            60,
        ));
    }
    let (c0, c1) = split(&storage, 15).unwrap();
    assert_eq!(6, c0.len());
    assert_eq!(6, c1.len());
}

#[test]
fn rejects_single_strand_low_mapq_and_impure_clusters() {
    let seq_a = "CAGCAGCAGCAGCAG";
    let seq_b = "CAGCAGCAACAGCAG";
    let seq_c = "CAGCAGCATCAGCAG";

    // A cluster failing the strand or MAPQ check is rejected whether it ranks first (4 passing reads: a tie, which
    // seqB's signature wins) or second (5 passing reads)
    for passing_reads in [4, 5] {
        // Single-stranded cluster
        let mut storage: Vec<FastPathSpanningTract> = (0..passing_reads)
            .map(|i| tract(seq_a, i % 2 == 1, 60))
            .collect();
        storage.extend((0..4).map(|_| tract(seq_b, false, 60)));
        assert!(split(&storage, 15).is_none(), "{passing_reads}");

        // Mean MAPQ < 20 on a cluster
        let mut storage: Vec<FastPathSpanningTract> = (0..passing_reads)
            .map(|i| tract(seq_a, i % 2 == 1, 60))
            .collect();
        storage.extend((0..4).map(|i| tract(seq_b, i % 2 == 1, 10)));
        assert!(split(&storage, 15).is_none(), "{passing_reads}");
    }

    // Impure 3-way split (< 80% in the top 2 clusters)
    let storage: Vec<FastPathSpanningTract> = (0..4)
        .flat_map(|i| {
            [seq_a, seq_b, seq_c]
                .into_iter()
                .map(move |seq| tract(seq, i % 2 == 1, 60))
        })
        .collect();
    assert!(split(&storage, 15).is_none());
}

#[test]
fn low_quality_bases_count_neither_for_nor_against_a_split() {
    let seq_a = "CAGCAGCAGCAGCAG";
    let seq_b = "CAGCAGCAACAGCAG";
    let seq_b_low_quality = "CAGCAGCAaCAGCAG";

    // 9 G and 3 A tracts make the column a het column, and the 4 lowercase tracts join neither cluster. In C++, they
    // prevent the split, since the 2 clusters hold 12 of 16 tracts (< 80%).
    let mut storage: Vec<FastPathSpanningTract> =
        (0..9).map(|i| tract(seq_a, i % 2 == 1, 60)).collect();
    storage.extend((0..3).map(|i| tract(seq_b, i % 2 == 1, 60)));
    storage.extend((0..4).map(|i| tract(seq_b_low_quality, i % 2 == 1, 60)));
    let (c0, c1) = split(&storage, 15).unwrap();
    assert_eq!((9, 3), (c0.len(), c1.len()));

    // They can't stand in for a high-quality tract
    storage.remove(9);
    assert!(split(&storage, 15).is_none());
}

// FastPathUnitsContinuingTheTractPeriod

#[test]
fn stop_at_the_first_base_that_breaks_the_period() {
    // Inserted AAAAAGAAGAAG plus 2 flank bases before a 6-unit GAA tract: only the last 3 inserted units (and the 2
    // bases after them) continue the period, so 3 of the 4 inserted units count
    let tract = "GAAGAAGAAGAAGAAGAA";
    let interrupted = "AAAAAGAAGAAG".to_string() + "AA" + tract;
    assert_eq!(
        3,
        count_units_continuing_the_tract_period(interrupted.as_bytes(), 14, 14 + 18, 3, 4, true)
    );
    // A pure insertion continues the period throughout; the count is capped at the inserted units
    let pure = "GAAGAAGAAGAAGAAGAA".to_string() + tract;
    assert_eq!(
        4,
        count_units_continuing_the_tract_period(pure.as_bytes(), 18, 18 + 18, 3, 4, true)
    );
    // To the right: GAAGAAG then TT continue the period for 7 bases, 2 whole units
    let to_the_right = tract.to_string() + "GAAGAAGTT";
    assert_eq!(
        2,
        count_units_continuing_the_tract_period(to_the_right.as_bytes(), 0, 18, 3, 3, false)
    );
    assert_eq!(
        0,
        count_units_continuing_the_tract_period(to_the_right.as_bytes(), 0, 18, 3, 0, false)
    );
}

#[test]
fn the_key_with_the_most_reads_is_found_with_ties_to_the_smallest() {
    assert_eq!(
        7,
        key_with_most_reads(&BTreeMap::from([(5, 1), (7, 3), (8, 3), (9, 2)]))
    );
    assert_eq!((0, 0), key_with_most_reads::<(i32, i32)>(&BTreeMap::new()));
}

// process_locus_fast on the end-to-end fixture's CHR1_CAG locus, a 15-unit CAG repeat at chr1:1500-1545 (Rust-only
// tests; the differential check against the oracle is tests/compare_with_cpp/parity/quick)

const FIXTURE_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/e2e/data/parallel_processing_fixtures"
);

struct Fixture {
    params: ProgramParameters,
    reference: FastaReference,
    locus: LocusDescription,
    chr1: String,
}

/// The fixture with 100 bp flanks, so that a dozen read pairs give a coverage of 24
fn fixture() -> Fixture {
    let mut params = ProgramParameters {
        input_paths: crate::core::params::InputPaths {
            hts_file: format!("{FIXTURE_DIR}/reads.bam"),
            reference: format!("{FIXTURE_DIR}/reference.fa"),
            catalog: format!("{FIXTURE_DIR}/variant_catalog.json"),
            hts_index_file: String::new(),
        },
        analysis_mode: crate::core::params::AnalysisMode::OptimizedStreaming,
        ..ProgramParameters::default()
    };
    params.heuristics.region_extension_length = 100;
    let contig_info = crate::core::contig_info::ReferenceContigInfo::from_reads_header(
        &params.input_paths.hts_file,
    )
    .unwrap();
    let reference =
        FastaReference::new(&params.input_paths.reference, contig_info.clone()).unwrap();
    let (catalog, _) =
        crate::catalog::loading::load_locus_descriptions(&params, &contig_info).unwrap();
    let locus = catalog
        .into_iter()
        .find(|locus| locus.locus_id() == "CHR1_CAG")
        .unwrap();
    let chr1 = reference.get_sequence("chr1", 0, 2000).unwrap();
    Fixture {
        params,
        reference,
        locus,
        chr1,
    }
}

/// A pair whose read 1 starts at `pos` in the left flank and spans the repeat with `extra_units` CAG units inserted at
/// its end, and whose read 2 fills the right flank
fn spanning_pair(
    fixture: &Fixture,
    name: &str,
    pos: usize,
    extra_units: usize,
) -> Arc<FullReadPair> {
    let full_read =
        |mate_number, bases: String, pos: usize, cigar: Vec<u32>, is_reversed| FullRead {
            r: Read::new(
                ReadId::new(name.to_string(), mate_number).unwrap(),
                bases,
                is_reversed,
            )
            .unwrap(),
            s: LinearAlignmentStats {
                chrom_id: fixture.locus.locus_contig_index(),
                pos: pos as i32,
                mapq: 60,
                is_paired: true,
                is_mapped: true,
                is_mate_mapped: true,
                cigar,
                ..Default::default()
            },
        };
    let left = 1545 - pos;
    let mut bases =
        fixture.chr1[pos..1545].to_string() + &"CAG".repeat(extra_units) + &fixture.chr1[1545..];
    bases.truncate(100);
    let cigar = if extra_units == 0 {
        vec![cigar_op(100, BAM_CMATCH)]
    } else {
        vec![
            cigar_op(left, BAM_CMATCH),
            cigar_op(3 * extra_units, BAM_CINS),
            cigar_op(100 - left - 3 * extra_units, BAM_CMATCH),
        ]
    };
    let is_reversed = pos % 2 == 1;
    Arc::new(FullReadPair {
        first_mate: Some(full_read(
            MateNumber::FirstMate,
            bases,
            pos,
            cigar,
            is_reversed,
        )),
        second_mate: Some(full_read(
            MateNumber::SecondMate,
            fixture.chr1[1545..1645].to_string(),
            1545,
            vec![cigar_op(100, BAM_CMATCH)],
            !is_reversed,
        )),
    })
}

/// 6 read pairs of each given allele (extra units), read 1 starting at 1462, 1463, ...
fn read_pairs(fixture: &Fixture, alleles: &[usize]) -> Vec<Arc<FullReadPair>> {
    let mut read_pairs = Vec::new();
    for (allele_index, &extra_units) in alleles.iter().enumerate() {
        for read_index in 0..6 {
            let pos = 1462 + 6 * allele_index + read_index;
            read_pairs.push(spanning_pair(
                fixture,
                &format!("frag{pos}"),
                pos,
                extra_units,
            ));
        }
    }
    read_pairs
}

fn run(
    fixture: &Fixture,
    params: &ProgramParameters,
    read_pairs: &[Arc<FullReadPair>],
) -> FastPathOutcome {
    process_locus_fast(
        params,
        &fixture.reference,
        &fixture.locus,
        read_pairs,
        false,
        100,
    )
    .unwrap()
}

fn repeat_findings(outcome: &FastPathOutcome) -> &RepeatFindings {
    match outcome {
        FastPathOutcome::Record { locus_findings, .. } => locus_findings.findings_for_each_variant
            ["CHR1_CAG"]
            .as_repeat()
            .unwrap(),
        other => panic!("expected a record, got {other:?}"),
    }
}

#[test]
fn a_heterozygous_locus_is_quick_genotyped_with_quality_metrics_and_consensus_sequences() {
    let fixture = fixture();
    let outcome = run(&fixture, &fixture.params, &read_pairs(&fixture, &[0, 2]));
    let FastPathOutcome::Record { locus_findings, .. } = &outcome else {
        panic!("expected a record, got {outcome:?}");
    };
    assert_eq!(locus_findings.stats.depth(), 24.0);
    let findings = repeat_findings(&outcome);
    assert_eq!(
        findings.genotype.as_ref().unwrap().to_string(),
        "15-15/17-17"
    );
    assert_eq!(findings.genotype_filter, GenotypeFilter::Pass);
    assert_eq!(
        findings.counts_of_spanning_reads.to_string(),
        "(15, 6), (17, 6)"
    );
    assert!(findings.quick_genotype);
    assert!(!findings.reservoir_sampling);
    assert_eq!(findings.genotyping_time_millis, None);
    let metrics = findings.allele_quality_metrics.as_ref().unwrap();
    assert_eq!(metrics.len(), 2);
    assert_eq!((metrics[1].allele_size, metrics[1].depth), (17, 6.0));
    assert_eq!(metrics[1].read_repeat_purity, 1.0);
    assert_eq!(
        findings.consensus_sequences,
        vec!["CAG".repeat(15), "CAG".repeat(17)]
    );
    assert_eq!(
        findings.consensus_read_support,
        vec!["6".repeat(45), "6".repeat(51)]
    );
    assert_eq!(findings.parts_of_alleles_missing_from_consensus.len(), 2);
}

#[test]
fn a_minor_allele_with_few_reads_one_unit_from_the_major_allele_is_taken_for_stutter() {
    let fixture = fixture();
    let mut read_pairs = read_pairs(&fixture, &[0, 0]);
    read_pairs.push(spanning_pair(&fixture, "stutter1", 1474, 1));
    read_pairs.push(spanning_pair(&fixture, "stutter2", 1475, 1));
    let outcome = run(&fixture, &fixture.params, &read_pairs);
    let findings = repeat_findings(&outcome);
    assert_eq!(
        findings.counts_of_spanning_reads.to_string(),
        "(15, 12), (16, 2)"
    );
    let genotype = findings.genotype.as_ref().unwrap();
    assert_eq!(genotype.short_allele_size_in_units(), 15);
    assert_eq!(genotype.long_allele_size_in_units(), 15);
}

#[test]
fn the_genotyping_time_is_recorded_under_output_genotype_timing() {
    let fixture = fixture();
    let params = ProgramParameters {
        output_genotype_timing: true,
        ..fixture.params.clone()
    };
    let outcome = run(&fixture, &params, &read_pairs(&fixture, &[0, 2]));
    assert!(repeat_findings(&outcome).genotyping_time_millis.unwrap() >= 0.0);
}

#[test]
fn a_hom_ref_call_gets_no_record_under_skip_hom_ref() {
    let fixture = fixture();
    let pairs = read_pairs(&fixture, &[0, 0]);
    let outcome = run(&fixture, &fixture.params, &pairs);
    assert_eq!(
        repeat_findings(&outcome)
            .genotype
            .as_ref()
            .unwrap()
            .to_string(),
        "15-15/15-15"
    );
    let params = ProgramParameters {
        skip_hom_ref: true,
        ..fixture.params.clone()
    };
    assert!(matches!(
        run(&fixture, &params, &pairs),
        FastPathOutcome::NoRecord
    ));
}

#[test]
fn plot_all_declines_under_auto_but_not_under_only_quick() {
    let fixture = fixture();
    let pairs = read_pairs(&fixture, &[0, 2]);
    let mut params = ProgramParameters {
        plot_all: true,
        ..fixture.params.clone()
    };
    assert!(matches!(
        run(&fixture, &params, &pairs),
        FastPathOutcome::Declined
    ));
    params.genotyping_approach = GenotypingApproach::OnlyQuick;
    assert!(repeat_findings(&run(&fixture, &params, &pairs)).quick_genotype);
}

#[test]
fn a_locus_below_min_locus_coverage_is_quick_genotyped_under_auto_and_only_quick() {
    let fixture = fixture();
    let pairs = &read_pairs(&fixture, &[0])[..2];
    for genotyping_approach in [GenotypingApproach::Auto, GenotypingApproach::OnlyQuick] {
        let mut params = ProgramParameters {
            genotyping_approach,
            ..fixture.params.clone()
        };
        // a threshold above the locus's coverage, which the quick genotyper ignores
        params.heuristics.min_locus_coverage = 10.0;
        let outcome = run(&fixture, &params, pairs);
        let FastPathOutcome::Record { locus_findings, .. } = &outcome else {
            panic!("expected a record, got {outcome:?}");
        };
        assert!(crate::locus::variant_analyzer::is_locus_low_depth(
            &locus_findings.stats,
            params.heuristics.min_locus_coverage
        ));
        let findings = repeat_findings(&outcome);
        assert!(findings.genotype.is_some());
        assert!(findings.quick_genotype);
    }
}

// Rust-only

/// The rotation of a motif that sorts first, as `minimalMotifUnderShift` computes it
fn minimal_motif_under_shift(unit: &[u8]) -> Vec<u8> {
    (0..unit.len())
        .map(|shift| [&unit[shift..], &unit[..shift]].concat())
        .fold(unit.to_vec(), |minimal, rotation| minimal.min(rotation))
}

#[test]
fn a_rotation_has_the_same_canonical_motif() {
    // Every pair of sequences of up to 4 bases from A, C and a (a lowercase base is a different symbol)
    let sequences: Vec<Vec<u8>> = (0..=4)
        .flat_map(|length| {
            (0..3_usize.pow(length)).map(move |index| {
                (0..length)
                    .map(|position| b"ACa"[index / 3_usize.pow(position) % 3])
                    .collect()
            })
        })
        .collect();
    for sequence in &sequences {
        for motif in sequences
            .iter()
            .filter(|motif| motif.len() == sequence.len())
        {
            assert_eq!(
                is_rotation_of(sequence, motif),
                minimal_motif_under_shift(sequence) == minimal_motif_under_shift(motif),
                "{sequence:?} {motif:?}"
            );
        }
    }
}
