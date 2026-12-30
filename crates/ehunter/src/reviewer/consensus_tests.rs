//! The remaining cases of `tests/ConsensusSequenceTest.cpp` (RepeatAlignedBases, ConsensusResult,
//! ComputeRepeatRegionLength, ClassifyAsAnchor, BuildConsensusFromAnchors and Integration); the PositionVotesTest and
//! AlleleConsensusTest cases are in `consensus.rs`.

use super::*;
use crate::catalog::region_graph::test_support::region_graph;
use crate::core::read::MateNumber;
use crate::reviewer::aligns::test_support::{align, align_ptr, read};

/// The number of reads (or mates) of the consensus that carry each interrupting indel (`countReadsByInterruptingIndel`,
/// `ConsensusSequenceTest.cpp:41-53`)
fn count_reads_by_interrupting_indel(
    consensus: &AlleleConsensus,
) -> BTreeMap<InterruptingIndel, i32> {
    let mut reads_by_indel = BTreeMap::new();
    for read in &consensus.read_extents {
        for indel in &read.interrupting_indels {
            *reads_by_indel.entry(*indel).or_insert(0) += 1;
        }
    }
    reads_by_indel
}

/// A FragAssignment that picks the first alignment of each fragment (`createFragAssignment`,
/// `ConsensusSequenceTest.cpp:55-67`)
fn create_frag_assignment(frag_path_aligns_by_id: &FragPathAlignsById) -> FragAssignment {
    FragAssignment {
        frag_ids: frag_path_aligns_by_id.keys().cloned().collect(),
        align_index_by_frag: vec![0; frag_path_aligns_by_id.len()],
    }
}

/// `buildConsensusFromAnchors(diplotype, fragById, fragPathAlignsById, createFragAssignment(fragPathAlignsById))`
fn build_consensus(
    graph: &Graph,
    diplotype: &[Path],
    frag_by_id: &FragById,
    frag_path_aligns_by_id: &FragPathAlignsById,
) -> ConsensusResult {
    build_consensus_from_anchors(
        graph,
        diplotype,
        frag_by_id,
        frag_path_aligns_by_id,
        &create_frag_assignment(frag_path_aligns_by_id),
    )
    .unwrap()
}

/// A forward read with its graph alignment starting at offset 0 (`makeReadWithAlign`, `ConsensusSequenceTest.cpp:419-428`)
fn make_read_with_align(
    frag_id: &str,
    mate_num: MateNumber,
    sequence: &str,
    graph: &Graph,
    align_encoding: &str,
) -> ReadWithAlign {
    ReadWithAlign {
        read: read(frag_id, mate_num, sequence, false),
        align: align(graph, 0, align_encoding),
    }
}

/// `makeFragment`, `ConsensusSequenceTest.cpp:430-438`
fn make_fragment(
    frag_id: &str,
    read_seq: &str,
    mate_seq: &str,
    graph: &Graph,
    read_align_encoding: &str,
    mate_align_encoding: &str,
) -> Frag {
    Frag {
        read: make_read_with_align(
            frag_id,
            MateNumber::FirstMate,
            read_seq,
            graph,
            read_align_encoding,
        ),
        mate: make_read_with_align(
            frag_id,
            MateNumber::SecondMate,
            mate_seq,
            graph,
            mate_align_encoding,
        ),
        is_offtarget_irr_pair: false,
    }
}

/// A read and mate alignment (each starting at offset 0 of its first node) placed on `haplotype_path`, the
/// `FragPathAlign(ReadPathAlign(path, pathIndex, readStartIdx, readAlign), ReadPathAlign(path, pathIndex, mateStartIdx,
/// mateAlign))` the C++ tests spell out
fn frag_path_align(
    graph: &Graph,
    haplotype_path: &Path,
    path_index: usize,
    read_start_idx: usize,
    read_align_encoding: &str,
    mate_start_idx: usize,
    mate_align_encoding: &str,
) -> FragPathAlign {
    FragPathAlign {
        read_align: ReadPathAlign::new(
            graph,
            haplotype_path,
            path_index,
            read_start_idx,
            align_ptr(graph, 0, read_align_encoding),
        ),
        mate_align: ReadPathAlign::new(
            graph,
            haplotype_path,
            path_index,
            mate_start_idx,
            align_ptr(graph, 0, mate_align_encoding),
        ),
    }
}

/// Adds a fragment and its one placement on `haplotype_path` (`createFragmentWithAlignment`,
/// `ConsensusSequenceTest.cpp:555-574`)
#[allow(clippy::too_many_arguments)]
fn create_fragment_with_alignment(
    frag_id: &str,
    read_seq: &str,
    mate_seq: &str,
    graph: &Graph,
    read_align_encoding: &str,
    mate_align_encoding: &str,
    haplotype_path: &Path,
    path_index: usize,
    read_start_idx: usize,
    mate_start_idx: usize,
    frag_by_id: &mut FragById,
    frag_path_aligns_by_id: &mut FragPathAlignsById,
) {
    // std::map::emplace keeps an existing entry
    frag_by_id.entry(frag_id.to_owned()).or_insert_with(|| {
        make_fragment(
            frag_id,
            read_seq,
            mate_seq,
            graph,
            read_align_encoding,
            mate_align_encoding,
        )
    });
    frag_path_aligns_by_id
        .entry(frag_id.to_owned())
        .or_default()
        .push(frag_path_align(
            graph,
            haplotype_path,
            path_index,
            read_start_idx,
            read_align_encoding,
            mate_start_idx,
            mate_align_encoding,
        ));
}

/// A homozygous genotype gets one consensus per allele: the second is a copy of the first
/// (`expectTwoAllelesWithTheSameConsensus`, `ConsensusSequenceTest.cpp:1334-1346`)
fn expect_two_alleles_with_the_same_consensus(result: &ConsensusResult) {
    assert_eq!(2, result.allele_consensuses.len());
    let consensus0 = &result.allele_consensuses[0];
    let consensus1 = &result.allele_consensuses[1];
    assert_eq!(consensus0.to_string(), consensus1.to_string());
    assert_eq!(
        consensus0.to_read_support_string(),
        consensus1.to_read_support_string()
    );
    assert_eq!(consensus0.repeat_length, consensus1.repeat_length);
    assert_eq!(consensus0.anchor_read_count, consensus1.anchor_read_count);
}

const CAG_REGEX: &str = "ATTCGATTCGA(CAG)*ATGTCGATGTCG";

// ConsensusSequenceTest.cpp:358
#[test]
fn repeat_aligned_bases_default_values() {
    let rab = RepeatAlignedBases::default();

    assert!(rab.sequence.is_empty());
    assert!(rab.repeat_positions.is_empty());
}

// ConsensusSequenceTest.cpp:373
#[test]
fn consensus_result_default_values() {
    let result = ConsensusResult::default();

    assert!(result.allele_consensuses.is_empty());
    assert_eq!(0, result.total_anchors);
    assert_eq!(0, result.total_fragments);
}

// ConsensusSequenceTest.cpp:387
#[test]
fn compute_repeat_region_length_path_with_repeat_nodes() {
    // Node 0: ATTCGA (6 bases) - left flank; node 1: CAG (3 bases, repeat); node 2: ATGTCG (6 bases) - right flank
    let graph = region_graph("ATTCGA(CAG)*ATGTCG");

    // Path with 3 repeat units: 0 -> 1 -> 1 -> 1 -> 2
    let path = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 6);

    let repeat_length = compute_repeat_region_length(&graph, &path);
    assert_eq!(9, repeat_length); // 3 units * 3 bases per unit = 9
}

// ConsensusSequenceTest.cpp:403
#[test]
fn compute_repeat_region_length_path_with_no_repeat_nodes() {
    let graph = region_graph("ATTCGAATGTCG");

    let path = Path::new(&graph, 0, &[0], 12);

    let repeat_length = compute_repeat_region_length(&graph, &path);
    assert_eq!(0, repeat_length);
}

/// Two repeats like HTT's, with CAACAG between them: nodes 1 and 3 are the repeats, node 2 the bases between them
const TWO_REPEATS_REGEX: &str = "ATTCGATTCGA(CAG)*CAACAG(CCG)*ATGTCGATGTCG";

// Not in the C++ tests
#[test]
fn repeat_region_of_two_repeats_includes_the_bases_between_them() {
    let graph = region_graph(TWO_REPEATS_REGEX);
    for (nodes, expected_length) in [
        (vec![0, 1, 1, 2, 3, 4], 15),
        // The region has the same ends when the haplotype has no units of a repeat
        (vec![0, 2, 3, 4], 9),
        (vec![0, 1, 2, 4], 9),
        (vec![0, 2, 4], 6),
    ] {
        let path = Path::new(&graph, 0, &nodes, 12);
        assert_eq!(expected_length, compute_repeat_region_length(&graph, &path));
    }
}

// Not in the C++ tests
#[test]
fn consensus_of_two_repeats_runs_from_the_first_to_the_last_one() {
    let graph = region_graph(TWO_REPEATS_REGEX);
    let diplotype = [
        Path::new(&graph, 0, &[0, 1, 1, 2, 3, 3, 4], 12),
        Path::new(&graph, 0, &[0, 1, 1, 1, 2, 3, 4], 12),
        Path::new(&graph, 0, &[0, 2, 3, 4], 12),
    ];
    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();
    for (path_index, frag_id, read_seq, read_align, mate_seq, mate_align, mate_start_idx) in [
        (
            0,
            "frag1",
            "ATTCGATTCGACAGCAGCAACAGCCG",
            "0[11M]1[3M]1[3M]2[6M]3[3M]",
            "CAACAGCCGCCGATGTCGATGTCG",
            "2[6M]3[3M]3[3M]4[12M]",
            3,
        ),
        // Its CAACAG has turned into CAGCAG
        (
            1,
            "frag2",
            "ATTCGATTCGACAGCAGCAGCAGCAG",
            "0[11M]1[3M]1[3M]1[3M]2[2M1X3M]",
            "ATGTCGATGTCG",
            "4[12M]",
            6,
        ),
        // No CAG units
        (
            2,
            "frag3",
            "ATTCGATTCGACAACAG",
            "0[11M]2[6M]",
            "CCGATGTCGATGTCG",
            "3[3M]4[12M]",
            2,
        ),
    ] {
        create_fragment_with_alignment(
            frag_id,
            read_seq,
            mate_seq,
            &graph,
            read_align,
            mate_align,
            &diplotype[path_index],
            path_index,
            0,
            mate_start_idx,
            &mut frag_by_id,
            &mut frag_path_aligns_by_id,
        );
    }
    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);
    let consensuses: Vec<(String, String)> = result
        .allele_consensuses
        .iter()
        .map(|consensus| (consensus.to_string(), consensus.to_read_support_string()))
        .collect();
    let expected = [
        ("CAGCAGCAACAGCCGCCG", "111111222222222111"),
        // No read has the CCG
        ("CAGCAGCAGCAGCAGNNN", "111111111111111000"),
        ("CAACAGCCG", "111111111"),
    ];
    assert_eq!(
        expected.map(|(sequence, support)| (sequence.to_string(), support.to_string())),
        consensuses.as_slice()
    );
}

// ConsensusSequenceTest.cpp:441
#[test]
fn classify_as_anchor_single_path_is_anchor() {
    let graph = region_graph(CAG_REGEX);

    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);

    // Only one alignment - fragment aligns to only one allele (path 0)
    let aligns = [frag_path_align(
        &graph,
        &path0,
        0,
        0,
        "0[11M]",
        1,
        "1[3M]1[3M]1[3M]",
    )];

    // Should be anchor since all alignments have same path_index
    assert_eq!(Some(0), classify_as_anchor(&aligns));
}

// ConsensusSequenceTest.cpp:470, 1664
#[test]
fn classify_as_anchor_multiple_paths_is_not_anchor() {
    let graph = region_graph(CAG_REGEX);

    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 1, 2], 12);

    // Alignments to BOTH alleles
    let aligns = [
        frag_path_align(&graph, &path0, 0, 0, "0[11M]", 1, "1[3M]1[3M]"),
        frag_path_align(&graph, &path1, 1, 0, "0[11M]", 1, "1[3M]1[3M]"),
    ];

    // Should NOT be anchor since alignments have different path_index values
    assert_eq!(None, classify_as_anchor(&aligns));
}

// ConsensusSequenceTest.cpp:506
#[test]
fn classify_as_anchor_no_alignments_is_not_anchor() {
    assert_eq!(None, classify_as_anchor(&[]));
}

// ConsensusSequenceTest.cpp:518
#[test]
fn classify_as_anchor_multiple_alignments_same_path_is_anchor() {
    let graph = region_graph(CAG_REGEX);

    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);

    // Two different alignments, both to path 0
    let aligns = [
        frag_path_align(&graph, &path0, 0, 0, "0[11M]", 1, "1[3M]1[3M]"),
        frag_path_align(&graph, &path0, 0, 0, "0[10M]", 1, "1[3M]1[3M]1[3M]"),
    ];

    // Should be anchor since all alignments have path_index 0
    assert_eq!(Some(0), classify_as_anchor(&aligns));
}

// ConsensusSequenceTest.cpp:577
#[test]
fn build_consensus_from_anchors_one_allele_genotype_gets_one_consensus() {
    // Node 0: ATTCGATTCGA (11 bases) - left flank; node 1: CAG (3 bases, repeat); node 2: ATGTCGATGTCG (12 bases) -
    // right flank
    let graph = region_graph(CAG_REGEX);

    // Single path (one-allele genotype, 3 repeat units = 9 bp repeat region)
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // Anchor fragment 1: read is the full left flank + 3 repeat units, mate the full right flank
    create_fragment_with_alignment(
        "frag1",
        "ATTCGATTCGACAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    // Anchor fragment 2: read is the full left flank + 2 repeat units, mate 1 repeat unit + the full right flank
    create_fragment_with_alignment(
        "frag2",
        "ATTCGATTCGACAGCAG",
        "CAGATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]",
        "1[3M]2[12M]",
        &path0,
        0,
        0,
        3,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    assert_eq!(1, result.allele_consensuses.len());

    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(9, consensus0.repeat_length); // 3 units * 3 bp = 9 bp

    // Positions 0-5 are covered by both fragments' reads, positions 6-8 by frag1's read and frag2's mate
    assert_eq!("CAGCAGCAG", consensus0.to_string());

    assert_eq!(2, result.total_anchors);
    assert_eq!(2, result.total_fragments);
    assert!(consensus0.anchor_read_count >= 1); // At least 1 anchor contributed
}

// ConsensusSequenceTest.cpp:654
#[test]
fn build_consensus_from_anchors_heterozygous_two_alleles() {
    let graph = region_graph(CAG_REGEX);

    // Allele 0: 2 repeat units (6 bp repeat region); allele 1: 4 repeat units (12 bp repeat region)
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 2], 12);
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 1, 2], 12);
    let diplotype = vec![path0.clone(), path1.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // Anchor for the shorter allele: read spans the left flank and 2 repeats, mate the right flank
    create_fragment_with_alignment(
        "frag_short",
        "ATTCGATTCGACAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        3,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    // Anchor for the longer allele, aligned ONLY to path1: read spans the left flank and 4 repeats, mate (after 4
    // repeat nodes) the right flank
    create_fragment_with_alignment(
        "frag_long",
        "ATTCGATTCGACAGCAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]1[3M]1[3M]",
        "2[12M]",
        &path1,
        1,
        0,
        5,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    assert_eq!(2, result.allele_consensuses.len());

    // Allele 0 (shorter, 2 repeats = 6 bp)
    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(6, consensus0.repeat_length);
    assert_eq!("CAGCAG", consensus0.to_string());

    // Allele 1 (longer, 4 repeats = 12 bp)
    let consensus1 = &result.allele_consensuses[1];
    assert_eq!(12, consensus1.repeat_length);
    assert_eq!("CAGCAGCAGCAG", consensus1.to_string());

    assert_eq!(2, result.total_anchors);
}

// ConsensusSequenceTest.cpp:753
#[test]
fn build_consensus_from_anchors_no_anchor_reads() {
    let graph = region_graph(CAG_REGEX);

    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12); // 3 repeat units
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 1, 2], 12); // 4 repeat units
    let diplotype = vec![path0.clone(), path1.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // A fragment that aligns to BOTH paths (ambiguous), so not an anchor: read is the left flank + 2 repeat units (fits
    // on both alleles), mate the right flank
    let frag_id = "frag_ambiguous";
    frag_by_id.insert(
        frag_id.to_owned(),
        make_fragment(
            frag_id,
            "ATTCGATTCGACAGCAG",
            "ATGTCGATGTCG",
            &graph,
            "0[11M]1[3M]1[3M]",
            "2[12M]",
        ),
    );
    let aligns = frag_path_aligns_by_id
        .entry(frag_id.to_owned())
        .or_default();
    aligns.push(frag_path_align(
        &graph,
        &path0,
        0,
        0,
        "0[11M]1[3M]1[3M]",
        3,
        "2[12M]",
    ));
    aligns.push(frag_path_align(
        &graph,
        &path1,
        1,
        0,
        "0[11M]1[3M]1[3M]",
        4,
        "2[12M]",
    ));

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    assert_eq!(2, result.allele_consensuses.len());

    // Both consensuses should be all N's since no anchors qualified (all fragments ambiguous)
    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(9, consensus0.repeat_length);
    assert_eq!("NNNNNNNNN", consensus0.to_string());
    assert_eq!(0, consensus0.known_positions());
    assert_eq!(0, consensus0.anchor_read_count);

    let consensus1 = &result.allele_consensuses[1];
    assert_eq!(12, consensus1.repeat_length);
    assert_eq!("NNNNNNNNNNNN", consensus1.to_string());
    assert_eq!(0, consensus1.known_positions());
    assert_eq!(0, consensus1.anchor_read_count);

    assert_eq!(0, result.total_anchors);
    assert_eq!(1, result.total_fragments);
}

// ConsensusSequenceTest.cpp:824
#[test]
fn build_consensus_from_anchors_repeat_interruption() {
    let graph = region_graph(CAG_REGEX);

    // Single path (3 repeat units = 9 bp)
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // Fragment 1: normal CAG repeat
    create_fragment_with_alignment(
        "frag1",
        "ATTCGATTCGACAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    // Fragment 2: CAG + CAA + CAG (interruption), aligned with a mismatch
    create_fragment_with_alignment(
        "frag2",
        "ATTCGATTCGACAGCAACAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[2M1X]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    assert_eq!(1, result.allele_consensuses.len());

    // Position 5: G from frag1, A from frag2; the tie goes to A (A, C, G, T order)
    assert_eq!("CAGCAACAG", result.allele_consensuses[0].to_string());

    assert_eq!(2, result.total_anchors);
}

// ConsensusSequenceTest.cpp:880
#[test]
fn build_consensus_from_anchors_interrupting_insertions_are_counted_by_equivalence_interval() {
    let graph = region_graph(CAG_REGEX);
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();
    for frag_id in ["frag1", "frag2"] {
        // An A inserted before the second CAG unit, at repeat position 3 (does not slide left or right)
        create_fragment_with_alignment(
            frag_id,
            "ATTCGATTCGACAGACAGCAG",
            "ATGTCGATGTCG",
            &graph,
            "0[11M]1[3M]1[1I3M]1[3M]",
            "2[12M]",
            &path0,
            0,
            0,
            4,
            &mut frag_by_id,
            &mut frag_path_aligns_by_id,
        );
    }
    create_fragment_with_alignment(
        "frag3",
        "ATTCGATTCGACAGCAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3I3M]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    assert_eq!(1, result.allele_consensuses.len());
    let consensus = &result.allele_consensuses[0];
    assert_eq!("CAGCAGCAG", consensus.to_string());
    let expected = InterruptingIndel {
        leftmost_pos: 3,
        rightmost_pos: 3,
        deleted_length: 0,
    };
    assert_eq!(
        BTreeMap::from([(expected, 2)]),
        count_reads_by_interrupting_indel(consensus)
    );
    // 2 of the 3 reads with a base at position 3 carry the insertion
    assert_eq!(vec![expected], consensus.find_interrupting_indels(2));
    assert!(consensus.find_interrupting_indels(3).is_empty());

    // With a fourth read without the insertion, 2 of 4 is not a majority (it spans the insertion's interval)
    create_fragment_with_alignment(
        "frag4",
        "ATTCGATTCGACAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );
    let result_with_a_fourth_read =
        build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);
    assert_eq!(1, result_with_a_fourth_read.allele_consensuses.len());
    let consensus_with_a_fourth_read = &result_with_a_fourth_read.allele_consensuses[0];
    assert_eq!(
        BTreeMap::from([(expected, 2)]),
        count_reads_by_interrupting_indel(consensus_with_a_fourth_read)
    );
    assert!(consensus_with_a_fourth_read
        .find_interrupting_indels(2)
        .is_empty());
}

// ConsensusSequenceTest.cpp:925
#[test]
fn build_consensus_from_anchors_sliding_insertions_and_interrupting_deletions() {
    let graph = region_graph(CAG_REGEX);
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0.clone()];

    for (read_seq, read_align_encoding, leftmost_pos, rightmost_pos) in [
        // Case 1: 'C' inserted before repeat pos 6 in CAGCAGCAG slides across [6, 7] (since repeatSeq[6] == 'C').
        // 'C' inserted before repeat pos 1 slides left to 0 (boundary) and must be ignored.
        (
            "ATTCGATTCGACCAGCAGCCAG",
            "0[11M]1[1M1I2M]1[3M]1[1I3M]",
            6,
            7,
        ),
        // Case 1b: 'G' inserted before repeat pos 3 in CAGCAGCAG slides left across [2, 3] (since repeatSeq[2] == 'G').
        ("ATTCGATTCGACAGGCAGCAG", "0[11M]1[3M]1[1I3M]1[3M]", 2, 3),
    ] {
        let mut frag_by_id = FragById::new();
        let mut frag_path_aligns_by_id = FragPathAlignsById::new();
        for frag_id in ["frag1", "frag2"] {
            create_fragment_with_alignment(
                frag_id,
                read_seq,
                "ATGTCGATGTCG",
                &graph,
                read_align_encoding,
                "2[12M]",
                &path0,
                0,
                0,
                4,
                &mut frag_by_id,
                &mut frag_path_aligns_by_id,
            );
        }
        let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);
        assert_eq!(1, result.allele_consensuses.len());
        let expected = InterruptingIndel {
            leftmost_pos,
            rightmost_pos,
            deleted_length: 0,
        };
        assert_eq!(
            vec![expected],
            result.allele_consensuses[0].find_interrupting_indels(2)
        );
    }

    // Case 2: 1bp deletion of 'A' at repeat pos 4 inside CAGCAGCAG -> equivalence interval [4, 5], deleted_length = 1.
    // A 3bp deletion split across two repeat nodes (2D + 1D) is coalesced into a whole-unit deletion and skipped.
    {
        let mut frag_by_id = FragById::new();
        let mut frag_path_aligns_by_id = FragPathAlignsById::new();
        for frag_id in ["frag1", "frag2"] {
            create_fragment_with_alignment(
                frag_id,
                "ATTCGATTCGACAGCGCAG",
                "ATGTCGATGTCG",
                &graph,
                "0[11M]1[3M]1[1M1D1M]1[3M]",
                "2[12M]",
                &path0,
                0,
                0,
                4,
                &mut frag_by_id,
                &mut frag_path_aligns_by_id,
            );
        }
        create_fragment_with_alignment(
            "frag3",
            "ATTCGATTCGACAGCAG",
            "ATGTCGATGTCG",
            &graph,
            "0[11M]1[1M2D]1[1D2M]1[3M]",
            "2[12M]",
            &path0,
            0,
            0,
            4,
            &mut frag_by_id,
            &mut frag_path_aligns_by_id,
        );
        let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);
        assert_eq!(1, result.allele_consensuses.len());
        let expected = InterruptingIndel {
            leftmost_pos: 4,
            rightmost_pos: 5,
            deleted_length: 1,
        };
        assert_eq!(
            BTreeMap::from([(expected, 2)]),
            count_reads_by_interrupting_indel(&result.allele_consensuses[0])
        );
        assert_eq!(
            vec![expected],
            result.allele_consensuses[0].find_interrupting_indels(2)
        );
    }
}

// ConsensusSequenceTest.cpp:993
#[test]
fn build_consensus_from_anchors_reads_with_a_competing_deletion_count_against_an_indel() {
    let graph = region_graph(CAG_REGEX);
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();
    for frag_id in ["frag1", "frag2"] {
        create_fragment_with_alignment(
            frag_id,
            "ATTCGATTCGACAGCGCAG",
            "ATGTCGATGTCG",
            &graph,
            "0[11M]1[3M]1[1M1D1M]1[3M]",
            "2[12M]",
            &path0,
            0,
            0,
            4,
            &mut frag_by_id,
            &mut frag_path_aligns_by_id,
        );
    }
    create_fragment_with_alignment(
        "frag3",
        "ATTCGATTCGACAGAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[1D2M]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );
    create_fragment_with_alignment(
        "frag4",
        "ATTCGATTCGACAGCACAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[2M1D]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);
    assert_eq!(1, result.allele_consensuses.len());
    let consensus = &result.allele_consensuses[0];
    let indel = InterruptingIndel {
        leftmost_pos: 4,
        rightmost_pos: 5,
        deleted_length: 1,
    };
    assert_eq!(2, count_reads_by_interrupting_indel(consensus)[&indel]);
    assert!(consensus.find_interrupting_indels(2).is_empty());
}

// ConsensusSequenceTest.cpp:1069
#[test]
fn build_consensus_from_anchors_empty_input() {
    let graph = region_graph(CAG_REGEX);

    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0];

    let frag_by_id = FragById::new();
    let frag_path_aligns_by_id = FragPathAlignsById::new();

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    // Should still produce an allele consensus (with all N's)
    assert_eq!(1, result.allele_consensuses.len());

    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(9, consensus0.repeat_length);
    assert_eq!("NNNNNNNNN", consensus0.to_string());
    assert_eq!(0, consensus0.known_positions());
    assert_eq!(0, consensus0.anchor_read_count);
    assert_eq!(0, result.total_anchors);
    assert_eq!(0, result.total_fragments);
}

// ConsensusSequenceTest.cpp:1104
#[test]
fn repeat_aligned_bases_deletion_in_repeat_preserves_positions() {
    // Node 0: ATTCGATTCGA (11 bases) - left flank; node 1: CAGCAG (6 bases, repeat unit); node 2: ATGTCGATGTCG (12
    // bases) - right flank
    let graph = region_graph("ATTCGATTCGA(CAGCAG)*ATGTCGATGTCG");

    // 2 repeat units (12 bp repeat region total)
    let haplotype_path = Path::new(&graph, 0, &[0, 1, 1, 2], 12);

    // "CACAG" aligns to the first repeat unit CAGCAG as CA-CAG (2M1D3M), at repeat positions 0, 1, 3, 4, 5
    let read_with_align = make_read_with_align(
        "frag_del",
        MateNumber::FirstMate,
        "CACAG",
        &graph,
        "1[2M1D3M]",
    );

    // The alignment starts at the second node of the path (the first repeat node)
    let path_align = ReadPathAlign::new(
        &graph,
        &haplotype_path,
        0,
        1,
        align_ptr(&graph, 0, "1[2M1D3M]"),
    );

    let result =
        extract_repeat_aligned_bases(&graph, &read_with_align, &path_align, &haplotype_path)
            .unwrap();

    assert_eq!(b"CACAG".as_slice(), result.sequence.as_slice());
    assert_eq!(5, result.sequence.len());

    // KEY TEST: the repeat positions are correct (no left shift after the deletion of position 2)
    assert_eq!(vec![0, 1, 3, 4, 5], result.repeat_positions);
}

// ConsensusSequenceTest.cpp:1170
#[test]
fn repeat_aligned_bases_deletion_at_end_of_repeat_unit() {
    let graph = region_graph(CAG_REGEX);

    // 3 repeat units (9 bp repeat region)
    let haplotype_path = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);

    // "CACAGCAG" aligns to CAGCAGCAG as CA-CAGCAG (2M1D6M across 3 repeat nodes)
    let read_with_align = make_read_with_align(
        "frag_del2",
        MateNumber::FirstMate,
        "CACAGCAG",
        &graph,
        "1[2M1D]1[3M]1[3M]",
    );

    let path_align = ReadPathAlign::new(
        &graph,
        &haplotype_path,
        0,
        1,
        align_ptr(&graph, 0, "1[2M1D]1[3M]1[3M]"),
    );

    let result =
        extract_repeat_aligned_bases(&graph, &read_with_align, &path_align, &haplotype_path)
            .unwrap();

    assert_eq!(b"CACAGCAG".as_slice(), result.sequence.as_slice());
    assert_eq!(8, result.sequence.len());

    // Deletion at position 2
    assert_eq!(vec![0, 1, 3, 4, 5, 6, 7, 8], result.repeat_positions);
}

// ConsensusSequenceTest.cpp:1218
#[test]
fn build_consensus_from_anchors_deletion_does_not_shift_consensus_positions() {
    let graph = region_graph("ATTCGATTCGA(CAGCAG)*ATGTCGATGTCG");

    // Single path (1 repeat unit = 6 bp repeat region)
    let path0 = Path::new(&graph, 0, &[0, 1, 2], 12);
    let diplotype = vec![path0.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // Anchor fragment 1: perfect alignment (no deletion)
    create_fragment_with_alignment(
        "frag_perfect",
        "ATTCGATTCGACAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[6M]",
        "2[12M]",
        &path0,
        0,
        0,
        2,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    // Anchor fragment 2: left flank + the repeat with position 2 (G) deleted, voting at positions 0, 1, 3, 4, 5
    create_fragment_with_alignment(
        "frag_deletion",
        "ATTCGATTCGACACAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[2M1D3M]",
        "2[12M]",
        &path0,
        0,
        0,
        2,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    assert_eq!(1, result.allele_consensuses.len());

    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(6, consensus0.repeat_length);

    // Position 2: only frag_perfect votes 'G' (frag_deletion has the deletion here)
    assert_eq!("CAGCAG", consensus0.to_string());

    assert_eq!(2, result.total_anchors);
    assert_eq!(2, result.total_fragments);

    // Position 2 should have lower support (only 1 read vs 2 for others)
    assert_eq!("221222", consensus0.to_read_support_string());
}

// ConsensusSequenceTest.cpp:1351
#[test]
fn build_consensus_from_anchors_homozygous_two_identical_paths() {
    let graph = region_graph(CAG_REGEX);

    // Two paths of the same repeat length (homozygous 3/3 genotype)
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0.clone(), path1.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // Anchor fragment 1: aligned to path0
    create_fragment_with_alignment(
        "frag1",
        "ATTCGATTCGACAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    // Anchor fragment 2: aligned to path1
    create_fragment_with_alignment(
        "frag2",
        "ATTCGATTCGACAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]1[3M]",
        "2[12M]",
        &path1,
        1,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    // KEY ASSERTION: both alleles get the same consensus (not one with all N's)
    expect_two_alleles_with_the_same_consensus(&result);

    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(9, consensus0.repeat_length);

    let consensus_str = consensus0.to_string();
    assert_eq!(9, consensus_str.len());
    assert_eq!("CAGCAGCAG", consensus_str);

    // BOTH anchors should be counted
    assert_eq!(2, result.total_anchors);
    assert_eq!(2, result.total_fragments);

    assert!(consensus0.anchor_read_count >= 1);
}

// ConsensusSequenceTest.cpp:1414
#[test]
fn build_consensus_from_anchors_homozygous_allele1_only_anchor_contributes() {
    let graph = region_graph(CAG_REGEX);

    // Two paths of the same repeat length (homozygous 3/3 genotype)
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0, path1.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // An anchor fragment aligned ONLY to allele 1 (NOT allele 0)
    create_fragment_with_alignment(
        "frag_allele1_only",
        "ATTCGATTCGACAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]1[3M]",
        "2[12M]",
        &path1,
        1,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    expect_two_alleles_with_the_same_consensus(&result);

    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(9, consensus0.repeat_length);

    // KEY ASSERTION: the fragment contributed to the consensus even though it only aligned to allele 1
    let consensus_str = consensus0.to_string();
    assert_eq!(9, consensus_str.len());
    assert_eq!("CAGCAGCAG", consensus_str);

    assert_eq!(1, result.total_anchors);
    assert_eq!(1, result.total_fragments);

    assert_eq!(1, consensus0.anchor_read_count);

    assert_eq!("111111111", consensus0.to_read_support_string());
}

// ConsensusSequenceTest.cpp:1488
#[test]
fn build_consensus_from_anchors_ambiguous_fragments_not_counted_in_total_anchors() {
    let graph = region_graph(CAG_REGEX);

    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12); // 3 repeat units
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 1, 2], 12); // 4 repeat units
    let diplotype = vec![path0.clone(), path1.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // One AMBIGUOUS fragment that aligns equally well to both alleles: read is the full left flank, mate 2 repeat units
    let frag_id = "frag_ambiguous";
    frag_by_id.insert(
        frag_id.to_owned(),
        make_fragment(
            frag_id,
            "ATTCGATTCGA",
            "CAGCAG",
            &graph,
            "0[11M]",
            "1[3M]1[3M]",
        ),
    );
    let aligns = frag_path_aligns_by_id
        .entry(frag_id.to_owned())
        .or_default();
    aligns.push(frag_path_align(
        &graph,
        &path0,
        0,
        0,
        "0[11M]",
        1,
        "1[3M]1[3M]",
    ));
    aligns.push(frag_path_align(
        &graph,
        &path1,
        1,
        0,
        "0[11M]",
        1,
        "1[3M]1[3M]",
    ));

    // One UNAMBIGUOUS fragment that ONLY aligns to allele 0: read is the full left flank, mate 3 repeat units
    create_fragment_with_alignment(
        "frag_unambiguous",
        "ATTCGATTCGA",
        "CAGCAGCAG",
        &graph,
        "0[11M]",
        "1[3M]1[3M]1[3M]",
        &path0,
        0,
        0,
        1,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    // KEY ASSERTION: only the unambiguous fragment is counted
    assert_eq!(1, result.total_anchors);
    assert_eq!(2, result.total_fragments);

    assert_eq!(2, result.allele_consensuses.len());

    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(9, consensus0.repeat_length);
    assert_eq!(9, consensus0.to_string().len());

    // Allele 1 has no anchors (the ambiguous one was excluded)
    let consensus1 = &result.allele_consensuses[1];
    assert_eq!(12, consensus1.repeat_length);
    assert_eq!("NNNNNNNNNNNN", consensus1.to_string());
}

// ConsensusSequenceTest.cpp:1580
#[test]
fn build_consensus_from_anchors_ambiguous_fragment_order_independent() {
    let graph = region_graph(CAG_REGEX);

    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12); // 3 repeat units
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 1, 2], 12); // 4 repeat units
    let diplotype = vec![path0.clone(), path1.clone()];

    let create_fragment_data = |frag_id: &str, allele0_first: bool| {
        let mut frag_by_id = FragById::new();
        let mut frag_path_aligns_by_id = FragPathAlignsById::new();

        frag_by_id.insert(
            frag_id.to_owned(),
            make_fragment(
                frag_id,
                "ATTCGATTCGA",
                "CAGCAG",
                &graph,
                "0[11M]",
                "1[3M]1[3M]",
            ),
        );

        let frag_path_align0 = frag_path_align(&graph, &path0, 0, 0, "0[11M]", 1, "1[3M]1[3M]");
        let frag_path_align1 = frag_path_align(&graph, &path1, 1, 0, "0[11M]", 1, "1[3M]1[3M]");

        let aligns = frag_path_aligns_by_id
            .entry(frag_id.to_owned())
            .or_default();
        if allele0_first {
            aligns.push(frag_path_align0);
            aligns.push(frag_path_align1);
        } else {
            aligns.push(frag_path_align1);
            aligns.push(frag_path_align0);
        }

        (frag_by_id, frag_path_aligns_by_id)
    };

    let (frag_by_id_0_first, frag_path_aligns_by_id_0_first) =
        create_fragment_data("frag_ambiguous", true);
    let result_0_first = build_consensus(
        &graph,
        &diplotype,
        &frag_by_id_0_first,
        &frag_path_aligns_by_id_0_first,
    );

    let (frag_by_id_1_first, frag_path_aligns_by_id_1_first) =
        create_fragment_data("frag_ambiguous", false);
    let result_1_first = build_consensus(
        &graph,
        &diplotype,
        &frag_by_id_1_first,
        &frag_path_aligns_by_id_1_first,
    );

    // KEY ASSERTIONS: results are IDENTICAL regardless of order
    assert_eq!(result_0_first.total_anchors, result_1_first.total_anchors);
    assert_eq!(
        result_0_first.total_fragments,
        result_1_first.total_fragments
    );

    // Both have 0 anchors (ambiguous fragment excluded)
    assert_eq!(0, result_0_first.total_anchors);
    assert_eq!(0, result_1_first.total_anchors);

    assert_eq!(
        result_0_first.allele_consensuses.len(),
        result_1_first.allele_consensuses.len()
    );
    assert_eq!(2, result_0_first.allele_consensuses.len());

    for (i, (consensus_0_first, consensus_1_first)) in result_0_first
        .allele_consensuses
        .iter()
        .zip(&result_1_first.allele_consensuses)
        .enumerate()
    {
        assert_eq!(
            consensus_0_first.to_string(),
            consensus_1_first.to_string(),
            "Consensus for allele {i} differs based on alignment order"
        );
        assert_eq!(
            consensus_0_first.repeat_length,
            consensus_1_first.repeat_length
        );
        assert_eq!(
            consensus_0_first.anchor_read_count,
            consensus_1_first.anchor_read_count
        );
    }
}

// ConsensusSequenceTest.cpp:1703
#[test]
fn classify_as_anchor_ambiguous_classification_order_independent() {
    let graph = region_graph(CAG_REGEX);

    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 1, 2], 12);

    // Allele 0 alignment first, then allele 1 alignment first
    let mut aligns = [
        frag_path_align(&graph, &path0, 0, 0, "0[11M]", 1, "1[3M]1[3M]"),
        frag_path_align(&graph, &path1, 1, 0, "0[11M]", 1, "1[3M]1[3M]"),
    ];
    assert_eq!(None, classify_as_anchor(&aligns));
    aligns.reverse();
    assert_eq!(None, classify_as_anchor(&aligns));
}

// ConsensusSequenceTest.cpp:1771
#[test]
fn build_consensus_from_anchors_homozygous_mixed_allele_anchors_all_contribute() {
    let graph = region_graph(CAG_REGEX);

    // Two paths of the same repeat length (both have 3 repeats)
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0.clone(), path1.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // Fragment 1 aligns ONLY to allele 0; fragments 2 and 3 ONLY to allele 1
    for (frag_id, path, path_index) in [
        ("frag_allele0", &path0, 0),
        ("frag_allele1", &path1, 1),
        ("frag_allele1_b", &path1, 1),
    ] {
        create_fragment_with_alignment(
            frag_id,
            "ATTCGATTCGACAGCAGCAG",
            "ATGTCGATGTCG",
            &graph,
            "0[11M]1[3M]1[3M]1[3M]",
            "2[12M]",
            path,
            path_index,
            0,
            4,
            &mut frag_by_id,
            &mut frag_path_aligns_by_id,
        );
    }

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    expect_two_alleles_with_the_same_consensus(&result);

    let consensus0 = &result.allele_consensuses[0];

    // ALL THREE fragments contributed, regardless of their original allele assignment
    assert_eq!(3, result.total_anchors);
    assert_eq!(3, result.total_fragments);

    assert_eq!("CAGCAGCAG", consensus0.to_string());

    assert_eq!(3, consensus0.anchor_read_count);

    assert_eq!("333333333", consensus0.to_read_support_string());
}

// ConsensusSequenceTest.cpp:1872
#[test]
fn integration_json_output_fields_format() {
    let graph = region_graph(CAG_REGEX);

    // Single path (one-allele genotype, 3 repeat units)
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let diplotype = vec![path0.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    for frag_id in ["frag1", "frag2"] {
        create_fragment_with_alignment(
            frag_id,
            "ATTCGATTCGACAGCAGCAG",
            "ATGTCGATGTCG",
            &graph,
            "0[11M]1[3M]1[3M]1[3M]",
            "2[12M]",
            &path0,
            0,
            0,
            4,
            &mut frag_by_id,
            &mut frag_path_aligns_by_id,
        );
    }

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    assert_eq!(1, result.allele_consensuses.len());
    let consensus = &result.allele_consensuses[0];

    // ConsensusSequences format: a DNA string of A, C, G, T or N
    let seq_str = consensus.to_string();
    assert_eq!(9, seq_str.len());
    for c in seq_str.chars() {
        assert!(
            matches!(c, 'A' | 'C' | 'G' | 'T' | 'N'),
            "Invalid character '{c}' in consensus sequence"
        );
    }

    // ConsensusSequencesReadSupport format: digits only
    let support_str = consensus.to_read_support_string();
    assert_eq!(seq_str.len(), support_str.len());
    for c in support_str.chars() {
        assert!(
            c.is_ascii_digit(),
            "Invalid character '{c}' in read support string"
        );
    }

    assert_eq!("CAGCAGCAG", seq_str);
    assert_eq!("222222222", support_str); // 2 reads at each position
}

// ConsensusSequenceTest.cpp:1925
#[test]
fn integration_deletion_mapping_in_homozygous_genotype() {
    let graph = region_graph("ATTCGATTCGA(CAGCAG)*ATGTCGATGTCG");

    // Homozygous diplotype (two identical paths with 1 repeat unit = 6bp)
    let path0 = Path::new(&graph, 0, &[0, 1, 2], 12);
    let path1 = Path::new(&graph, 0, &[0, 1, 2], 12);
    let diplotype = vec![path0.clone(), path1.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // Fragment 1: perfect alignment on allele 0
    create_fragment_with_alignment(
        "frag_perfect_a0",
        "ATTCGATTCGACAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[6M]",
        "2[12M]",
        &path0,
        0,
        0,
        2,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    // Fragment 2: alignment with a deletion (of repeat position 2), on allele 1 - should still contribute in
    // homozygous mode
    create_fragment_with_alignment(
        "frag_deletion_a1",
        "ATTCGATTCGACACAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[2M1D3M]",
        "2[12M]",
        &path1,
        1,
        0,
        2,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    expect_two_alleles_with_the_same_consensus(&result);

    let consensus = &result.allele_consensuses[0];

    assert_eq!(2, result.total_anchors);

    assert_eq!("CAGCAG", consensus.to_string());

    // Position 2 has support from only 1 read (the one without the deletion), all others from 2
    assert_eq!("221222", consensus.to_read_support_string());
}

// ConsensusSequenceTest.cpp:2004
#[test]
fn integration_heterozygous_with_ambiguous_and_unambiguous_reads() {
    let graph = region_graph(CAG_REGEX);

    // Heterozygous: 3 repeats vs 5 repeats
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12); // 3 repeats (9bp)
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 1, 1, 2], 12); // 5 repeats (15bp)
    let diplotype = vec![path0.clone(), path1.clone()];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // Unambiguous anchor for allele 0 (only aligns to the shorter allele)
    create_fragment_with_alignment(
        "frag_unambig_a0",
        "ATTCGATTCGACAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        4,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    // Unambiguous anchor for allele 1 (length-discriminating, extends beyond the shorter allele): 11bp flank + 15bp
    // repeat (5 units)
    create_fragment_with_alignment(
        "frag_unambig_a1",
        "ATTCGATTCGACAGCAGCAGCAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]1[3M]1[3M]1[3M]",
        "2[12M]",
        &path1,
        1,
        0,
        6,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    // Ambiguous fragment (aligns to both alleles): read is the left flank only, mate 2 repeats (fits on both alleles)
    let frag_id = "frag_ambiguous";
    frag_by_id.insert(
        frag_id.to_owned(),
        make_fragment(
            frag_id,
            "ATTCGATTCGA",
            "CAGCAG",
            &graph,
            "0[11M]",
            "1[3M]1[3M]",
        ),
    );
    let aligns = frag_path_aligns_by_id
        .entry(frag_id.to_owned())
        .or_default();
    aligns.push(frag_path_align(
        &graph,
        &path0,
        0,
        0,
        "0[11M]",
        1,
        "1[3M]1[3M]",
    ));
    aligns.push(frag_path_align(
        &graph,
        &path1,
        1,
        0,
        "0[11M]",
        1,
        "1[3M]1[3M]",
    ));

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    assert_eq!(2, result.allele_consensuses.len());

    // Only 2 anchors (the two unambiguous ones), NOT 3
    assert_eq!(2, result.total_anchors);
    assert_eq!(3, result.total_fragments); // 3 fragments examined

    // Allele 0 consensus (3 repeats)
    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(9, consensus0.repeat_length);
    assert_eq!("CAGCAGCAG", consensus0.to_string());
    assert_eq!("111111111", consensus0.to_read_support_string()); // 1 unambiguous anchor

    // Allele 1 consensus (5 repeats)
    let consensus1 = &result.allele_consensuses[1];
    assert_eq!(15, consensus1.repeat_length);
    assert_eq!("CAGCAGCAGCAGCAG", consensus1.to_string());
    assert_eq!("111111111111111", consensus1.to_read_support_string()); // 1 unambiguous anchor
}

// ConsensusSequenceTest.cpp:2094
#[test]
fn integration_read_support_capped_at_nine() {
    let mut consensus = AlleleConsensus {
        repeat_length: 3,
        positions: vec![None; 3],
        ..Default::default()
    };

    // Position 0: 5 reads; position 1: 10 reads (should cap at '9'); position 2: 15 reads (should cap at '9')
    for (position, base, read_count) in [(0, b'C', 5), (1, b'A', 10), (2, b'G', 15)] {
        let votes = consensus.positions[position].insert(PositionVotes::default());
        for _ in 0..read_count {
            votes.add_vote(base, 1.0);
        }
    }

    assert_eq!("CAG", consensus.to_string());

    assert_eq!("599", consensus.to_read_support_string());
}

// ConsensusSequenceTest.cpp:2134
#[test]
fn integration_partial_coverage_produces_correct_output() {
    let graph = region_graph(CAG_REGEX);

    // Heterozygous: 2 repeats vs 4 repeats
    let path0 = Path::new(&graph, 0, &[0, 1, 1, 2], 12); // 2 repeats (6bp)
    let path1 = Path::new(&graph, 0, &[0, 1, 1, 1, 1, 2], 12); // 4 repeats (12bp)
    let diplotype = vec![path0.clone(), path1];

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();

    // Anchor for the shorter allele (allele 0); none for the longer allele, which should be all N's
    create_fragment_with_alignment(
        "frag_short",
        "ATTCGATTCGACAGCAG",
        "ATGTCGATGTCG",
        &graph,
        "0[11M]1[3M]1[3M]",
        "2[12M]",
        &path0,
        0,
        0,
        3,
        &mut frag_by_id,
        &mut frag_path_aligns_by_id,
    );

    let result = build_consensus(&graph, &diplotype, &frag_by_id, &frag_path_aligns_by_id);

    assert_eq!(2, result.allele_consensuses.len());

    // Allele 0 has full coverage
    let consensus0 = &result.allele_consensuses[0];
    assert_eq!(6, consensus0.repeat_length);
    assert_eq!("CAGCAG", consensus0.to_string());
    assert_eq!("111111", consensus0.to_read_support_string());

    // Allele 1 has no coverage (all N's, all 0's)
    let consensus1 = &result.allele_consensuses[1];
    assert_eq!(12, consensus1.repeat_length);
    assert_eq!("NNNNNNNNNNNN", consensus1.to_string());
    assert_eq!("000000000000", consensus1.to_read_support_string());
}

/// The consensus of a 3-unit CAG call with 2 identical haplotypes, from fragments whose first mates have the given
/// bases, alignments and strands and whose second mates lie in the right flank
fn build_homozygous_consensus(reads: &[(&str, &str, bool)]) -> Vec<AlleleConsensus> {
    let read_pairs: Vec<_> = reads
        .iter()
        .map(|&read| (read, ("ATGTCGATGTCG", "2[12M]", 4)))
        .collect();
    build_homozygous_consensus_of_read_pairs(&read_pairs)
}

/// A read (bases, alignment and whether it is reversed) and its mate (bases, alignment and the index of its first node on
/// the path)
type ReadAndMate<'a> = ((&'a str, &'a str, bool), (&'a str, &'a str, usize));

fn build_homozygous_consensus_of_read_pairs(read_pairs: &[ReadAndMate]) -> Vec<AlleleConsensus> {
    let graph = region_graph(CAG_REGEX);
    let path = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 12);
    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();
    for (index, &((bases, alignment, is_reversed), mate)) in read_pairs.iter().enumerate() {
        let (mate_bases, mate_alignment, mate_start_index_on_path) = mate;
        let frag_id = format!("frag{index:02}");
        create_fragment_with_alignment(
            &frag_id,
            bases,
            mate_bases,
            &graph,
            alignment,
            mate_alignment,
            &path,
            0,
            0,
            mate_start_index_on_path,
            &mut frag_by_id,
            &mut frag_path_aligns_by_id,
        );
        frag_by_id.get_mut(&frag_id).unwrap().read.read =
            read(&frag_id, MateNumber::FirstMate, bases, is_reversed);
    }
    build_consensus(
        &graph,
        &[path.clone(), path],
        &frag_by_id,
        &frag_path_aligns_by_id,
    )
    .allele_consensuses
}

const PURE_READ: (&str, &str) = (
    "ATTCGATTCGACAGCAGCAGATGTCGATGTCG",
    "0[11M]1[3M]1[3M]1[3M]2[12M]",
);
const INTERRUPTED_READ: (&str, &str) = (
    "ATTCGATTCGACAGCAACAGATGTCGATGTCG",
    "0[11M]1[3M]1[2M1X]1[3M]2[12M]",
);

// Not in the C++ tests
#[test]
fn haplotypes_of_the_same_size_get_a_consensus_each() {
    let mut reads = Vec::new();
    for is_reversed in [true, false, true, false] {
        reads.push((PURE_READ.0, PURE_READ.1, is_reversed));
        reads.push((INTERRUPTED_READ.0, INTERRUPTED_READ.1, is_reversed));
    }
    // A read that ends in the repeat votes for the haplotype it matches, or for both
    reads.push(("ATTCGATTCGACAGCAA", "0[11M]1[3M]1[2M1X]", false));
    reads.push(("ATTCGATTCGACAG", "0[11M]1[3M]", false));
    let consensuses = build_homozygous_consensus(&reads);
    assert_eq!("CAGCAACAG", consensuses[0].to_string());
    assert_eq!("666555444", consensuses[0].to_read_support_string());
    assert_eq!("CAGCAGCAG", consensuses[1].to_string());
    assert_eq!("555444444", consensuses[1].to_read_support_string());

    // A difference that only reads of one strand show is a sequencing artifact
    for read in &mut reads {
        read.2 |= read.0 == INTERRUPTED_READ.0;
    }
    expect_two_alleles_with_the_same_consensus(&ConsensusResult {
        allele_consensuses: build_homozygous_consensus(&reads),
        ..ConsensusResult::default()
    });
}

// Not in the C++ tests
#[test]
fn consensus_of_each_haplotype_counts_a_read_pair_once() {
    // Both reads of each pair span the repeat
    let read_pairs: Vec<_> = [PURE_READ, INTERRUPTED_READ]
        .into_iter()
        .flat_map(|(bases, alignment)| {
            [true, false, true, false]
                .map(|is_reversed| ((bases, alignment, is_reversed), (bases, alignment, 0)))
        })
        .collect();
    let consensuses = build_homozygous_consensus_of_read_pairs(&read_pairs);
    assert_ne!(consensuses[0].to_string(), consensuses[1].to_string());
    assert_eq!("888888888", consensuses[0].to_read_support_string());
    assert_eq!(4, consensuses[0].anchor_read_count);
    assert_eq!(4, consensuses[1].anchor_read_count);
}

// Not in the C++ tests
#[test]
fn low_quality_bases_where_the_haplotypes_differ_do_not_vote() {
    let mut reads = Vec::new();
    for is_reversed in [true, false, true, false] {
        reads.push((PURE_READ.0, PURE_READ.1, is_reversed));
        // The G that tells the haplotypes apart has a low quality
        reads.push(("ATTCGATTCGACAGCAgCAGATGTCGATGTCG", PURE_READ.1, is_reversed));
    }
    for is_reversed in [true, false, true] {
        reads.push((INTERRUPTED_READ.0, INTERRUPTED_READ.1, is_reversed));
    }
    let consensuses = build_homozygous_consensus(&reads);
    assert_eq!("CAGCAACAG", consensuses[0].to_string());
    assert_eq!("777773777", consensuses[0].to_read_support_string());
    assert_eq!("CAGCAGCAG", consensuses[1].to_string());
    assert_eq!("888884888", consensuses[1].to_read_support_string());
}

// Not in the C++ tests
#[test]
fn deletion_that_reaches_one_edge_of_the_repeat_is_interrupting() {
    // The allele has 8 bases, so its reads delete the last base of the 3rd unit
    let partial_unit_read = (
        "ATTCGATTCGACAGCAGCAATGTCGATGTCG",
        "0[11M]1[3M]1[3M]1[2M1D]2[12M]",
        false,
    );
    let pure_read = (PURE_READ.0, PURE_READ.1, false);
    let deletion = InterruptingIndel {
        leftmost_pos: 8,
        rightmost_pos: 9,
        deleted_length: 1,
    };
    let interrupting_indels = |reads: &[(&str, &str, bool)]| {
        build_homozygous_consensus(reads)[0].find_interrupting_indels(2)
    };
    assert_eq!(
        vec![deletion],
        interrupting_indels(&[partial_unit_read, partial_unit_read, pure_read])
    );
    // A read that reaches into the right flank without the deletion counts against it, and one that ends at the last
    // base of the repeat doesn't
    let read_that_ends_at_the_edge = ("ATTCGATTCGACAGCAGCAG", "0[11M]1[3M]1[3M]1[3M]", false);
    assert_eq!(
        vec![deletion],
        interrupting_indels(&[
            partial_unit_read,
            partial_unit_read,
            read_that_ends_at_the_edge,
            read_that_ends_at_the_edge,
        ])
    );
    assert!(
        interrupting_indels(&[partial_unit_read, partial_unit_read, pure_read, pure_read])
            .is_empty()
    );
}
