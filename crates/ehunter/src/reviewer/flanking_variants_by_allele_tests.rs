//! Port of `ehunter/tests/FlankingVariantsByAlleleTest.cpp`, with tests of what C++ does differently.

use std::sync::Arc;

use graphtools::{Graph, GraphAlignment, Path};

use super::*;
use crate::catalog::region_graph::test_support::region_graph;
use crate::reviewer::aligns::test_support::{align, frag};
use crate::reviewer::aligns::{FragPathAlign, ReadPathAlign};

// The parts next to the repeat of the two flanks of a CAG repeat, at chr index 0. Those further out make the reads that
// reach them long enough to have a few differences from the reference (see `extend_into_outer_flanks`).
const LEFT_FLANK: &str = "TTTCGATGCA";
const RIGHT_FLANK: &str = "GAAAACTTGC";
const OUTER_LEFT_FLANK: &str = "\
    ATATAGTCTCCGTGTAGATTCGAGGCGGCTCTGAGGTGATTGCGCGCTAG\
    CTCTCAGCATAACTTCTACTCACTCTAATTCAACTTCGGTGACAACCTTG";
const OUTER_RIGHT_FLANK: &str = "\
    ACATCAACTCCGTATAGCAGTATTAGCTGGTGTATTAATGACTCCATCCG\
    TGTCGCCAGGCGAACCTGCGCTGTCTATCAACAATCTGTGGACACGGATC";
const OUTER_FLANK_LENGTH: i64 = 100;
const LEFT_FLANK_START: i64 = 1000;
const REFERENCE_REPEAT_UNITS: i64 = 2;
const RIGHT_FLANK_START: i64 = LEFT_FLANK_START + 10 + 3 * REFERENCE_REPEAT_UNITS;

/// The graph of a locus with the given repeats and the parts of the flanks next to them
fn make_graph(inner_structure: &str) -> Graph {
    region_graph(&format!(
        "{OUTER_LEFT_FLANK}{inner_structure}{OUTER_RIGHT_FLANK}"
    ))
}

fn make_locus_graph() -> Graph {
    make_graph(&format!("{LEFT_FLANK}(CAG)*{RIGHT_FLANK}"))
}

fn make_node_regions() -> Vec<GenomicRegion> {
    vec![
        GenomicRegion::new(
            0,
            LEFT_FLANK_START - OUTER_FLANK_LENGTH,
            LEFT_FLANK_START + 10,
        ),
        GenomicRegion::new(0, LEFT_FLANK_START + 10, RIGHT_FLANK_START),
        GenomicRegion::new(
            0,
            RIGHT_FLANK_START,
            RIGHT_FLANK_START + 10 + OUTER_FLANK_LENGTH,
        ),
    ]
}

fn make_haplotype_path(graph: &Graph, repeat_units: usize) -> Path {
    make_path(graph, &vec![1; repeat_units])
}

/// The path of a haplotype that has the given nodes between the flanks
fn make_path(graph: &Graph, inner_nodes: &[NodeId]) -> Path {
    let right_flank_node = graph.num_nodes() as NodeId - 1;
    let nodes = [&[0], inner_nodes, &[right_flank_node]].concat();
    Path::new(
        graph,
        0,
        &nodes,
        graph.node_seq(right_flank_node).len() as i32,
    )
}

/// One read of a read pair: its bases and its alignment, given by the offset in its first node and a graph CIGAR
#[derive(Clone, Copy)]
struct TestRead<'a> {
    bases: &'a str,
    start_offset: i32,
    graph_cigar: &'a str,
}

fn test_read<'a>(bases: &'a str, start_offset: i32, graph_cigar: &'a str) -> TestRead<'a> {
    TestRead {
        bases,
        start_offset,
        graph_cigar,
    }
}

/// The bases and alignment of a read, which also covers the whole outer flank wherever it reaches it
fn extend_into_outer_flanks(graph: &Graph, read: &TestRead) -> (String, GraphAlignment) {
    let outer_flank_match = format!("{OUTER_FLANK_LENGTH}M");
    let mut bases = read.bases.to_owned();
    let mut graph_cigar = read.graph_cigar.to_owned();
    let mut start_offset = read.start_offset;
    if graph_cigar.starts_with("0[") {
        if start_offset == 0 {
            bases.insert_str(0, OUTER_LEFT_FLANK);
            graph_cigar.insert_str(2, &outer_flank_match);
        } else {
            start_offset += OUTER_FLANK_LENGTH as i32;
        }
    }
    let path = align(graph, start_offset, &graph_cigar).path().clone();
    let right_flank_node = graph.num_nodes() as NodeId - 1;
    let start_of_outer_flank =
        graph.node_seq(right_flank_node).len() as i32 - OUTER_FLANK_LENGTH as i32;
    if path.last_node_id() == right_flank_node && path.end_position() == start_of_outer_flank {
        bases.push_str(OUTER_RIGHT_FLANK);
        graph_cigar.insert_str(graph_cigar.len() - 1, &outer_flank_match);
    }
    (bases, align(graph, start_offset, &graph_cigar))
}

/// Read pairs and how each one is placed on the haplotype paths, built up by the tests
#[derive(Default)]
struct TestReadPairs {
    frag_by_id: FragById,
    frag_path_aligns_by_id: FragPathAlignsById,
    frag_ids_placed_on_one_path_by_alignment_score: BTreeSet<String>,
}

impl TestReadPairs {
    /// Adds a read pair whose alignments fall on the given paths (one alignment per path, all with the same reads). A
    /// pair placed on one path got there by its alignment score unless `placed_by_fragment_length` is set, in which
    /// case it scored equally on every path and the fragment-length filter picked this one.
    fn add_placed(
        &mut self,
        frag_id: &str,
        read_pair: (TestRead, TestRead),
        graph: &Graph,
        paths_and_indexes: &[(&Path, usize)],
        placed_by_fragment_length: bool,
    ) {
        let (test_read1, test_read2) = read_pair;
        if paths_and_indexes.len() == 1 && !placed_by_fragment_length {
            self.frag_ids_placed_on_one_path_by_alignment_score
                .insert(frag_id.to_owned());
        }
        let (bases1, alignment1) = extend_into_outer_flanks(graph, &test_read1);
        let (bases2, alignment2) = extend_into_outer_flanks(graph, &test_read2);
        self.frag_by_id.insert(
            frag_id.to_owned(),
            frag(
                frag_id,
                &bases1,
                alignment1.clone(),
                &bases2,
                alignment2.clone(),
            ),
        );

        for &(path, path_index) in paths_and_indexes {
            // Where the read's first node first appears on the path; enough for these tests, whose reads start in a
            // flank or in the first repeat unit
            let start_index_on_path = |align: &GraphAlignment| {
                path.node_ids()
                    .iter()
                    .position(|&node| node == align.path().first_node_id())
                    .unwrap_or(path.num_nodes())
            };
            let read_align = Arc::new(alignment1.clone());
            let mate_align = Arc::new(alignment2.clone());
            let frag_path_align = FragPathAlign {
                read_align: ReadPathAlign::new(
                    graph,
                    path,
                    path_index,
                    start_index_on_path(&read_align),
                    read_align,
                ),
                mate_align: ReadPathAlign::new(
                    graph,
                    path,
                    path_index,
                    start_index_on_path(&mate_align),
                    mate_align,
                ),
            };
            self.frag_path_aligns_by_id
                .entry(frag_id.to_owned())
                .or_default()
                .push(frag_path_align);
        }
    }

    fn add(
        &mut self,
        frag_id: &str,
        read: TestRead,
        mate: TestRead,
        graph: &Graph,
        paths_and_indexes: &[(&Path, usize)],
    ) {
        self.add_placed(frag_id, (read, mate), graph, paths_and_indexes, false);
    }

    fn assign_first_alignment(&self) -> FragAssignment {
        FragAssignment {
            frag_ids: self.frag_path_aligns_by_id.keys().cloned().collect(),
            align_index_by_frag: vec![0; self.frag_path_aligns_by_id.len()],
        }
    }
}

/// A read crossing the right flank's 4 A's, with nothing else in it
const RIGHT_FLANK_READ: TestRead = TestRead {
    bases: RIGHT_FLANK,
    start_offset: 0,
    graph_cigar: "2[10M]",
};

const LEFT_FLANK_READ: TestRead = TestRead {
    bases: LEFT_FLANK,
    start_offset: 0,
    graph_cigar: "0[10M]",
};

/// The variants at a locus whose nodes have the given reference regions and which has the given base before the right
/// flank
fn find_variants_with(
    graph: &Graph,
    node_regions: &[GenomicRegion],
    reference_base_before_right_flank: u8,
    diplotype: &[Path],
    read_pairs: &TestReadPairs,
) -> Vec<AlleleFlankingVariants> {
    find_flanking_variants_by_allele(
        graph,
        node_regions,
        reference_base_before_right_flank,
        diplotype,
        &read_pairs.frag_by_id,
        &read_pairs.frag_path_aligns_by_id,
        &read_pairs.assign_first_alignment(),
        &read_pairs.frag_ids_placed_on_one_path_by_alignment_score,
    )
    .unwrap()
}

fn find_variants(
    graph: &Graph,
    diplotype: &[Path],
    read_pairs: &TestReadPairs,
) -> Vec<AlleleFlankingVariants> {
    find_variants_with(graph, &make_node_regions(), b'G', diplotype, read_pairs)
}

fn find_counts<'a>(
    allele: &'a AlleleFlankingVariants,
    variant: &FlankingVariant,
) -> Option<&'a FlankingVariantReadCounts> {
    allele
        .variants
        .iter()
        .find(|counts| &counts.variant == variant)
}

/// The read pairs that show the REF allele, the ALT allele and another allele
fn read_counts(counts: &FlankingVariantReadCounts) -> (i32, i32, i32) {
    (counts.ref_reads, counts.alt_reads, counts.other_reads)
}

fn variant(position: i64, ref_allele: &str, alt_allele: &str) -> FlankingVariant {
    FlankingVariant {
        position,
        ref_allele: ref_allele.to_owned(),
        alt_allele: alt_allele.to_owned(),
    }
}

fn variants_of(allele: &AlleleFlankingVariants) -> Vec<FlankingVariant> {
    allele
        .variants
        .iter()
        .map(|counts| counts.variant.clone())
        .collect()
}

/// The variants shown by two read pairs, each with `read` as both mates, at the start of `path`
fn variants_of_two_read_pairs(graph: &Graph, path: &Path, read: TestRead) -> Vec<FlankingVariant> {
    let mut read_pairs = TestReadPairs::default();
    read_pairs.add("frag1", read, read, graph, &[(path, 0)]);
    read_pairs.add("frag2", read, read, graph, &[(path, 0)]);
    variants_of(&find_variants(graph, std::slice::from_ref(path), &read_pairs)[0])
}

// The variants shown by two read pairs, each with `read` as both mates, at a locus whose left flank TTTCGACCCCC ends in
// 5 C's and right flank GGGGGACTTGC (starting at RIGHT_FLANK_OF_RUNS_START) starts with 5 G's, next to the first C and
// last G of a CAG repeat with 2 reference units, so that a base deleted from either run could equally well be deleted
// from the repeat
const RIGHT_FLANK_OF_RUNS_START: i64 = LEFT_FLANK_START + 11 + 3 * REFERENCE_REPEAT_UNITS;

fn find_variants_next_to_runs_of_repeat_bases(test_read: TestRead) -> Vec<FlankingVariant> {
    let graph = make_graph("TTTCGACCCCC(CAG)*GGGGGACTTGC");
    let regions = [
        GenomicRegion::new(
            0,
            LEFT_FLANK_START - OUTER_FLANK_LENGTH,
            LEFT_FLANK_START + 11,
        ),
        GenomicRegion::new(0, LEFT_FLANK_START + 11, RIGHT_FLANK_OF_RUNS_START),
        GenomicRegion::new(
            0,
            RIGHT_FLANK_OF_RUNS_START,
            RIGHT_FLANK_OF_RUNS_START + 11 + OUTER_FLANK_LENGTH,
        ),
    ];
    let path = make_haplotype_path(&graph, 2);
    let mut read_pairs = TestReadPairs::default();
    read_pairs.add("frag1", test_read, test_read, &graph, &[(&path, 0)]);
    read_pairs.add("frag2", test_read, test_read, &graph, &[(&path, 0)]);

    let alleles = find_variants_with(&graph, &regions, b'G', &[path], &read_pairs);
    variants_of(&alleles[0])
}

#[test]
fn shift_deletion_left_moves_deletion_to_start_of_homopolymer() {
    assert_eq!(1, shift_deletion_left(b"CAAAAT", 4, 5));
    assert_eq!(1, shift_deletion_left(b"CAAAAT", 1, 2));
}

#[test]
fn shift_deletion_left_moves_deletion_across_dinucleotide_repeat() {
    // Deleting "AC" at [5, 7) of GACACACT is the same as deleting it at [1, 3)
    assert_eq!(1, shift_deletion_left(b"GACACACT", 5, 7));
}

#[test]
fn shift_deletion_left_leaves_deletion_without_repeated_bases_in_place() {
    assert_eq!(3, shift_deletion_left(b"ACGTAC", 3, 4));
}

#[test]
fn shift_insertion_left_moves_insertion_to_start_of_homopolymer() {
    assert_eq!(
        (1, b"A".to_vec()),
        shift_insertion_left(b"CAAAT", 4, b"A".to_vec())
    );
}

#[test]
fn shift_insertion_left_rotates_inserted_bases_while_shifting() {
    // Inserting "CA" before offset 4 of GACACT gives GACACACT, the same as inserting "AC" before offset 1
    assert_eq!(
        (1, b"AC".to_vec()),
        shift_insertion_left(b"GACACT", 4, b"CA".to_vec())
    );
}

#[test]
fn phases_variants_with_heterozygous_repeat_alleles() {
    let graph = make_locus_graph();
    let short_path = make_haplotype_path(&graph, 2);
    let long_path = make_haplotype_path(&graph, 4);
    // The long allele's path comes first, to check that entries are ordered by allele size
    let diplotype = [long_path.clone(), short_path.clone()];

    let mut read_pairs = TestReadPairs::default();
    // Short allele: an SNV at left flank offset 3 (C>A), in two read pairs whose mates cover the right flank
    let short_allele_read = test_read("TTTAGATGCACAGCAGGAAAA", 0, "0[3M1X6M]1[3M]1[3M]2[5M]");
    read_pairs.add(
        "short1",
        short_allele_read,
        RIGHT_FLANK_READ,
        &graph,
        &[(&short_path, 1)],
    );
    read_pairs.add(
        "short2",
        short_allele_read,
        RIGHT_FLANK_READ,
        &graph,
        &[(&short_path, 1)],
    );
    // Long allele: reads that start at left flank offset 4 (so don't cover the SNV), and mates with a T inserted after
    // right flank offset 5
    let long_allele_read = test_read("GATGCACAGCAGCAGCAGGA", 4, "0[6M]1[3M]1[3M]1[3M]1[3M]2[2M]");
    let long_allele_mate = test_read("GAAAACTTTGC", 0, "2[6M1I4M]");
    read_pairs.add(
        "long1",
        long_allele_read,
        long_allele_mate,
        &graph,
        &[(&long_path, 0)],
    );
    read_pairs.add(
        "long2",
        long_allele_read,
        long_allele_mate,
        &graph,
        &[(&long_path, 0)],
    );

    let alleles = find_variants(&graph, &diplotype, &read_pairs);
    assert_eq!(2, alleles.len());
    let (short_allele, long_allele) = (&alleles[0], &alleles[1]);

    let snv = variant(LEFT_FLANK_START + 3, "C", "A");
    // The T is inserted between the C at right flank offset 5 and the TT at offsets 6-7. It can't shift further left,
    // so its anchor base is that C.
    let insertion = variant(RIGHT_FLANK_START + 5, "C", "CT");

    // The same variants, in the same order, under both alleles
    assert_eq!(
        vec![snv.clone(), insertion.clone()],
        variants_of(short_allele)
    );
    assert_eq!(vec![snv, insertion], variants_of(long_allele));

    assert_eq!(
        (0, 2),
        (
            short_allele.variants[0].ref_reads,
            short_allele.variants[0].alt_reads
        )
    );
    // The long allele's reads don't reach the SNV
    assert_eq!(
        (0, 0),
        (
            long_allele.variants[0].ref_reads,
            long_allele.variants[0].alt_reads
        )
    );
    // Only the short allele's mates cross the insertion point; its reads end at right flank offset 4
    assert_eq!(
        (2, 0),
        (
            short_allele.variants[1].ref_reads,
            short_allele.variants[1].alt_reads
        )
    );
    assert_eq!(
        (0, 2),
        (
            long_allele.variants[1].ref_reads,
            long_allele.variants[1].alt_reads
        )
    );

    assert_eq!(
        Some(GenomicRegion::new(
            0,
            LEFT_FLANK_START - OUTER_FLANK_LENGTH,
            RIGHT_FLANK_START + 10 + OUTER_FLANK_LENGTH
        )),
        short_allele.haplotype_region
    );
    assert_eq!(
        Some(GenomicRegion::new(
            0,
            LEFT_FLANK_START + 4,
            RIGHT_FLANK_START + 10 + OUTER_FLANK_LENGTH
        )),
        long_allele.haplotype_region
    );
}

#[test]
fn ignores_read_pairs_that_fit_both_alleles() {
    let graph = make_locus_graph();
    let short_path = make_haplotype_path(&graph, 2);
    let long_path = make_haplotype_path(&graph, 4);
    let diplotype = [short_path.clone(), long_path.clone()];

    let mut read_pairs = TestReadPairs::default();
    // Two read pairs that lie in the right flank and fit both paths, with an SNV at right flank offset 6 (T>C)
    let flank_only_read = test_read("GAAAACCTGC", 0, "2[6M1X3M]");
    let both_paths = [(&short_path, 0), (&long_path, 1)];
    read_pairs.add(
        "both1",
        flank_only_read,
        flank_only_read,
        &graph,
        &both_paths,
    );
    read_pairs.add(
        "both2",
        flank_only_read,
        flank_only_read,
        &graph,
        &both_paths,
    );

    let alleles = find_variants(&graph, &diplotype, &read_pairs);
    assert_eq!(2, alleles.len());
    assert!(alleles[0].variants.is_empty());
    assert!(alleles[1].variants.is_empty());
    assert!(alleles[0].haplotype_region.is_none());
    assert!(alleles[1].haplotype_region.is_none());
}

#[test]
fn ignores_read_pairs_placed_on_an_allele_by_fragment_length_alone() {
    let graph = make_locus_graph();
    let short_path = make_haplotype_path(&graph, 2);
    let long_path = make_haplotype_path(&graph, 4);
    let diplotype = [short_path, long_path.clone()];

    let mut read_pairs = TestReadPairs::default();
    // Pairs with one read in each flank fit both paths equally well; the fragment-length filter put these two on the
    // long allele's path. They show an SNV at right flank offset 6 (T>C).
    let snv_read = test_read("GAAAACCTGC", 0, "2[6M1X3M]");
    read_pairs.add_placed(
        "byLength1",
        (LEFT_FLANK_READ, snv_read),
        &graph,
        &[(&long_path, 1)],
        true,
    );
    read_pairs.add_placed(
        "byLength2",
        (LEFT_FLANK_READ, snv_read),
        &graph,
        &[(&long_path, 1)],
        true,
    );

    let alleles = find_variants(&graph, &diplotype, &read_pairs);
    assert!(alleles[0].variants.is_empty());
    assert!(alleles[1].haplotype_region.is_none());
}

#[test]
fn homozygous_genotype_has_one_entry_with_every_read_pair() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);
    let diplotype = [path.clone(), path.clone()];

    let mut read_pairs = TestReadPairs::default();
    let snv_read = test_read("GAAAACCTGC", 0, "2[6M1X3M]");
    // The pairs fit both (identical) paths, which is how REViewer places them for a homozygous genotype
    let both_paths = [(&path, 0), (&path, 1)];
    read_pairs.add("alt1", snv_read, snv_read, &graph, &both_paths);
    read_pairs.add("alt2", snv_read, snv_read, &graph, &both_paths);
    read_pairs.add(
        "ref1",
        RIGHT_FLANK_READ,
        RIGHT_FLANK_READ,
        &graph,
        &both_paths,
    );
    read_pairs.add(
        "ref2",
        RIGHT_FLANK_READ,
        RIGHT_FLANK_READ,
        &graph,
        &both_paths,
    );

    let alleles = find_variants(&graph, &diplotype, &read_pairs);
    assert_eq!(1, alleles.len());
    assert_eq!(
        vec![variant(RIGHT_FLANK_START + 6, "T", "C")],
        variants_of(&alleles[0])
    );
    assert_eq!(
        (2, 2),
        (
            alleles[0].variants[0].ref_reads,
            alleles[0].variants[0].alt_reads
        )
    );
}

#[test]
fn lists_only_variants_shown_by_at_least_two_read_pairs_of_one_allele() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);

    let mut read_pairs = TestReadPairs::default();
    // A single read pair shows T>C at right flank offset 6; its other read is in the left flank
    read_pairs.add(
        "frag1",
        LEFT_FLANK_READ,
        test_read("GAAAACCTGC", 0, "2[6M1X3M]"),
        &graph,
        &[(&path, 0)],
    );

    let alleles = find_variants(&graph, &[path], &read_pairs);
    assert_eq!(1, alleles.len());
    assert!(alleles[0].variants.is_empty());
}

#[test]
fn low_quality_bases_show_neither_allele() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);

    let mut read_pairs = TestReadPairs::default();
    let high_quality_alt_read = test_read("GAAAACCTGC", 0, "2[6M1X3M]");
    // The same C, but low quality (lower case), and a low-quality reference T, each in its own fragment with a mate in
    // the left flank, so that a fragment showing ALT or REF here could only come from the low-quality base
    let low_quality_alt_read = test_read("GAAAACcTGC", 0, "2[6M1X3M]");
    let low_quality_ref_read = test_read("GAAAACtTGC", 0, "2[10M]");
    read_pairs.add(
        "frag1",
        high_quality_alt_read,
        high_quality_alt_read,
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag2",
        high_quality_alt_read,
        high_quality_alt_read,
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag3",
        LEFT_FLANK_READ,
        low_quality_alt_read,
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag4",
        LEFT_FLANK_READ,
        low_quality_ref_read,
        &graph,
        &[(&path, 0)],
    );

    let alleles = find_variants(&graph, &[path], &read_pairs);
    assert_eq!(1, alleles[0].variants.len());
    assert_eq!((0, 2, 0), read_counts(&alleles[0].variants[0]));
}

#[test]
fn merges_a_deletion_placed_anywhere_in_a_homopolymer() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);

    let mut read_pairs = TestReadPairs::default();
    // One A deleted from the right flank's AAAA (offsets 1-4), placed at offset 4 by one fragment and offset 1 by another
    read_pairs.add(
        "frag1",
        LEFT_FLANK_READ,
        test_read("GAAACTTGC", 0, "2[4M1D5M]"),
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag2",
        LEFT_FLANK_READ,
        test_read("GAAACTTGC", 0, "2[1M1D8M]"),
        &graph,
        &[(&path, 0)],
    );
    // A fragment without the deletion shows the REF allele; one with two A's deleted shows another allele
    read_pairs.add(
        "frag3",
        LEFT_FLANK_READ,
        RIGHT_FLANK_READ,
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag4",
        LEFT_FLANK_READ,
        test_read("GAACTTGC", 0, "2[3M2D5M]"),
        &graph,
        &[(&path, 0)],
    );

    let alleles = find_variants(&graph, &[path], &read_pairs);
    let counts = find_counts(&alleles[0], &variant(RIGHT_FLANK_START, "GA", "G")).unwrap();
    assert_eq!((1, 2, 1), read_counts(counts));
    // The two-A deletion has a single read, so it is not listed
    assert_eq!(1, alleles[0].variants.len());
}

#[test]
fn merges_a_change_that_reads_split_into_different_pieces() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);

    let mut read_pairs = TestReadPairs::default();
    // Both fragments replace the AAC at right flank offsets 3-5 (GAA[AAC]TTGC) with TTGG. One is aligned as 3
    // mismatches followed by an inserted G, the other as an inserted T followed by 3 mismatches.
    read_pairs.add(
        "frag1",
        LEFT_FLANK_READ,
        test_read("GAATTGGTTGC", 0, "2[3M3X1I4M]"),
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag2",
        LEFT_FLANK_READ,
        test_read("GAATTGGTTGC", 0, "2[3M1I3X4M]"),
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag3",
        LEFT_FLANK_READ,
        RIGHT_FLANK_READ,
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag4",
        LEFT_FLANK_READ,
        RIGHT_FLANK_READ,
        &graph,
        &[(&path, 0)],
    );

    let alleles = find_variants(&graph, &[path], &read_pairs);
    assert_eq!(
        vec![variant(RIGHT_FLANK_START + 3, "AAC", "TTGG")],
        variants_of(&alleles[0])
    );
    assert_eq!(
        (2, 2),
        (
            alleles[0].variants[0].ref_reads,
            alleles[0].variants[0].alt_reads
        )
    );
}

#[test]
fn merges_snvs_at_most_two_bases_apart_and_all_nearby_changes_if_one_is_an_indel() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);
    let variants_of_read = |bases: &str, graph_cigar: &str| {
        variants_of_two_read_pairs(&graph, &path, test_read(bases, 0, graph_cigar))
    };
    let variant_at = |offset: i64, ref_allele: &str, alt_allele: &str| {
        variant(RIGHT_FLANK_START + offset, ref_allele, alt_allele)
    };

    // SNVs in the right flank GAAAACTTGC at offsets 1 and 3, then at offsets 1 and 4
    assert_eq!(
        vec![variant_at(1, "AAA", "TAT")],
        variants_of_read("GTATACTTGC", "2[1M1X1M1X6M]")
    );
    assert_eq!(
        vec![variant_at(1, "A", "T"), variant_at(4, "A", "T")],
        variants_of_read("GTAATCTTGC", "2[1M1X2M1X5M]")
    );
    // At offsets 1, 4 and 6: only the last two are close enough
    assert_eq!(
        vec![variant_at(1, "A", "T"), variant_at(4, "ACT", "TCA")],
        variants_of_read("GTAATCATGC", "2[1M1X2M1X1M1X3M]")
    );
    // The SNVs at offsets 1 and 4 with a G inserted before offset 7
    assert_eq!(
        vec![variant_at(1, "AAAACT", "TAATCTG")],
        variants_of_read("GTAATCTGTGC", "2[1M1X2M1X2M1I3M]")
    );
}

#[test]
fn low_quality_mismatch_next_to_an_snv_does_not_merge_with_it() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);

    let mut read_pairs = TestReadPairs::default();
    let snv_read = test_read("GAAAACCTGC", 0, "2[6M1X3M]");
    // The same SNV, with a low-quality mismatch 2 bases away (offset 8, G read as t)
    let snv_with_low_quality_neighbor_read = test_read("GAAAACCTtC", 0, "2[6M1X1M1X1M]");
    read_pairs.add("frag1", snv_read, snv_read, &graph, &[(&path, 0)]);
    read_pairs.add(
        "frag2",
        snv_with_low_quality_neighbor_read,
        snv_with_low_quality_neighbor_read,
        &graph,
        &[(&path, 0)],
    );

    let alleles = find_variants(&graph, &[path], &read_pairs);
    assert_eq!(
        vec![variant(RIGHT_FLANK_START + 6, "T", "C")],
        variants_of(&alleles[0])
    );
    assert_eq!(
        (0, 2),
        (
            alleles[0].variants[0].ref_reads,
            alleles[0].variants[0].alt_reads
        )
    );
}

#[test]
fn leaves_out_indels_that_could_equally_well_be_in_the_repeat() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 2);
    let variants_of_read = |read: TestRead| variants_of_two_read_pairs(&graph, &path, read);

    // The right flank's first G deleted; the repeat ends in G, so the same deletion could be the repeat's last G
    let deletion = test_read("CAGCAGAAAACTTGC", 0, "1[3M]1[3M]2[1D9M]");
    assert!(variants_of_read(deletion).is_empty());

    // Bases inserted at the end of the left flank, which the repeat CAG.. could start with if they are C or CA. CT could
    // not all be in the repeat, so it is reported, anchored on the flank's last A.
    let variants_of_insertion = |inserted_bases: &str| {
        variants_of_read(test_read(
            &format!("{LEFT_FLANK}{inserted_bases}CAGCAG"),
            0,
            &format!("0[10M{}I]1[3M]1[3M]", inserted_bases.len()),
        ))
    };
    assert!(variants_of_insertion("C").is_empty());
    assert!(variants_of_insertion("CAGCA").is_empty());
    assert_eq!(
        vec![variant(LEFT_FLANK_START + 9, "A", "ACT")],
        variants_of_insertion("CT")
    );

    // The same at the start of the right flank, which the repeat ..CAG could end with if they are G, AG or CAG
    let variants_of_insertion = |inserted_bases: &str| {
        variants_of_read(test_read(
            &format!("CAGCAG{inserted_bases}{RIGHT_FLANK}"),
            0,
            &format!("1[3M]1[3M]2[{}I10M]", inserted_bases.len()),
        ))
    };
    assert!(variants_of_insertion("AG").is_empty());
    assert!(variants_of_insertion("GCAG").is_empty());
    assert_eq!(
        vec![variant(RIGHT_FLANK_START - 1, "G", "GTG")],
        variants_of_insertion("TG")
    );
}

#[test]
fn anchors_insertion_at_start_of_right_flank_on_base_before_it() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 2);
    let diplotype = [path.clone()];

    let mut read_pairs = TestReadPairs::default();
    // A T inserted between the repeat and the right flank, placed at the start of the right flank's alignment
    let insertion_read = test_read("CAGCAGTGAAAACTTGC", 0, "1[3M]1[3M]2[1I10M]");
    read_pairs.add(
        "frag1",
        insertion_read,
        insertion_read,
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag2",
        insertion_read,
        insertion_read,
        &graph,
        &[(&path, 0)],
    );
    // A fragment crossing from the repeat into the right flank shows the REF allele; a fragment that starts in the
    // right flank doesn't, since it can't tell whether something was inserted before it
    read_pairs.add(
        "frag3",
        test_read("CAGCAGGAAAACTTGC", 0, "1[3M]1[3M]2[10M]"),
        RIGHT_FLANK_READ,
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "frag4",
        RIGHT_FLANK_READ,
        RIGHT_FLANK_READ,
        &graph,
        &[(&path, 0)],
    );

    let alleles = find_variants(&graph, &diplotype, &read_pairs);
    assert_eq!(
        vec![variant(RIGHT_FLANK_START - 1, "G", "GT")],
        variants_of(&alleles[0])
    );
    assert_eq!(
        (1, 2),
        (
            alleles[0].variants[0].ref_reads,
            alleles[0].variants[0].alt_reads
        )
    );

    // Without the base before the right flank, the insertion can't be written in VCF form, so it is left out
    let without_anchor =
        find_variants_with(&graph, &make_node_regions(), b'N', &diplotype, &read_pairs);
    assert!(without_anchor[0].variants.is_empty());
}

#[test]
fn overlapping_mates_of_one_fragment_count_once() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);
    let diplotype = [path.clone()];
    let snv_read = test_read("GAAAACCTGC", 0, "2[6M1X3M]");

    // A single fragment whose overlapping mates both carry a PCR error must not pass the >=2 threshold or satisfy the
    // >=2 coverage requirement for the haplotype region on its own
    let mut single_frag = TestReadPairs::default();
    single_frag.add("frag1", snv_read, snv_read, &graph, &[(&path, 0)]);
    let single_alleles = find_variants(&graph, &diplotype, &single_frag);
    assert!(single_alleles[0].variants.is_empty());
    assert!(single_alleles[0].haplotype_region.is_none());

    // One fragment showing the SNV plus one conflicting fragment (one mate ALT, overlapping mate REF) don't list it,
    // since the conflicting fragment counts toward neither allele
    let mut one_alt_and_conflict = TestReadPairs::default();
    one_alt_and_conflict.add("frag1", snv_read, snv_read, &graph, &[(&path, 0)]);
    one_alt_and_conflict.add(
        "conflict",
        snv_read,
        RIGHT_FLANK_READ,
        &graph,
        &[(&path, 0)],
    );
    let one_alt_and_conflict_alleles = find_variants(&graph, &diplotype, &one_alt_and_conflict);
    assert!(one_alt_and_conflict_alleles[0].variants.is_empty());

    // Two distinct fragments with overlapping mates carrying the SNV count as 2 (not 4), and one conflicting fragment
    // (one mate ALT, overlapping mate REF) counts toward no allele
    let mut multi_frag = TestReadPairs::default();
    multi_frag.add("frag1", snv_read, snv_read, &graph, &[(&path, 0)]);
    multi_frag.add("frag2", snv_read, snv_read, &graph, &[(&path, 0)]);
    multi_frag.add(
        "conflict",
        snv_read,
        RIGHT_FLANK_READ,
        &graph,
        &[(&path, 0)],
    );
    multi_frag.add(
        "ref1",
        RIGHT_FLANK_READ,
        RIGHT_FLANK_READ,
        &graph,
        &[(&path, 0)],
    );
    let multi_alleles = find_variants(&graph, &diplotype, &multi_frag);
    assert_eq!(
        vec![variant(RIGHT_FLANK_START + 6, "T", "C")],
        variants_of(&multi_alleles[0])
    );
    assert_eq!((1, 2, 0), read_counts(&multi_alleles[0].variants[0]));
}

#[test]
fn repeat_units_inserted_at_the_end_of_the_left_flank_dont_merge_with_an_snv() {
    let graph = make_locus_graph();
    // Projecting a read with 2 CAG units onto a 0-unit allele's path turns them into an insertion at the end of the
    // left flank
    let path = make_haplotype_path(&graph, 0);

    let mut read_pairs = TestReadPairs::default();
    // An SNV at left flank offset 7 (G>A), 3 bases before the inserted CAGCAG
    let test_read = test_read("TTTCGATACACAGCAGGAAAA", 0, "0[10M6I]2[5M]");
    read_pairs.add("frag1", test_read, test_read, &graph, &[(&path, 0)]);
    read_pairs.add("frag2", test_read, test_read, &graph, &[(&path, 0)]);

    let alleles = find_variants(&graph, &[path], &read_pairs);
    assert_eq!(
        vec![variant(LEFT_FLANK_START + 7, "G", "A")],
        variants_of(&alleles[0])
    );
    assert_eq!(2, alleles[0].variants[0].alt_reads);
}

#[test]
fn deletion_that_could_be_in_the_repeat_doesnt_merge_with_an_snv() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 2);

    // The right flank's first G deleted, which could equally well be the repeat's last G, and an SNV 2 bases later (A>T)
    let test_read = test_read("CAGCAGATAACTTGC", 0, "1[3M]1[3M]2[1D1M1X7M]");
    assert_eq!(
        vec![variant(RIGHT_FLANK_START + 2, "A", "T")],
        variants_of_two_read_pairs(&graph, &path, test_read)
    );
}

#[test]
fn deletion_that_could_be_in_the_repeat_is_kept_when_the_read_differs_between_it_and_the_repeat() {
    // A C deleted from the left flank's CCCCC (offsets 6-10) could be the repeat's first C
    assert!(find_variants_next_to_runs_of_repeat_bases(test_read(
        "TTTCGACCCCCAGCAGGGGGG",
        0,
        "0[6M1D4M]1[3M]1[3M]2[5M]"
    ))
    .is_empty());
    // Unless the read also has a C>A between it and the repeat (offset 9). The two then make CC>A at offset 8; the C>A
    // alone is neither the read's sequence with the repeat intact nor with the C deleted from the repeat.
    assert_eq!(
        vec![variant(LEFT_FLANK_START + 8, "CC", "A")],
        find_variants_next_to_runs_of_repeat_bases(test_read(
            "TTTCGACCACCAGCAGGGGGG",
            0,
            "0[6M1D2M1X1M]1[3M]1[3M]2[5M]"
        ))
    );
}

#[test]
fn deletion_that_could_be_in_the_repeat_is_kept_when_the_read_differs_between_the_repeat_and_it() {
    // A G deleted from the right flank's GGGGG (offsets 0-4) could be the repeat's last G
    assert!(find_variants_next_to_runs_of_repeat_bases(test_read(
        "CAGCAGGGGGACTTGC",
        0,
        "1[3M]1[3M]2[4M1D6M]"
    ))
    .is_empty());
    // Unless the read also has a G>A between the repeat and it (offset 1), which together make GG>A at offset 1
    assert_eq!(
        vec![variant(RIGHT_FLANK_OF_RUNS_START + 1, "GG", "A")],
        find_variants_next_to_runs_of_repeat_bases(test_read(
            "CAGCAGGAGGACTTGC",
            0,
            "1[3M]1[3M]2[1M1X2M1D6M]"
        ))
    );
}

#[test]
fn differences_on_either_side_of_a_low_quality_difference_dont_merge() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);

    // Each read has SNVs at right flank offsets 1 (A>T) and 3 (A>G), 2 bases apart, and something else between them
    let variants_of_read = |read: TestRead| variants_of_two_read_pairs(&graph, &path, read);
    let separate_snvs = vec![
        variant(RIGHT_FLANK_START + 1, "A", "T"),
        variant(RIGHT_FLANK_START + 3, "A", "G"),
    ];

    // A low-quality c read in place of the A at offset 2. A variant merging the SNVs would have the reference A there.
    assert_eq!(
        separate_snvs,
        variants_of_read(test_read("GTcGACTTGC", 0, "2[1M1X1X1X6M]"))
    );
    // A low-quality g inserted before offset 2, which a variant merging the SNVs would leave out
    assert_eq!(
        separate_snvs,
        variants_of_read(test_read("GTgAGACTTGC", 0, "2[1M1X1I1M1X6M]"))
    );
    // A low-quality a read in place of the A at offset 2 agrees with the reference, so the SNVs still merge
    assert_eq!(
        vec![variant(RIGHT_FLANK_START + 1, "AAA", "TAG")],
        variants_of_read(test_read("GTaGACTTGC", 0, "2[1M1X1M1X6M]"))
    );
}

#[test]
fn substitution_that_changes_the_length_needs_the_base_on_each_side_for_its_ref_allele() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);

    let mut read_pairs = TestReadPairs::default();
    // Two fragments replace the AAC at right flank offsets 3-5 (GAA[AAC]TTGC) with TTGG
    let alt_read = test_read("GAATTGGTTGC", 0, "2[3M3X1I4M]");
    read_pairs.add("alt1", LEFT_FLANK_READ, alt_read, &graph, &[(&path, 0)]);
    read_pairs.add("alt2", LEFT_FLANK_READ, alt_read, &graph, &[(&path, 0)]);
    // Of the fragments with the reference AAC, only the one aligned through offsets 2-6 with nothing inserted shows the
    // REF allele. A T inserted just before the AAC or a G just after it makes another allele, and a read that starts at
    // the AAC can't show whether something was inserted before it.
    read_pairs.add(
        "ref",
        LEFT_FLANK_READ,
        RIGHT_FLANK_READ,
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "insBefore",
        LEFT_FLANK_READ,
        test_read("GAATAACTTGC", 0, "2[3M1I7M]"),
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "insAfter",
        LEFT_FLANK_READ,
        test_read("GAAAACGTTGC", 0, "2[6M1I4M]"),
        &graph,
        &[(&path, 0)],
    );
    read_pairs.add(
        "startsAtAac",
        LEFT_FLANK_READ,
        test_read("AACTTGC", 3, "2[7M]"),
        &graph,
        &[(&path, 0)],
    );

    let alleles = find_variants(&graph, &[path.clone(), path], &read_pairs);
    let counts = find_counts(&alleles[0], &variant(RIGHT_FLANK_START + 3, "AAC", "TTGG")).unwrap();
    assert_eq!((1, 2, 2), read_counts(counts));
}

#[test]
fn counts_the_read_pairs_that_show_another_allele() {
    let graph = make_locus_graph();
    let short_path = make_haplotype_path(&graph, 2);
    let long_path = make_haplotype_path(&graph, 4);
    let diplotype = [short_path.clone(), long_path.clone()];

    // The bases at right flank offsets 6-8 (GAAAAC[TTG]C), and the read's alignment
    let reads = [
        ("short", "G", test_read("GAAAACGTGC", 0, "2[6M1X3M]"), 3),
        ("short", "A", test_read("GAAAACATGC", 0, "2[6M1X3M]"), 1),
        ("long", "A", test_read("GAAAACATGC", 0, "2[6M1X3M]"), 1),
        // Merged into one variant, TTG>GTC, that includes the T>G
        (
            "long",
            "GTC",
            test_read("GAAAACGTCC", 0, "2[6M1X1M1X1M]"),
            4,
        ),
        // Ends before offset 8, so it could show either T>G or TTG>GTC, but not any other of the variants
        (
            "long",
            "GT",
            test_read(
                "TTTCGATGCACAGCAGCAGCAGGAAAACGT",
                0,
                "0[10M]1[3M]1[3M]1[3M]1[3M]2[6M1X1M]",
            ),
            1,
        ),
        // A low-quality G at offset 6 shows nothing there, and nothing about TTG>GTC
        ("long", "gTG", test_read("GAAAACgTGC", 0, "2[6M1X3M]"), 1),
        // Both T's deleted
        ("long", "--G", test_read("GAAAACGC", 0, "2[6M2D2M]"), 1),
    ];
    let mut read_pairs = TestReadPairs::default();
    for (allele, bases, read, num_frags) in reads {
        let path_and_index = if allele == "short" {
            (&short_path, 0)
        } else {
            (&long_path, 1)
        };
        for index in 0..num_frags {
            let frag_id = format!("{allele}{bases}{index}");
            read_pairs.add(&frag_id, LEFT_FLANK_READ, read, &graph, &[path_and_index]);
        }
    }

    let alleles = find_variants(&graph, &diplotype, &read_pairs);
    let position = RIGHT_FLANK_START + 6;
    let to_g = variant(position, "T", "G");
    let to_gtc = variant(position, "TTG", "GTC");
    // The T>A is only in a small part of the reads of each allele
    assert_eq!(vec![to_g.clone(), to_gtc.clone()], variants_of(&alleles[0]));
    let counts_of = |allele: &AlleleFlankingVariants, variant| {
        read_counts(find_counts(allele, variant).unwrap())
    };
    // The short allele's 3 G's and 1 A
    assert_eq!((0, 3, 1), counts_of(&alleles[0], &to_g));
    assert_eq!((0, 0, 4), counts_of(&alleles[0], &to_gtc));
    // The long allele's 1 A, 4 GTC's, 1 GT and 1 deletion
    assert_eq!((0, 1, 6), counts_of(&alleles[1], &to_g));
    assert_eq!((0, 4, 2), counts_of(&alleles[1], &to_gtc));
}

#[test]
fn a_read_with_a_base_inserted_into_a_homopolymer_does_not_show_the_ref_allele_of_a_deletion_there()
{
    let graph = make_locus_graph();
    let short_path = make_haplotype_path(&graph, 2);
    let long_path = make_haplotype_path(&graph, 4);
    let mut read_pairs = TestReadPairs::default();
    // The right flank GAAAACTTGC with 3 A's
    for index in 0..3 {
        read_pairs.add(
            &format!("short{index}"),
            LEFT_FLANK_READ,
            test_read("GAAACTTGC", 0, "2[1M1D8M]"),
            &graph,
            &[(&short_path, 0)],
        );
    }
    // With 5 A's, the inserted one before the first, between two or after the last
    for (index, graph_cigar) in ["2[1M1I9M]", "2[3M1I7M]", "2[5M1I5M]"].iter().enumerate() {
        read_pairs.add(
            &format!("long{index}"),
            LEFT_FLANK_READ,
            test_read("GAAAAACTTGC", 0, graph_cigar),
            &graph,
            &[(&long_path, 1)],
        );
    }

    let alleles = find_variants(&graph, &[short_path, long_path], &read_pairs);
    let counts_of = |allele: usize, ref_allele, alt_allele| {
        let variant = variant(RIGHT_FLANK_START, ref_allele, alt_allele);
        read_counts(find_counts(&alleles[allele], &variant).unwrap())
    };
    assert_eq!((0, 3, 0), counts_of(0, "GA", "G"));
    assert_eq!((0, 0, 3), counts_of(0, "G", "GA"));
    assert_eq!((0, 0, 3), counts_of(1, "GA", "G"));
    assert_eq!((0, 3, 0), counts_of(1, "G", "GA"));
}

#[test]
fn a_read_pair_whose_reads_show_different_alleles_is_not_counted() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);
    // T>C, T>A and the reference T at right flank offset 6
    let to_c = test_read("GAAAACCTGC", 0, "2[6M1X3M]");
    let to_a = test_read("GAAAACATGC", 0, "2[6M1X3M]");

    let mut read_pairs = TestReadPairs::default();
    for (frag_id, read, mate) in [
        ("c1", to_c, LEFT_FLANK_READ),
        ("c2", to_c, to_c),
        ("a1", LEFT_FLANK_READ, to_a),
        ("a2", to_a, to_a),
        ("ref", RIGHT_FLANK_READ, RIGHT_FLANK_READ),
        ("c and a", to_c, to_a),
        ("a and c", to_a, to_c),
        ("ref and a", RIGHT_FLANK_READ, to_a),
        ("c and ref", to_c, RIGHT_FLANK_READ),
    ] {
        read_pairs.add(frag_id, read, mate, &graph, &[(&path, 0)]);
    }

    let alleles = find_variants(&graph, &[path.clone(), path], &read_pairs);
    for alt_allele in ["A", "C"] {
        let snv = variant(RIGHT_FLANK_START + 6, "T", alt_allele);
        let counts = find_counts(&alleles[0], &snv).unwrap();
        assert_eq!((1, 2, 2), read_counts(counts));
    }
}

#[test]
fn a_low_quality_insertion_does_not_show_another_allele() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);
    let mut read_pairs = TestReadPairs::default();
    // Two fragments with a T inserted after right flank offset 5 (GAAAAC[T]TTGC)
    let alt_read = test_read("GAAAACTTTGC", 0, "2[6M1I4M]");
    for (frag_id, read) in [
        ("alt1", alt_read),
        ("alt2", alt_read),
        // Another base inserted there, along with a C>G at offset 5: with low quality, it could be the T
        ("lowQuality", test_read("GAAAAGaTTGC", 0, "2[5M1X1I4M]")),
        ("highQuality", test_read("GAAAAGATTGC", 0, "2[5M1X1I4M]")),
    ] {
        read_pairs.add(frag_id, LEFT_FLANK_READ, read, &graph, &[(&path, 0)]);
    }

    let alleles = find_variants(&graph, &[path.clone()], &read_pairs);
    let insertion = variant(RIGHT_FLANK_START + 5, "C", "CT");
    let counts = find_counts(&alleles[0], &insertion).unwrap();
    assert_eq!((0, 2, 1), read_counts(counts));

    // A low-quality insertion next to an SNV says nothing about the SNV
    let mut read_pairs = TestReadPairs::default();
    for (frag_id, read) in [
        ("alt1", test_read("GAAAACCTGC", 0, "2[6M1X3M]")),
        ("alt2", test_read("GAAAACCTGC", 0, "2[6M1X3M]")),
        ("other", test_read("GAAAACaATGC", 0, "2[6M1I1X3M]")),
    ] {
        read_pairs.add(frag_id, LEFT_FLANK_READ, read, &graph, &[(&path, 0)]);
    }
    let alleles = find_variants(&graph, &[path], &read_pairs);
    let snv = variant(RIGHT_FLANK_START + 6, "T", "C");
    let counts = find_counts(&alleles[0], &snv).unwrap();
    assert_eq!((0, 2, 1), read_counts(counts));
}

#[test]
fn lists_only_variants_in_enough_of_the_read_pairs_of_a_haplotype() {
    let graph = make_locus_graph();
    let short_path = make_haplotype_path(&graph, 2);
    let long_path = make_haplotype_path(&graph, 4);
    let reads = [
        RIGHT_FLANK_READ,
        test_read("GAAAACCTGC", 0, "2[6M1X3M]"),
        test_read("GAAAACATGC", 0, "2[6M1X3M]"),
    ];
    // Whether the T>C is listed if the short allele has the given numbers of read pairs with T, C and A
    let is_listed = |diplotype: &[Path], counts: [i32; 3]| {
        let mut read_pairs = TestReadPairs::default();
        for (read, count) in reads.into_iter().zip(counts) {
            for index in 0..count {
                let frag_id = format!("{}{index}", read.bases);
                let path = [(&diplotype[0], 0)];
                read_pairs.add(&frag_id, LEFT_FLANK_READ, read, &graph, &path);
            }
        }
        let alleles = find_variants(&graph, diplotype, &read_pairs);
        let snv = variant(RIGHT_FLANK_START + 6, "T", "C");
        find_counts(&alleles[0], &snv).is_some()
    };
    let haploid = std::slice::from_ref(&short_path);
    let heterozygous = &[short_path.clone(), long_path];
    let homozygous = &[short_path.clone(), short_path.clone()];
    for diplotype in [haploid, heterozygous] {
        assert!(is_listed(diplotype, [3, 3, 0]));
        assert!(is_listed(diplotype, [2, 3, 1]));
        assert!(!is_listed(diplotype, [4, 3, 0]));
        assert!(!is_listed(diplotype, [2, 3, 2]));
    }
    assert!(is_listed(homozygous, [6, 2, 0]));
    assert!(is_listed(homozygous, [5, 2, 1]));
    assert!(!is_listed(homozygous, [7, 2, 0]));
    assert!(!is_listed(homozygous, [5, 2, 2]));
}

/// A read of the right flank from offset `start` to `end`, with other bases than the reference at the given offsets
struct RightFlankRead {
    bases: String,
    start_offset: i32,
    graph_cigar: String,
}

impl RightFlankRead {
    fn new(graph: &Graph, start: usize, end: usize, changed_offsets: &[usize]) -> Self {
        let mut bases = String::new();
        let mut graph_cigar = String::from("2[");
        for (offset, base) in graph.node_seq(2).char_indices().take(end).skip(start) {
            if changed_offsets.contains(&offset) {
                bases.push(if base == 'A' { 'C' } else { 'A' });
                graph_cigar.push_str("1X");
            } else {
                bases.push(base);
                graph_cigar.push_str("1M");
            }
        }
        graph_cigar.push(']');
        Self {
            bases,
            start_offset: start as i32,
            graph_cigar,
        }
    }

    fn as_test_read(&self) -> TestRead<'_> {
        test_read(&self.bases, self.start_offset, &self.graph_cigar)
    }
}

#[test]
fn ignores_reads_with_too_many_variants() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);
    let find_variants_of_reads = |changed_offsets: &[usize]| {
        let read = RightFlankRead::new(&graph, 0, 100, changed_offsets);
        let mut read_pairs = TestReadPairs::default();
        for frag_id in ["frag1", "frag2"] {
            read_pairs.add(
                frag_id,
                read.as_test_read(),
                read.as_test_read(),
                &graph,
                &[(&path, 0)],
            );
        }
        let mut alleles = find_variants(&graph, std::slice::from_ref(&path), &read_pairs);
        alleles.pop().unwrap()
    };
    // The changes at offsets 40 to 44 are one variant
    let changed_offsets = [20, 30, 40, 41, 42, 43, 44, 60];
    assert_eq!(
        3,
        find_variants_of_reads(&changed_offsets[..7]).variants.len()
    );
    let allele = find_variants_of_reads(&changed_offsets);
    assert!(allele.variants.is_empty());
    assert!(allele.haplotype_region.is_none());
}

#[test]
fn read_pairs_with_too_many_variants_can_keep_a_variant_from_being_listed_but_are_not_counted() {
    let graph = make_locus_graph();
    let path = make_haplotype_path(&graph, 3);
    let alt = RightFlankRead::new(&graph, 0, 100, &[70, 71]);
    // With the REF bases at offsets 70 and 71, with the ALT bases there, and ending between the two
    let ignored_ref = RightFlankRead::new(&graph, 0, 100, &[20, 30, 40, 60]);
    let ignored_alt = RightFlankRead::new(&graph, 0, 100, &[20, 30, 40, 70, 71]);
    let ignored_partly_over = RightFlankRead::new(&graph, 0, 71, &[20, 30, 40, 60]);
    // The read counts of the variant at offsets 70 and 71, if it is listed, when 3 read pairs show its ALT allele
    let find_counts_with = |other_pairs: &[[&RightFlankRead; 2]]| {
        let mut read_pairs = TestReadPairs::default();
        for (index, [read, mate]) in [[&alt, &alt]; 3].iter().chain(other_pairs).enumerate() {
            read_pairs.add(
                &format!("frag{index}"),
                read.as_test_read(),
                mate.as_test_read(),
                &graph,
                &[(&path, 0)],
            );
        }
        let alleles = find_variants(&graph, std::slice::from_ref(&path), &read_pairs);
        assert!(alleles[0].variants.len() <= 1);
        alleles[0].variants.first().map(read_counts)
    };
    assert_eq!(
        Some((0, 3, 0)),
        find_counts_with(&[[&ignored_partly_over, &ignored_partly_over]; 4])
    );
    let ref_pair = [&ignored_ref, &ignored_ref];
    let alt_pair = [&ignored_alt, &ignored_alt];
    assert_eq!(
        Some((0, 3, 0)),
        find_counts_with(&[ref_pair, ref_pair, alt_pair])
    );
    // The ALT allele is then in less than half of the read pairs that cover the variant
    assert_eq!(None, find_counts_with(&[ref_pair; 4]));
    // The other read of the pair can still show an allele
    assert_eq!(
        Some((0, 7, 0)),
        find_counts_with(&[[&alt, &ignored_ref]; 4])
    );
}

#[test]
fn phases_read_pairs_by_the_variants_that_they_share_with_phased_ones() {
    let graph = make_locus_graph();
    let short_path = make_haplotype_path(&graph, 2);
    let long_path = make_haplotype_path(&graph, 4);
    let diplotype = [short_path.clone(), long_path.clone()];

    // The short allele has SNVs at right flank offsets 20, 30, 60 and 100. The reads of pairs that fit both alleles
    // equally well are placed on the long allele's path.
    let read_pairs_with = |frags: &[(&str, usize, usize, &[usize])]| {
        let mut read_pairs = TestReadPairs::default();
        for (index, &(allele, start, end, changed_offsets)) in frags.iter().enumerate() {
            let read = RightFlankRead::new(&graph, start, end, changed_offsets);
            read_pairs.add_placed(
                &format!("frag{index}"),
                (read.as_test_read(), read.as_test_read()),
                &graph,
                &[if allele == "short" {
                    (&short_path, 0)
                } else {
                    (&long_path, 1)
                }],
                allele == "both",
            );
        }
        read_pairs
    };
    let phased: [(&str, usize, usize, &[usize]); 5] = [
        ("short", 0, 45, &[20, 30]),
        ("short", 0, 45, &[20, 30]),
        ("long", 0, 45, &[]),
        ("long", 0, 45, &[]),
        // Has too many variants, but the others can be phased anyway
        ("long", 0, 110, &[10, 40, 70, 90]),
    ];
    let unphased: [(&str, usize, usize, &[usize]); 10] = [
        // From the short allele, which only the SNV at offset 30 shows
        ("both", 25, 75, &[30, 60]),
        ("both", 25, 75, &[30, 60]),
        // From the long allele
        ("both", 25, 75, &[]),
        ("both", 25, 75, &[]),
        // These can be phased only after those above, by the SNV at offset 60
        ("both", 50, 110, &[60, 100]),
        ("both", 50, 110, &[60, 100]),
        ("both", 50, 110, &[]),
        ("both", 50, 110, &[]),
        // An allele of each haplotype
        ("both", 10, 50, &[20]),
        // No SNV
        ("both", 65, 95, &[]),
    ];
    let snv_at = |offset: usize| {
        let base = &graph.node_seq(2)[offset..=offset];
        variant(
            RIGHT_FLANK_START + offset as i64,
            base,
            if base == "A" { "C" } else { "A" },
        )
    };
    let alleles = find_variants(
        &graph,
        &diplotype,
        &read_pairs_with(&[&phased[..], &unphased].concat()),
    );
    assert_eq!(
        vec![snv_at(20), snv_at(30), snv_at(60), snv_at(100)],
        variants_of(&alleles[0])
    );
    let counts_of = |allele: &AlleleFlankingVariants| -> Vec<(i32, i32, i32)> {
        allele.variants.iter().map(read_counts).collect()
    };
    assert_eq!(
        vec![(0, 2, 0), (0, 4, 0), (0, 4, 0), (0, 2, 0)],
        counts_of(&alleles[0])
    );
    assert_eq!(
        vec![(2, 0, 0), (4, 0, 0), (4, 0, 0), (2, 0, 0)],
        counts_of(&alleles[1])
    );
    // The short allele's reads reach the end of the flank
    assert_eq!(
        Some(GenomicRegion::new(
            0,
            RIGHT_FLANK_START - 6,
            RIGHT_FLANK_START + 10 + OUTER_FLANK_LENGTH
        )),
        alleles[0].haplotype_region
    );

    // Pairs aren't phased by a variant that a pair of the other allele shows too, or that only one of its pairs lacks
    for frags_of_long_allele in [
        vec![
            ("long", 0, 45, &[][..]),
            ("long", 0, 45, &[]),
            ("long", 0, 45, &[30]),
        ],
        vec![("long", 0, 45, &[])],
    ] {
        let frags = [&phased[..2], &frags_of_long_allele, &unphased[..4]].concat();
        let alleles = find_variants(&graph, &diplotype, &read_pairs_with(&frags));
        assert!(find_counts(&alleles[0], &snv_at(60)).is_none());
    }
}

#[test]
fn finds_the_variants_of_the_haplotypes_of_several_repeats() {
    let graph = make_graph(&format!("{LEFT_FLANK}(CAG)*CAACAG(CCG)*{RIGHT_FLANK}"));
    let right_flank_start = LEFT_FLANK_START + 10 + 6 + 6 + 6;
    let node_regions = [
        GenomicRegion::new(
            0,
            LEFT_FLANK_START - OUTER_FLANK_LENGTH,
            LEFT_FLANK_START + 10,
        ),
        GenomicRegion::new(0, LEFT_FLANK_START + 10, LEFT_FLANK_START + 16),
        GenomicRegion::new(0, LEFT_FLANK_START + 16, LEFT_FLANK_START + 22),
        GenomicRegion::new(0, LEFT_FLANK_START + 22, right_flank_start),
        GenomicRegion::new(
            0,
            right_flank_start,
            right_flank_start + 10 + OUTER_FLANK_LENGTH,
        ),
    ];
    // The haplotypes have 2 CAG and 3 CCG, and 2 CAG and 1 CCG. The second one comes first in the output.
    let more_ccgs = make_path(&graph, &[1, 1, 2, 3, 3, 3]);
    let fewer_ccgs = make_path(&graph, &[1, 1, 2, 3]);
    let snv_read = test_read("GAAAACCTGC", 0, "4[6M1X3M]");
    // A base deleted from the end of the CCG's or from the start of the right flank
    let deletion_read = test_read("CCGAAAACTTGC", 0, "3[3M]4[1D9M]");

    let mut read_pairs = TestReadPairs::default();
    for (frag_id, read) in [("more1", snv_read), ("more2", snv_read)] {
        read_pairs.add(frag_id, LEFT_FLANK_READ, read, &graph, &[(&more_ccgs, 0)]);
    }
    for frag_id in ["fewer1", "fewer2"] {
        read_pairs.add(
            frag_id,
            LEFT_FLANK_READ,
            deletion_read,
            &graph,
            &[(&fewer_ccgs, 1)],
        );
    }
    let haplotypes = find_variants_with(
        &graph,
        &node_regions,
        b'G',
        &[more_ccgs, fewer_ccgs],
        &read_pairs,
    );
    let snv = variant(right_flank_start + 6, "T", "C");
    let counts_of_haplotypes: Vec<_> = haplotypes
        .iter()
        .map(|haplotype| {
            assert_eq!(vec![snv.clone()], variants_of(haplotype));
            read_counts(&haplotype.variants[0])
        })
        .collect();
    assert_eq!(vec![(2, 0, 0), (0, 2, 0)], counts_of_haplotypes);
}
