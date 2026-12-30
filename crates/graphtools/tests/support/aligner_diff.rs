//! Inputs and output format of the graph aligner's differential check against C++ (used by
//! `examples/gapped_aligner_diff.rs` and `tests/gapped_aligner_cpp_parity.rs`).
//!
//! A splitmix64 stream generates STR-like graphs (flanks, self-loop repeat nodes with 1-6 bp motifs, interruptions,
//! adjacent repeats, an allele pair before a repeat; IUPAC codes and lowercase runs in the reference) and reads sampled
//! from them with substitutions, indels, N bases, lowercase runs and soft-clip-like overhangs. Each read is aligned
//! with ExpansionHunter's aligner settings (kmer 14, padding 10, seed affix trim 14, scores +5/-4/-8/-2) and every
//! alignment is printed. The C++ driver (`tests/compare_with_cpp/parity/gapped_aligner/gapped_aligner_diff_driver.cpp`,
//! built against graph-tools by `tests/compare_with_cpp/parity/gapped_aligner/run_gapped_aligner_parity.sh`) generates
//! the same inputs from the same seed and prints the same format.

use std::fmt::Write as _;
use std::time::Instant;

use graphtools::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
use graphtools::graphutils::sequence_operations::expand_reference_symbol;
use graphtools::{GappedGraphAligner, Graph, PinnedDagAligner};

// The examples and integration tests of this crate are built without its `test-support` feature
#[path = "../../src/test_support/rng.rs"]
#[allow(dead_code)]
mod rng;

use rng::Rng;

const BASES: &[u8] = b"ACGT";
const IUPAC: &[u8] = b"NRYKMSWBDHV";

fn rand_base(rng: &mut Rng) -> u8 {
    rng.pick(BASES)
}

fn make_seq(rng: &mut Rng, len: i64, iupac_permille: u64) -> Vec<u8> {
    let mut seq = Vec::new();
    let mut iupac_count = 0;
    for _ in 0..len {
        // At most 3 degenerate symbols: the C++ Graph::setNodeSeq materializes every expansion of the node
        if iupac_permille > 0 && rng.next_u64() % 1000 < iupac_permille && iupac_count < 3 {
            iupac_count += 1;
            seq.push(rng.pick(IUPAC));
        } else {
            seq.push(rand_base(rng));
        }
    }
    seq
}

fn lowercase_run(rng: &mut Rng, seq: &mut [u8], min_run: i64, max_run: i64) {
    if seq.is_empty() {
        return;
    }
    let start = rng.integer(0, seq.len() as i64 - 1);
    let run_len = rng.integer(min_run, max_run);
    for i in start..(seq.len() as i64).min(start + run_len) {
        seq[i as usize] = seq[i as usize].to_ascii_lowercase();
    }
}

struct TestGraph {
    shape: u64,
    nodes: Vec<Vec<u8>>,
    edges: Vec<(u32, u32)>,
}

fn flank_len(rng: &mut Rng) -> i64 {
    if rng.percent(10) {
        rng.integer(900, 1100)
    } else {
        rng.integer(20, 400)
    }
}

fn motif(rng: &mut Rng, iupac: u64) -> Vec<u8> {
    let len = rng.integer(1, 6);
    let mut seq = make_seq(rng, len, 0);
    // A degenerate base only in motifs of 3+ bases (like GCN): every kmer path is indexed under all its expansions
    if iupac > 0 && rng.percent(10) && len >= 3 {
        let pos = rng.integer(0, len - 1) as usize;
        seq[pos] = rng.pick(IUPAC);
    }
    seq
}

fn gen_graph(rng: &mut Rng) -> TestGraph {
    let shape = rng.next_u64() % 5;
    let iupac = if rng.percent(25) { 5 } else { 0 };
    let lowercase = rng.percent(15);
    let (mut nodes, edges) = match shape {
        0 | 4 => {
            let len = flank_len(rng);
            let left_flank = make_seq(rng, len, iupac);
            let repeat = motif(rng, iupac);
            let len = flank_len(rng);
            let right_flank = make_seq(rng, len, iupac);
            let edges = if shape == 0 {
                vec![(0, 1), (0, 2), (1, 1), (1, 2)]
            } else {
                vec![(0, 1), (1, 1), (1, 2)]
            };
            (vec![left_flank, repeat, right_flank], edges)
        }
        1 => {
            let len = flank_len(rng);
            let left_flank = make_seq(rng, len, iupac);
            let repeat1 = motif(rng, iupac);
            let len = rng.integer(1, 6);
            let interruption = make_seq(rng, len, 0);
            let repeat2 = motif(rng, iupac);
            let len = flank_len(rng);
            let right_flank = make_seq(rng, len, iupac);
            (
                vec![left_flank, repeat1, interruption, repeat2, right_flank],
                vec![
                    (0, 1),
                    (0, 2),
                    (1, 1),
                    (1, 2),
                    (2, 3),
                    (2, 4),
                    (3, 3),
                    (3, 4),
                ],
            )
        }
        2 => {
            let len = flank_len(rng);
            let left_flank = make_seq(rng, len, iupac);
            let repeat1 = motif(rng, iupac);
            let repeat2 = motif(rng, iupac);
            let len = flank_len(rng);
            let right_flank = make_seq(rng, len, iupac);
            (
                vec![left_flank, repeat1, repeat2, right_flank],
                vec![
                    (0, 1),
                    (0, 2),
                    (0, 3),
                    (1, 1),
                    (1, 2),
                    (1, 3),
                    (2, 2),
                    (2, 3),
                ],
            )
        }
        _ => {
            let len = rng.integer(20, 200);
            let left_flank1 = make_seq(rng, len, iupac);
            let len = rng.integer(1, 3);
            let allele_a = make_seq(rng, len, 0);
            let len = rng.integer(1, 3);
            let allele_b = make_seq(rng, len, 0);
            let len = rng.integer(5, 50);
            let left_flank2 = make_seq(rng, len, iupac);
            let repeat = motif(rng, iupac);
            let len = flank_len(rng);
            let right_flank = make_seq(rng, len, iupac);
            (
                vec![
                    left_flank1,
                    allele_a,
                    allele_b,
                    left_flank2,
                    repeat,
                    right_flank,
                ],
                vec![
                    (0, 1),
                    (0, 2),
                    (1, 3),
                    (2, 3),
                    (3, 4),
                    (3, 5),
                    (4, 4),
                    (4, 5),
                ],
            )
        }
    };
    if lowercase {
        let node = rng.integer(0, nodes.len() as i64 - 1) as usize;
        lowercase_run(rng, &mut nodes[node], 5, 60);
    }
    TestGraph {
        shape,
        nodes,
        edges,
    }
}

fn gen_read(rng: &mut Rng, graph: &TestGraph) -> String {
    let mut path: Vec<usize> = vec![0];
    let add_repeat = |rng: &mut Rng, path: &mut Vec<usize>, node: usize, min_units: i64| {
        let units = rng.integer(min_units, 300 / graph.nodes[node].len() as i64);
        path.extend(std::iter::repeat_n(node, units as usize));
    };
    match graph.shape {
        0 | 4 => {
            add_repeat(rng, &mut path, 1, if graph.shape == 4 { 1 } else { 0 });
            path.push(2);
        }
        1 => {
            add_repeat(rng, &mut path, 1, 0);
            path.push(2);
            add_repeat(rng, &mut path, 3, 0);
            path.push(4);
        }
        2 => {
            add_repeat(rng, &mut path, 1, 0);
            add_repeat(rng, &mut path, 2, 0);
            path.push(3);
        }
        _ => {
            path.push(if rng.percent(50) { 1 } else { 2 });
            path.push(3);
            add_repeat(rng, &mut path, 4, 0);
            path.push(5);
        }
    }

    let mut hap = Vec::new();
    for &node in &path {
        for &base in &graph.nodes[node] {
            let bases =
                expand_reference_symbol(base.to_ascii_uppercase()).expect("a reference symbol");
            hap.push(rng.pick(bases.as_bytes()));
        }
    }

    let len = rng.integer(100, 250);
    let mut read = Vec::new();
    if rng.percent(3) {
        read = make_seq(rng, len, 0);
    } else {
        let hap_len = hap.len() as i64;
        let hi = (hap_len - len + 30).max(-30);
        let mut pos = rng.integer(-30, hi);
        while (read.len() as i64) < len {
            if pos < 0 || pos >= hap_len {
                read.push(rand_base(rng));
                pos += 1;
                continue;
            }
            let event = rng.next_u64() % 1000;
            if event < 15 {
                read.push(rand_base(rng));
                pos += 1;
            } else if event < 20 {
                let insertion_len = rng.integer(1, 4);
                for _ in 0..insertion_len {
                    read.push(rand_base(rng));
                }
            } else if event < 25 {
                pos += rng.integer(1, 4);
            } else {
                read.push(hap[pos as usize]);
                pos += 1;
            }
        }
        read.truncate(len as usize);
        if rng.percent(10) {
            let clip_len = rng.integer(5, 40);
            let at_start = rng.percent(50);
            for i in 0..clip_len {
                let index = if at_start { i } else { len - 1 - i };
                read[index as usize] = rand_base(rng);
            }
        }
    }
    for base in &mut read {
        if rng.next_u64() % 1000 < 5 {
            *base = b'N';
        }
    }
    if rng.percent(20) {
        lowercase_run(rng, &mut read, 10, 50);
    }
    String::from_utf8(read).expect("reads are ASCII")
}

/// Generates `num_graphs` graphs with `reads_per_graph` reads each from the seed, aligns the reads, and returns the
/// printed alignments and a one-line summary with the counts and the time spent indexing and aligning
pub fn run(seed: u64, num_graphs: usize, reads_per_graph: usize) -> (String, String) {
    let mut rng = Rng(seed);
    let mut out = String::new();
    let mut align_seconds = 0.0;
    let mut index_seconds = 0.0;
    let mut num_reads = 0;
    let mut num_alignments = 0;
    let mut dag_aligner = PinnedDagAligner::new(&LinearAlignmentParameters::default());
    for graph_index in 0..num_graphs {
        let test_graph = gen_graph(&mut rng);
        let mut graph = Graph::new(test_graph.nodes.len(), "");
        let graph_result = test_graph
            .nodes
            .iter()
            .enumerate()
            .try_for_each(|(node_id, sequence)| {
                graph.set_node_seq(node_id as u32, std::str::from_utf8(sequence).unwrap())
            })
            .and_then(|()| {
                test_graph
                    .edges
                    .iter()
                    .try_for_each(|&(source_id, sink_id)| graph.add_edge(source_id, sink_id))
            });
        let _ = write!(out, "G{graph_index} shape {}", test_graph.shape);
        for node in &test_graph.nodes {
            let _ = write!(out, " {}", std::str::from_utf8(node).unwrap());
        }
        out.push('\n');

        let reads: Vec<String> = (0..reads_per_graph)
            .map(|_| gen_read(&mut rng, &test_graph))
            .collect();

        if let Err(error) = graph_result {
            let _ = writeln!(out, "G{graph_index} GRAPH ERROR {error}");
            continue;
        }

        let index_start = Instant::now();
        let aligner = match GappedGraphAligner::new(&graph, 14, 10, 14) {
            Ok(aligner) => aligner,
            Err(error) => {
                let _ = writeln!(out, "G{graph_index} ERROR {error}");
                continue;
            }
        };
        index_seconds += index_start.elapsed().as_secs_f64();

        for (read_index, read) in reads.iter().enumerate() {
            let _ = writeln!(out, "G{graph_index} R{read_index} {read}");
            num_reads += 1;
            let start = Instant::now();
            let result = aligner.align(read, &mut dag_aligner);
            align_seconds += start.elapsed().as_secs_f64();
            match result {
                Ok(alignments) => {
                    if alignments.is_empty() {
                        out.push_str("  NONE\n");
                    }
                    for alignment in &alignments {
                        num_alignments += 1;
                        let _ = writeln!(
                            out,
                            "  {} {}",
                            alignment.path().encode(),
                            alignment.generate_cigar()
                        );
                    }
                }
                Err(error) => {
                    let _ = writeln!(out, "  ERROR {error}");
                }
            }
        }
    }
    let summary = format!(
        "graphs {num_graphs} reads {num_reads} alignments {num_alignments} index_seconds {index_seconds:.3} \
         align_seconds {align_seconds:.3}"
    );
    (out, summary)
}
