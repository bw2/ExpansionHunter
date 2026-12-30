//! Differential driver for the graph aligner: prints the alignments of generated reads to generated STR-like graphs,
//! in the format of the C++ driver `tests/compare_with_cpp/parity/gapped_aligner/gapped_aligner_diff_driver.cpp`, so
//! the two outputs can be compared byte for byte
//! (`tests/compare_with_cpp/parity/gapped_aligner/run_gapped_aligner_parity.sh`; see `tests/support/aligner_diff.rs`).
//! The summary line with counts and timings goes to stderr.
//!
//! Usage: `cargo run --release -p graphtools --example gapped_aligner_diff -- <seed> <num_graphs> <reads_per_graph>`

use std::io::Write as _;

#[path = "../tests/support/aligner_diff.rs"]
mod aligner_diff;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 4 {
        eprintln!("usage: gapped_aligner_diff <seed> <num_graphs> <reads_per_graph>");
        std::process::exit(2);
    }
    let seed = args[1].parse().expect("seed");
    let num_graphs = args[2].parse().expect("number of graphs");
    let reads_per_graph = args[3].parse().expect("reads per graph");

    let (out, summary) = aligner_diff::run(seed, num_graphs, reads_per_graph);
    std::io::stdout()
        .write_all(out.as_bytes())
        .expect("write output");
    eprintln!("{summary}");
}
