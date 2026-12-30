//! Checks the graph aligner against output of the C++ graph-tools aligner (as vendored in commit b694ffc)
//! on generated STR graphs and reads. `tests/data/gapped_aligner_cpp_seed7_100x5.txt` holds, for each of 100 graphs,
//! the line count and FNV-1a 64 hash of the C++ differential driver's output for that graph (see
//! `tests/support/aligner_diff.rs`). On a mismatch,
//! `tests/compare_with_cpp/parity/gapped_aligner/run_gapped_aligner_parity.sh
//! --seeds 7 --graphs 100 --reads 5` diffs the full outputs, and its `--write-test-data` option regenerates the data
//! file.

#[path = "support/aligner_diff.rs"]
mod aligner_diff;

fn fnv1a64(data: &[u8]) -> u64 {
    data.iter().fold(0xCBF2_9CE4_8422_2325, |hash, &byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01B3)
    })
}

/// Splits the output into one block of lines per graph, each starting at its `G<i> shape` line
fn graph_blocks(output: &str) -> Vec<String> {
    let mut blocks: Vec<String> = Vec::new();
    for line in output.split_inclusive('\n') {
        if blocks.is_empty() || (line.starts_with('G') && line.contains(" shape ")) {
            blocks.push(String::new());
        }
        blocks
            .last_mut()
            .expect("a block was started")
            .push_str(line);
    }
    blocks
}

#[test]
fn alignments_match_cpp_on_generated_str_graphs() {
    let expected: Vec<&str> = include_str!("data/gapped_aligner_cpp_seed7_100x5.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect();

    let (output, _) = aligner_diff::run(7, 100, 5);
    let blocks = graph_blocks(&output);
    assert_eq!(expected.len(), blocks.len());
    for (graph_index, (block, expected_line)) in blocks.iter().zip(&expected).enumerate() {
        let observed_line = format!(
            "G{graph_index} {} {:016x}",
            block.lines().count(),
            fnv1a64(block.as_bytes())
        );
        assert_eq!(
            *expected_line, observed_line,
            "graph {graph_index} differs from C++; Rust output:\n{block}"
        );
    }
}
