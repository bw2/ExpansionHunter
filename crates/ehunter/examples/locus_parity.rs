//! Differential check of the locus analyzers against the C++ oracle.
//!
//! Reads a dump of loci (the specification fields the analyzers read), the fragments each locus's analyzer is given,
//! the off-target pairs discovery found and synthetic in-repeat pairs, written by the C++ harness
//! (`tests/compare_with_cpp/parity/locus/locus_harness.cpp`, modes `dump` and `random`), genotypes every locus under
//! the given configuration and prints, per locus, the locus statistics, each variant's findings, the alignment buffer
//! and the off-target pairs kept for REViewer, or the error: the same lines as the harness's `analyze` mode, which
//! `tests/compare_with_cpp/parity/locus/run_locus_parity.sh` compares byte for byte.
//!
//! Usage: `cargo run --release --example locus_parity -- <dump.txt> <config>`, where the config is a comma-separated
//! list of the sex (female|male), the optimized-streaming tract cap (os0|os1), discovery (asis|none|forced, which runs
//! it for the locus's first repeat) and the compact read visualization (crv0|crv1).

mod parity_common;

use std::io::{BufWriter, Write as _};

use ehunter::catalog::locus_description::{
    PlotReadVisualization, PlotThresholdAppliedTo, PlotThresholdComparisonOp,
};
use ehunter::core::params::HeuristicParameters;
use ehunter::core::read::Read;
use ehunter::locus::locus_analyzer::LocusAnalyzer;
use graphtools::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
use graphtools::PinnedDagAligner;
use parity_common::{
    build_spec, encode_alignment, parse_config, print_findings, process_reads, read_dump, Config,
    DumpLocus,
};

/// The L line of this harness's dump ends with the number of plot conditions. Under --disable-all-plots the conditions
/// decide only whether the analyzer keeps an alignment buffer, so any condition will do.
fn read_plot_condition_count(fields: &[&str], locus: &mut DumpLocus) {
    locus.plot_conditions = vec![
        PlotReadVisualization {
            applied_to: PlotThresholdAppliedTo::LongAllele,
            op: PlotThresholdComparisonOp::GreaterThan,
            threshold: 0,
            apply_to: Vec::new(),
        };
        fields[0].parse().unwrap()
    ];
}

fn print_buffers(out: &mut String, analyzer: &LocusAnalyzer) {
    match analyzer.alignment_buffer() {
        None => out.push_str("B\t-\n"),
        Some(buffer) => {
            out.push_str(&format!("B\t{}\n", buffer.len()));
            for fragment in buffer.fragments().values() {
                out.push_str(&format!(
                    "b\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                    fragment.fragment_id,
                    fragment.read_bases,
                    encode_alignment(&fragment.read_alignment),
                    u8::from(fragment.read_is_forward_strand),
                    fragment.mate_bases,
                    encode_alignment(&fragment.mate_alignment),
                    u8::from(fragment.mate_is_forward_strand),
                    u8::from(fragment.is_offtarget_irr_pair)
                ));
            }
        }
    }
    let read_fields = |read: &Read| {
        format!(
            "{}\t{}\t{}\t{}",
            read.fragment_id(),
            if read.is_first_mate() { 1 } else { 2 },
            u8::from(read.is_reversed()),
            read.sequence()
        )
    };
    out.push_str(&format!("T\t{}\n", analyzer.offtarget_read_pairs().len()));
    for (read, mate) in analyzer.offtarget_read_pairs() {
        out.push_str(&format!(
            "t\t{}\t{}\n",
            read_fields(read),
            read_fields(mate)
        ));
    }
}

/// Genotypes the locus as seeking mode does, with the discovered pairs set before the reads are given, and returns the
/// lines that follow "L <id>"
fn analyze_locus(
    locus: &DumpLocus,
    config: &Config,
    heuristics: &HeuristicParameters,
    dag_aligner: &mut PinnedDagAligner,
) -> ehunter::Result<String> {
    let spec = build_spec(locus, config)?;
    let analyzer = process_reads(&spec, locus, config, heuristics, "", dag_aligner)?;
    let mut buffers = String::new();
    print_buffers(&mut buffers, &analyzer);
    let findings = analyzer.analyze()?;
    let mut lines = String::new();
    print_findings(&mut lines, &spec, &findings);
    Ok(lines + &buffers)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(), 3, "usage: locus_parity <dump.txt> <config>");
    let config = parse_config(&args[2]);
    let heuristics = HeuristicParameters::new(1000, 10.0);
    let mut dag_aligner = PinnedDagAligner::new(&LinearAlignmentParameters::default());
    let mut out = BufWriter::new(std::io::stdout().lock());
    for locus in read_dump(&args[1], read_plot_condition_count) {
        match analyze_locus(&locus, &config, &heuristics, &mut dag_aligner) {
            Ok(lines) => write!(out, "L\t{}\tOK\n{lines}", locus.id).unwrap(),
            Err(error) => writeln!(out, "L\t{}\tERR\t{error}", locus.id).unwrap(),
        }
    }
}
