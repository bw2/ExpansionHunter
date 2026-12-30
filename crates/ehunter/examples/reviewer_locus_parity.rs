//! Differential check of the REViewer step of the locus analyzer against the C++ oracle.
//!
//! Reads a dump of loci (the specification fields the analyzers and REViewer read: graph, variants, node reference
//! regions, reference bases next to the flanks, plot conditions), the fragments each locus's analyzer is given, the
//! off-target pairs discovery found and synthetic in-repeat pairs, written by the C++ harness
//! (`tests/compare_with_cpp/parity/reviewer_locus/reviewer_locus_harness.cpp`, modes `dump` and `random`), genotypes
//! every locus with the REViewer outputs of the configuration on and prints, per locus, the locus findings, every
//! REViewer-derived field but the consensus sequences and the flanking variants (doubles as bit patterns) and the text
//! of every SVG file the analyzer wrote, or the error: the same lines as the harness's `analyze` mode, which
//! `tests/compare_with_cpp/parity/reviewer_locus/run_reviewer_locus_parity.sh` compares byte for byte, except the log
//! messages about the consensus sequences and the flanking variants.
//!
//! Usage: `cargo run --release --example reviewer_locus_parity -- <dump.txt> <config> <svg_dir>`, where the config is
//! a comma-separated list of the sex (female|male), discovery (asis|none|forced, which runs it for the locus's first
//! repeat), the plot policy (catalog|all|noplots) and the REViewer outputs as o<AQM><consensus><flanking variants>
//! <CompressedReadViz> bits (e.g. o1111).

mod parity_common;

use std::io::{BufWriter, Write as _};
use std::sync::Mutex;

use ehunter::core::params::HeuristicParameters;
use ehunter::locus::locus_findings::LocusFindings;
use ehunter::locus::locus_specification::LocusSpecification;
use ehunter::locus::variant_findings::{RepeatFindings, VariantFindings};
use graphtools::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
use graphtools::test_support::hex_bits;
use graphtools::PinnedDagAligner;
use parity_common::{
    build_spec, encode_counts, parse_config, print_findings, process_reads, read_dump, Config,
    DumpLocus,
};

/// The L line of this harness's dump ends with the reference bases next to the flanks, of which the one after the left
/// flank is only used by C++
fn read_flank_bases(fields: &[&str], locus: &mut DumpLocus) {
    locus.base_before_right_flank = fields[1].as_bytes()[0];
}

fn print_repeat_reviewer_findings(out: &mut String, id: &str, repeat: &RepeatFindings) {
    match &repeat.allele_quality_metrics {
        Some(metrics) => {
            out.push_str(&format!(
                // 1 is the C++ hasMetrics, which is set whenever there are metrics
                "Q\t{id}\t1\t{}\n",
                metrics.len()
            ));
            for allele in metrics {
                out.push_str(&format!(
                    "q\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                    allele.allele_number,
                    allele.allele_size,
                    hex_bits(allele.depth),
                    hex_bits(allele.qd),
                    hex_bits(allele.mean_inserted_bases_within_repeats),
                    hex_bits(allele.mean_deleted_bases_within_repeats),
                    hex_bits(allele.read_repeat_purity),
                    hex_bits(allele.strand_bias_binomial_phred),
                    hex_bits(allele.left_flank_normalized_depth),
                    hex_bits(allele.right_flank_normalized_depth),
                    allele.high_quality_unambiguous_reads
                ));
            }
        }
        None => out.push_str(&format!("Q\t{id}\t-\n")),
    }
    out.push_str(&format!(
        "H\t{id}\t{}\n",
        encode_counts(&repeat.counts_of_high_quality_unambiguous_reads)
    ));
}

/// Every REViewer-derived field of the findings, as the harness's `printReviewerFindings` prints them
fn print_reviewer_findings(out: &mut String, spec: &LocusSpecification, findings: &LocusFindings) {
    for variant_spec in spec.variant_specs() {
        if let Some(VariantFindings::Repeat(repeat)) =
            findings.findings_for_each_variant.get(variant_spec.id())
        {
            print_repeat_reviewer_findings(out, variant_spec.id(), repeat);
        }
    }
    match &findings.repeat_allele_phasing {
        Some(phasing) => {
            let haplotypes = phasing
                .repeat_size_by_variant_id_on_each_haplotype
                .iter()
                .map(|haplotype| {
                    haplotype
                        .iter()
                        .map(|(variant_id, size)| format!("{variant_id}={size}"))
                        .collect::<Vec<_>>()
                        .join(",")
                })
                .collect::<Vec<_>>()
                .join("|");
            out.push_str(&format!(
                "P\t{haplotypes}\t{}\t{}\t{}\n",
                phasing.number_of_possible_pairings,
                phasing.fragments_supporting_chosen_pairing_over_next_best,
                phasing.fragments_supporting_next_best_pairing_over_chosen
            ));
        }
        None => out.push_str("P\t-\n"),
    }
    out.push_str(&format!(
        "Z\t{}\n",
        findings.compressed_read_viz.as_deref().unwrap_or("-")
    ));
    out.push_str(&format!(
        "Z2\t{}\n",
        findings
            .compressed_read_viz_with_offtarget_reads
            .as_deref()
            .unwrap_or("-")
    ));
}

/// Every message logged at debug level and above, as "<level>\t<message>" with spdlog's level names
static LOG_LINES: Mutex<Vec<String>> = Mutex::new(Vec::new());

struct CaptureLogger;

impl log::Log for CaptureLogger {
    fn enabled(&self, metadata: &log::Metadata) -> bool {
        metadata.level() <= log::Level::Debug
    }

    fn log(&self, record: &log::Record) {
        if self.enabled(record.metadata()) {
            let level = match record.level() {
                log::Level::Error => "error",
                log::Level::Warn => "warning",
                log::Level::Info => "info",
                log::Level::Debug => "debug",
                log::Level::Trace => "trace",
            };
            LOG_LINES
                .lock()
                .unwrap()
                .push(format!("{level}\t{}", record.args()));
        }
    }

    fn flush(&self) {}
}

/// The messages that the REViewer step logs start with one of these
const REVIEWER_LOG_PREFIXES: [&str; 5] = [
    "REViewer",
    "Failed to",
    "Skipping reviewer workflow",
    "Consensus",
    "Skipping flanking variants",
];

/// Prints the REViewer step's messages logged since the last call as "W <level> <message>" lines, and forgets the log
fn print_reviewer_log_lines(out: &mut Vec<u8>) {
    for line in LOG_LINES.lock().unwrap().drain(..) {
        let message = line.split_once('\t').map_or("", |(_, message)| message);
        if REVIEWER_LOG_PREFIXES
            .iter()
            .any(|prefix| message.starts_with(prefix))
        {
            out.extend_from_slice(format!("W\t{line}\n").as_bytes());
        }
    }
}

/// Prints and removes the SVG files the analyzer wrote for the locus: "SVG <suffix> <bytes>" and the file's text
fn print_and_remove_svgs(out: &mut Vec<u8>, svg_prefix: &str, locus_id: &str) {
    for suffix in [".svg", ".with_offtarget_reads.svg"] {
        let path = format!("{svg_prefix}.{locus_id}{suffix}");
        let Ok(svg) = std::fs::read(&path) else {
            continue;
        };
        out.extend_from_slice(format!("SVG\t{suffix}\t{}\n", svg.len()).as_bytes());
        out.extend_from_slice(&svg);
        std::fs::remove_file(&path).unwrap();
    }
}

/// Genotypes the locus as seeking mode does, with the discovered pairs set before the reads are given, and returns the
/// lines that follow "L <id>"
fn analyze_locus(
    locus: &DumpLocus,
    config: &Config,
    heuristics: &HeuristicParameters,
    dag_aligner: &mut PinnedDagAligner,
    svg_prefix: &str,
) -> ehunter::Result<String> {
    let spec = build_spec(locus, config)?;
    let findings =
        process_reads(&spec, locus, config, heuristics, svg_prefix, dag_aligner)?.analyze()?;
    let mut lines = String::new();
    print_findings(&mut lines, &spec, &findings);
    print_reviewer_findings(&mut lines, &spec, &findings);
    Ok(lines)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(
        args.len(),
        4,
        "usage: reviewer_locus_parity <dump.txt> <config> <svg_dir>"
    );
    let config = parse_config(&args[2]);
    log::set_logger(&CaptureLogger).unwrap();
    log::set_max_level(log::LevelFilter::Debug);
    let svg_prefix = format!("{}/locus", args[3]);
    let heuristics = HeuristicParameters::new(1000, 10.0);
    let mut dag_aligner = PinnedDagAligner::new(&LinearAlignmentParameters::default());
    let mut out = BufWriter::new(std::io::stdout().lock());
    for locus in read_dump(&args[1], read_flank_bases) {
        let mut lines =
            match analyze_locus(&locus, &config, &heuristics, &mut dag_aligner, &svg_prefix) {
                Ok(lines) => format!("L\t{}\tOK\n{lines}", locus.id).into_bytes(),
                Err(error) => format!("L\t{}\tERR\t{error}\n", locus.id).into_bytes(),
            };
        print_reviewer_log_lines(&mut lines);
        print_and_remove_svgs(&mut lines, &svg_prefix, &locus.id);
        out.write_all(&lines).unwrap();
    }
}
