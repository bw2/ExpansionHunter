//! Off-target region discovery as seeking mode runs it, for the differential check against the oracle
//! (`tests/compare_with_cpp/parity/discovery/run_discovery_parity.sh`; the C++ side is
//! `tests/compare_with_cpp/parity/discovery/discovery_harness.cpp`, whose output format this prints).
//!
//!     discovery_parity <catalog.json> <reference.fa> <reads.bam|cram> [--discover]
//!
//! For every locus whose analyzer has off-target region discovery, collects the locus's candidate read pairs as seeking
//! mode does and runs discovery on them; prints the number of candidate pairs, the discovery log lines, the in-repeat
//! pairs counted and their number.

use std::sync::Mutex;

use ehunter::catalog::loading::load_locus_descriptions;
use ehunter::catalog::read_length::probe_typical_read_length;
use ehunter::catalog::spec_decoding::decode_locus_specification;
use ehunter::core::contig_info::ReferenceContigInfo;
use ehunter::core::params::{InputPaths, ProgramParameters};
use ehunter::hts::analyzer_finder::AnalyzerFinder;
use ehunter::locus::locus_analyzer::LocusAnalyzer;
use ehunter::locus::locus_specification::PlotPolicy;
use ehunter::modes::genotyping_settings;
use ehunter::modes::offtarget_read_pairs::find_offtarget_read_pairs;
use ehunter::modes::seeking::{collect_candidate_reads, SeekingModeReaders};
use ehunter::Result;

/// Keeps every log message's text
struct CapturingLogger(Mutex<Vec<String>>);

impl log::Log for CapturingLogger {
    fn enabled(&self, metadata: &log::Metadata) -> bool {
        metadata.level() <= log::Level::Debug
    }

    fn log(&self, record: &log::Record) {
        if self.enabled(record.metadata()) {
            self.0.lock().unwrap().push(record.args().to_string());
        }
    }

    fn flush(&self) {}
}

static LOGGER: CapturingLogger = CapturingLogger(Mutex::new(Vec::new()));

fn program_parameters(
    reads: &str,
    reference: &str,
    catalog: &str,
    discover: bool,
) -> ProgramParameters {
    ProgramParameters {
        input_paths: InputPaths {
            hts_file: reads.to_string(),
            reference: reference.to_string(),
            catalog: catalog.to_string(),
            ..InputPaths::default()
        },
        disable_all_plots: true,
        enable_allele_quality_metrics: false,
        enable_consensus_sequences: false,
        enable_compressed_read_viz: false,
        discover_offtarget_regions: discover,
        ..ProgramParameters::default()
    }
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 4 && args.len() != 5 {
        eprintln!("usage: discovery_parity <catalog.json> <reference.fa> <reads> [--discover]");
        std::process::exit(2);
    }
    let discover = args.len() == 5 && args[4] == "--discover";
    let params = program_parameters(&args[3], &args[2], &args[1], discover);
    log::set_logger(&LOGGER).expect("no other logger");
    log::set_max_level(log::LevelFilter::Debug);

    let contig_info = ReferenceContigInfo::from_reads_header(&params.input_paths.hts_file)?;
    let (catalog, _) = load_locus_descriptions(&params, &contig_info)?;
    let typical_read_length = probe_typical_read_length(&params.input_paths)?;
    let mut readers = SeekingModeReaders::open(&params)?;

    for locus in &catalog {
        let Ok(mut locus_spec) =
            decode_locus_specification(locus, &readers.reference, &params.heuristics, true)
        else {
            continue;
        };
        locus_spec.set_plot_policy(PlotPolicy::None);
        let analyzer = LocusAnalyzer::new(&locus_spec, genotyping_settings(&params, &locus_spec))?;
        let Some(irr_pair_finder) = analyzer
            .offtarget_irr_pair_finder()
            .filter(|_| locus_spec.discover_offtarget_regions())
        else {
            continue;
        };
        let analyzer_finder = AnalyzerFinder::from_locus_specs([&locus_spec]);
        let read_pairs = collect_candidate_reads(&locus_spec, &mut readers, &analyzer_finder)?;
        let locus_read_pairs: Vec<_> = read_pairs.pairs().collect();

        println!("L\t{}\t{}", locus_spec.locus_id(), locus_read_pairs.len());
        LOGGER.0.lock().unwrap().clear();
        let pairs = find_offtarget_read_pairs(
            &locus_spec,
            irr_pair_finder,
            &locus_read_pairs,
            i64::from(params.heuristics.region_extension_length),
            typical_read_length,
            &mut readers,
        )?;
        for line in LOGGER.0.lock().unwrap().iter() {
            if line.contains("off-target region discovery found")
                || line.contains(": discovered region ")
            {
                println!("G\t{line}");
            }
        }
        for (read, mate) in &pairs {
            println!(
                "P\t{}\t{}\t{}",
                read.fragment_id(),
                read.sequence(),
                mate.sequence()
            );
        }
        println!("N\t{}", pairs.len());
    }
    Ok(())
}
