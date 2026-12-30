//! Differential check of the optimized-streaming quick genotyper against the C++ oracle.
//!
//! Reads a dump of the read pairs each locus's optimized-streaming cache holds, written by the C++ harness
//! (`tests/compare_with_cpp/parity/quick/quick_harness.cpp`, modes `dump` and `random`), loads the catalog and the
//! reference, runs `process_locus_fast` on every dumped locus under the given configuration (adding the motif
//! composition to a record, as optimized-streaming mode does) and prints, per locus, its outcome and the JSON and VCF
//! text the optimized-streaming writers would write for it, as the harness's `run` mode does.
//! `tests/compare_with_cpp/parity/quick/run_quick_parity.sh` compares the two texts byte for byte, after putting the
//! JSON in a common layout and leaving out the fields that Rust computes differently on purpose.
//!
//! Usage: `cargo run --release --example quick_parity -- <dump.txt> <catalog.json> <reference.fa> <config>`, where the
//! config is a comma-separated list of `auto`|`onlyquick`, `female`|`male`, and any of `plotall`, `disableplots`,
//! `skiphomref`, `skipmissing`, `noaqm`, `noconsensus`, `copyfields`, `gq` (the JSON writer adds the embedded
//! genotype-quality model's predictions) and `motif` (`--output-motif-composition all-loci`).

use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, BufWriter, Lines, Write as _};
use std::sync::Arc;

use gqmodel::GenotypeQualityModel;

use ehunter::catalog::loading::load_locus_descriptions;
use ehunter::core::common::Sex;
use ehunter::core::contig_info::ReferenceContigInfo;
use ehunter::core::params::{
    AnalysisMode, GenotypingApproach, HeuristicParameters, InputPaths, MotifCompositionMode,
    ProgramParameters,
};
use ehunter::core::read::{FullRead, FullReadPair, LinearAlignmentStats, MateNumber, Read, ReadId};
use ehunter::core::reference::FastaReference;
use ehunter::modes::motif_composition::add_motif_composition;
use ehunter::modes::optimized_streaming::fast_path::{process_locus_fast, FastPathOutcome};
use ehunter::output::iterative_writers::{write_json_record, write_vcf_records};
use ehunter::output::json_writer::build_locus_record;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn params(
    catalog: &str,
    reference: &str,
    region_extension_length: i32,
    config: &str,
) -> Result<ProgramParameters> {
    let mut heuristics = HeuristicParameters::new(region_extension_length, 10.0);
    heuristics.is_optimized_streaming_mode = true;
    let mut params = ProgramParameters {
        input_paths: InputPaths {
            hts_file: "reads.bam".to_string(),
            reference: reference.to_string(),
            catalog: catalog.to_string(),
            ..InputPaths::default()
        },
        heuristics,
        analysis_mode: AnalysisMode::OptimizedStreaming,
        ..ProgramParameters::default()
    };
    for item in config.split(',') {
        match item {
            "auto" => params.genotyping_approach = GenotypingApproach::Auto,
            "onlyquick" => params.genotyping_approach = GenotypingApproach::OnlyQuick,
            "female" => params.sample.sex = Sex::Female,
            "male" => params.sample.sex = Sex::Male,
            "plotall" => params.plot_all = true,
            "disableplots" => params.disable_all_plots = true,
            "skiphomref" => params.skip_hom_ref = true,
            "skipmissing" => params.skip_missing_genotypes = true,
            "noaqm" => params.enable_allele_quality_metrics = false,
            "noconsensus" => params.enable_consensus_sequences = false,
            "copyfields" => params.copy_catalog_fields = true,
            "gq" => {
                params.genotype_quality_model =
                    Some(Arc::new(GenotypeQualityModel::load_embedded()?))
            }
            "motif" => params.motif_composition_mode = MotifCompositionMode::AllLoci,
            _ => return Err(format!("bad config item {item}").into()),
        }
    }
    Ok(params)
}

fn next_line(lines: &mut Lines<impl BufRead>) -> Result<String> {
    Ok(lines.next().ok_or("unexpected end of dump")??)
}

fn parse_read(fields: &[&str]) -> Result<FullRead> {
    let flag = |index: usize| fields[11].as_bytes()[index] == b'1';
    let cigar = if fields[12] == "-" {
        Vec::new()
    } else {
        fields[12]
            .split(',')
            .map(str::parse)
            .collect::<std::result::Result<_, _>>()?
    };
    let mate_number = if fields[3] == "1" {
        MateNumber::FirstMate
    } else {
        MateNumber::SecondMate
    };
    Ok(FullRead {
        r: Read::new(
            ReadId::new(fields[2].to_string(), mate_number)?,
            fields[4].to_string(),
            fields[5] == "1",
        )?,
        s: LinearAlignmentStats {
            chrom_id: fields[6].parse()?,
            pos: fields[7].parse()?,
            mapq: fields[8].parse()?,
            mate_chrom_id: fields[9].parse()?,
            mate_pos: fields[10].parse()?,
            is_paired: flag(0),
            is_mapped: flag(1),
            is_mate_mapped: flag(2),
            is_supplementary_alignment: flag(3),
            is_secondary_alignment: flag(4),
            is_flagged_as_duplicate: flag(5),
            is_flagged_as_failing_quality_checks: flag(6),
            cigar,
        },
    })
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 5 {
        return Err("usage: quick_parity <dump.txt> <catalog.json> <reference.fa> <config>".into());
    }
    let mut lines = BufReader::new(std::fs::File::open(&args[1])?).lines();
    let header = next_line(&mut lines)?;
    let header: Vec<&str> = header.split('\t').collect();
    let typical_read_length: i32 = header[1].parse()?;
    let region_extension_length: i32 = header[2].parse()?;

    let mut names_and_sizes = Vec::new();
    let mut line = next_line(&mut lines)?;
    while let Some(contig) = line.strip_prefix("C\t") {
        let (name, size) = contig.split_once('\t').ok_or("bad contig line")?;
        names_and_sizes.push((name.to_string(), size.parse()?));
        line = match lines.next() {
            Some(next) => next?,
            None => String::new(),
        };
    }
    let contig_info = ReferenceContigInfo::new(names_and_sizes);
    let params = params(&args[2], &args[3], region_extension_length, &args[4])?;
    let reference = FastaReference::new(&args[3], contig_info.clone())?;
    let (catalog, _) = load_locus_descriptions(&params, &contig_info)?;
    let index_by_id: BTreeMap<&str, usize> = catalog
        .iter()
        .enumerate()
        .map(|(index, locus)| (locus.locus_id(), index))
        .collect();

    let mut out = BufWriter::new(std::io::stdout().lock());
    while !line.is_empty() {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields[0] != "L" {
            return Err(format!("expected a locus line: {line}").into());
        }
        let locus_id = fields[1].to_string();
        let reservoir_sampled = fields[2] == "1";
        let num_pairs: usize = fields[3].parse()?;
        let mut read_pairs = Vec::with_capacity(num_pairs);
        for _ in 0..num_pairs {
            let pair_line = next_line(&mut lines)?;
            let num_reads: usize = pair_line
                .split('\t')
                .nth(1)
                .ok_or("bad pair line")?
                .parse()?;
            let mut pair = FullReadPair::default();
            for _ in 0..num_reads {
                let read_line = next_line(&mut lines)?;
                let read_fields: Vec<&str> = read_line.split('\t').collect();
                let read = parse_read(&read_fields)?;
                if read_fields[1] == "1" {
                    pair.first_mate = Some(read);
                } else {
                    pair.second_mate = Some(read);
                }
            }
            read_pairs.push(Arc::new(pair));
        }
        line = match lines.next() {
            Some(next) => next?,
            None => String::new(),
        };

        let locus = &catalog[*index_by_id
            .get(locus_id.as_str())
            .ok_or("dumped locus not in the catalog")?];
        let (outcome, decode_error, json, vcf) = match process_locus_fast(
            &params,
            &reference,
            locus,
            &read_pairs,
            reservoir_sampled,
            typical_read_length,
        ) {
            Ok(FastPathOutcome::Declined) => {
                ("declined".to_string(), None, String::new(), String::new())
            }
            Ok(FastPathOutcome::NoRecord) => {
                ("done".to_string(), None, String::new(), String::new())
            }
            Ok(FastPathOutcome::Record {
                locus_spec,
                mut locus_findings,
            }) => {
                let pairs: Vec<&FullReadPair> = read_pairs.iter().map(Arc::as_ref).collect();
                add_motif_composition(
                    &params,
                    &reference,
                    &locus_spec,
                    &mut locus_findings,
                    &pairs,
                    typical_read_length,
                )?;
                let record = build_locus_record(
                    &contig_info,
                    &locus_spec,
                    &locus_findings,
                    params.copy_catalog_fields,
                    params.enable_consensus_sequences,
                    params.genotype_quality_model.as_deref(),
                )?;
                let (mut json, mut vcf) = (String::new(), String::new());
                write_json_record(&mut json, locus_spec.locus_id(), &record);
                write_vcf_records(&mut vcf, &reference, &locus_spec, &locus_findings)?;
                ("done".to_string(), None, json, vcf)
            }
            Ok(FastPathOutcome::DecodeFailed(error)) => {
                let mut json = String::new();
                // As C++ writes it; the Rust version writes a LocusSkippedReason instead
                let record = serde_json::json!({"LocusId": locus_id, "Status": "skipped", "Reason": "error"});
                write_json_record(&mut json, &locus_id, &record);
                (
                    "done".to_string(),
                    Some(error.to_string()),
                    json,
                    String::new(),
                )
            }
            Err(error) => (format!("EXC {error}"), None, String::new(), String::new()),
        };
        writeln!(out, "L\t{locus_id}\t{outcome}")?;
        if let Some(decode_error) = decode_error {
            writeln!(out, "E\t{decode_error}")?;
        }
        write!(out, "{json}\n--\n{vcf}==\n")?;
    }
    Ok(())
}
