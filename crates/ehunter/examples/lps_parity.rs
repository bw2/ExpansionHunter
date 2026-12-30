//! Differential check of the longest pure segments against the C++ oracle.
//!
//! Reads a dump written by the C++ harness (`tests/compare_with_cpp/parity/lps/lps_harness.cpp`, modes `dump` and
//! `random`) and prints the same lines as the harness's `analyze` mode: for each record, the longest pure segments of
//! every motif written, as given and with the fast-path flag flipped.
//! `tests/compare_with_cpp/parity/lps/run_lps_parity.sh` compares only which calls are analyzed, and counts the
//! estimates that differ, since the Rust version computes them differently on purpose.
//!
//! Usage: `cargo run --release --example lps_parity -- <dump.txt>`

use std::io::{BufRead, BufReader, BufWriter, Write as _};

use ehunter::genotyping::repeat_genotype::RepeatGenotype;
use ehunter::locus::longest_pure_segments::{
    estimate_longest_pure_segments, InterruptingIndel, PartsOfAlleleMissingFromConsensus,
};
use ehunter::locus::motif_composition::{MotifComposition, MotifCompositionCounts};

type Error = Box<dyn std::error::Error>;

#[derive(Default)]
struct LpsRecord {
    id: String,
    motif_size: i32,
    num_alleles: i32,
    short_allele: i32,
    short_ci: (i32, i32),
    long_allele: i32,
    long_ci: (i32, i32),
    read_length: i32,
    is_fast_path_call: bool,
    consensuses: Vec<String>,
    read_support: Vec<String>,
    parts_missing: Vec<PartsOfAlleleMissingFromConsensus>,
    composition: MotifComposition,
}

/// The items of a comma-separated list (none for an empty field)
fn list(text: &str) -> impl Iterator<Item = &str> {
    text.split(',').filter(|item| !item.is_empty())
}

fn ints(text: &str) -> Result<Vec<i32>, Error> {
    list(text).map(|item| Ok(item.parse()?)).collect()
}

fn group<'a>(composition: &'a mut MotifComposition, index: &str) -> &'a mut MotifCompositionCounts {
    match index {
        "0" => &mut composition.locus,
        "1" => &mut composition.allele1,
        _ => &mut composition.allele2,
    }
}

/// Fills the record from one dump line; true at the end of the record
fn read_line(record: &mut LpsRecord, line: &str) -> Result<bool, Error> {
    let fields: Vec<&str> = line.split('\t').collect();
    match fields[0] {
        "L" => {
            *record = LpsRecord {
                id: fields[1].to_string(),
                motif_size: fields[2].parse()?,
                num_alleles: fields[3].parse()?,
                short_allele: fields[4].parse()?,
                short_ci: (fields[5].parse()?, fields[6].parse()?),
                long_allele: fields[7].parse()?,
                long_ci: (fields[8].parse()?, fields[9].parse()?),
                read_length: fields[10].parse()?,
                is_fast_path_call: fields[11] == "1",
                ..LpsRecord::default()
            };
        }
        "A" => {
            record.consensuses.push(fields[1].to_string());
            record.read_support.push(fields[2].to_string());
            let interrupting_indels = list(fields[7])
                .map(|indel| {
                    let values = ints(&indel.replace(':', ","))?;
                    Ok(InterruptingIndel {
                        leftmost_pos: values[0],
                        rightmost_pos: values[1],
                        deleted_length: values[2],
                    })
                })
                .collect::<Result<_, Error>>()?;
            record
                .parts_missing
                .push(PartsOfAlleleMissingFromConsensus {
                    units_missing_at_the_left_edge: fields[3].parse()?,
                    units_missing_at_the_right_edge: fields[4].parse()?,
                    units_missing_at_the_left_edge_that_continue_the_period: fields[5].parse()?,
                    units_missing_at_the_right_edge_that_continue_the_period: fields[6].parse()?,
                    interrupting_indels,
                });
        }
        "P" => {
            record.composition.motifs = list(fields[1]).map(str::to_string).collect();
            record.composition.has_allele_blocks = fields[2] == "1";
        }
        "g" => {
            let counts = group(&mut record.composition, fields[1]);
            for item in list(fields[2]) {
                let values = ints(&item.replace(':', ","))?;
                counts.motifs.insert(values[0], (values[1], values[2]));
            }
            for item in list(fields[3]) {
                let values = ints(&item.replace([':', '-'], ","))?;
                counts
                    .motif_pairs
                    .insert((values[0], values[1]), (values[2], values[3]));
            }
            for item in list(fields[4]) {
                let values = ints(&item.replace(':', ","))?;
                counts.pairs_into_gap.insert(values[0], values[1]);
            }
            counts.has_unincorporated_boundary_insertions = fields[5] == "1";
        }
        "e" => {
            let evidence = group(&mut record.composition, fields[1])
                .read_run_evidence
                .entry(fields[2].parse()?)
                .or_default();
            evidence.total_reads_in_group = fields[3].parse()?;
            evidence.total_spanning_reads_in_group = fields[4].parse()?;
            evidence.max_run_per_read = ints(fields[5])?;
            evidence.spanning_max_run_per_read = ints(fields[6])?;
            evidence.max_truncated_run_per_read = ints(fields[7])?;
        }
        "E" => return Ok(true),
        kind => return Err(format!("unknown line kind {kind}").into()),
    }
    Ok(false)
}

fn genotype_of(record: &LpsRecord) -> Result<RepeatGenotype, Error> {
    let sizes = if record.num_alleles == 1 {
        vec![record.short_allele]
    } else {
        vec![record.short_allele, record.long_allele]
    };
    let mut genotype = RepeatGenotype::new(record.motif_size, &sizes)?;
    genotype.set_short_allele_size_in_units_ci(record.short_ci.0, record.short_ci.1);
    genotype.set_long_allele_size_in_units_ci(record.long_ci.0, record.long_ci.1);
    Ok(genotype)
}

fn analyze_record(out: &mut impl std::io::Write, record: &LpsRecord) -> Result<(), Error> {
    let genotype = genotype_of(record)?;
    for is_fast_path_call in [record.is_fast_path_call, !record.is_fast_path_call] {
        let segments = estimate_longest_pure_segments(
            &record.consensuses,
            &record.read_support,
            &record.parts_missing,
            &record.composition,
            &genotype,
            record.read_length,
            is_fast_path_call,
        );
        writeln!(
            out,
            "l\t{}\t{}\t{}",
            record.id,
            u8::from(is_fast_path_call),
            segments.len()
        )?;
        for motif_segments in &segments {
            let lps: Vec<String> = motif_segments
                .alleles
                .iter()
                .map(|segment| segment.lps.map_or(".".to_string(), |lps| lps.to_string()))
                .collect();
            let ranges: Vec<String> = motif_segments
                .alleles
                .iter()
                .map(|segment| format!("{}-{}", segment.lowest_lps, segment.highest_lps))
                .collect();
            writeln!(
                out,
                "s\t{}\t{}\t{}",
                motif_segments.motif,
                lps.join("/"),
                ranges.join("/")
            )?;
        }
    }
    Ok(())
}

fn main() -> Result<(), Error> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 2 {
        return Err("usage: lps_parity <dump.txt>".into());
    }
    let input = BufReader::new(std::fs::File::open(&args[1])?);
    let mut out = BufWriter::new(std::io::stdout().lock());
    let mut record = LpsRecord::default();
    for line in input.lines() {
        if read_line(&mut record, &line?)? {
            analyze_record(&mut out, &record)?;
        }
    }
    out.flush()?;
    Ok(())
}
