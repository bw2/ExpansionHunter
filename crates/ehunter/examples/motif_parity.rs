//! Differential check of motif composition and the RFC1 motif analysis against the C++ oracle.
//!
//! Reads a dump written by the C++ harness (`tests/compare_with_cpp/parity/motif/motif_harness.cpp`, modes `dump`,
//! `random-motif`, `random-rfc1` and `random-poisson`) and prints the same lines as the harness's `analyze` mode, which
//! `tests/compare_with_cpp/parity/motif/run_motif_parity.sh` compares: for each motif record, the motif composition
//! with and without `only_loci_with_non_ref_motifs` and read-run evidence (every field, including the ones the JSON
//! leaves out) and the validated KnownMotifs; for each RFC1 record, the call and description; for each Poisson record,
//! the upper tail as bits. The script leaves out the counts of each allele and whether there are any, which the Rust
//! version computes differently on purpose.
//!
//! Usage: `cargo run --release --example motif_parity -- <dump.txt>`

use std::io::{BufRead, BufReader, BufWriter, Write as _};

use ehunter::catalog::blueprint::decode_features_from_regex;
use ehunter::catalog::region_graph::make_region_graph;
use ehunter::core::common::AlleleCount;
use ehunter::core::count_table::CountTable;
use ehunter::core::locus_stats::LocusStats;
use ehunter::core::read::{FullRead, FullReadPair, LinearAlignmentStats, MateNumber, Read, ReadId};
use ehunter::genotyping::repeat_genotype::RepeatGenotype;
use ehunter::locus::alignment_buffer::{AlignedFragment, AlignmentBuffer};
use ehunter::locus::locus_findings::LocusFindings;
use ehunter::locus::motif_composition::{
    compute_motif_composition, compute_poisson_upper_tail, validate_known_motifs, MotifComposition,
    MotifCompositionCounts, MotifCompositionLocus,
};
use ehunter::locus::rfc1_motif_analysis::run_rfc1_motif_analysis;
use ehunter::locus::variant_findings::{GenotypeFilter, RepeatFindings, VariantFindings};
use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
use graphtools::test_support::{from_hex_bits, hex_bits};

type Error = Box<dyn std::error::Error>;

#[derive(Default)]
struct MotifRecord {
    id: String,
    locus: MotifCompositionLocus,
    flank_length: i64,
    known_motifs_as_written: Vec<String>,
    num_alleles: i32,
    short_allele: i32,
    long_allele: i32,
    read_pairs: Vec<FullReadPair>,
}

struct Rfc1Fragment {
    fragment_id: String,
    read_bases: String,
    read_start: i32,
    read_cigar: String,
    read_is_forward: bool,
    mate_bases: String,
    mate_start: i32,
    mate_cigar: String,
    mate_is_forward: bool,
}

#[derive(Default)]
struct Rfc1Record {
    id: String,
    left_flank: String,
    right_flank: String,
    num_alleles: i32,
    short_allele: i32,
    long_allele: i32,
    depth: f64,
    mean_read_length: i32,
    fragments: Vec<Rfc1Fragment>,
}

fn join<T: ToString>(values: &[T]) -> String {
    values
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

/// One read of an R line: `-`, or 8 fields (the harness's `parseRead`)
fn parse_read(
    fields: &[&str],
    index: &mut usize,
    fragment_id: &str,
) -> Result<Option<FullRead>, Error> {
    if fields[*index] == "-" {
        *index += 1;
        return Ok(None);
    }
    let field = |offset: usize| fields[*index + offset];
    let mate_number = if field(0) == "1" {
        MateNumber::FirstMate
    } else {
        MateNumber::SecondMate
    };
    let read = Read::new(
        ReadId::new(fragment_id.to_string(), mate_number)?,
        field(2).to_string(),
        field(1) == "1",
    )?;
    let flags: i32 = field(6).parse()?;
    let cigar = if field(7) == "*" {
        Vec::new()
    } else {
        field(7)
            .split(',')
            .map(str::parse::<u32>)
            .collect::<Result<Vec<_>, _>>()?
    };
    let stats = LinearAlignmentStats {
        chrom_id: field(3).parse()?,
        pos: field(4).parse()?,
        mapq: field(5).parse()?,
        is_paired: flags & 1 != 0,
        is_mapped: flags & 2 != 0,
        is_mate_mapped: flags & 4 != 0,
        is_supplementary_alignment: flags & 8 != 0,
        is_secondary_alignment: flags & 16 != 0,
        cigar,
        ..LinearAlignmentStats::default()
    };
    *index += 8;
    Ok(Some(FullRead { r: read, s: stats }))
}

fn print_counts(
    out: &mut impl std::io::Write,
    group: i32,
    counts: &MotifCompositionCounts,
) -> std::io::Result<()> {
    let motifs: Vec<String> = counts
        .motifs
        .iter()
        .map(|(id, (occurrences, reads))| format!("{id}:{occurrences}:{reads}"))
        .collect();
    let pairs: Vec<String> = counts
        .motif_pairs
        .iter()
        .map(|((first, second), (occurrences, reads))| {
            format!("{first}-{second}:{occurrences}:{reads}")
        })
        .collect();
    let gaps: Vec<String> = counts
        .pairs_into_gap
        .iter()
        .map(|(id, count)| format!("{id}:{count}"))
        .collect();
    writeln!(
        out,
        "g\t{group}\t{}\t{}\t{}\t{}",
        join(&motifs),
        join(&pairs),
        join(&gaps),
        u8::from(counts.has_unincorporated_boundary_insertions)
    )?;
    for (id, evidence) in &counts.read_run_evidence {
        writeln!(
            out,
            "e\t{group}\t{id}\t{}\t{}\t{}\t{}\t{}",
            evidence.total_reads_in_group,
            evidence.total_spanning_reads_in_group,
            join(&evidence.max_run_per_read),
            join(&evidence.spanning_max_run_per_read),
            join(&evidence.max_truncated_run_per_read)
        )?;
    }
    Ok(())
}

fn print_composition(
    out: &mut impl std::io::Write,
    id: &str,
    nonref: i32,
    collect: i32,
    composition: &Option<MotifComposition>,
) -> std::io::Result<()> {
    write!(out, "C\t{id}\t{nonref}\t{collect}\t")?;
    let Some(composition) = composition else {
        return writeln!(out, "NONE");
    };
    writeln!(
        out,
        "{}\t{}",
        join(&composition.motifs),
        u8::from(composition.has_allele_blocks)
    )?;
    print_counts(out, 0, &composition.locus)?;
    print_counts(out, 1, &composition.allele1)?;
    print_counts(out, 2, &composition.allele2)
}

fn analyze_motif_record(out: &mut impl std::io::Write, record: &MotifRecord) -> Result<(), Error> {
    let motif_size = record.locus.catalog_motif.len() as i32;
    let validated = validate_known_motifs(&record.known_motifs_as_written, motif_size, &record.id);
    let mut locus = record.locus.clone();
    locus.known_motifs = validated.clone();
    let genotype = match record.num_alleles {
        0 => None,
        1 => Some(RepeatGenotype::new(motif_size, &[record.short_allele])?),
        _ => Some(RepeatGenotype::new(
            motif_size,
            &[record.short_allele, record.long_allele],
        )?),
    };
    let read_pairs: Vec<&FullReadPair> = record.read_pairs.iter().collect();
    for nonref in 0..2 {
        for collect in 0..2 {
            let composition = compute_motif_composition(
                &locus,
                record.flank_length,
                &read_pairs,
                genotype.as_ref(),
                nonref == 1,
                collect == 1,
                None,
                false,
            );
            print_composition(out, &record.id, nonref, collect, &composition)?;
        }
    }
    writeln!(out, "k\t{}\t{}", record.id, join(&validated))?;
    Ok(())
}

fn rfc1_status(record: &Rfc1Record) -> Result<String, Error> {
    let regex = format!("{}(AARRG)*{}", record.left_flank, record.right_flank);
    let graph = make_region_graph(&decode_features_from_regex(&regex)?, "")?;
    let mut buffer = AlignmentBuffer::default();
    for fragment in &record.fragments {
        buffer.insert_fragment(AlignedFragment {
            fragment_id: fragment.fragment_id.clone(),
            read_bases: fragment.read_bases.clone(),
            read_alignment: decode_graph_alignment(
                fragment.read_start,
                &fragment.read_cigar,
                &graph,
            )?,
            read_is_forward_strand: fragment.read_is_forward,
            mate_bases: fragment.mate_bases.clone(),
            mate_alignment: decode_graph_alignment(
                fragment.mate_start,
                &fragment.mate_cigar,
                &graph,
            )?,
            mate_is_forward_strand: fragment.mate_is_forward,
            is_offtarget_irr_pair: false,
        });
    }
    let allele_count = if record.num_alleles == 1 {
        AlleleCount::One
    } else {
        AlleleCount::Two
    };
    let genotype = if record.num_alleles == 1 {
        RepeatGenotype::new(5, &[record.short_allele])?
    } else {
        RepeatGenotype::new(5, &[record.short_allele, record.long_allele])?
    };
    let mut findings = LocusFindings::new(LocusStats::new(
        allele_count,
        record.mean_read_length,
        0,
        record.depth,
    ));
    findings.findings_for_each_variant.insert(
        "RFC1".to_string(),
        VariantFindings::Repeat(Box::new(RepeatFindings::new(
            CountTable::new(),
            CountTable::new(),
            CountTable::new(),
            allele_count,
            Some(genotype),
            GenotypeFilter::Pass,
        ))),
    );
    run_rfc1_motif_analysis(&buffer, &mut findings)?;
    let status = findings.findings_for_each_variant["RFC1"]
        .as_repeat()
        .and_then(|findings| findings.rfc1_status.clone())
        .ok_or("no RFC1 status")?;
    Ok(format!("{}\t{}", status.call.label(), status.description))
}

fn main() -> Result<(), Error> {
    let args: Vec<String> = std::env::args().collect();
    let [_, dump_path] = args.as_slice() else {
        return Err("usage: motif_parity <dump.txt>".into());
    };
    let input = BufReader::new(std::fs::File::open(dump_path)?);
    let mut out = BufWriter::new(std::io::stdout().lock());
    let mut motif_record: Option<MotifRecord> = None;
    let mut rfc1_record: Option<Rfc1Record> = None;
    for line in input.lines() {
        let line = line?;
        let fields: Vec<&str> = line.split('\t').collect();
        match fields[0] {
            "M" => {
                motif_record = Some(MotifRecord {
                    id: fields[1].to_string(),
                    locus: MotifCompositionLocus {
                        contig_index: fields[2].parse()?,
                        locus_start: fields[3].parse()?,
                        locus_end: fields[4].parse()?,
                        catalog_motif: fields[5].to_string(),
                        reference_repeat_sequence: fields[6].to_string(),
                        known_motifs: Vec::new(),
                        left_flank_sequence: fields[7].to_string(),
                        right_flank_sequence: fields[8].to_string(),
                        mean_fragment_length: fields[9].parse()?,
                    },
                    flank_length: fields[10].parse()?,
                    ..MotifRecord::default()
                });
            }
            "K" => {
                let record = motif_record.as_mut().ok_or("K outside a record")?;
                let count: usize = fields[1].parse()?;
                record.known_motifs_as_written = fields[2..2 + count]
                    .iter()
                    .map(|motif| motif.to_string())
                    .collect();
            }
            "G" => {
                let record = motif_record.as_mut().ok_or("G outside a record")?;
                record.num_alleles = fields[1].parse()?;
                record.short_allele = fields[2].parse()?;
                record.long_allele = fields[3].parse()?;
            }
            "R" => {
                let record = motif_record.as_mut().ok_or("R outside a record")?;
                let mut index = 2;
                record.read_pairs.push(FullReadPair {
                    first_mate: parse_read(&fields, &mut index, fields[1])?,
                    second_mate: parse_read(&fields, &mut index, fields[1])?,
                });
            }
            "F" => {
                rfc1_record = Some(Rfc1Record {
                    id: fields[1].to_string(),
                    left_flank: fields[2].to_string(),
                    right_flank: fields[3].to_string(),
                    num_alleles: fields[4].parse()?,
                    short_allele: fields[5].parse()?,
                    long_allele: fields[6].parse()?,
                    depth: from_hex_bits(fields[7])?,
                    mean_read_length: fields[8].parse()?,
                    fragments: Vec::new(),
                });
            }
            "f" => {
                let record = rfc1_record.as_mut().ok_or("f outside a record")?;
                record.fragments.push(Rfc1Fragment {
                    fragment_id: fields[1].to_string(),
                    read_bases: fields[2].to_string(),
                    read_start: fields[3].parse()?,
                    read_cigar: fields[4].to_string(),
                    read_is_forward: fields[5] == "1",
                    mate_bases: fields[6].to_string(),
                    mate_start: fields[7].parse()?,
                    mate_cigar: fields[8].to_string(),
                    mate_is_forward: fields[9] == "1",
                });
            }
            "E" => {
                if let Some(record) = motif_record.take() {
                    analyze_motif_record(&mut out, &record)?;
                }
                if let Some(record) = rfc1_record.take() {
                    match rfc1_status(&record) {
                        Ok(status) => writeln!(out, "r\t{}\t{status}", record.id)?,
                        Err(error) => writeln!(out, "r\t{}\tERR\t{error}", record.id)?,
                    }
                }
            }
            "Q" => {
                let mean = from_hex_bits(fields[1])?;
                let count: i32 = fields[2].parse()?;
                writeln!(
                    out,
                    "q\t{}\t{count}\t{}",
                    fields[1],
                    hex_bits(compute_poisson_upper_tail(mean, count))
                )?;
            }
            other => return Err(format!("unknown dump line kind {other}").into()),
        }
    }
    out.flush()?;
    Ok(())
}
