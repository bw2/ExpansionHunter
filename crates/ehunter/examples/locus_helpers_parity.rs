//! Differential check of the Rust port (self-contained locus helpers and REViewer helpers) against the C++ oracle.
//!
//! Generates pseudo-random inputs from a seed with splitmix64 and prints the port's outputs, one line per case, in
//! the format of the C++ harness that links the oracle library and mirrors this generator draw for draw
//! (`tests/compare_with_cpp/parity/locus_helpers/locus_helpers_harness.cpp`;
//! `tests/compare_with_cpp/parity/locus_helpers/run_locus_helpers_parity.sh` builds and runs both). The two outputs
//! must be identical; doubles are printed as their bit patterns. For `strand` that holds for the harness built with
//! htslib's `kf_betai` compiled without fused multiply-adds. The `libhts` that the oracle links has them, which changes
//! the last bits, so the runner compares the oracle's own values separately, rounded to 3 decimals.
//!
//! Usage: `cargo run --release --example locus_helpers_parity -- <component> <seed> <num_cases>` with component
//! `strand` (strand-bias phred), `consensus` (PositionVotes, AlleleConsensus), `plot` (shouldPlotReadVisualization),
//! `tract` (RepeatTractEdges), `irr` (alignment to the repeat node, IrrPairFinder), `discovery` (off-target region
//! building and the read cap) or `buffer` (AlignmentBuffer).

use std::collections::BTreeMap;
use std::fmt::Write;

use ehunter::catalog::locus_description::{
    PlotReadVisualization, PlotThresholdAppliedTo, PlotThresholdComparisonOp,
};
use ehunter::core::common::ChromType;
use ehunter::core::genomic_region::GenomicRegion;
use ehunter::core::params::GenotyperParameters;
use ehunter::genotyping::repeat_genotype::RepeatGenotype;
use ehunter::locus::alignment_buffer::{AlignedFragment, AlignmentBuffer};
use ehunter::locus::irr_pair_finder::{align_to_repeat_node, IrrPairFinder, RepeatNodeAlignment};
use ehunter::locus::locus_specification::{LocusSpecification, PlotPolicy};
use ehunter::locus::longest_pure_segments::InterruptingIndel;
use ehunter::locus::offtarget_region_discovery::{
    build_discovered_regions, max_reads_in_discovered_region,
};
use ehunter::locus::repeat_tract_edges::RepeatTractEdges;
use ehunter::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};
use ehunter::reviewer::consensus::{AlleleConsensus, PositionVotes, ReadExtent};
use ehunter::reviewer::metrics::compute_strand_bias_binomial_phred;
use ehunter::reviewer::workflow::should_plot_read_visualization;
use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
use graphtools::graphutils::sequence_operations::reverse_complement;
use graphtools::test_support::{
    case_seed, hex_bits, make_graph, make_str_graph, power_of_ten, Rng,
};

fn run_strand(seed: u64, num_cases: u64) {
    for forward in 0..=2000 {
        for reverse in 0..=2000 {
            println!(
                "g {forward} {reverse} {}",
                hex_bits(compute_strand_bias_binomial_phred(forward, reverse))
            );
        }
    }
    for case_index in 0..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let (mut forward, mut reverse) = match rng.int32(0, 3) {
            0 => {
                let forward = rng.int32(0, 1_000_000);
                (forward, rng.int32(0, 1_000_000))
            }
            1 => {
                let n = rng.int32(0, 1_000_000);
                let forward = rng.int32(0, i64::from(n));
                (forward, n - forward)
            }
            2 => {
                let half = rng.int32(0, 1_000_000);
                (half, half + rng.int32(0, 4000))
            }
            _ => {
                let forward = rng.int32(0, 1 << 30);
                (forward, rng.int32(0, 50))
            }
        };
        if rng.int32(0, 1) == 1 {
            std::mem::swap(&mut forward, &mut reverse);
        }
        println!(
            "r {forward} {reverse} {}",
            hex_bits(compute_strand_bias_binomial_phred(forward, reverse))
        );
    }
}

fn votes_string(votes: &PositionVotes) -> String {
    let mut out = String::new();
    for weight in votes.weights {
        write!(out, "{},", hex_bits(weight)).unwrap();
    }
    for count in votes.counts {
        write!(out, "{count},").unwrap();
    }
    write!(
        out,
        "{},{},{},{},{}",
        votes.coverage,
        char::from(votes.consensus_base()),
        votes.consensus_base_count(),
        hex_bits(votes.total_weight()),
        i32::from(votes.has_votes())
    )
    .unwrap();
    out
}

fn run_consensus(seed: u64, num_cases: u64) {
    for case_index in 0..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let mut votes = PositionVotes::default();
        let num_votes = rng.int32(0, 25);
        let weight_mode = rng.int32(0, 3);
        for _ in 0..num_votes {
            let base = rng.pick(b"ACGTacgtNX-n");
            let weight = match weight_mode {
                1 => rng.unif(),
                2 => f64::from(rng.int32(0, 3)) * 0.5,
                3 => rng.unif() * 4.0 - 2.0,
                _ => 0.99,
            };
            votes.add_vote(base, weight);
        }

        let repeat_length = rng.int32(0, 30);
        let mut consensus = AlleleConsensus {
            repeat_length,
            positions: vec![None; repeat_length as usize],
            ..Default::default()
        };
        for position in &mut consensus.positions {
            let kind = rng.int32(0, 3);
            if kind == 0 {
                continue;
            }
            let position_votes = position.insert(PositionVotes::default());
            if kind == 1 {
                continue;
            }
            let num_position_votes = rng.int32(1, 12);
            for _ in 0..num_position_votes {
                let base = rng.pick(b"ACGTacgtN");
                let weight = if rng.int32(0, 1) == 0 {
                    0.99
                } else {
                    f64::from(rng.int32(1, 4)) * 0.25
                };
                position_votes.add_vote(base, weight);
            }
        }
        let num_reads = rng.int32(0, 8);
        for _ in 0..num_reads {
            let first_pos = rng.int32(0, 25);
            let last_pos = rng.int32(i64::from(first_pos) - 2, i64::from(first_pos) + 30);
            let mut extent = ReadExtent {
                first_pos,
                last_pos,
                interrupting_indels: Vec::new(),
            };
            let num_indels = rng.int32(0, 3);
            for _ in 0..num_indels {
                let deleted_length = rng.int32(0, 2);
                let leftmost_pos = rng.int32(1, 12);
                let rightmost_pos = if rng.int32(0, 9) == 0 {
                    rng.int32(i64::from(leftmost_pos), i64::from(leftmost_pos) + 3)
                } else {
                    leftmost_pos + deleted_length + rng.int32(0, 4)
                };
                extent.interrupting_indels.push(InterruptingIndel {
                    leftmost_pos,
                    rightmost_pos,
                    deleted_length,
                });
            }
            consensus.read_extents.push(extent);
        }
        let min_reads = rng.int32(0, 4);

        let mut indels = String::new();
        for indel in consensus.find_interrupting_indels(min_reads) {
            write!(
                indels,
                "{},{},{};",
                indel.leftmost_pos, indel.rightmost_pos, indel.deleted_length
            )
            .unwrap();
        }
        println!(
            "{case_index} v={} s={} rs={} k={} i={indels}",
            votes_string(&votes),
            consensus,
            consensus.to_read_support_string(),
            consensus.known_positions()
        );
    }
}

const COMPARISON_OPS: [PlotThresholdComparisonOp; 6] = [
    PlotThresholdComparisonOp::LessThan,
    PlotThresholdComparisonOp::LessThanOrEqual,
    PlotThresholdComparisonOp::Equal,
    PlotThresholdComparisonOp::NotEqual,
    PlotThresholdComparisonOp::GreaterThanOrEqual,
    PlotThresholdComparisonOp::GreaterThan,
];

/// C++ checks every condition against the first repeat with a genotype, so each condition's ApplyTo picks that repeat.
/// The result is -1 where there are conditions but no such repeat, since the two programs differ there on purpose: C++
/// uses another genotype or 0, and here no condition is met.
fn run_plot(seed: u64, num_cases: u64) {
    for case_index in 0..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let policy = match rng.int32(0, 5) {
            0 => PlotPolicy::All,
            1 => PlotPolicy::None,
            _ => PlotPolicy::Conditional,
        };
        let num_conditions = rng.int32(0, 3);
        let mut conditions = Vec::new();
        for _ in 0..num_conditions {
            let applied_to = if rng.int32(0, 1) == 0 {
                PlotThresholdAppliedTo::ShortAllele
            } else {
                PlotThresholdAppliedTo::LongAllele
            };
            let op = COMPARISON_OPS[rng.int32(0, 5) as usize];
            conditions.push(PlotReadVisualization {
                applied_to,
                op,
                threshold: rng.int32(-2, 40),
                apply_to: Vec::new(),
            });
        }
        let num_variants = rng.int32(0, 3);
        let mut variants = Vec::new();
        for _ in 0..num_variants {
            let id = format!("V{}", rng.int32(0, 4));
            let variant_type = rng.int32(0, 2);
            let (classification, reference_locus) = if variant_type == 2 {
                (
                    VariantClassification::new(
                        VariantType::SmallVariant,
                        VariantSubtype::Insertion,
                    ),
                    GenomicRegion::new(0, 100, 101),
                )
            } else {
                let subtype = if variant_type == 0 {
                    VariantSubtype::CommonRepeat
                } else {
                    VariantSubtype::RareRepeat
                };
                (
                    VariantClassification::new(VariantType::Repeat, subtype),
                    GenomicRegion::new(0, 100, 130),
                )
            };
            variants.push((id, classification, reference_locus));
        }
        let mut genotypes: BTreeMap<String, RepeatGenotype> = BTreeMap::new();
        for id_index in 0..5 {
            let kind = rng.int32(0, 4);
            if kind == 2 || kind == 3 {
                let num_alleles = rng.int32(1, 2);
                let mut sizes = vec![rng.int32(0, 40)];
                if num_alleles == 2 {
                    let other = rng.int32(0, 40);
                    sizes.push(sizes[0].max(other));
                    sizes[0] = sizes[0].min(other);
                }
                genotypes.insert(
                    format!("V{id_index}"),
                    RepeatGenotype::new(3, &sizes).unwrap(),
                );
            }
        }
        let genotyped_repeats: BTreeMap<&str, &RepeatGenotype> = genotypes
            .iter()
            .map(|(id, genotype)| (id.as_str(), genotype))
            .collect();
        let first_genotyped_repeat = variants.iter().position(|(id, classification, _)| {
            classification.variant_type == VariantType::Repeat
                && genotyped_repeats.contains_key(id.as_str())
        });
        let is_compared = policy != PlotPolicy::Conditional
            || conditions.is_empty()
            || first_genotyped_repeat.is_some();
        for condition in &mut conditions {
            condition.apply_to = (0..variants.len())
                .map(|index| Some(index) == first_genotyped_repeat)
                .collect();
        }
        let mut spec = LocusSpecification::new(
            "LOCUS".to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, 100, 200)],
            make_graph(&["ATTCGA", "CAG", "ATGTCG"], &[]),
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            conditions,
            None,
            Vec::new(),
        );
        spec.set_plot_policy(policy);
        for (id, classification, reference_locus) in &variants {
            spec.add_variant_specification(
                id.clone(),
                *classification,
                *reference_locus,
                vec![1],
                None,
                -1.0,
            )
            .unwrap();
        }
        let result = if is_compared {
            i32::from(should_plot_read_visualization(&spec, &genotyped_repeats))
        } else {
            -1
        };
        println!("{case_index} {result}");
    }
}

/// BAM operation codes drawn for the tract component, weighted toward matches
fn draw_operation(rng: &mut Rng) -> u32 {
    match rng.int32(0, 19) {
        0..=7 => 0,               // M
        8..=10 => 1,              // I
        11..=12 => 2,             // D
        draw => draw as u32 - 10, // N S H P = X B
    }
}

fn run_tract(seed: u64, num_cases: u64) {
    for case_index in 0..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let locus_start = rng.integer(0, 200);
        let locus_end = locus_start + rng.integer(0, 60);
        let motif_size = rng.int32(1, 6);
        let mut edges = RepeatTractEdges::new(locus_start, locus_end, motif_size);
        let mut reference_position = locus_start - rng.integer(0, 60);
        let mut read_position = rng.int32(0, 5);
        let num_operations = rng.int32(1, 12);
        for _ in 0..num_operations {
            let operation = draw_operation(&mut rng);
            let length = if operation == 1 {
                if rng.int32(0, 1) == 0 {
                    motif_size * rng.int32(0, 5)
                } else {
                    rng.int32(1, 20)
                }
            } else {
                rng.int32(0, 40)
            };
            edges.add_operation(operation, length, reference_position, read_position);
            // M D N = X advance the reference; M I S = X the read
            if matches!(operation, 0 | 2 | 3 | 7 | 8) {
                reference_position += i64::from(length);
            }
            if matches!(operation, 0 | 1 | 4 | 7 | 8) {
                read_position += length;
            }
        }
        println!(
            "{case_index} {} {} {} {} {} {} {} {}",
            edges.start,
            edges.reference_position_at_start,
            edges.end,
            i32::from(edges.starts_with_edge_insertion),
            i32::from(edges.ends_with_edge_insertion),
            edges.allele_length,
            edges.whole_motif_inserted_bases_left_of_tract,
            edges.whole_motif_inserted_bases_right_of_tract
        );
    }
}

/// A read of the repeat (with errors, lowercase bases and either strand), or occasionally a random sequence
fn draw_read(rng: &mut Rng, motif: &[u8]) -> String {
    let length = rng.int32(1, 150);
    let mut read = Vec::new();
    if rng.int32(0, 19) == 0 {
        for _ in 0..length {
            read.push(rng.pick(b"ACGTN"));
        }
        return String::from_utf8(read).unwrap();
    }
    let motif_length = motif.len();
    let rotation = rng.int32(0, motif_length as i64 - 1) as usize;
    for i in 0..length as usize {
        let mut base = motif[(rotation + i) % motif_length];
        if !b"ACGT".contains(&base) {
            base = rng.pick(b"ACGT");
        }
        let error = rng.int32(0, 99);
        if error < 5 {
            base = rng.pick(b"ACGTN");
        } else if error < 10 {
            base = base.to_ascii_lowercase();
        }
        read.push(base);
    }
    let read = String::from_utf8(read).unwrap();
    if rng.int32(0, 1) == 0 {
        read
    } else {
        reverse_complement(&read)
    }
}

fn repeat_node_alignment_string(alignment: &RepeatNodeAlignment) -> String {
    format!(
        "{},{},{}",
        i32::from(alignment.is_reverse_complemented),
        alignment.align.path().encode(),
        alignment.align.generate_cigar()
    )
}

fn run_irr(seed: u64, num_cases: u64) {
    for case_index in 0..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let motif_length = rng.int32(1, 8);
        let motif: Vec<u8> = (0..motif_length)
            .map(|_| rng.pick(b"ACGTACGTACGTACGTRYNW"))
            .collect();
        let graph = make_str_graph("ATTCGA", std::str::from_utf8(&motif).unwrap(), "ATGTCG");
        let read = draw_read(&mut rng, &motif);
        let mate = draw_read(&mut rng, &motif);
        let mut target_motif = String::from_utf8(motif.clone()).unwrap();
        if rng.int32(0, 3) == 0 {
            let target_length = rng.int32(1, 6);
            target_motif = (0..target_length)
                .map(|_| char::from(rng.pick(b"ACGT")))
                .collect();
        }
        let finder = IrrPairFinder::new(target_motif);
        println!(
            "{case_index} r={} m={} i={}{}{}",
            repeat_node_alignment_string(&align_to_repeat_node(&graph, 1, &read).unwrap()),
            repeat_node_alignment_string(&align_to_repeat_node(&graph, 1, &mate).unwrap()),
            i32::from(finder.is_inrepeat_read(&read)),
            i32::from(finder.is_inrepeat_read(&mate)),
            i32::from(finder.check(&read, &mate))
        );
    }
}

fn draw_rate(rng: &mut Rng) -> f64 {
    match rng.int32(0, 5) {
        0 => 0.0,
        1 => rng.unif() * 0.5,
        2 => rng.unif() * 1e-4,
        3 => {
            let scale = power_of_ten(rng.integer(-8, 3));
            scale * rng.unif()
        }
        4 => [f64::NAN, f64::INFINITY, -1.0, 1e300][rng.int32(0, 3) as usize],
        _ => rng.unif() * 5.0,
    }
}

fn run_discovery(seed: u64, num_cases: u64) {
    for case_index in 0..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let num_seeds = rng.int32(0, 40);
        let mut seeds = Vec::new();
        for _ in 0..num_seeds {
            let contig = rng.int32(0, 3);
            let start = if rng.int32(0, 1) == 0 {
                rng.integer(0, 1000)
            } else {
                rng.integer(0, 20000)
            };
            seeds.push(GenomicRegion::new(
                contig,
                start,
                start + rng.integer(1, 300),
            ));
        }
        let num_locus_regions = rng.int32(0, 3);
        let mut locus_regions = Vec::new();
        for _ in 0..num_locus_regions {
            let contig = rng.int32(0, 3);
            let start = rng.integer(0, 20000);
            locus_regions.push(GenomicRegion::new(
                contig,
                start,
                start + rng.integer(0, 3000),
            ));
        }
        let mut out = String::new();
        for region in build_discovered_regions(seeds, &locus_regions) {
            write!(
                out,
                "{},{},{},{};",
                region.region.contig_index,
                region.region.start,
                region.region.end,
                region.num_seeds
            )
            .unwrap();
        }
        let rate = draw_rate(&mut rng);
        let region_start = rng.integer(0, 1_000_000);
        let region = GenomicRegion::new(0, region_start, region_start + rng.integer(0, 100_000));
        let read_length = rng.int32(0, 300);
        println!(
            "{case_index} {out} {}",
            max_reads_in_discovered_region(rate, &region, read_length)
        );
    }
}

const BUFFER_CIGARS: [&str; 5] = [
    "0[4M]1[3M]",
    "1[3M]2[4M]",
    "0[4M]1[3M]1[3M]2[4M]",
    "1[2M1X]",
    "0[1M1I3M]1[3M]",
];

fn draw_bases(rng: &mut Rng) -> String {
    let length = rng.int32(0, 10);
    (0..length).map(|_| char::from(rng.pick(b"ACGT"))).collect()
}

fn run_buffer(seed: u64, num_cases: u64) {
    let graph = make_str_graph("ATAT", "CCG", "ATTT");
    for case_index in 0..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let mut buffer = AlignmentBuffer::new();
        let num_inserts = rng.int32(0, 12);
        for _ in 0..num_inserts {
            let fragment_id = format!("f{}", rng.int32(0, 6));
            let read_bases = draw_bases(&mut rng);
            let read_cigar = BUFFER_CIGARS[rng.int32(0, 4) as usize];
            let read_is_forward_strand = rng.int32(0, 1) == 1;
            let mate_bases = draw_bases(&mut rng);
            let mate_cigar = BUFFER_CIGARS[rng.int32(0, 4) as usize];
            let mate_is_forward_strand = rng.int32(0, 1) == 1;
            let is_offtarget_irr_pair = rng.int32(0, 1) == 1;
            buffer.insert_fragment(AlignedFragment {
                fragment_id,
                read_bases,
                read_alignment: decode_graph_alignment(0, read_cigar, &graph).unwrap(),
                read_is_forward_strand,
                mate_bases,
                mate_alignment: decode_graph_alignment(0, mate_cigar, &graph).unwrap(),
                mate_is_forward_strand,
                is_offtarget_irr_pair,
            });
        }
        let mut out = String::new();
        for (fragment_id, fragment) in buffer.fragments() {
            write!(
                out,
                "{fragment_id},{},{},{},{},{},{},{},{};",
                fragment.fragment_id,
                fragment.read_bases,
                fragment.read_alignment.generate_cigar(),
                i32::from(fragment.read_is_forward_strand),
                fragment.mate_bases,
                fragment.mate_alignment.generate_cigar(),
                i32::from(fragment.mate_is_forward_strand),
                i32::from(fragment.is_offtarget_irr_pair)
            )
            .unwrap();
        }
        println!(
            "{case_index} {} {} {out}",
            buffer.len(),
            i32::from(buffer.is_empty())
        );
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!(
            "Usage: {} <strand|consensus|plot|tract|irr|discovery|buffer> <seed> <num_cases>",
            args[0]
        );
        std::process::exit(2);
    }
    let seed: u64 = args[2].parse().expect("numeric seed");
    let num_cases: u64 = args[3].parse().expect("numeric case count");
    match args[1].as_str() {
        "strand" => run_strand(seed, num_cases),
        "consensus" => run_consensus(seed, num_cases),
        "plot" => run_plot(seed, num_cases),
        "tract" => run_tract(seed, num_cases),
        "irr" => run_irr(seed, num_cases),
        "discovery" => run_discovery(seed, num_cases),
        "buffer" => run_buffer(seed, num_cases),
        component => {
            eprintln!("Unknown component {component}");
            std::process::exit(2);
        }
    }
}
