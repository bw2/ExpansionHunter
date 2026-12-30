//! The dump types, parsers and encoders shared by the parity examples that read a dump of loci written by a C++ harness:
//! `locus_parity`, `reviewer_locus_parity` and, for reads, graphs and alignments, `alignment_parity`. Each includes it
//! with `mod parity_common;` (Cargo builds no example from a subdirectory without a main.rs).

// Each example uses only part of this module
#![allow(dead_code)]

use std::io::{BufRead, BufReader};

use ehunter::catalog::locus_description::{
    PlotReadVisualization, PlotThresholdAppliedTo, PlotThresholdComparisonOp,
};
use ehunter::core::common::{AlleleCount, ChromType, Sex};
use ehunter::core::count_table::CountTable;
use ehunter::core::genomic_region::GenomicRegion;
use ehunter::core::params::{GenotyperParameters, HeuristicParameters};
use ehunter::core::read::{MateNumber, Read, ReadId};
use ehunter::genotyping::allele_checker::AlleleCheckSummary;
use ehunter::genotyping::repeat_genotype::RepeatGenotype;
use ehunter::genotyping::small_variant_genotype::{AlleleType, SmallVariantGenotype};
use ehunter::locus::locus_analyzer::{
    GenotypingSettings, LocusAnalyzer, LocusFragment, LocusReadSet, ReviewerOutputs,
};
use ehunter::locus::locus_findings::LocusFindings;
use ehunter::locus::locus_specification::{LocusSpecification, PlotPolicy};
use ehunter::locus::variant_findings::{GenotypeFilter, VariantFindings};
use ehunter::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};
use graphtools::test_support::{from_hex_bits, hex_bits};
use graphtools::{Graph, GraphAlignment, NodeId, PinnedDagAligner};

pub struct DumpRead {
    pub mate_number: i32,
    pub is_reversed: bool,
    pub bases: String,
}

pub struct DumpFragment {
    pub id: String,
    pub reads: Vec<DumpRead>,
}

pub struct DumpVariant {
    pub id: String,
    pub is_repeat: bool,
    pub subtype: VariantSubtype,
    pub nodes: Vec<NodeId>,
    pub ref_node: Option<NodeId>,
}

pub struct DumpLocus {
    pub id: String,
    pub chrom_type: ChromType,
    pub min_locus_coverage: f64,
    pub error_rate: f64,
    pub likelihood_ratio_threshold: f64,
    pub min_breakpoint_spanning_reads: i32,
    pub discovery_variant_index: Option<usize>,
    pub rfc1: bool,
    /// The reference base before the right flank: 'N', the specification's default, where the dump has none
    pub base_before_right_flank: u8,
    pub node_seqs: Vec<String>,
    pub edges: Vec<(NodeId, NodeId)>,
    pub node_regions: Vec<GenomicRegion>,
    pub plot_conditions: Vec<PlotReadVisualization>,
    pub variants: Vec<DumpVariant>,
    pub fragments: Vec<DumpFragment>,
    pub discovered_pairs: Option<Vec<DumpFragment>>,
    pub synthetic_pairs: Vec<DumpFragment>,
}

pub fn reads_from(fields: &[&str]) -> Vec<DumpRead> {
    fields
        .chunks_exact(3)
        .map(|read| DumpRead {
            mate_number: read[0].parse().unwrap(),
            is_reversed: read[1] == "1",
            bases: read[2].to_string(),
        })
        .collect()
}

const OP_CODES: [(&str, PlotThresholdComparisonOp); 6] = [
    ("lt", PlotThresholdComparisonOp::LessThan),
    ("le", PlotThresholdComparisonOp::LessThanOrEqual),
    ("eq", PlotThresholdComparisonOp::Equal),
    ("ne", PlotThresholdComparisonOp::NotEqual),
    ("ge", PlotThresholdComparisonOp::GreaterThanOrEqual),
    ("gt", PlotThresholdComparisonOp::GreaterThan),
];

/// [`build_spec`] sets the condition's `apply_to`.
fn parse_condition(fields: &[&str]) -> PlotReadVisualization {
    PlotReadVisualization {
        applied_to: if fields[0] == "S" {
            PlotThresholdAppliedTo::ShortAllele
        } else {
            PlotThresholdAppliedTo::LongAllele
        },
        op: OP_CODES
            .iter()
            .find(|(code, _)| *code == fields[1])
            .unwrap_or_else(|| panic!("bad plot condition operator {}", fields[1]))
            .1,
        threshold: fields[2].parse().unwrap(),
        apply_to: Vec::new(),
    }
}

fn parse_subtype(text: &str) -> VariantSubtype {
    [
        VariantSubtype::CommonRepeat,
        VariantSubtype::Insertion,
        VariantSubtype::Deletion,
        VariantSubtype::Swap,
        VariantSubtype::Smn,
    ]
    .into_iter()
    .find(|subtype| subtype.to_string() == text)
    .unwrap_or_else(|| panic!("bad subtype {text}"))
}

/// Which list the `P` lines go to: the discovered pairs or the synthetic ones
enum PairList {
    Discovered,
    Synthetic,
}

/// Reads a dump written by the harness's `dump` or `random` mode. The fields of an L line after the RFC1 flag differ
/// between the harnesses; `read_locus_tail` reads them into the locus.
pub fn read_dump(path: &str, read_locus_tail: fn(&[&str], &mut DumpLocus)) -> Vec<DumpLocus> {
    let file =
        std::fs::File::open(path).unwrap_or_else(|error| panic!("cannot open {path}: {error}"));
    let mut loci: Vec<DumpLocus> = Vec::new();
    let mut pair_list = PairList::Synthetic;
    for line in BufReader::new(file).lines() {
        let line = line.unwrap();
        let fields: Vec<&str> = line.split('\t').collect();
        if fields[0] == "L" {
            let mut locus = DumpLocus {
                id: fields[1].to_string(),
                chrom_type: match fields[2] {
                    "X" => ChromType::X,
                    "Y" => ChromType::Y,
                    "A" => ChromType::Autosome,
                    _ => ChromType::PseudoautosomalRegion,
                },
                min_locus_coverage: from_hex_bits(fields[3]).unwrap(),
                error_rate: from_hex_bits(fields[4]).unwrap(),
                likelihood_ratio_threshold: from_hex_bits(fields[5]).unwrap(),
                min_breakpoint_spanning_reads: fields[6].parse().unwrap(),
                discovery_variant_index: (fields[7] != "-").then(|| fields[7].parse().unwrap()),
                rfc1: fields[8] == "1",
                base_before_right_flank: b'N',
                node_seqs: Vec::new(),
                edges: Vec::new(),
                node_regions: Vec::new(),
                plot_conditions: Vec::new(),
                variants: Vec::new(),
                fragments: Vec::new(),
                discovered_pairs: None,
                synthetic_pairs: Vec::new(),
            };
            read_locus_tail(&fields[9..], &mut locus);
            loci.push(locus);
            continue;
        }
        let locus = loci.last_mut().unwrap();
        match fields[0] {
            "" => {}
            "N" => locus
                .node_seqs
                .push(fields.get(1).unwrap_or(&"").to_string()),
            "E" => locus
                .edges
                .push((fields[1].parse().unwrap(), fields[2].parse().unwrap())),
            "G" => locus.node_regions.push(GenomicRegion::new(
                fields[1].parse().unwrap(),
                fields[2].parse().unwrap(),
                fields[3].parse().unwrap(),
            )),
            "C" => locus.plot_conditions.push(parse_condition(&fields[1..])),
            "V" => locus.variants.push(DumpVariant {
                id: fields[1].to_string(),
                is_repeat: fields[2] == "R",
                subtype: parse_subtype(fields[3]),
                nodes: fields[4]
                    .split(',')
                    .map(|node| node.parse().unwrap())
                    .collect(),
                ref_node: (fields[5] != "-").then(|| fields[5].parse().unwrap()),
            }),
            "F" => locus.fragments.push(DumpFragment {
                id: fields[1].to_string(),
                reads: reads_from(&fields[2..]),
            }),
            "D" => {
                locus.discovered_pairs = Some(Vec::new());
                pair_list = PairList::Discovered;
            }
            "Y" => pair_list = PairList::Synthetic,
            "P" => {
                let pair = DumpFragment {
                    id: fields[1].to_string(),
                    reads: reads_from(&fields[2..]),
                };
                match pair_list {
                    PairList::Discovered => locus.discovered_pairs.as_mut().unwrap().push(pair),
                    PairList::Synthetic => locus.synthetic_pairs.push(pair),
                }
            }
            _ => panic!("bad dump line: {line}"),
        }
    }
    loci
}

#[derive(Clone, Copy)]
pub enum Discovery {
    AsIs,
    NotRun,
    Forced,
}

pub struct Config {
    pub sex: Sex,
    pub is_optimized_streaming: bool,
    pub discovery: Discovery,
    pub plot_policy: PlotPolicy,
    pub reviewer_outputs: ReviewerOutputs,
}

/// Parses a comma-separated list of the sex (female|male), the optimized-streaming tract cap (os0|os1), discovery
/// (asis|none|forced, which runs it for the locus's first repeat), the plot policy (catalog|all|noplots) and the
/// REViewer outputs: the compact read visualization alone (crv0|crv1), or all of them as
/// o<AQM><consensus><flanking variants><CompressedReadViz> bits (e.g. o1111). Unlisted items default to female, os0,
/// asis, noplots and no REViewer outputs.
pub fn parse_config(text: &str) -> Config {
    let mut config = Config {
        sex: Sex::Female,
        is_optimized_streaming: false,
        discovery: Discovery::AsIs,
        plot_policy: PlotPolicy::None,
        reviewer_outputs: ReviewerOutputs {
            allele_quality_metrics: false,
            consensus_sequences: false,
            flanking_variants: false,
            compressed_read_viz: false,
        },
    };
    for item in text.split(',') {
        match item {
            "female" => config.sex = Sex::Female,
            "male" => config.sex = Sex::Male,
            "os0" | "os1" => config.is_optimized_streaming = item == "os1",
            "asis" => config.discovery = Discovery::AsIs,
            "none" => config.discovery = Discovery::NotRun,
            "forced" => config.discovery = Discovery::Forced,
            "catalog" => config.plot_policy = PlotPolicy::Conditional,
            "all" => config.plot_policy = PlotPolicy::All,
            "noplots" => config.plot_policy = PlotPolicy::None,
            "crv0" | "crv1" => config.reviewer_outputs.compressed_read_viz = item == "crv1",
            _ if item.len() == 5 && item.starts_with('o') => {
                let bit = |index: usize| item.as_bytes()[index] == b'1';
                config.reviewer_outputs = ReviewerOutputs {
                    allele_quality_metrics: bit(1),
                    consensus_sequences: bit(2),
                    flanking_variants: bit(3),
                    compressed_read_viz: bit(4),
                };
            }
            _ => panic!("bad config item {item}"),
        }
    }
    config
}

pub fn make_read(fragment_id: &str, read: &DumpRead) -> Read {
    let mate_number = if read.mate_number == 1 {
        MateNumber::FirstMate
    } else {
        MateNumber::SecondMate
    };
    Read::new(
        ReadId::new(fragment_id.to_string(), mate_number).unwrap(),
        read.bases.clone(),
        read.is_reversed,
    )
    .unwrap()
}

fn make_pairs(pairs: &[DumpFragment]) -> Vec<(Read, Read)> {
    pairs
        .iter()
        .map(|pair| {
            (
                make_read(&pair.id, &pair.reads[0]),
                make_read(&pair.id, &pair.reads[1]),
            )
        })
        .collect()
}

pub fn build_graph(
    id: &str,
    node_seqs: &[String],
    edges: &[(NodeId, NodeId)],
) -> graphtools::Result<Graph> {
    let mut graph = Graph::new(node_seqs.len(), id);
    for (node, sequence) in node_seqs.iter().enumerate() {
        graph.set_node_seq(node as NodeId, sequence)?;
    }
    for &(source, sink) in edges {
        graph.add_edge(source, sink)?;
    }
    Ok(graph)
}

pub fn build_spec(locus: &DumpLocus, config: &Config) -> ehunter::Result<LocusSpecification> {
    let graph = build_graph(&locus.id, &locus.node_seqs, &locus.edges)?;
    let mut params = GenotyperParameters::new(locus.min_locus_coverage);
    params.error_rate = locus.error_rate;
    params.likelihood_ratio_threshold = locus.likelihood_ratio_threshold;
    params.min_breakpoint_spanning_reads = locus.min_breakpoint_spanning_reads;
    params.is_optimized_streaming_mode = config.is_optimized_streaming;
    let first_repeat_index = locus.variants.iter().position(|variant| variant.is_repeat);
    let mut plot_conditions = locus.plot_conditions.clone();
    for condition in &mut plot_conditions {
        // C++ checks the first repeat
        condition.apply_to = (0..locus.variants.len())
            .map(|index| Some(index) == first_repeat_index)
            .collect();
    }
    let mut spec = LocusSpecification::new(
        locus.id.clone(),
        locus.chrom_type,
        Vec::new(),
        graph,
        locus.node_regions.clone(),
        params,
        locus.rfc1,
        plot_conditions,
        None,
        Vec::new(),
    );
    for variant in &locus.variants {
        let variant_type = if variant.is_repeat {
            VariantType::Repeat
        } else {
            VariantType::SmallVariant
        };
        spec.add_variant_specification(
            variant.id.clone(),
            VariantClassification::new(variant_type, variant.subtype),
            GenomicRegion::new(0, 0, 1),
            variant.nodes.clone(),
            variant.ref_node,
            -1.0,
        )?;
    }
    spec.set_offtarget_variant_index(match config.discovery {
        Discovery::AsIs => locus.discovery_variant_index,
        Discovery::NotRun => None,
        Discovery::Forced => first_repeat_index,
    });
    spec.set_reference_base_before_right_flank(locus.base_before_right_flank);
    spec.set_plot_policy(config.plot_policy);
    Ok(spec)
}

/// Builds the locus's analyzer and gives it the locus's reads as seeking mode does, with the discovered pairs set before
/// the reads
pub fn process_reads<'a>(
    spec: &'a LocusSpecification,
    locus: &DumpLocus,
    config: &Config,
    heuristics: &'a HeuristicParameters,
    output_prefix: &'a str,
    dag_aligner: &mut PinnedDagAligner,
) -> ehunter::Result<LocusAnalyzer<'a>> {
    let settings = GenotypingSettings {
        sample_sex: config.sex,
        heuristics,
        reviewer_outputs: config.reviewer_outputs,
        output_prefix,
        bamlet_output: false,
    };
    let mut analyzer = LocusAnalyzer::new(spec, settings)?;
    let discovered_pairs = match config.discovery {
        Discovery::AsIs => locus.discovered_pairs.as_deref().map(make_pairs),
        Discovery::NotRun => None,
        // At a locus without a repeat there is no discovery to give them to
        Discovery::Forced => analyzer
            .offtarget_irr_pair_finder()
            .map(|_| make_pairs(&locus.synthetic_pairs)),
    };
    let read_set = LocusReadSet::new(
        locus
            .fragments
            .iter()
            .map(|fragment| LocusFragment {
                read: make_read(&fragment.id, &fragment.reads[0]),
                mate: fragment
                    .reads
                    .get(1)
                    .map(|mate| make_read(&fragment.id, mate)),
            })
            .collect(),
    );
    analyzer.process_read_set(read_set, discovered_pairs, dag_aligner)?;
    Ok(analyzer)
}

pub fn encode_counts(counts: &CountTable) -> String {
    let encoding = counts
        .iter()
        .map(|(element, count)| format!("{element}:{count}"))
        .collect::<Vec<_>>()
        .join(",");
    if encoding.is_empty() {
        "-".to_string()
    } else {
        encoding
    }
}

pub fn encode_alignment(alignment: &GraphAlignment) -> String {
    format!(
        "{}\t{}",
        alignment.path().encode(),
        alignment.generate_cigar()
    )
}

fn encode_repeat_genotype(genotype: &Option<RepeatGenotype>) -> String {
    let Some(genotype) = genotype else {
        return "-".to_string();
    };
    let short_ci = genotype.short_allele_size_in_units_ci();
    let mut encoding = format!(
        "{}:{}:{}({}-{})",
        genotype.repeat_unit_len(),
        genotype.num_alleles(),
        genotype.short_allele_size_in_units(),
        short_ci.start,
        short_ci.end
    );
    if genotype.num_alleles() == 2 {
        let long_ci = genotype.long_allele_size_in_units_ci();
        encoding += &format!(
            "/{}({}-{})",
            genotype.long_allele_size_in_units(),
            long_ci.start,
            long_ci.end
        );
    }
    encoding
}

fn encode_small_genotype(genotype: &Option<SmallVariantGenotype>) -> String {
    let Some(genotype) = genotype else {
        return "-".to_string();
    };
    let allele = |allele_type| match allele_type {
        AlleleType::Ref => "R",
        AlleleType::Alt => "A",
    };
    if matches!(genotype, SmallVariantGenotype::Haploid(_)) {
        allele(genotype.first_allele_type()).to_string()
    } else {
        format!(
            "{}{}",
            allele(genotype.first_allele_type()),
            allele(genotype.second_allele_type())
        )
    }
}

fn encode_status(summary: &AlleleCheckSummary) -> String {
    format!(
        "{}\t{}",
        summary.status,
        hex_bits(summary.log_likelihood_ratio)
    )
}

fn allele_count(allele_count: AlleleCount) -> i32 {
    allele_count as i32
}

fn filter(genotype_filter: GenotypeFilter) -> u32 {
    match genotype_filter {
        GenotypeFilter::Pass => 0,
        GenotypeFilter::LowDepth => 1,
    }
}

/// The locus statistics and each variant's findings, as the harnesses' `printFindings` prints them
pub fn print_findings(out: &mut String, spec: &LocusSpecification, findings: &LocusFindings) {
    let stats = &findings.stats;
    out.push_str(&format!(
        "S\t{}\t{}\t{}\t{}\n",
        allele_count(stats.allele_count()),
        stats.mean_read_length(),
        stats.mean_frag_length(),
        hex_bits(stats.depth())
    ));
    for variant_spec in spec.variant_specs() {
        match findings.findings_for_each_variant.get(variant_spec.id()) {
            None => out.push_str(&format!("M\t{}\n", variant_spec.id())),
            Some(VariantFindings::Repeat(repeat)) => out.push_str(&format!(
                "R\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                variant_spec.id(),
                allele_count(repeat.allele_count),
                filter(repeat.genotype_filter),
                encode_counts(&repeat.counts_of_spanning_reads),
                encode_counts(&repeat.counts_of_flanking_reads),
                encode_counts(&repeat.counts_of_inrepeat_reads),
                encode_repeat_genotype(&repeat.genotype),
                repeat
                    .count_of_offtarget_read_pairs
                    .map_or("-".to_string(), |count| count.to_string()),
                encode_repeat_genotype(&repeat.genotype_with_offtarget_reads)
            )),
            Some(VariantFindings::Small(small)) => out.push_str(&format!(
                "V\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                variant_spec.id(),
                allele_count(small.allele_count),
                filter(small.genotype_filter),
                small.num_ref_reads,
                small.num_alt_reads,
                encode_status(&small.ref_allele_presence_status),
                encode_status(&small.alt_allele_presence_status),
                encode_small_genotype(&small.genotype)
            )),
        }
    }
}
