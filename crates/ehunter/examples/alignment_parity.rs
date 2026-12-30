//! Differential check of the alignment port against the C++ oracle.
//!
//! Reads a dump of loci (graph and variant nodes) and fragments written by the C++ harness
//! (`tests/compare_with_cpp/parity/alignment/alignment_harness.cpp`, modes `dump` and `random`) and prints, per
//! fragment, each read's orientation, all its alignments, their pairwise intersections, its canonical alignment and
//! score, the locally-placed decision, the `LocusAligner` result and the per-variant classification of the final
//! alignments, then per-locus variant statistics: the same lines as the harness's `align` mode, which
//! `tests/compare_with_cpp/parity/alignment/run_alignment_parity.sh` compares byte for byte.
//!
//! Usage: `cargo run --release --example alignment_parity -- <dump.txt>`

mod parity_common;

use std::fmt::Write as _;
use std::io::{BufRead, BufReader, BufWriter, Write as _};

use ehunter::alignment::alignment_filters::check_if_locally_placed_read_pair;
use ehunter::alignment::classifier_of_alignments_to_variant::ClassifierOfAlignmentsToVariant;
use ehunter::alignment::graph_variant_alignment_stats::GraphVariantAlignmentStatsCalculator;
use ehunter::alignment::greedy_alignment_intersector::intersect_alignments;
use ehunter::alignment::operations_on_alignments::{
    compute_canonical_alignment, score_alignment_to_nonloop_nodes,
};
use ehunter::alignment::orientation_predictor::{OrientationPrediction, OrientationPredictor};
use ehunter::core::params::HeuristicParameters;
use ehunter::locus::locus_aligner::LocusAligner;
use graphtools::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
use graphtools::graphutils::sequence_operations::reverse_complement;
use graphtools::{GappedGraphAligner, Graph, GraphAlignment, NodeId, PinnedDagAligner};
use parity_common::{
    build_graph, encode_alignment, encode_counts, make_read, reads_from, DumpRead,
};

struct DumpFragment {
    id: String,
    reads: Vec<DumpRead>,
}

struct DumpVariant {
    id: String,
    nodes: Vec<NodeId>,
}

#[derive(Default)]
struct DumpLocus {
    id: String,
    node_seqs: Vec<String>,
    edges: Vec<(NodeId, NodeId)>,
    variants: Vec<DumpVariant>,
    fragments: Vec<DumpFragment>,
}

fn read_dump(path: &str) -> Vec<DumpLocus> {
    let file =
        std::fs::File::open(path).unwrap_or_else(|error| panic!("cannot open {path}: {error}"));
    let mut loci: Vec<DumpLocus> = Vec::new();
    for line in BufReader::new(file).lines() {
        let line = line.unwrap();
        let fields: Vec<&str> = line.split('\t').collect();
        let locus = loci.last_mut();
        match fields[0] {
            "" => {}
            "L" => loci.push(DumpLocus {
                id: fields[1].to_string(),
                ..DumpLocus::default()
            }),
            "N" => locus
                .unwrap()
                .node_seqs
                .push(fields.get(1).unwrap_or(&"").to_string()),
            "E" => locus
                .unwrap()
                .edges
                .push((fields[1].parse().unwrap(), fields[2].parse().unwrap())),
            "V" => locus.unwrap().variants.push(DumpVariant {
                id: fields[1].to_string(),
                nodes: fields
                    .get(2)
                    .unwrap_or(&"")
                    .split(',')
                    .filter(|node| !node.is_empty())
                    .map(|node| node.parse().unwrap())
                    .collect(),
            }),
            "F" => locus.unwrap().fragments.push(DumpFragment {
                id: fields[1].to_string(),
                reads: reads_from(&fields[2..]),
            }),
            _ => panic!("bad dump line: {line}"),
        }
    }
    loci
}

fn encode_intersection(result: ehunter::Result<Option<GraphAlignment>>) -> String {
    match result {
        Ok(Some(intersection)) => encode_alignment(&intersection),
        Ok(None) => "-".to_string(),
        Err(error) => format!("ERR\t{error}"),
    }
}

fn encode_classification(
    classifier: &ClassifierOfAlignmentsToVariant,
    stats_calculator: &GraphVariantAlignmentStatsCalculator,
) -> String {
    let stats = stats_calculator.stats();
    format!(
        "{}\t{}\t{}\t{}\t{}\t{}",
        encode_counts(classifier.counts_of_reads_flanking_upstream()),
        encode_counts(classifier.counts_of_reads_flanking_downstream()),
        encode_counts(classifier.counts_of_spanning_reads()),
        classifier.num_bypassing_reads(),
        stats.num_reads_spanning_left_breakpoint,
        stats.num_reads_spanning_right_breakpoint
    )
}

/// The per-read steps of `LocusAligner`, one by one; returns the canonical alignment
fn print_read_steps(
    out: &mut String,
    slot: usize,
    bases: &str,
    graph: &Graph,
    orientation_predictor: &OrientationPredictor,
    aligner: &GappedGraphAligner,
    dag_aligner: &mut PinnedDagAligner,
) -> Option<GraphAlignment> {
    let orientation = orientation_predictor.predict(bases);
    let oriented_bases =
        if orientation == OrientationPrediction::AlignsInReverseComplementOrientation {
            reverse_complement(bases)
        } else {
            bases.to_string()
        };
    writeln!(out, "R\t{slot}\t{orientation}\t{oriented_bases}").unwrap();
    if orientation == OrientationPrediction::DoesNotAlign {
        return None;
    }

    let alignments = match aligner.align(&oriented_bases, dag_aligner) {
        Ok(alignments) => alignments,
        Err(error) => {
            writeln!(out, "A\t{slot}\tERR\t{error}").unwrap();
            return None;
        }
    };
    writeln!(out, "A\t{slot}\t{}", alignments.len()).unwrap();
    for (index, alignment) in alignments.iter().enumerate() {
        writeln!(out, "A\t{slot}\t{index}\t{}", encode_alignment(alignment)).unwrap();
    }
    if alignments.is_empty() {
        return None;
    }

    let num_intersected = alignments.len().min(4);
    for first in 0..num_intersected {
        for second in (0..num_intersected).filter(|&second| second != first) {
            let intersection = intersect_alignments(graph, &alignments[first], &alignments[second]);
            writeln!(
                out,
                "I\t{slot}\t{first}\t{second}\t{}",
                encode_intersection(intersection)
            )
            .unwrap();
        }
    }

    match compute_canonical_alignment(graph, &alignments) {
        Ok(canonical) => {
            writeln!(
                out,
                "C\t{slot}\t{}\t{}",
                encode_alignment(&canonical),
                score_alignment_to_nonloop_nodes(graph, &canonical)
            )
            .unwrap();
            Some(canonical)
        }
        Err(error) => {
            writeln!(out, "C\t{slot}\tERR\t{error}").unwrap();
            None
        }
    }
}

struct LocusTools<'g> {
    locus_aligner: LocusAligner<'g>,
    orientation_predictor: OrientationPredictor,
    aligner: GappedGraphAligner<'g>,
    classifiers: Vec<ClassifierOfAlignmentsToVariant>,
    stats_calculators: Vec<GraphVariantAlignmentStatsCalculator>,
}

fn build_tools<'g>(graph: &'g Graph, locus: &DumpLocus) -> ehunter::Result<LocusTools<'g>> {
    let params = HeuristicParameters::new(1000, 10.0);
    Ok(LocusTools {
        locus_aligner: LocusAligner::new(graph, &params)?,
        orientation_predictor: OrientationPredictor::new(
            graph,
            params.orientation_predictor_kmer_len as usize,
            params.orientation_predictor_min_kmer_count,
        )?,
        aligner: GappedGraphAligner::new(
            graph,
            params.kmer_len_for_alignment as usize,
            params.padding_length as usize,
            params.seed_affix_trim_length as usize,
        )?,
        classifiers: locus
            .variants
            .iter()
            .map(|variant| ClassifierOfAlignmentsToVariant::new(&variant.nodes))
            .collect::<ehunter::Result<_>>()?,
        stats_calculators: locus
            .variants
            .iter()
            .map(|variant| GraphVariantAlignmentStatsCalculator::new(&variant.nodes))
            .collect::<ehunter::Result<_>>()?,
    })
}

fn align_dump_locus(out: &mut String, locus: &DumpLocus, dag_aligner: &mut PinnedDagAligner) {
    write!(out, "L\t{}", locus.id).unwrap();
    let graph = match build_graph(&locus.id, &locus.node_seqs, &locus.edges) {
        Ok(graph) => graph,
        Err(error) => {
            writeln!(out, "\tERR\t{error}").unwrap();
            return;
        }
    };
    let mut tools = match build_tools(&graph, locus) {
        Ok(tools) => tools,
        Err(error) => {
            writeln!(out, "\tERR\t{error}").unwrap();
            return;
        }
    };
    out.push('\n');

    for (fragment_index, fragment) in locus.fragments.iter().enumerate() {
        writeln!(out, "F\t{fragment_index}\t{}", fragment.id).unwrap();

        let canonicals: Vec<Option<GraphAlignment>> = fragment
            .reads
            .iter()
            .enumerate()
            .map(|(slot, read)| {
                print_read_steps(
                    out,
                    slot,
                    &read.bases,
                    &graph,
                    &tools.orientation_predictor,
                    &tools.aligner,
                    dag_aligner,
                )
            })
            .collect();

        let has_mate = fragment.reads.len() == 2;
        if let (true, Some(read_canonical), Some(mate_canonical)) = (
            has_mate,
            &canonicals[0],
            canonicals.get(1).and_then(Option::as_ref),
        ) {
            for (slot, first, second) in [
                (0, read_canonical, mate_canonical),
                (1, mate_canonical, read_canonical),
            ] {
                let intersection = intersect_alignments(&graph, first, second);
                writeln!(out, "X\t{slot}\t{}", encode_intersection(intersection)).unwrap();
            }
        }

        let read_whose_length_sets_min_score = if has_mate && fragment.reads[1].mate_number == 1 {
            &fragment.reads[1]
        } else {
            &fragment.reads[0]
        };
        let num_matching_bases =
            ((read_whose_length_sets_min_score.bases.len() as f64 / 7.5) as i32).max(10);
        let is_locally_placed = check_if_locally_placed_read_pair(
            &graph,
            canonicals[0].as_ref(),
            canonicals.get(1).and_then(Option::as_ref),
            num_matching_bases * LinearAlignmentParameters::default().match_score,
        );
        writeln!(out, "P\t{}", is_locally_placed as i32).unwrap();

        let read = make_read(&fragment.id, &fragment.reads[0]);
        let mate = has_mate.then(|| make_read(&fragment.id, &fragment.reads[1]));
        let aligned_pair = match tools.locus_aligner.align(read, mate, dag_aligner) {
            Ok(aligned_pair) => aligned_pair,
            Err(error) => {
                writeln!(out, "Q\tERR\t{error}").unwrap();
                continue;
            }
        };

        let final_reads = std::iter::once(&aligned_pair.read).chain(aligned_pair.mate.as_ref());
        for (slot, aligned_read) in final_reads.enumerate() {
            let final_alignment = aligned_read.alignment.as_ref();
            writeln!(
                out,
                "Q\t{slot}\t{}\t{}\t{}",
                aligned_read.read.sequence(),
                aligned_read.read.is_reversed() as i32,
                final_alignment.map_or("-".to_string(), encode_alignment)
            )
            .unwrap();
            let Some(final_alignment) = final_alignment else {
                continue;
            };
            for variant in &locus.variants {
                let mut classifier = ClassifierOfAlignmentsToVariant::new(&variant.nodes).unwrap();
                let mut stats_calculator =
                    GraphVariantAlignmentStatsCalculator::new(&variant.nodes).unwrap();
                classifier.classify(final_alignment);
                stats_calculator.inspect(final_alignment);
                writeln!(
                    out,
                    "K\t{slot}\t{}\t{}",
                    variant.id,
                    encode_classification(&classifier, &stats_calculator)
                )
                .unwrap();
            }
        }

        // As the variant analyzers see them: both mates of pairs where both aligned, read then mate
        let mate_alignment = aligned_pair
            .mate
            .as_ref()
            .and_then(|mate| mate.alignment.as_ref());
        if let (Some(read_alignment), Some(mate_alignment)) =
            (&aligned_pair.read.alignment, mate_alignment)
        {
            for (classifier, stats_calculator) in tools
                .classifiers
                .iter_mut()
                .zip(&mut tools.stats_calculators)
            {
                for alignment in [read_alignment, mate_alignment] {
                    classifier.classify(alignment);
                    stats_calculator.inspect(alignment);
                }
            }
        }
    }

    for ((variant, classifier), stats_calculator) in locus
        .variants
        .iter()
        .zip(&tools.classifiers)
        .zip(&tools.stats_calculators)
    {
        writeln!(
            out,
            "V\t{}\t{}",
            variant.id,
            encode_classification(classifier, stats_calculator)
        )
        .unwrap();
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let [_, dump_path] = args.as_slice() else {
        eprintln!("usage: alignment_parity <dump.txt>");
        std::process::exit(2);
    };
    let mut dag_aligner = PinnedDagAligner::new(&LinearAlignmentParameters::default());
    let mut stdout = BufWriter::new(std::io::stdout().lock());
    let mut out = String::new();
    for locus in read_dump(dump_path) {
        out.clear();
        align_dump_locus(&mut out, &locus, &mut dag_aligner);
        stdout.write_all(out.as_bytes()).unwrap();
    }
    stdout.flush().unwrap();
}
