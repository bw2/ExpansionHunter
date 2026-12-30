//! Differential check of the REViewer core port against the C++ oracle.
//!
//! Reads a dump of cases written by the C++ harness (`tests/compare_with_cpp/parity/reviewer/reviewer_harness.cpp`,
//! modes `dump` and `random`): a locus, the genotype of each repeat variant, the mean fragment length, the oracle's top
//! diplotype and the alignment buffer. Runs the REViewer steps the way the C++ workflow calls them (candidate
//! diplotypes, mean fragment length, projection, fragment-length filter, origin assignment, in-repeat pair placement,
//! lane plots and SVG, CompressedReadViz) and prints the same lines as the harness's `run` mode, which
//! `tests/compare_with_cpp/parity/reviewer/run_reviewer_parity.sh` compares byte for byte.
//!
//! Usage: `cargo run --release --example reviewer_parity -- <dump.txt>`

use std::io::{BufRead, BufReader, BufWriter, Write};

use ehunter::core::common::{AlleleCount, ChromType};
use ehunter::core::count_table::CountTable;
use ehunter::core::genomic_region::GenomicRegion;
use ehunter::core::params::GenotyperParameters;
use ehunter::core::read::{MateNumber, Read, ReadId};
use ehunter::genotyping::repeat_genotype::RepeatGenotype;
use ehunter::locus::locus_findings::LocusFindings;
use ehunter::locus::locus_specification::LocusSpecification;
use ehunter::locus::variant_findings::{GenotypeFilter, RepeatFindings, VariantFindings};
use ehunter::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};
use ehunter::reviewer::aligns::{Frag, FragById, FragPathAlign, ReadPathAlign, ReadWithAlign};
use ehunter::reviewer::compressed_read_viz::encode_compressed_read_viz;
use ehunter::reviewer::frag_len_filter::{
    get_mean_frag_len, place_inrepeat_pairs_by_frag_len, resolve_by_frag_len,
};
use ehunter::reviewer::generate_svg::render_svg;
use ehunter::reviewer::genotype_paths::{get_candidate_diplotypes, summarize_diplotype};
use ehunter::reviewer::lane_plot::generate_blueprint;
use ehunter::reviewer::origin::get_best_frag_assignment;
use ehunter::reviewer::projection::project;
use ehunter::reviewer::rng::Mt19937;
use ehunter::Result;
use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
use graphtools::{Graph, GraphAlignment, NodeId};

struct DumpVariant {
    id: String,
    is_repeat: bool,
    nodes: Vec<NodeId>,
}

struct DumpFragment {
    id: String,
    read_bases: String,
    read_align: (i32, String),
    read_is_forward: bool,
    mate_bases: String,
    mate_align: (i32, String),
    mate_is_forward: bool,
    is_offtarget_irr_pair: bool,
}

#[derive(Default)]
struct DumpCase {
    id: String,
    node_seqs: Vec<String>,
    edges: Vec<(NodeId, NodeId)>,
    variants: Vec<DumpVariant>,
    /// The findings of each repeat variant that has any, with only the genotype set
    findings: LocusFindings,
    mean_frag_len: i32,
    top_index: i32,
    production_crv: Option<String>,
    fragments: Vec<DumpFragment>,
}

fn parse_case_line(dump_case: &mut DumpCase, fields: &[&str]) {
    let field = |index: usize| fields[index];
    match field(0) {
        "N" => dump_case
            .node_seqs
            .push(fields.get(1).unwrap_or(&"").to_string()),
        "E" => dump_case
            .edges
            .push((field(1).parse().unwrap(), field(2).parse().unwrap())),
        "V" => dump_case.variants.push(DumpVariant {
            id: field(1).to_string(),
            is_repeat: field(2) == "R",
            nodes: fields
                .get(3)
                .unwrap_or(&"")
                .split(',')
                .filter(|node| !node.is_empty())
                .map(|node| node.parse().unwrap())
                .collect(),
        }),
        "G" => {
            let genotype = match field(2) {
                "missing" => return,
                "nogt" => None,
                _ => {
                    let sizes: Vec<i32> = field(4)
                        .split(',')
                        .map(|size| size.parse().unwrap())
                        .collect();
                    Some(RepeatGenotype::new(field(3).parse().unwrap(), &sizes).unwrap())
                }
            };
            dump_case.findings.findings_for_each_variant.insert(
                field(1).to_string(),
                VariantFindings::Repeat(Box::new(RepeatFindings::new(
                    CountTable::new(),
                    CountTable::new(),
                    CountTable::new(),
                    AlleleCount::Two,
                    genotype,
                    GenotypeFilter::Pass,
                ))),
            );
        }
        "M" => dump_case.mean_frag_len = field(1).parse().unwrap(),
        "T" => dump_case.top_index = field(1).parse().unwrap(),
        "Y" => {
            dump_case.production_crv = Some(if field(1) == "-" {
                String::new()
            } else {
                field(1).to_string()
            })
        }
        "F" => dump_case.fragments.push(DumpFragment {
            id: field(1).to_string(),
            read_bases: field(2).to_string(),
            read_align: (field(3).parse().unwrap(), field(4).to_string()),
            read_is_forward: field(5) == "1",
            mate_bases: field(6).to_string(),
            mate_align: (field(7).parse().unwrap(), field(8).to_string()),
            mate_is_forward: field(9) == "1",
            is_offtarget_irr_pair: field(10) == "1",
        }),
        kind => panic!("bad dump line kind {kind}"),
    }
}

fn make_graph(dump_case: &DumpCase) -> Graph {
    let mut graph = Graph::new(dump_case.node_seqs.len(), dump_case.id.as_str());
    for (node, seq) in dump_case.node_seqs.iter().enumerate() {
        graph.set_node_seq(node as NodeId, seq).unwrap();
    }
    for &(source, sink) in &dump_case.edges {
        graph.add_edge(source, sink).unwrap();
    }
    graph
}

fn make_spec(dump_case: &DumpCase) -> LocusSpecification {
    let mut spec = LocusSpecification::new(
        dump_case.id.clone(),
        ChromType::Autosome,
        vec![GenomicRegion::new(0, 0, 1)],
        make_graph(dump_case),
        Vec::new(),
        GenotyperParameters::new(10.0),
        false,
        Vec::new(),
        None,
        Vec::new(),
    );
    for variant in &dump_case.variants {
        let classification = if variant.is_repeat {
            VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat)
        } else {
            VariantClassification::new(VariantType::SmallVariant, VariantSubtype::Insertion)
        };
        spec.add_variant_specification(
            variant.id.clone(),
            classification,
            GenomicRegion::new(0, 0, 0),
            variant.nodes.clone(),
            None,
            -1.0,
        )
        .unwrap();
    }
    spec
}

fn decode(graph: &Graph, (start, cigar): &(i32, String)) -> GraphAlignment {
    decode_graph_alignment(*start, cigar, graph).unwrap()
}

/// ReviewerWorkflow.cpp's convertToFragById
fn convert_to_frag_by_id(graph: &Graph, fragments: &[DumpFragment]) -> FragById {
    let read = |id: &str, mate_number, bases: &str, is_forward: bool, align: &(i32, String)| {
        ReadWithAlign {
            read: Read::new(
                ReadId::new(id.to_string(), mate_number).unwrap(),
                bases.to_string(),
                !is_forward,
            )
            .unwrap(),
            align: decode(graph, align),
        }
    };
    fragments
        .iter()
        .map(|fragment| {
            let frag = Frag {
                read: read(
                    &fragment.id,
                    MateNumber::FirstMate,
                    &fragment.read_bases,
                    fragment.read_is_forward,
                    &fragment.read_align,
                ),
                mate: read(
                    &fragment.id,
                    MateNumber::SecondMate,
                    &fragment.mate_bases,
                    fragment.mate_is_forward,
                    &fragment.mate_align,
                ),
                is_offtarget_irr_pair: fragment.is_offtarget_irr_pair,
            };
            (fragment.id.clone(), frag)
        })
        .collect()
}

fn encode_read_path_align(align: &ReadPathAlign) -> String {
    format!(
        "{}:{}:{}:{}:{}:{}",
        align.path_index,
        align.start_index_on_path,
        align.begin,
        align.end,
        align.align.path().start_position(),
        align.align.generate_cigar()
    )
}

fn encode_read_path_aligns(aligns: &[ReadPathAlign]) -> String {
    aligns
        .iter()
        .map(encode_read_path_align)
        .collect::<Vec<_>>()
        .join(",")
}

fn encode_frag_path_aligns(aligns: &[FragPathAlign]) -> String {
    aligns
        .iter()
        .map(|align| {
            format!(
                "{}/{}",
                encode_read_path_align(&align.read_align),
                encode_read_path_align(&align.mate_align)
            )
        })
        .collect::<Vec<_>>()
        .join(";")
}

/// The REViewer steps of one case, as the C++ harness runs them
fn run_case(out: &mut impl Write, dump_case: &DumpCase) -> Result<()> {
    let spec = make_spec(dump_case);
    let graph = spec.region_graph();

    let diplotypes = match get_candidate_diplotypes(&spec, &dump_case.findings) {
        Ok(diplotypes) => {
            writeln!(out, "D\t{}", diplotypes.len()).unwrap();
            for diplotype in &diplotypes {
                write!(out, "DP\t{}", summarize_diplotype(graph, diplotype)).unwrap();
                for path in diplotype {
                    write!(out, "\t{}", path.encode()).unwrap();
                }
                writeln!(out).unwrap();
            }
            diplotypes
        }
        Err(error) => {
            writeln!(out, "D\tERR\t{error}").unwrap();
            Vec::new()
        }
    };

    let frag_by_id = convert_to_frag_by_id(graph, &dump_case.fragments);
    let mean_frag_len_of_frags = get_mean_frag_len(graph, &frag_by_id);
    match &mean_frag_len_of_frags {
        Ok(mean_frag_len) => writeln!(out, "ML\t{mean_frag_len}").unwrap(),
        Err(error) => writeln!(out, "ML\tERR\t{error}").unwrap(),
    }
    if frag_by_id.is_empty() {
        writeln!(out, "EMPTY").unwrap();
        return Ok(());
    }
    if diplotypes.is_empty() {
        return Ok(());
    }

    let effective_mean_frag_len = if dump_case.mean_frag_len > 0 {
        dump_case.mean_frag_len
    } else {
        mean_frag_len_of_frags.unwrap_or(350)
    };
    writeln!(out, "EML\t{effective_mean_frag_len}").unwrap();

    let (inrepeat_frag_by_id, mut frag_by_id): (FragById, FragById) = frag_by_id
        .into_iter()
        .partition(|(_, frag)| frag.is_offtarget_irr_pair);

    if dump_case.top_index < 0 || dump_case.top_index as usize >= diplotypes.len() {
        writeln!(out, "TOP\tERR").unwrap();
        return Ok(());
    }
    writeln!(out, "TOP\t{}", dump_case.top_index).unwrap();
    let top_diplotype = &diplotypes[dump_case.top_index as usize];

    let pair_path_align_by_id = project(graph, top_diplotype, &frag_by_id)?;
    for (frag_id, pair_path_align) in &pair_path_align_by_id {
        writeln!(
            out,
            "PJ\t{frag_id}\t{}\t{}",
            encode_read_path_aligns(&pair_path_align.read_aligns),
            encode_read_path_aligns(&pair_path_align.mate_aligns)
        )
        .unwrap();
    }

    let mut frag_path_aligns_by_id =
        resolve_by_frag_len(effective_mean_frag_len, &pair_path_align_by_id);
    for (frag_id, aligns) in &frag_path_aligns_by_id {
        writeln!(out, "RF\t{frag_id}\t{}", encode_frag_path_aligns(aligns)).unwrap();
    }

    let mut rng = Mt19937::new(14345);
    let mut frag_assignment = get_best_frag_assignment(&frag_path_aligns_by_id, &mut rng)?;
    for (frag_id, align_index) in frag_assignment
        .frag_ids
        .iter()
        .zip(&frag_assignment.align_index_by_frag)
    {
        writeln!(out, "AS\t{frag_id}\t{align_index}").unwrap();
    }

    let mut inrepeat_rng = Mt19937::new(14345);
    let inrepeat_frag_path_aligns_by_id = place_inrepeat_pairs_by_frag_len(
        graph,
        effective_mean_frag_len,
        top_diplotype,
        &inrepeat_frag_by_id,
        &mut inrepeat_rng,
    )?;
    for (frag_id, aligns) in &inrepeat_frag_path_aligns_by_id {
        writeln!(out, "IR\t{frag_id}\t{}", encode_frag_path_aligns(aligns)).unwrap();
    }
    for frag_id in inrepeat_frag_path_aligns_by_id.keys() {
        frag_assignment.frag_ids.push(frag_id.clone());
        frag_assignment.align_index_by_frag.push(0);
    }
    for (frag_id, aligns) in inrepeat_frag_path_aligns_by_id {
        frag_path_aligns_by_id.entry(frag_id).or_insert(aligns);
    }
    for (frag_id, frag) in inrepeat_frag_by_id {
        frag_by_id.entry(frag_id).or_insert(frag);
    }

    match generate_blueprint(
        graph,
        top_diplotype.clone(),
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    ) {
        Ok(lane_plots) => {
            let svg = render_svg(&lane_plots);
            writeln!(out, "SVG\t{}", svg.len()).unwrap();
            out.write_all(&svg).unwrap();
        }
        Err(error) => writeln!(out, "SVG\tERR\t{error}").unwrap(),
    }

    let mut crv = None;
    match encode_compressed_read_viz(
        graph,
        top_diplotype.clone(),
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    ) {
        Ok(encoded) => {
            writeln!(out, "CRV\t{}", encoded.as_deref().unwrap_or("none")).unwrap();
            crv = encoded;
        }
        Err(error) => writeln!(out, "CRV\tERR\t{error}").unwrap(),
    }
    if let Some(production_crv) = &dump_case.production_crv {
        let same = crv.as_deref().unwrap_or("") == production_crv;
        writeln!(out, "YCRV\t{}", if same { "same" } else { "differs" }).unwrap();
    }
    Ok(())
}

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("usage: reviewer_parity <dump.txt>");
    let file =
        std::fs::File::open(&path).unwrap_or_else(|error| panic!("cannot open {path}: {error}"));
    // Where panics unwind (not in the release profile, which aborts), they are reported in the output instead
    if cfg!(panic = "unwind") {
        std::panic::set_hook(Box::new(|_| {}));
    }
    let mut out = BufWriter::new(std::io::stdout().lock());
    let mut process = |dump_case: &DumpCase| {
        writeln!(out, "C\t{}", dump_case.id).unwrap();
        // A panic (a failed debug assertion in a build with them) is reported as a line that the oracle never prints
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            run_case(&mut out, dump_case)
        }));
        match result {
            Ok(Ok(())) => {}
            Ok(Err(error)) => writeln!(out, "ERR\t{error}").unwrap(),
            Err(panic) => {
                let message = panic
                    .downcast_ref::<String>()
                    .map(String::as_str)
                    .or_else(|| panic.downcast_ref::<&str>().copied())
                    .unwrap_or("");
                writeln!(out, "PANIC\t{message}").unwrap();
            }
        }
    };

    let mut current: Option<DumpCase> = None;
    for line in BufReader::new(file).lines() {
        let line = line.unwrap();
        let fields: Vec<&str> = line.split('\t').collect();
        match fields[0] {
            "" => {}
            "C" => {
                if let Some(dump_case) = current.take() {
                    process(&dump_case);
                }
                current = Some(DumpCase {
                    id: fields[1].to_string(),
                    top_index: -1,
                    ..DumpCase::default()
                });
            }
            _ => parse_case_line(current.as_mut().expect("a case"), &fields),
        }
    }
    if let Some(dump_case) = current {
        process(&dump_case);
    }
    out.flush().unwrap();
}
