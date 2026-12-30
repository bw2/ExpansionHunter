//! Differential check of the genotyping port against the C++ oracle.
//!
//! Generates pseudo-random inputs from a seed with splitmix64 and prints the port's outputs, one line per case, in
//! the format of the C++ harness that links the oracle library and mirrors this generator draw for draw
//! (`tests/compare_with_cpp/parity/genotyping/genotyping_harness.cpp`;
//! `tests/compare_with_cpp/parity/genotyping/run_genotyping_parity.sh` builds and runs both). The two outputs must be
//! identical; doubles are printed as their bit patterns.
//!
//! Usage: `cargo run --release --example genotyping_parity -- <component> <seed> <num_cases> [first_case] [verbose]`
//! with component `str` (alignment matrix, IRR copies, count tables, filtering, candidates, one- and two-allele
//! genotypes, fragment log-likelihoods), `svg` (small-variant genotyper and Poisson pdf), `allele` (allele checker),
//! `lgamma`, `pdf` or `stats` (graph-based locus stats).

use std::collections::BTreeSet;

use ehunter::core::common::{AlleleCount, ChromType, Sex};
use ehunter::core::locus_stats::LocusStatsCalculator;
use ehunter::genotyping::align_matrix::{add_irr_pairs_if_possible_expansion, AlignMatrix};
use ehunter::genotyping::align_matrix_filtering::count_aligns;
use ehunter::genotyping::allele_checker::AlleleChecker;
use ehunter::genotyping::frag_logliks::FragLogliks;
use ehunter::genotyping::repeat_genotype::RepeatGenotype;
use ehunter::genotyping::small_variant_genotyper::SmallVariantGenotyper;
use ehunter::genotyping::str_align::StrAlignType;
use ehunter::genotyping::str_genotyper::{genotype, get_allele_candidates};
use ehunter::util::boost_math::{lgamma, PoissonDistribution};
use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
use graphtools::test_support::{case_seed, hex_bits, make_str_graph, power_of_ten, Rng};
use graphtools::{Graph, GraphAlignment};

struct Locus {
    left_len: i32,
    motif_len: i32,
    right_len: i32,
    graph: Graph,
}

impl Locus {
    fn new(left_len: i32, motif_len: i32, right_len: i32) -> Self {
        Self {
            left_len,
            motif_len,
            right_len,
            graph: make_str_graph(
                &"A".repeat(left_len as usize),
                &"ACGTAC"[..motif_len as usize],
                &"G".repeat(right_len as usize),
            ),
        }
    }
}

#[derive(Default)]
struct Ops(Vec<(char, i32)>);

impl Ops {
    fn emit(&mut self, op: char, length: i32) {
        match self.0.last_mut() {
            Some(last) if last.0 == op => last.1 += length,
            _ => self.0.push((op, length)),
        }
    }

    fn encode(&self) -> String {
        self.0
            .iter()
            .map(|(op, length)| format!("{length}{op}"))
            .collect()
    }
}

/// A read of `read_len` bases starting at haplotype position `start` (left flank + allele motifs + right flank);
/// bases outside the haplotype are soft-clipped
#[allow(clippy::too_many_arguments)]
fn gen_alignment(
    rng: &mut Rng,
    locus: &Locus,
    allele: i32,
    read_len: i32,
    start: i32,
    p_mm: f64,
    p_ins: f64,
    p_del: f64,
) -> GraphAlignment {
    let (l, m, r) = (locus.left_len, locus.motif_len, locus.right_len);
    let h = l + allele * m + r;
    let (s, e) = (start, start + read_len);
    let (cs, ce) = (s.max(0), e.min(h));
    let (lead_clip, trail_clip) = (cs - s, e - ce);
    // (node, offset on the node, length)
    let mut segs: Vec<(i32, i32, i32)> = Vec::new();
    let mut p = cs;
    while p < ce {
        let (node, node_start, node_end) = if p < l {
            (0, 0, l)
        } else if p < l + allele * m {
            let k = (p - l) / m;
            (1, l + k * m, l + (k + 1) * m)
        } else {
            (2, l + allele * m, h)
        };
        let seg_end = node_end.min(ce);
        segs.push((node, p - node_start, seg_end - p));
        p = seg_end;
    }
    let mut cigar = String::new();
    for (j, &(node, _, n)) in segs.iter().enumerate() {
        let mut bases: Vec<char> = (0..n)
            .map(|_| if rng.unif() < p_mm { 'X' } else { 'M' })
            .collect();
        if n >= 2 && rng.unif() < p_del {
            bases[rng.integer(0, i64::from(n) - 1) as usize] = 'D';
        }
        let (mut ins_pos, mut ins_len) = (-1, 0);
        if rng.unif() < p_ins {
            ins_pos = rng.int32(0, i64::from(n));
            ins_len = rng.int32(1, 3);
        }
        let mut ops = Ops::default();
        if j == 0 && lead_clip > 0 {
            ops.emit('S', lead_clip);
        }
        for (i, &base) in bases.iter().enumerate() {
            if i as i32 == ins_pos {
                ops.emit('I', ins_len);
            }
            ops.emit(base, 1);
        }
        if ins_pos == n {
            ops.emit('I', ins_len);
        }
        if j + 1 == segs.len() && trail_clip > 0 {
            ops.emit('S', trail_clip);
        }
        cigar += &format!("{node}[{}]", ops.encode());
    }
    decode_graph_alignment(segs[0].1, &cigar, &locus.graph).expect("valid generated alignment")
}

fn feed_hash(hash: &mut u64, value: i64) {
    *hash ^= u64::from(value as u32);
    *hash = hash.wrapping_mul(0x100000001b3);
}

fn hash_matrix(matrix: &AlignMatrix) -> u64 {
    let mut hash = 0xcbf29ce484222325;
    for read_index in 0..matrix.num_reads() {
        let best = matrix.get_best_align(read_index);
        for align in std::iter::once(&best).chain(&matrix.matrix()[read_index]) {
            feed_hash(&mut hash, align.align_type() as i64);
            feed_hash(&mut hash, i64::from(align.num_motifs()));
            feed_hash(&mut hash, i64::from(align.score()));
            feed_hash(&mut hash, i64::from(align.num_indels()));
        }
        feed_hash(&mut hash, -1);
    }
    hash
}

fn genotype_string(gt: &RepeatGenotype) -> String {
    format!(
        "{}:{},{}:{gt}",
        gt.num_alleles(),
        gt.short_allele_size_in_units(),
        gt.long_allele_size_in_units()
    )
}

fn set_string(set: &BTreeSet<i32>) -> String {
    let mut text = String::from("{");
    for value in set {
        text += &format!("{value},");
    }
    text + "}"
}

fn run_str(seed: u64, first_case: u64, num_cases: u64, verbose: bool) {
    const P_CHOICES: [f64; 3] = [0.0, 0.005, 0.02];
    const P_INDEL_CHOICES: [f64; 3] = [0.0, 0.02, 0.1];
    for case_index in first_case..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let is_long = rng.integer(0, 99) == 0;
        let m = rng.int32(1, 6);
        let read_len = if is_long {
            rng.int32(5000, 8000)
        } else {
            rng.int32(100, 250)
        };
        let l = if is_long {
            rng.int32(5000, 9000)
        } else {
            rng.int32(50, 400)
        };
        let r = if is_long {
            rng.int32(5000, 9000)
        } else {
            rng.int32(50, 400)
        };
        let scale = rng.integer(0, 2);
        let max_allele = if is_long {
            if rng.integer(0, 1) == 0 {
                100
            } else {
                3000
            }
        } else {
            [20, read_len / m, 3 * read_len / m][scale as usize]
        };
        let mut a1 = rng.int32(0, i64::from(max_allele));
        let mut a2 = rng.int32(0, i64::from(max_allele));
        if a1 > a2 {
            std::mem::swap(&mut a1, &mut a2);
        }
        let p_mm = P_CHOICES[rng.integer(0, 2) as usize];
        // Long reads get many indels, so that some exceed the 255 indels a StrAlign can hold
        let p_ins = P_INDEL_CHOICES[rng.integer(0, 2) as usize];
        let p_ins = if is_long { 0.5 } else { p_ins };
        let p_del = P_INDEL_CHOICES[rng.integer(0, 2) as usize];
        let p_del = if is_long { 0.5 } else { p_del };
        let num_frags = if is_long {
            rng.int32(1, 3)
        } else {
            rng.int32(0, 100)
        };
        let frag_len_param = if rng.integer(0, 1) == 0 {
            0
        } else {
            rng.int32(i64::from(read_len), 3 * i64::from(read_len))
        };
        let num_irr_pairs = if rng.integer(0, 3) == 0 {
            rng.int32(1, 30)
        } else {
            0
        };
        let opt = rng.integer(0, 1) == 1;

        let locus = Locus::new(l, m, r);
        let mut matrix = AlignMatrix::new(1);
        let mut error = None;
        for _ in 0..num_frags {
            let allele = if rng.integer(0, 1) == 1 { a2 } else { a1 };
            let h = l + allele * m + r;
            let kind = rng.integer(0, 9);
            let s = rng.int32(i64::from(-read_len / 4), i64::from(h - 1));
            let read = gen_alignment(&mut rng, &locus, allele, read_len, s, p_mm, p_ins, p_del);
            let mate = if kind == 1 {
                let ms = rng.int32(
                    i64::from(-(read_len / 2)),
                    i64::from((-(read_len / 2)).max(l - read_len)),
                );
                gen_alignment(&mut rng, &locus, allele, read_len, ms, p_mm, p_ins, p_del)
            } else if kind >= 2 {
                let frag_actual = rng.int32(i64::from(read_len), 2 * i64::from(read_len) + 100);
                let ms = (s + frag_actual - read_len).min(h - 1);
                gen_alignment(&mut rng, &locus, allele, read_len, ms, p_mm, p_ins, p_del)
            } else {
                read.clone()
            };
            let swap = rng.integer(0, 1) == 1;
            let added = if swap {
                matrix.add(&locus.graph, &mate, &read)
            } else {
                matrix.add(&locus.graph, &read, &mate)
            };
            if let Err(e) = added {
                error = Some(e);
                break;
            }
        }
        if let Some(error) = error {
            println!("{case_index} error {error}");
            continue;
        }
        if verbose {
            for read_index in 0..matrix.num_reads() {
                let b = matrix.get_best_align(read_index);
                let mut line = format!(
                    "  read {read_index} best {},{},{},{} row",
                    b.align_type() as i32,
                    b.num_motifs(),
                    b.score(),
                    b.num_indels()
                );
                for a in &matrix.matrix()[read_index] {
                    line += &format!(
                        " {},{},{},{}",
                        a.align_type() as i32,
                        a.num_motifs(),
                        a.score(),
                        a.num_indels()
                    );
                }
                println!("{line}");
            }
        }

        let max_motifs_in_read = (f64::from(read_len) / f64::from(m)).ceil() as i32;
        let mut irr_added = false;
        if num_irr_pairs != 0 {
            irr_added =
                add_irr_pairs_if_possible_expansion(max_motifs_in_read, &mut matrix, num_irr_pairs);
        }
        let spanning = count_aligns(StrAlignType::Spanning, &matrix).to_string();
        let flanking = count_aligns(StrAlignType::Flanking, &matrix).to_string();
        let inrepeat = count_aligns(StrAlignType::InRepeat, &matrix).to_string();
        let hash = hash_matrix(&matrix);

        let mut copy2 = matrix.clone();
        let gt2 = genotype(
            AlleleCount::Two,
            m,
            read_len,
            frag_len_param,
            &mut copy2,
            opt,
        );
        let candidates = get_allele_candidates(read_len, m, &copy2);
        let mut fl = String::new();
        {
            let mut logliks = FragLogliks::new(m, read_len, frag_len_param, &copy2);
            let nf = logliks.num_frags();
            for _ in 0..nf.min(4) {
                let frag_index = rng.integer(0, nf as i64 - 1) as usize;
                let allele = rng.int32(0, 3 * i64::from(max_allele) + 5);
                fl += &format!("{},", hex_bits(logliks.get_loglik(frag_index, allele)));
            }
        }
        let mut copy1 = matrix.clone();
        let gt1 = genotype(
            AlleleCount::One,
            m,
            read_len,
            frag_len_param,
            &mut copy1,
            opt,
        );

        println!(
            "{case_index} n={} hash={hash:016x} irr={} span={spanning} flank={flanking} inrep={inrepeat} filtered={} \
             cand={} gt2={} gt1={} fl={fl}",
            matrix.num_reads(),
            i32::from(irr_added),
            copy2.num_reads(),
            set_string(&candidates),
            genotype_string(&gt2),
            genotype_string(&gt1),
        );
    }
}

fn random_depth(rng: &mut Rng) -> f64 {
    if rng.integer(0, 49) == 0 {
        return 0.0;
    }
    match rng.integer(0, 3) {
        0 => rng.unif() * 5.0,
        1 => rng.unif() * 50.0,
        2 => rng.unif() * 500.0 + 500.0,
        _ => rng.unif() * 10000.0,
    }
}

fn random_count(rng: &mut Rng) -> i32 {
    if rng.integer(0, 99) == 0 {
        return -1;
    }
    const MAX_COUNT: [i64; 3] = [10, 200, 50000];
    let max_count = MAX_COUNT[rng.integer(0, 2) as usize];
    rng.int32(0, max_count)
}

fn pdf_string(mean: f64, k: i32) -> String {
    hex_bits(PoissonDistribution::new(mean).unwrap().pdf(k as u32))
}

fn run_svg(seed: u64, first_case: u64, num_cases: u64) {
    for case_index in first_case..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let depth = random_depth(&mut rng);
        let allele_count = if rng.integer(1, 2) == 1 {
            AlleleCount::One
        } else {
            AlleleCount::Two
        };
        let ref_count = random_count(&mut rng);
        let alt_count = random_count(&mut rng);
        let result =
            match SmallVariantGenotyper::new(depth, allele_count).genotype(ref_count, alt_count) {
                Ok(Some(gt)) => gt.to_string(),
                Ok(None) => "none".to_string(),
                Err(e) => format!("error {e}"),
            };
        let mut pdfs = String::new();
        if ref_count >= 0 && alt_count >= 0 {
            pdfs = format!(
                "{},{}",
                pdf_string(0.05, ref_count),
                pdf_string(0.05, alt_count)
            );
            if depth > 0.0 {
                for copies in 1..=2 {
                    let mean = f64::from(copies) * depth;
                    pdfs += &format!(
                        ",{},{}",
                        pdf_string(mean, ref_count),
                        pdf_string(mean, alt_count)
                    );
                }
            }
        }
        println!(
            "{case_index} depth={} ac={} ref={ref_count} alt={alt_count} gt={result} pdf={pdfs}",
            hex_bits(depth),
            allele_count as i32
        );
    }
}

fn run_allele(seed: u64, first_case: u64, num_cases: u64) {
    for case_index in first_case..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let error_rate = match rng.integer(0, 2) {
            0 => 0.02,
            1 => rng.unif() * 0.2 + 0.001,
            _ => rng.unif(),
        };
        let threshold = match rng.integer(0, 9) {
            0 => -1.0,
            1..=5 => 10000.0,
            _ => rng.unif() * 1e6,
        };
        let depth = random_depth(&mut rng);
        let target = random_count(&mut rng);
        let other = random_count(&mut rng);
        let result = match AlleleChecker::new(error_rate, threshold)
            .and_then(|checker| checker.check(depth, target, other))
        {
            Ok(summary) => format!(
                "{} {}",
                summary.status,
                hex_bits(summary.log_likelihood_ratio)
            ),
            Err(e) => format!("error {e}"),
        };
        println!(
            "{case_index} er={} thr={} depth={} t={target} o={other} {result}",
            hex_bits(error_rate),
            hex_bits(threshold),
            hex_bits(depth)
        );
    }
}

fn run_lgamma(seed: u64, first_case: u64, num_cases: u64) {
    for case_index in first_case..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let z = if rng.integer(0, 1) == 0 {
            rng.integer(1, 2_000_000) as f64
        } else {
            rng.unif() * power_of_ten(rng.integer(-12, 7)) + 1e-300
        };
        println!("{case_index} {} {}", hex_bits(z), hex_bits(lgamma(z)));
    }
}

fn run_pdf(seed: u64, first_case: u64, num_cases: u64) {
    const MAX_K: [i64; 3] = [10, 1000, 100000];
    for case_index in first_case..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let mean = rng.unif() * power_of_ten(rng.integer(-3, 4)) + 1e-9;
        let max_k = MAX_K[rng.integer(0, 2) as usize];
        let k = rng.int32(0, max_k);
        println!(
            "{case_index} {} {k} {}",
            hex_bits(mean),
            pdf_string(mean, k)
        );
    }
}

fn run_stats(seed: u64, first_case: u64, num_cases: u64) {
    for case_index in first_case..num_cases {
        let mut rng = Rng(case_seed(seed, case_index));
        let m = rng.int32(1, 6);
        let l = rng.int32(5, 400);
        let r = rng.int32(5, 400);
        let read_len = rng.int32(30, 250);
        let allele = rng.int32(0, 50);
        let num_frags = rng.int32(0, 60);
        let chrom_type = match rng.integer(0, 3) {
            0 => ChromType::X,
            1 => ChromType::Y,
            2 => ChromType::Autosome,
            _ => ChromType::PseudoautosomalRegion,
        };
        let sex = if rng.integer(0, 1) == 0 {
            Sex::Male
        } else {
            Sex::Female
        };
        let locus = Locus::new(l, m, r);
        let mut calculator = LocusStatsCalculator::new(chrom_type, &locus.graph);
        let h = l + allele * m + r;
        for _ in 0..num_frags {
            let kind = rng.integer(0, 2);
            let s = rng.int32(i64::from(-read_len / 4), i64::from(h - 1));
            let read = gen_alignment(&mut rng, &locus, allele, read_len, s, 0.01, 0.05, 0.05);
            match kind {
                0 => {
                    let frag_actual = rng.int32(i64::from(read_len), 2 * i64::from(read_len) + 100);
                    let ms = (s + frag_actual - read_len).min(h - 1);
                    let mate =
                        gen_alignment(&mut rng, &locus, allele, read_len, ms, 0.01, 0.05, 0.05);
                    calculator.inspect(&read, &mate);
                }
                1 => calculator.inspect_read(&read),
                _ => calculator.record_read_len(&read),
            }
        }
        let stats = calculator.estimate(sex);
        println!(
            "{case_index} ac={} rl={} fl={} depth={}",
            stats.allele_count() as i32,
            stats.mean_read_length(),
            stats.mean_frag_length(),
            hex_bits(stats.depth())
        );
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!(
            "Usage: {} <str|svg|allele|lgamma|pdf|stats> <seed> <num_cases> [first_case] [verbose]",
            args[0]
        );
        std::process::exit(2);
    }
    let seed: u64 = args[2].parse().expect("numeric seed");
    let num_cases: u64 = args[3].parse().expect("numeric case count");
    let first_case: u64 = args
        .get(4)
        .map_or(0, |value| value.parse().expect("numeric first case"));
    let verbose = args.len() > 5;
    match args[1].as_str() {
        "str" => run_str(seed, first_case, num_cases, verbose),
        "svg" => run_svg(seed, first_case, num_cases),
        "allele" => run_allele(seed, first_case, num_cases),
        "lgamma" => run_lgamma(seed, first_case, num_cases),
        "pdf" => run_pdf(seed, first_case, num_cases),
        "stats" => run_stats(seed, first_case, num_cases),
        component => {
            eprintln!("Unknown component {component}");
            std::process::exit(2);
        }
    }
}
