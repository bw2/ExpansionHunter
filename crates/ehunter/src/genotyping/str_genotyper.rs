//! Entry point of the STR genotyper: candidate allele sizes and the one- or two-allele genotyping run (port of
//! `genotyping/StrGenotyper.{hh,cpp}`, with the oracle's patch P2).

use std::collections::BTreeSet;

use crate::core::common::AlleleCount;
use crate::core::log_sum::get_log_sum;
use crate::genotyping::align_matrix::AlignMatrix;
use crate::genotyping::align_matrix_filtering::filter;
use crate::genotyping::frag_logliks::FragLogliks;
use crate::genotyping::one_allele_str_genotyper::OneAlleleGenotyper;
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::genotyping::str_align::StrAlignType;
use crate::genotyping::two_allele_str_genotyper::TwoAlleleGenotyper;

/// Candidate allele sizes, from the best alignments (`getAlleleCandidates`, `StrGenotyper.cpp:38-81`): every spanning
/// size; the longest flanking size if there are no spanning reads or it exceeds them all; and, when there are
/// flanking (spanning reads count twice) and in-repeat reads, sizes for a read-length allele and for medium and long
/// expansions estimated from the in-repeat read count. The sizes are kept in a `BTreeSet`, so the genotypers try
/// them in ascending order (the C++ uses an `unordered_set`, the oracle a `std::set`).
pub fn get_allele_candidates(
    read_len: i32,
    motif_len: i32,
    align_matrix: &AlignMatrix,
) -> BTreeSet<i32> {
    let mut candidate_sizes = BTreeSet::new();

    let mut num_in_repeat_reads = 0;
    let mut num_flanking_reads = 0;
    let mut longest_flanking_size = 0;

    for read_index in 0..align_matrix.num_reads() {
        let top_align = align_matrix.get_best_align(read_index);
        match top_align.align_type() {
            StrAlignType::Spanning => {
                candidate_sizes.insert(top_align.num_motifs());
                num_flanking_reads += 2;
            }
            StrAlignType::Flanking => {
                longest_flanking_size = longest_flanking_size.max(top_align.num_motifs());
                num_flanking_reads += 1;
            }
            StrAlignType::InRepeat => num_in_repeat_reads += 1,
            StrAlignType::Outside => {}
        }
    }

    if candidate_sizes
        .last()
        .is_none_or(|&largest_size| largest_size < longest_flanking_size)
    {
        candidate_sizes.insert(longest_flanking_size);
    }

    if num_flanking_reads > 0 && num_in_repeat_reads > 0 {
        candidate_sizes.insert((f64::from(read_len) / f64::from(motif_len)) as i32);
        let depth = f64::from(num_flanking_reads) / 2.0;
        let medium_expansion =
            f64::from(read_len) + f64::from(num_in_repeat_reads * read_len) / depth;
        candidate_sizes.insert((medium_expansion / f64::from(motif_len)) as i32);
        let long_expansion =
            f64::from(read_len) + f64::from(2 * num_in_repeat_reads * read_len) / depth;
        candidate_sizes.insert((long_expansion / f64::from(motif_len)) as i32);
    }

    candidate_sizes
}

/// For each fragment, its highest log-likelihood over the candidate sizes (the likelihood under mismapping;
/// `getTopFragLogliks`, `StrGenotyper.cpp:83-101`)
fn get_top_frag_logliks(
    loglik_calc: &mut FragLogliks,
    allele_candidates: &BTreeSet<i32>,
) -> Vec<f64> {
    let mut top_frag_logliks = vec![f64::MIN; loglik_calc.num_frags()];
    for (frag_index, top_frag_loglik) in top_frag_logliks.iter_mut().enumerate() {
        for &allele_size in allele_candidates {
            let frag_loglik = loglik_calc.get_loglik(frag_index, allele_size);
            if frag_loglik > *top_frag_loglik {
                *top_frag_loglik = frag_loglik;
            }
        }
    }
    top_frag_logliks
}

/// Filters the matrix in place, then genotypes the repeat with one or two alleles (`genotype`,
/// `StrGenotyper.cpp:103-124`). `is_optimized_streaming_mode` caps each allele's repeat tract at the read length in
/// the two-allele mixing weight.
pub fn genotype(
    allele_count: AlleleCount,
    motif_len: i32,
    read_len: i32,
    frag_len: i32,
    align_matrix: &mut AlignMatrix,
    is_optimized_streaming_mode: bool,
) -> RepeatGenotype {
    filter(align_matrix);
    let align_matrix: &AlignMatrix = align_matrix;
    let mut frag_loglik_calc = FragLogliks::new(motif_len, read_len, frag_len, align_matrix);
    let candidate_allele_sizes = get_allele_candidates(read_len, motif_len, align_matrix);
    let top_frag_logliks = get_top_frag_logliks(&mut frag_loglik_calc, &candidate_allele_sizes);

    match allele_count {
        AlleleCount::Two => TwoAlleleGenotyper::new(
            motif_len,
            frag_len,
            read_len,
            top_frag_logliks,
            &mut frag_loglik_calc,
            is_optimized_streaming_mode,
        )
        .genotype(&candidate_allele_sizes),
        AlleleCount::One => {
            OneAlleleGenotyper::new(motif_len, top_frag_logliks, &mut frag_loglik_calc)
                .genotype(&candidate_allele_sizes)
        }
    }
}

/// The log-likelihood of a genotype: the sum over fragments of logsum(ln(0.001) + mismapped loglik, ln(0.999) + loglik
/// given a correct mapping). `top_frag_logliks` holds each fragment's log-likelihood under mismapping, and
/// `loglik_given_rightmap` returns that of a fragment given the genotype and a correct mapping. The part that
/// `OneAlleleStrGenotyper.cpp:159-178` and `TwoAlleleStrGenotyper.cpp:184-229` have in common.
pub(crate) fn get_genotype_loglik(
    top_frag_logliks: &[f64],
    mut loglik_given_rightmap: impl FnMut(usize) -> f64,
) -> f64 {
    let mismap_prior = 0.001f64.ln();
    let rightmap_prior = (1.0f64 - 0.001).ln();
    let mut genotype_loglik = 0.0;
    for (frag_index, loglik_given_mismap) in top_frag_logliks.iter().enumerate() {
        genotype_loglik += get_log_sum(
            mismap_prior + loglik_given_mismap,
            rightmap_prior + loglik_given_rightmap(frag_index),
        );
    }
    genotype_loglik
}

/// One step of a confidence-interval walk: the interval explored so far and the log of its total likelihood
#[derive(Debug, Clone, Copy)]
struct CiAndLoglik {
    start_size: i32,
    end_size: i32,
    loglik: f64,
}

/// The CI walks stop once the interval is wider than this
const MAX_CI_WIDTH: i32 = 750;

/// The CI walk of both genotypers: grows the interval from `best_size`, whose log-likelihood is `best_loglik`, one size
/// at a time while the newly added size is at least 1% as likely as the best one and the interval is at most 750 wide,
/// then narrows it back. `grow` moves the start (its first argument) or the end (its second) of the interval by one and
/// returns the log-likelihoods of the added size and of the best one. The part that `getCiAlongX` of
/// `OneAlleleStrGenotyper.cpp:63-126` and of `TwoAlleleStrGenotyper.cpp:81-141` have in common.
pub(crate) fn get_ci(
    best_size: i32,
    best_loglik: f64,
    mut grow: impl FnMut(&mut i32, &mut i32) -> (f64, f64),
) -> (i32, i32) {
    let mut start_size = best_size;
    let mut end_size = best_size;
    let mut total_loglik = best_loglik;
    let mut ci_candidates = vec![CiAndLoglik {
        start_size,
        end_size,
        loglik: total_loglik,
    }];

    let mut likelihood_ratio = 1.0;
    while likelihood_ratio >= 0.01 && end_size - start_size <= MAX_CI_WIDTH {
        let (gt_loglik, top_gt_loglik) = grow(&mut start_size, &mut end_size);
        total_loglik = get_log_sum(total_loglik, gt_loglik);
        ci_candidates.push(CiAndLoglik {
            start_size,
            end_size,
            loglik: total_loglik,
        });
        likelihood_ratio = (gt_loglik - top_gt_loglik).exp();
    }

    narrow_ci(ci_candidates, total_loglik)
}

/// The last step of both CI walks: starting from the widest interval explored, steps back to narrower intervals
/// while the next narrower one still holds at least 95% of the total likelihood
/// (`OneAlleleStrGenotyper.cpp:110-125`, `TwoAlleleStrGenotyper.cpp:125-140`)
fn narrow_ci(mut ci_candidates: Vec<CiAndLoglik>, total_loglik: f64) -> (i32, i32) {
    let mut ci_candidate = *ci_candidates
        .last()
        .expect("at least the starting interval");
    while ci_candidates.len() > 1 {
        ci_candidates.pop();
        let next_ci_candidate = *ci_candidates.last().expect("checked length");
        let ci_probability = (next_ci_candidate.loglik - total_loglik).exp();
        if ci_probability >= 0.95 {
            ci_candidate = next_ci_candidate;
        } else {
            break;
        }
    }
    (ci_candidate.start_size, ci_candidate.end_size)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyping::test_util::{align, str_graph};

    // StrGenotyperTest.cpp

    #[test]
    fn str_allele_candidates_typical_alignments_computed() {
        let graph = str_graph("ATTCGA", "CAG", "ATGTCG");

        let mut align_matrix = AlignMatrix::new(1);
        let read_len = 24;
        let motif_len = 3;
        let mate = align(0, "0[6M]", &graph);
        let mut add = |read: &str, start| {
            align_matrix
                .add(&graph, &align(start, read, &graph), &mate)
                .unwrap()
        };
        add("0[3M]1[3M]1[3M]2[4M]", 3);
        add("0[3M]1[3M]1[3M]1[3M]2[2M]", 3);
        assert_eq!(
            get_allele_candidates(read_len, motif_len, &align_matrix),
            BTreeSet::from([2, 3])
        );

        let mut add = |read: &str, start| {
            align_matrix
                .add(&graph, &align(start, read, &graph), &mate)
                .unwrap()
        };
        add("1[3M]1[3M]1[3M]1[3M]1[3M]2[2M]", 0);
        add("0[3M]1[3M]1[3M]1[3M]", 3);
        assert_eq!(
            get_allele_candidates(read_len, motif_len, &align_matrix),
            BTreeSet::from([2, 3, 5])
        );
    }

    #[test]
    fn genotyping_str_with_two_alleles_typical_reads_computed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");

        let mut align_matrix = AlignMatrix::new(1);
        let mate = align(0, "0[6M]", &graph);
        let mut add = |read: &str, start| {
            align_matrix
                .add(&graph, &align(start, read, &graph), &mate)
                .unwrap()
        };
        add("0[3M]1[1M]1[1M]2[4M]", 3);
        add("0[3M]1[1M]1[1M]", 3);
        add("1[1M]1[1M]1[1M]2[4M]", 0);
        align_matrix
            .add(&graph, &mate, &align(0, "1[1M]1[1M]1[1M]1[1M]", &graph))
            .unwrap();

        let motif_len = 1;
        let read_len = 8;
        let frag_len = 20;
        let gt = genotype(
            AlleleCount::Two,
            motif_len,
            read_len,
            frag_len,
            &mut align_matrix,
            false,
        );

        let mut expected_gt = RepeatGenotype::new(motif_len, &[2, 12]).unwrap();
        expected_gt.set_short_allele_size_in_units_ci(2, 17);
        expected_gt.set_long_allele_size_in_units_ci(2, 73);
        assert_eq!(gt, expected_gt);
    }

    // Rust-only tests

    #[test]
    fn genotyping_str_with_one_allele_typical_reads_computed() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let mut align_matrix = AlignMatrix::new(1);
        let mate = align(0, "0[6M]", &graph);
        for _ in 0..3 {
            align_matrix
                .add(
                    &graph,
                    &align(3, "0[3M]1[1M]1[1M]1[1M]2[4M]", &graph),
                    &mate,
                )
                .unwrap();
        }
        let gt = genotype(AlleleCount::One, 1, 8, 20, &mut align_matrix, false);
        assert_eq!(gt.num_alleles(), 1);
        assert_eq!(gt.short_allele_size_in_units(), 3);
    }

    #[test]
    fn narrowing_keeps_the_widest_interval_when_the_next_holds_too_little() {
        let candidates = vec![
            CiAndLoglik {
                start_size: 5,
                end_size: 5,
                loglik: -3.0,
            },
            CiAndLoglik {
                start_size: 4,
                end_size: 5,
                loglik: -1.0,
            },
            CiAndLoglik {
                start_size: 4,
                end_size: 6,
                loglik: -0.99,
            },
        ];
        // exp(-1 - (-0.99)) >= 0.95 steps back to 4-5; exp(-3 - (-0.99)) < 0.95 stops there
        assert_eq!(narrow_ci(candidates, -0.99), (4, 5));
    }
}
