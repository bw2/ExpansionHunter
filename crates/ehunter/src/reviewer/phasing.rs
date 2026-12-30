//! Choosing among a locus's candidate diplotypes, and how its repeat alleles pair onto haplotypes (port of
//! `reviewer/Phasing.{hh,cpp}`).

use std::collections::BTreeMap;

use graphtools::{Graph, Path};

use crate::locus::locus_findings::RepeatAllelePhasing;
use crate::locus::locus_specification::LocusSpecification;
use crate::locus::variant_specification::VariantType;
use crate::reviewer::aligns::FragById;
use crate::reviewer::genotype_paths::Diplotype;
use crate::reviewer::projection::{project, score};
use crate::Result;

/// A candidate diplotype and its score (`reviewer/Phasing.hh:37`).
pub type ScoredDiplotype = (Diplotype, i32);

/// Scored diplotypes, highest score first (`reviewer/Phasing.hh:38`).
pub type ScoredDiplotypes = Vec<ScoredDiplotype>;

/// How strongly the fragments favor the top-scoring candidate diplotype over the next-best one
/// (`reviewer/Phasing.hh:40-51`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DiplotypeChoiceSupport {
    pub number_of_candidate_diplotypes: i32,
    /// Fragments whose best pair alignment score is higher on the top diplotype than on the next-best one
    pub fragments_favoring_top_diplotype: i32,
    /// Fragments whose best pair alignment score is higher on the next-best diplotype than on the top one
    pub fragments_favoring_next_best_diplotype: i32,
}

/// The best pair alignment score of each fragment on the haplotypes of the diplotype: projection keeps only each
/// fragment's best-scoring placements, so its first read and mate placements carry that score
/// (`getBestPairScoreByFragId`, `reviewer/Phasing.cpp:40-54`). A fragment that fits no haplotype is left out.
fn get_best_pair_score_by_frag_id(
    graph: &Graph,
    diplotype: &[Path],
    frag_by_id: &FragById,
) -> Result<BTreeMap<String, i32>> {
    Ok(project(graph, diplotype, frag_by_id)?
        .into_iter()
        .map(|(frag_id, pair_path_align)| {
            let pair_score = score(&pair_path_align.read_aligns[0].align)
                .wrapping_add(score(&pair_path_align.mate_aligns[0].align));
            (frag_id, pair_score)
        })
        .collect())
}

/// Scores each diplotype as the sum over fragments of each fragment's best pair alignment score on any of its
/// haplotypes, so that a fragment fitting several haplotypes equally well counts once, and sorts them by score,
/// highest first; diplotypes with equal scores keep their input order (`scoreDiplotypes`,
/// `reviewer/Phasing.cpp:56-84`).
pub fn score_diplotypes(
    graph: &Graph,
    frag_by_id: &FragById,
    diplotypes: &[Diplotype],
) -> Result<ScoredDiplotypes> {
    let mut scored_diplotypes = Vec::with_capacity(diplotypes.len());
    for diplotype in diplotypes {
        let diplotype_score = get_best_pair_score_by_frag_id(graph, diplotype, frag_by_id)?
            .values()
            .fold(0i32, |total, &pair_score| total.wrapping_add(pair_score));
        scored_diplotypes.push((diplotype.clone(), diplotype_score));
    }
    // Stable, so that tied diplotypes keep the (sorted) candidate order
    scored_diplotypes.sort_by(|first, second| second.1.cmp(&first.1));
    Ok(scored_diplotypes)
}

/// Counts the fragments whose best pair score is higher on the top diplotype than on the next-best one, and vice
/// versa; a fragment that fits no haplotype of a diplotype fits it worst. The counts stay 0 with fewer than two
/// candidates (`compareTopTwoDiplotypes`, `reviewer/Phasing.cpp:86-118`).
pub fn compare_top_two_diplotypes(
    graph: &Graph,
    frag_by_id: &FragById,
    scored_diplotypes: &[ScoredDiplotype],
) -> Result<DiplotypeChoiceSupport> {
    let mut support = DiplotypeChoiceSupport {
        number_of_candidate_diplotypes: scored_diplotypes.len() as i32,
        ..DiplotypeChoiceSupport::default()
    };
    let [(top, _), (next_best, _), ..] = scored_diplotypes else {
        return Ok(support);
    };

    let top_score_by_frag_id = get_best_pair_score_by_frag_id(graph, top, frag_by_id)?;
    let next_best_score_by_frag_id = get_best_pair_score_by_frag_id(graph, next_best, frag_by_id)?;
    for frag_id in frag_by_id.keys() {
        match (
            top_score_by_frag_id.get(frag_id),
            next_best_score_by_frag_id.get(frag_id),
        ) {
            (Some(top), next_best) if next_best.is_none_or(|next_best| top > next_best) => {
                support.fragments_favoring_top_diplotype += 1;
            }
            (top, Some(next_best)) if top.is_none_or(|top| next_best > top) => {
                support.fragments_favoring_next_best_diplotype += 1;
            }
            _ => {}
        }
    }
    Ok(support)
}

/// Which allele of each repeat variant the chosen diplotype places on each haplotype: each haplotype path holds each
/// repeat at the size of the allele it carries. Haplotypes are ordered by their repeat sizes, compared in catalog
/// variant order (`summarizeRepeatAllelePhasing`, `reviewer/Phasing.cpp:120-162`). A repeated VariantId keeps its
/// first size, as `std::map::emplace` does.
pub fn summarize_repeat_allele_phasing(
    locus_spec: &LocusSpecification,
    chosen_diplotype: &[Path],
    support: &DiplotypeChoiceSupport,
) -> RepeatAllelePhasing {
    let mut repeat_sizes_on_each_haplotype: Vec<Vec<i32>> =
        vec![Vec::new(); chosen_diplotype.len()];
    let mut repeat_variant_ids: Vec<&str> = Vec::new();
    for variant_spec in locus_spec.variant_specs() {
        if variant_spec.classification().variant_type != VariantType::Repeat {
            continue;
        }
        repeat_variant_ids.push(variant_spec.id());
        let repeat_node = variant_spec.nodes()[0];
        for (repeat_sizes, haplotype) in repeat_sizes_on_each_haplotype
            .iter_mut()
            .zip(chosen_diplotype)
        {
            repeat_sizes.push(
                haplotype
                    .node_ids()
                    .iter()
                    .filter(|&&node| node == repeat_node)
                    .count() as i32,
            );
        }
    }
    repeat_sizes_on_each_haplotype.sort();

    RepeatAllelePhasing {
        repeat_size_by_variant_id_on_each_haplotype: repeat_sizes_on_each_haplotype
            .iter()
            .map(|repeat_sizes| {
                let mut repeat_size_by_variant_id = BTreeMap::new();
                for (&variant_id, &repeat_size) in repeat_variant_ids.iter().zip(repeat_sizes) {
                    repeat_size_by_variant_id
                        .entry(variant_id.to_owned())
                        .or_insert(repeat_size);
                }
                repeat_size_by_variant_id
            })
            .collect(),
        number_of_possible_pairings: support.number_of_candidate_diplotypes,
        fragments_supporting_chosen_pairing_over_next_best: support
            .fragments_favoring_top_diplotype,
        fragments_supporting_next_best_pairing_over_chosen: support
            .fragments_favoring_next_best_diplotype,
    }
}

#[cfg(test)]
mod tests {
    //! Port of `tests/ReviewerPhasingTest.cpp`.

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::locus::locus_findings::LocusFindings;
    use crate::reviewer::aligns::test_support::{align, frag, locus_spec, make_findings};
    use crate::reviewer::genotype_paths::get_candidate_diplotypes;

    /// A fragment of two reads aligned to the graph (`makeFrag`, `ReviewerPhasingTest.cpp:57-71`)
    fn make_frag(
        frag_id: &str,
        graph: &Graph,
        read_seq: &str,
        read_align: &str,
        mate_seq: &str,
        mate_align: &str,
    ) -> crate::reviewer::aligns::Frag {
        frag(
            frag_id,
            read_seq,
            align(graph, 0, read_align),
            mate_seq,
            align(graph, 0, mate_align),
        )
    }

    /// A locus with two adjacent repeats, like HTT's CAG and CCG: "ATTCGA(C)*TT(G)*ATGTCG", nodes 0-4
    /// (`makeTwoRepeatLocusSpec`, `ReviewerPhasingTest.cpp:73-85`)
    fn make_two_repeat_locus_spec() -> LocusSpecification {
        locus_spec(
            "TWO_REPEAT_LOCUS",
            "ATTCGA(C)*TT(G)*ATGTCG",
            &[("C_REPEAT", 106, 1), ("G_REPEAT", 109, 3)],
        )
    }

    /// The pairing steps of the REViewer workflow (`phaseRepeatAlleles`, `ReviewerPhasingTest.cpp:101-109`)
    fn phase_repeat_alleles(
        spec: &LocusSpecification,
        findings: &LocusFindings,
        frag_by_id: &FragById,
    ) -> RepeatAllelePhasing {
        let candidates = get_candidate_diplotypes(spec, findings).unwrap();
        let graph = spec.region_graph();
        let scored_diplotypes = score_diplotypes(graph, frag_by_id, &candidates).unwrap();
        summarize_repeat_allele_phasing(
            spec,
            &scored_diplotypes[0].0,
            &compare_top_two_diplotypes(graph, frag_by_id, &scored_diplotypes).unwrap(),
        )
    }

    fn haplotypes(entries: &[&[(&str, i32)]]) -> Vec<BTreeMap<String, i32>> {
        entries
            .iter()
            .map(|haplotype| {
                haplotype
                    .iter()
                    .map(|&(variant_id, size)| (variant_id.to_string(), size))
                    .collect()
            })
            .collect()
    }

    // ReviewerPhasingTest.cpp:114
    #[test]
    fn score_diplotypes_single_diplotype_returns_scored() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let diplotype = vec![Path::new(&graph, 0, &[0, 1, 1, 2], 6)];
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag(
                "frag1",
                &graph,
                "ATTCGAC",
                "0[6M]1[1M]",
                "CATGTCG",
                "1[1M]2[6M]",
            ),
        );
        let result = score_diplotypes(&graph, &frag_by_id, &[diplotype.clone()]).unwrap();
        assert_eq!(1, result.len());
        assert!(result[0].1 > 0);
        assert_eq!(diplotype.len(), result[0].0.len());
    }

    // ReviewerPhasingTest.cpp:140
    #[test]
    fn score_diplotypes_multiple_diplotypes_sorted_by_score_descending() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let diplotype2 = vec![Path::new(&graph, 0, &[0, 1, 1, 2], 6)];
        let diplotype3 = vec![Path::new(&graph, 0, &[0, 1, 1, 1, 2], 6)];
        // The read spans 3 C's, so one of them is an insertion on the path with 2: 14 matches and a gap instead of 15
        // matches, plus the 6 matches of the mate on either path
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag(
                "frag1",
                &graph,
                "ATTCGACCCATGTCG",
                "0[6M]1[1M]1[1M]1[1M]2[6M]",
                "ATGTCG",
                "2[6M]",
            ),
        );
        let candidates = [diplotype2.clone(), diplotype3.clone()];
        assert_eq!(
            vec![(diplotype3, 105), (diplotype2, 92)],
            score_diplotypes(&graph, &frag_by_id, &candidates).unwrap()
        );
    }

    // ReviewerPhasingTest.cpp:167
    #[test]
    fn score_diplotypes_tied_scores_stable_ordering() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let diplotype1 = vec![Path::new(&graph, 0, &[0, 1, 1, 2], 6)];
        let diplotype2 = vec![Path::new(&graph, 0, &[0, 1, 1, 1, 2], 6)];
        // Neither read spans the repeat, so all 16 bases match on both paths
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag(
                "frag1",
                &graph,
                "ATTCGACC",
                "0[6M]1[1M]1[1M]",
                "CCATGTCG",
                "1[1M]1[1M]2[6M]",
            ),
        );
        for candidates in [
            [diplotype1.clone(), diplotype2.clone()],
            [diplotype2, diplotype1],
        ] {
            assert_eq!(
                candidates.clone().map(|diplotype| (diplotype, 80)).to_vec(),
                score_diplotypes(&graph, &frag_by_id, &candidates).unwrap()
            );
        }
    }

    // ReviewerPhasingTest.cpp:193
    #[test]
    fn score_diplotypes_no_fragments_all_diplotypes_score_zero() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let diplotype = vec![Path::new(&graph, 0, &[0, 1, 1, 2], 6)];
        let result = score_diplotypes(&graph, &FragById::new(), &[diplotype]).unwrap();
        assert_eq!(1, result.len());
        assert_eq!(0, result[0].1);
    }

    // ReviewerPhasingTest.cpp:212
    #[test]
    fn score_diplotypes_heterozygous_diplotype_both_haplotypes_scored() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let diplotype = vec![
            Path::new(&graph, 0, &[0, 1, 2], 6),
            Path::new(&graph, 0, &[0, 1, 1, 1, 2], 6),
        ];
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag(
                "frag1",
                &graph,
                "ATTCGAC",
                "0[6M]1[1M]",
                "CATGTCG",
                "1[1M]2[6M]",
            ),
        );
        let result = score_diplotypes(&graph, &frag_by_id, &[diplotype]).unwrap();
        assert_eq!(1, result.len());
        assert!(result[0].1 > 0);
        assert_eq!(2, result[0].0.len());
    }

    // ReviewerPhasingTest.cpp:238
    #[test]
    fn score_diplotypes_fragment_fitting_both_haplotypes_equally_counts_once() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let path_short = Path::new(&graph, 0, &[0, 1, 2], 6);
        let path_long = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 6);
        // Flank-only read and mate: 12 matched bases at 5 points each on either haplotype
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag("frag1", &graph, "ATTCGA", "0[6M]", "ATGTCG", "2[6M]"),
        );
        assert_eq!(
            60,
            score_diplotypes(&graph, &frag_by_id, &[vec![path_short, path_long]]).unwrap()[0].1
        );
    }

    // ReviewerPhasingTest.cpp:252
    #[test]
    fn score_diplotypes_multiple_fragments_scores_accumulate() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let diplotypes = [vec![Path::new(&graph, 0, &[0, 1, 1, 2], 6)]];
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag(
                "frag1",
                &graph,
                "ATTCGACC",
                "0[6M]1[1M]1[1M]",
                "CCATGTCG",
                "1[1M]1[1M]2[6M]",
            ),
        );
        let score1 = score_diplotypes(&graph, &frag_by_id, &diplotypes).unwrap()[0].1;
        frag_by_id.insert(
            "frag2".to_string(),
            make_frag(
                "frag2",
                &graph,
                "ATTCGACC",
                "0[6M]1[1M]1[1M]",
                "CCATGTCG",
                "1[1M]1[1M]2[6M]",
            ),
        );
        let score2 = score_diplotypes(&graph, &frag_by_id, &diplotypes).unwrap()[0].1;
        assert!(score2 > score1);
    }

    // ReviewerPhasingTest.cpp:282
    #[test]
    fn repeat_allele_phasing_fragment_spanning_both_repeats_pairs_short_alleles_together() {
        let spec = make_two_repeat_locus_spec();
        let findings = make_findings(&[("C_REPEAT", &[1, 3]), ("G_REPEAT", &[1, 2])]);
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag(
                "frag1",
                spec.region_graph(),
                "ATTCGACTTGATGTCG",
                "0[6M]1[1M]2[2M]3[1M]4[6M]",
                "ATGTCG",
                "4[6M]",
            ),
        );
        let phasing = phase_repeat_alleles(&spec, &findings, &frag_by_id);
        assert_eq!(
            haplotypes(&[
                &[("C_REPEAT", 1), ("G_REPEAT", 1)],
                &[("C_REPEAT", 3), ("G_REPEAT", 2)]
            ]),
            phasing.repeat_size_by_variant_id_on_each_haplotype
        );
        assert_eq!(2, phasing.number_of_possible_pairings);
        assert_eq!(
            1,
            phasing.fragments_supporting_chosen_pairing_over_next_best
        );
        assert_eq!(
            0,
            phasing.fragments_supporting_next_best_pairing_over_chosen
        );
    }

    // ReviewerPhasingTest.cpp:304
    #[test]
    fn repeat_allele_phasing_fragment_spanning_both_repeats_pairs_short_allele_with_long_allele() {
        let spec = make_two_repeat_locus_spec();
        let findings = make_findings(&[("C_REPEAT", &[1, 3]), ("G_REPEAT", &[1, 2])]);
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag(
                "frag1",
                spec.region_graph(),
                "ATTCGACTTGGATGTCG",
                "0[6M]1[1M]2[2M]3[1M]3[1M]4[6M]",
                "ATGTCG",
                "4[6M]",
            ),
        );
        let phasing = phase_repeat_alleles(&spec, &findings, &frag_by_id);
        assert_eq!(
            haplotypes(&[
                &[("C_REPEAT", 1), ("G_REPEAT", 2)],
                &[("C_REPEAT", 3), ("G_REPEAT", 1)]
            ]),
            phasing.repeat_size_by_variant_id_on_each_haplotype
        );
        assert_eq!(
            1,
            phasing.fragments_supporting_chosen_pairing_over_next_best
        );
        assert_eq!(
            0,
            phasing.fragments_supporting_next_best_pairing_over_chosen
        );
    }

    // ReviewerPhasingTest.cpp:326
    #[test]
    fn repeat_allele_phasing_equal_allele_length_differences_pairs_short_alleles_together() {
        let spec = make_two_repeat_locus_spec();
        let findings = make_findings(&[("C_REPEAT", &[1, 3]), ("G_REPEAT", &[1, 3])]);
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag(
                "frag1",
                spec.region_graph(),
                "ATTCGACTTGATGTCG",
                "0[6M]1[1M]2[2M]3[1M]4[6M]",
                "ATGTCG",
                "4[6M]",
            ),
        );
        let phasing = phase_repeat_alleles(&spec, &findings, &frag_by_id);
        assert_eq!(
            haplotypes(&[
                &[("C_REPEAT", 1), ("G_REPEAT", 1)],
                &[("C_REPEAT", 3), ("G_REPEAT", 3)]
            ]),
            phasing.repeat_size_by_variant_id_on_each_haplotype
        );
        assert_eq!(
            1,
            phasing.fragments_supporting_chosen_pairing_over_next_best
        );
        assert_eq!(
            0,
            phasing.fragments_supporting_next_best_pairing_over_chosen
        );
    }

    // ReviewerPhasingTest.cpp:347
    #[test]
    fn repeat_allele_phasing_no_fragment_spans_both_repeats_supports_neither_pairing() {
        let spec = make_two_repeat_locus_spec();
        let findings = make_findings(&[("C_REPEAT", &[1, 3]), ("G_REPEAT", &[1, 2])]);
        let mut frag_by_id = FragById::new();
        frag_by_id.insert(
            "frag1".to_string(),
            make_frag(
                "frag1",
                spec.region_graph(),
                "ATTCGA",
                "0[6M]",
                "ATGTCG",
                "4[6M]",
            ),
        );
        let phasing = phase_repeat_alleles(&spec, &findings, &frag_by_id);
        assert_eq!(2, phasing.number_of_possible_pairings);
        assert_eq!(
            0,
            phasing.fragments_supporting_chosen_pairing_over_next_best
        );
        assert_eq!(
            0,
            phasing.fragments_supporting_next_best_pairing_over_chosen
        );
    }

    // ReviewerPhasingTest.cpp:364
    #[test]
    fn repeat_allele_phasing_one_homozygous_repeat_single_possible_pairing() {
        let spec = make_two_repeat_locus_spec();
        let findings = make_findings(&[("C_REPEAT", &[2, 2]), ("G_REPEAT", &[1, 2])]);
        let phasing = phase_repeat_alleles(&spec, &findings, &FragById::new());
        assert_eq!(
            haplotypes(&[
                &[("C_REPEAT", 2), ("G_REPEAT", 1)],
                &[("C_REPEAT", 2), ("G_REPEAT", 2)]
            ]),
            phasing.repeat_size_by_variant_id_on_each_haplotype
        );
        assert_eq!(1, phasing.number_of_possible_pairings);
    }
}
