//! The haplotype paths of a locus's genotype (port of `reviewer/GenotypePaths.{hh,cpp}`).

use std::collections::{BTreeMap, BTreeSet};

use graphtools::{Graph, NodeId, Path};

use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::LocusSpecification;
use crate::locus::variant_specification::VariantType;
use crate::{Error, Result};

/// One haplotype path per allele: two for a diploid genotype, one for a haploid one (`reviewer/GenotypePaths.hh:39`).
pub type Diplotype = Vec<Path>;

/// The repeat allele sizes (short, then long for a diploid genotype) of variant `variant_id`
/// (`extractRepeatLengths`, `reviewer/GenotypePaths.cpp:50-78`).
fn extract_repeat_lengths(findings: &LocusFindings, variant_id: &str) -> Result<Vec<i32>> {
    let genotype = findings
        .findings_for_each_variant
        .get(variant_id)
        .ok_or_else(|| Error::msg(format!("No findings for variant {variant_id}")))?
        .as_repeat()
        .ok_or_else(|| Error::msg(format!("Variant {variant_id} is not a repeat variant")))?
        .genotype
        .as_ref()
        .ok_or_else(|| {
            Error::msg(format!(
                "Cannot create a plot because the genotype of {variant_id} is missing"
            ))
        })?;
    let mut sizes = vec![genotype.short_allele_size_in_units()];
    if genotype.num_alleles() == 2 {
        sizes.push(genotype.long_allele_size_in_units());
    }
    Ok(sizes)
}

/// The node sequence of each allele of each repeat variant, by repeat node: a (CAG)* repeat on node 1 with genotype 3/4
/// gives `{1: [[1, 1, 1], [1, 1, 1, 1]]}` (`getGenotypeNodesByRepeatNode`, `reviewer/GenotypePaths.cpp:89-116`).
fn get_genotype_nodes_by_repeat_node(
    locus_spec: &LocusSpecification,
    findings: &LocusFindings,
) -> Result<BTreeMap<NodeId, Vec<Vec<NodeId>>>> {
    let mut genotype_nodes_by_repeat_node = BTreeMap::new();
    for variant_spec in locus_spec.variant_specs() {
        if variant_spec.classification().variant_type == VariantType::SmallVariant {
            return Err(Error::msg(
                "REViewer does not accept locus definitions containing small variants (e.g. '(A|T)').",
            ));
        }
        let repeat_node = variant_spec.nodes()[0];
        // C++ throws std::length_error for a negative size, which a genotype never has
        let genotype_nodes: Vec<Vec<NodeId>> = extract_repeat_lengths(findings, variant_spec.id())?
            .into_iter()
            .map(|repeat_len| {
                usize::try_from(repeat_len)
                    .map(|len| vec![repeat_node; len])
                    .map_err(|_| {
                        Error::msg(format!(
                            "Variant {} has a negative allele size {repeat_len}",
                            variant_spec.id()
                        ))
                    })
            })
            .collect::<Result<_>>()?;
        genotype_nodes_by_repeat_node
            .entry(repeat_node)
            .or_insert(genotype_nodes);
    }
    Ok(genotype_nodes_by_repeat_node)
}

/// Extends each diplotype by each pairing of its haplotypes with the extension's alleles: one diplotype per haploid
/// diplotype, two per diploid one (`extendDiplotype`, `reviewer/GenotypePaths.cpp:118-153`). As in a C++ release
/// build, a haploid diplotype takes the extension's first allele, and a diploid one takes the extension's first and
/// last alleles, whatever the extension's size.
fn extend_diplotype(
    genotypes: &[Vec<Vec<NodeId>>],
    genotype_extension: &[Vec<NodeId>],
) -> Vec<Vec<Vec<NodeId>>> {
    let concat = |haplotype: &[NodeId], extension: &[NodeId]| -> Vec<NodeId> {
        haplotype.iter().chain(extension).copied().collect()
    };
    let extension_first = &genotype_extension[0];
    let extension_last = &genotype_extension[genotype_extension.len() - 1];
    let mut extended_genotypes = Vec::new();
    for genotype in genotypes {
        let first = &genotype[0];
        if genotype.len() == 1 {
            extended_genotypes.push(vec![concat(first, extension_first)]);
        } else {
            let last = &genotype[genotype.len() - 1];
            extended_genotypes.push(vec![
                concat(first, extension_first),
                concat(last, extension_last),
            ]);
            extended_genotypes.push(vec![
                concat(first, extension_last),
                concat(last, extension_first),
            ]);
        }
    }
    extended_genotypes
}

/// Every diplotype of the locus that has each repeat at its genotyped size, with the haplotypes of each diplotype in
/// a canonical order (the larger path first), sorted and without duplicates. Every haplotype path runs from the first
/// base of the left flank (node 0) to the last base of the right flank (the last node).
///
/// Fails, with the C++ messages, when the locus has a small variant or a repeat variant lacks a genotype
/// (`getCandidateDiplotypes`, `reviewer/GenotypePaths.cpp:155-211`).
pub fn get_candidate_diplotypes(
    locus_spec: &LocusSpecification,
    findings: &LocusFindings,
) -> Result<Vec<Diplotype>> {
    let graph = locus_spec.region_graph();
    let genotype_nodes_by_repeat_node = get_genotype_nodes_by_repeat_node(locus_spec, findings)?;

    // Assume that all variants have the same number of alleles
    let num_alleles = genotype_nodes_by_repeat_node
        .values()
        .next()
        .map_or(2, |genotype_nodes| genotype_nodes.len());

    let mut nodes_by_diplotype: Vec<Vec<Vec<NodeId>>> = vec![vec![vec![0]; num_alleles]];
    for node in 1..graph.num_nodes() as NodeId {
        match genotype_nodes_by_repeat_node.get(&node) {
            Some(genotype_nodes) => {
                nodes_by_diplotype = extend_diplotype(&nodes_by_diplotype, genotype_nodes);
            }
            None => {
                for haplotype_nodes in nodes_by_diplotype.iter_mut().flatten() {
                    haplotype_nodes.push(node);
                }
            }
        }
    }

    // Unchecked, as in the C++ release build: a 0-unit allele of an unskippable repeat gives a haplotype path that skips
    // the repeat node without an edge
    let right_flank_length = graph.node_seq(graph.num_nodes() as NodeId - 1).len() as i32;
    let mut diplotypes: Vec<Diplotype> = nodes_by_diplotype
        .iter()
        .map(|diplotype_nodes| {
            let mut diplotype: Diplotype = diplotype_nodes
                .iter()
                .map(|haplotype_nodes| Path::new_unchecked(0, haplotype_nodes, right_flank_length))
                .collect();
            // Diplotypes that differ only in the order of their haplotypes are the same diplotype
            let last = diplotype.len() - 1;
            if diplotype[0] < diplotype[last] {
                diplotype.swap(0, last);
            }
            diplotype
        })
        .collect();

    diplotypes.sort();
    diplotypes.dedup();
    Ok(diplotypes)
}

/// A path as `(LF)(CAG){3}(RF)`: each distinct node once, flanks abbreviated, repeat nodes with their unit count
/// (`summarizePath`, `reviewer/GenotypePaths.cpp:213-252`).
fn summarize_path(graph: &Graph, path: &Path) -> String {
    let mut summary = String::new();
    let mut observed_nodes = BTreeSet::new();
    for &node_id in path.node_ids() {
        if !observed_nodes.insert(node_id) {
            continue;
        }
        if node_id == 0 {
            summary += "(LF)";
        } else if node_id as usize + 1 == graph.num_nodes() {
            summary += "(RF)";
        } else {
            summary += &format!("({})", graph.node_seq(node_id));
            if graph.has_edge(node_id, node_id) {
                let num_motifs = path
                    .node_ids()
                    .iter()
                    .filter(|&&node| node == node_id)
                    .count();
                summary += &format!("{{{num_motifs}}}");
            }
        }
    }
    summary
}

/// A diplotype as `<first path>/<second path>`, each as `(LF)(CAG){3}(RF)` (C++ `operator<<` for `Diplotype`,
/// `reviewer/GenotypePaths.cpp:254-262`).
pub fn summarize_diplotype(graph: &Graph, diplotype: &[Path]) -> String {
    let mut summary = summarize_path(graph, &diplotype[0]);
    if diplotype.len() == 2 {
        summary += "/";
        summary += &summarize_path(graph, &diplotype[1]);
    }
    summary
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::common::AlleleCount;
    use crate::locus::variant_findings::{RepeatFindings, SmallVariantFindings, VariantFindings};
    use crate::reviewer::aligns::test_support::{locus_spec, make_findings};

    // Port of ehunter/tests/ReviewerGenotypePathsTest.cpp

    /// "ATTCGA(CAG)*ATGTCG" with a repeat variant on node 1
    fn create_test_locus_spec() -> LocusSpecification {
        create_locus_spec("ATTCGA(CAG)*ATGTCG")
    }

    /// A locus with a repeat variant on node 1
    fn create_locus_spec(locus_structure: &str) -> LocusSpecification {
        locus_spec("TEST_LOCUS", locus_structure, &[("TEST_VARIANT", 106, 1)])
    }

    fn diplotypes_for(allele_sizes: &[i32]) -> Vec<Diplotype> {
        get_candidate_diplotypes(
            &create_test_locus_spec(),
            &make_findings(&[("TEST_VARIANT", allele_sizes)]),
        )
        .unwrap()
    }

    /// The error for the test locus whose variant has the given findings
    fn error_for(variant_findings: Option<VariantFindings>) -> Error {
        let mut findings = LocusFindings::default();
        findings
            .findings_for_each_variant
            .extend(variant_findings.map(|findings| ("TEST_VARIANT".to_owned(), findings)));
        get_candidate_diplotypes(&create_test_locus_spec(), &findings).unwrap_err()
    }

    fn count_repeat_nodes(path: &Path) -> usize {
        path.node_ids().iter().filter(|&&node| node == 1).count()
    }

    #[test]
    fn homozygous_genotype_single_diplotype_with_same_path_twice() {
        let diplotypes = diplotypes_for(&[3, 3]);
        assert_eq!(1, diplotypes.len());
        let diplotype = &diplotypes[0];
        assert_eq!(2, diplotype.len());
        assert_eq!(diplotype[0], diplotype[1]);
        assert_eq!(&[0, 1, 1, 1, 2], diplotype[0].node_ids());
    }

    #[test]
    fn heterozygous_genotype_single_diplotype_with_two_different_paths() {
        let diplotypes = diplotypes_for(&[2, 4]);
        assert_eq!(1, diplotypes.len());
        let diplotype = &diplotypes[0];
        assert_eq!(2, diplotype.len());
        assert_ne!(diplotype[0].node_ids(), diplotype[1].node_ids());
        let counts = (
            count_repeat_nodes(&diplotype[0]),
            count_repeat_nodes(&diplotype[1]),
        );
        assert!(counts == (2, 4) || counts == (4, 2));
    }

    #[test]
    fn zero_repeat_count_path_with_no_repeat_nodes() {
        let diplotypes = diplotypes_for(&[0, 2]);
        assert_eq!(1, diplotypes.len());
        let diplotype = &diplotypes[0];
        assert_eq!(2, diplotype.len());
        let counts = (
            count_repeat_nodes(&diplotype[0]),
            count_repeat_nodes(&diplotype[1]),
        );
        assert!(counts == (0, 2) || counts == (2, 0));
    }

    #[test]
    fn large_repeat_size_path_keeps_genotyped_size() {
        let diplotypes = diplotypes_for(&[10, 500]);
        assert_eq!(1, diplotypes.len());
        let mut repeat_counts: Vec<usize> = diplotypes[0].iter().map(count_repeat_nodes).collect();
        repeat_counts.sort();
        assert_eq!(vec![10, 500], repeat_counts);
    }

    #[test]
    fn haploid_genotype_single_path_in_diplotype() {
        let diplotypes = diplotypes_for(&[5]);
        assert_eq!(1, diplotypes.len());
        assert_eq!(1, diplotypes[0].len());
        assert_eq!(5, count_repeat_nodes(&diplotypes[0][0]));
    }

    #[test]
    fn no_genotype_throws_exception() {
        assert_eq!(
            Error::msg("Cannot create a plot because the genotype of TEST_VARIANT is missing"),
            error_for(Some(VariantFindings::Repeat(Box::new(
                RepeatFindings::low_depth(AlleleCount::Two)
            ))))
        );
    }

    #[test]
    fn missing_variant_findings_throws_exception() {
        assert_eq!(
            Error::msg("No findings for variant TEST_VARIANT"),
            error_for(None)
        );
    }

    #[test]
    fn small_variant_findings_throw_exception() {
        assert_eq!(
            Error::msg("Variant TEST_VARIANT is not a repeat variant"),
            error_for(Some(VariantFindings::Small(
                SmallVariantFindings::low_depth(AlleleCount::Two)
            )))
        );
    }

    #[test]
    fn diplotype_output_stream_homozygous_diplotype_outputs_correct_format() {
        let diplotypes = diplotypes_for(&[2, 2]);
        let spec = create_test_locus_spec();
        assert_eq!(1, diplotypes.len());
        let output = summarize_diplotype(spec.region_graph(), &diplotypes[0]);
        assert!(output.contains("CAG"));
        assert_eq!("(LF)(CAG){2}(RF)/(LF)(CAG){2}(RF)", output);
    }

    #[test]
    fn diplotype_output_stream_heterozygous_diplotype_outputs_correct_format() {
        let diplotypes = diplotypes_for(&[1, 3]);
        let spec = create_test_locus_spec();
        assert_eq!(1, diplotypes.len());
        let output = summarize_diplotype(spec.region_graph(), &diplotypes[0]);
        assert!(output.contains("CAG"));
        assert!(output.contains('/'));
        // Paths compare by their node lists, so the 1-unit path (0, 1, 2) comes after the 3-unit one (0, 1, 1, ...)
        assert_eq!("(LF)(CAG){1}(RF)/(LF)(CAG){3}(RF)", output);
    }

    // A 0-unit allele of an unskippable repeat (the oracle genotyper calls one, e.g. 0/0 for a (TCTGGA)+ repeat) gives a
    // haplotype path that skips the repeat node without an edge. The C++ release build draws it, so the path is built with
    // Path::new_unchecked (Path::new would panic on it in builds with debug assertions).
    #[test]
    fn zero_units_of_an_unskippable_repeat_give_a_path_that_skips_it_and_reviewer_draws_it() {
        use std::collections::BTreeSet;

        use crate::core::genomic_region::GenomicRegion;
        use crate::reviewer::aligns::test_support::{align, frag};
        use crate::reviewer::aligns::FragById;
        use crate::reviewer::compressed_read_viz::encode_compressed_read_viz;
        use crate::reviewer::flanking_variants_by_allele::find_flanking_variants_by_allele;
        use crate::reviewer::frag_len_filter::resolve_by_frag_len;
        use crate::reviewer::lane_plot::{generate_blueprint, FeatureType};
        use crate::reviewer::origin::get_best_frag_assignment;
        use crate::reviewer::projection::project;
        use crate::reviewer::rng::Mt19937;

        let left_flank = "ACGTTGCA".repeat(8)[..60].to_string();
        let right_flank = "TTGACCAG".repeat(8)[..60].to_string();
        let spec = create_locus_spec(&format!("{left_flank}(CAG)+{right_flank}"));
        let graph = spec.region_graph();
        assert!(!graph.has_edge(0, 2));
        let diplotypes =
            get_candidate_diplotypes(&spec, &make_findings(&[("TEST_VARIANT", &[0, 0])])).unwrap();
        assert_eq!(1, diplotypes.len());
        assert_eq!("(0@0)-(2@60)", diplotypes[0][0].encode());
        assert_eq!(
            "(LF)(RF)/(LF)(RF)",
            summarize_diplotype(graph, &diplotypes[0])
        );

        // A read with one CAG, starting inside the clipped part of the left flank, and its mate in the right flank
        let read_bases = format!("{}CAG{}", &left_flank[5..], &right_flank[..20]);
        let frag_by_id = FragById::from([(
            "frag".to_owned(),
            frag(
                "frag",
                &read_bases,
                align(graph, 5, "0[55M]1[3M]2[20M]"),
                &right_flank[20..50],
                align(graph, 20, "2[30M]"),
            ),
        )]);
        let pair_path_aligns = project(graph, &diplotypes[0], &frag_by_id).unwrap();
        let projected = &pair_path_aligns["frag"].read_aligns[0].align;
        assert_eq!("(0@5)-(2@20)", projected.path().encode());
        assert_eq!("0[55M3I]2[20M]", projected.generate_cigar());
        let frag_path_aligns = resolve_by_frag_len(100, &pair_path_aligns);
        let assignment =
            get_best_frag_assignment(&frag_path_aligns, &mut Mt19937::new(14345)).unwrap();

        let lane_plots = generate_blueprint(
            graph,
            diplotypes[0].clone(),
            &frag_by_id,
            &assignment,
            &frag_path_aligns,
        )
        .unwrap();
        let read_features: Vec<FeatureType> = lane_plots
            .iter()
            .flat_map(|lane_plot| &lane_plot[2..])
            .flat_map(|lane| &lane.segments)
            .flat_map(|segment| &segment.features)
            .map(|feature| feature.feature_type)
            .collect();
        assert_eq!(
            vec![
                FeatureType::Rect,
                FeatureType::VerticalLine,
                FeatureType::Rect
            ],
            read_features
        );
        assert!(encode_compressed_read_viz(
            graph,
            diplotypes[0].clone(),
            &frag_by_id,
            &assignment,
            &frag_path_aligns
        )
        .unwrap()
        .is_some());
        let regions = vec![
            GenomicRegion::new(0, 1000, 1060),
            GenomicRegion::new(0, 1060, 1060),
            GenomicRegion::new(0, 1060, 1120),
        ];
        let entries = find_flanking_variants_by_allele(
            graph,
            &regions,
            b'G',
            &diplotypes[0],
            &frag_by_id,
            &frag_path_aligns,
            &assignment,
            &BTreeSet::new(),
        )
        .unwrap();
        assert_eq!(1, entries.len());
        assert!(entries[0].variants.is_empty());
    }
}
