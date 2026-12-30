//! Adds the motif composition of a locus's repeat, and with it the longest pure segments, to its findings where
//! `--output-motif-composition` or the catalog's OutputMotifComposition asks for it (port of `addMotifComposition`,
//! `sample/HtsLowMemStreamingHelpers.cpp:1451-1564`).
//! Seeking mode calls it after genotyping a locus; optimized-streaming mode calls it from its quick path, for a
//! zero-coverage locus, and after full genotyping.

use crate::core::genomic_region::GenomicRegion;
use crate::core::params::{MotifCompositionMode, ProgramParameters};
use crate::core::read::FullReadPair;
use crate::core::reference::FastaReference;
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::LocusSpecification;
use crate::locus::longest_pure_segments::estimate_longest_pure_segments;
use crate::locus::motif_composition::{
    compute_motif_composition, is_eligible_for_motif_composition, validate_known_motifs,
    MotifComposition, MotifCompositionLocus,
};
use crate::locus::variant_findings::VariantFindings;
use crate::Result;

/// Reference bases taken on each side of the repeat for the flank anchors and flank repeats (`kFlankLength`,
/// `sample/HtsLowMemStreamingHelpers.cpp:1517`)
const FLANK_LENGTH: i64 = 30;

/// Computes the motif composition of the locus's repeat from `read_pairs` (copies of the locus's reads as decoded,
/// before graph alignment reverse-complements them), and sets it in the repeat's findings. Applies only to loci with a
/// single repeat variant (small variants may sit alongside it) whose motif is between 2 bp and a third of
/// `typical_read_length`, and for which [`LocusSpecification::output_motif_composition`] is true; other loci get no
/// composition. With no reads at all, the locus gets an empty composition without reading the reference, except under
/// `loci-with-non-ref-motifs`, so that every eligible locus written to the JSON has the motif counts. Where the repeat
/// has a genotype and consensus sequences, the composition also gives its longest pure segments; the consensus
/// sequences are built for that also under `--disable-consensus-sequences`, unlike in C++. Fails only if the reference
/// cannot be read (`addMotifComposition`, `sample/HtsLowMemStreamingHelpers.cpp:1451-1564`).
pub fn add_motif_composition(
    params: &ProgramParameters,
    reference: &FastaReference,
    locus_spec: &LocusSpecification,
    locus_findings: &mut LocusFindings,
    read_pairs: &[&FullReadPair],
    typical_read_length: i32,
) -> Result<()> {
    if !locus_spec.output_motif_composition() {
        return Ok(());
    }
    // Loci with a single repeat only; small variants elsewhere in the locus do not matter
    let Some(variant_spec) = locus_spec.only_repeat_variant_spec() else {
        return Ok(());
    };
    let motif = locus_spec.region_graph().node_seq(variant_spec.nodes()[0]);
    if !is_eligible_for_motif_composition(motif.len() as i32, typical_read_length) {
        // The loader has already rejected the field at a locus whose motif is too short
        if params.motif_composition_mode == MotifCompositionMode::FromCatalog {
            log::warn!(
                "Locus {}: ignoring \"OutputMotifComposition\": true, since the motif ({} bp) is longer than a third of \
                 the read length ({} bp)",
                locus_spec.locus_id(),
                motif.len(),
                typical_read_length
            );
        }
        return Ok(());
    }
    let mean_fragment_length = locus_findings.stats.mean_frag_length();
    let mean_read_length = locus_findings.stats.mean_read_length();
    let Some(repeat_findings) = locus_findings
        .findings_for_each_variant
        .get_mut(variant_spec.id())
        .and_then(VariantFindings::as_repeat_mut)
    else {
        return Ok(());
    };

    let only_loci_with_non_ref_motifs =
        params.motif_composition_mode == MotifCompositionMode::LociWithNonRefMotifs;
    if read_pairs.is_empty() {
        if !only_loci_with_non_ref_motifs {
            repeat_findings.motif_composition = Some(MotifComposition::default());
        }
        return Ok(());
    }

    let reference_locus = variant_spec.reference_locus();
    let contig_index = reference_locus.contig_index;
    let contig_size = reference.contig_info().contig_size(contig_index);
    let locus = MotifCompositionLocus {
        contig_index,
        locus_start: reference_locus.start,
        locus_end: reference_locus.end,
        catalog_motif: motif.to_string(),
        reference_repeat_sequence: reference.get_region_sequence(reference_locus)?,
        known_motifs: validate_known_motifs(
            locus_spec.known_motifs(),
            motif.len() as i32,
            locus_spec.locus_id(),
        ),
        left_flank_sequence: reference.get_region_sequence(&GenomicRegion::new(
            contig_index,
            0.max(reference_locus.start - FLANK_LENGTH),
            reference_locus.start,
        ))?,
        right_flank_sequence: reference.get_region_sequence(&GenomicRegion::new(
            contig_index,
            reference_locus.end,
            contig_size.min(reference_locus.end + FLANK_LENGTH),
        ))?,
        mean_fragment_length,
    };

    // The consensus sequences are set by now, on every genotyping path
    let estimates_longest_pure_segments =
        repeat_findings.genotype.is_some() && !repeat_findings.consensus_sequences.is_empty();
    // The reads' pure runs are used only by the full-genotyper estimate of the longest pure segments
    let collect_read_run_evidence =
        estimates_longest_pure_segments && !repeat_findings.quick_genotype;
    // The two sequence haplotypes of a full-genotyper call whose alleles have the same size
    let haplotypes = match &repeat_findings.consensus_sequences[..] {
        [first, second]
            if !repeat_findings.quick_genotype
                && first.len() == second.len()
                && first != second =>
        {
            Some([first.as_bytes(), second.as_bytes()])
        }
        _ => None,
    };
    let Some(mut motif_composition) = compute_motif_composition(
        &locus,
        i64::from(params.heuristics.region_extension_length),
        read_pairs,
        repeat_findings.genotype.as_ref(),
        only_loci_with_non_ref_motifs,
        collect_read_run_evidence,
        haplotypes,
        repeat_findings.quick_genotype,
    ) else {
        return Ok(());
    };
    if estimates_longest_pure_segments {
        if let Some(genotype) = &repeat_findings.genotype {
            repeat_findings.longest_pure_segments = estimate_longest_pure_segments(
                &repeat_findings.consensus_sequences,
                &repeat_findings.consensus_read_support,
                &repeat_findings.parts_of_alleles_missing_from_consensus,
                &motif_composition,
                genotype,
                mean_read_length,
                repeat_findings.quick_genotype,
            );
        }
    }

    // Free the reads' pure runs before the composition is kept with the locus's findings
    for counts in [
        &mut motif_composition.locus,
        &mut motif_composition.allele1,
        &mut motif_composition.allele2,
    ] {
        counts.read_run_evidence.clear();
    }
    repeat_findings.motif_composition = Some(motif_composition);
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::catalog::loading::load_catalog_for_analysis;
    use crate::catalog::spec_decoding::convert_locus_descriptions_to_locus_specs;
    use crate::core::contig_info::ReferenceContigInfo;
    use crate::core::params::{InputPaths, OutputPaths};
    use crate::locus::locus_specification::PlotPolicy;
    use crate::locus::longest_pure_segments::{AlleleLongestPureSegment, MotifLongestPureSegments};
    use crate::modes::seeking::hts_seeking_sample_analysis;

    const E2E_DATA_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/e2e/data");

    /// Every repeat's findings of a seeking-mode run, by VariantId
    fn run_seeking_mode(
        fixture: &str,
        reads: &str,
        reference: &str,
        mode: MotifCompositionMode,
    ) -> BTreeMap<String, crate::locus::variant_findings::RepeatFindings> {
        let directory = format!("{E2E_DATA_DIR}/{fixture}");
        let params = ProgramParameters {
            input_paths: InputPaths {
                hts_file: format!("{directory}/{reads}"),
                reference: format!("{directory}/{reference}"),
                catalog: format!("{directory}/variant_catalog.json"),
                hts_index_file: String::new(),
            },
            output_paths: OutputPaths::default(),
            motif_composition_mode: mode,
            ..ProgramParameters::default()
        };
        let contig_info =
            ReferenceContigInfo::from_reads_header(&params.input_paths.hts_file).unwrap();
        let reference = FastaReference::new(&params.input_paths.reference, contig_info).unwrap();
        let (locus_descriptions, _, typical_read_length) =
            load_catalog_for_analysis(&params, reference.contig_info()).unwrap();
        let (region_catalog, _) = convert_locus_descriptions_to_locus_specs(
            &locus_descriptions,
            &params.heuristics,
            &reference,
            PlotPolicy::None,
        );
        hts_seeking_sample_analysis(
            &params,
            &region_catalog,
            reference.contig_info(),
            typical_read_length,
        )
        .unwrap()
        .into_iter()
        .flatten()
        .flat_map(|findings| findings.findings_for_each_variant)
        .filter_map(|(variant_id, findings)| match findings {
            VariantFindings::Repeat(findings) => Some((variant_id, *findings)),
            VariantFindings::Small(_) => None,
        })
        .collect()
    }

    #[test]
    fn each_mode_adds_the_compositions_its_loci_qualify_for() {
        let compositions = |mode| {
            run_seeking_mode(
                "parallel_processing_fixtures",
                "reads.bam",
                "reference.fa",
                mode,
            )
            .into_iter()
            .map(|(variant_id, findings)| (variant_id, findings.motif_composition))
            .collect::<BTreeMap<_, _>>()
        };
        // The repeats with reads get counts and CHR3_GAA, which has none, an empty composition; the repeat of a
        // locus with a small variant beside it qualifies too (motif_composition_modes_tests.py)
        let all_loci = compositions(MotifCompositionMode::AllLoci);
        for variant_id in ["CHR1_CAG", "CHR2_CCG", "CHR4_MULTI_chr4:1405-1475"] {
            assert!(
                !all_loci[variant_id].as_ref().unwrap().motifs.is_empty(),
                "{variant_id}"
            );
        }
        assert_eq!(all_loci["CHR3_GAA"], Some(MotifComposition::default()));
        // The catalog has no KnownMotifs or OutputMotifComposition, and every locus has its reference motif only
        for mode in [
            MotifCompositionMode::LociWithKnownMotifs,
            MotifCompositionMode::LociWithNonRefMotifs,
            MotifCompositionMode::FromCatalog,
            MotifCompositionMode::Never,
        ] {
            assert!(compositions(mode).values().all(Option::is_none), "{mode}");
        }
    }

    #[test]
    fn repeats_with_consensus_sequences_get_the_oracles_longest_pure_segments() {
        let findings = run_seeking_mode(
            "parallel_processing_fixtures",
            "reads.bam",
            "reference.fa",
            MotifCompositionMode::AllLoci,
        );
        // The oracle's values; CHR3_GAA has no genotype, and the locus of CHR4_MULTI, which has a small variant, no
        // consensus sequences
        for (variant_id, motif, lps) in [("CHR1_CAG", "CAG", 15), ("CHR2_CCG", "CCG", 12)] {
            let segment = AlleleLongestPureSegment {
                lps: Some(lps),
                lowest_lps: lps,
                highest_lps: lps,
            };
            assert_eq!(
                findings[variant_id].longest_pure_segments,
                [MotifLongestPureSegments {
                    motif: motif.to_string(),
                    alleles: vec![segment; 2],
                }]
            );
        }
        for variant_id in ["CHR3_GAA", "CHR4_MULTI_chr4:1405-1475"] {
            assert!(
                findings[variant_id].longest_pure_segments.is_empty(),
                "{variant_id}"
            );
        }
    }

    #[test]
    fn rfc1_fixture_samples_get_the_calls_of_the_cpp_oracle() {
        // tests/e2e/data/rfc1_fixtures/README.md
        let expected = [
            ("normal", "normal", "no expanded allele"),
            (
                "het_benign_expansion",
                "normal",
                "1 expanded benign allele, 1 short reference allele",
            ),
            (
                "benign_expansion",
                "normal",
                "2 expanded alleles (possibly reference)",
            ),
            (
                "carrier",
                "carrier",
                "1 expanded pathogenic allele, 1 short reference allele",
            ),
            (
                "expanded_carrier",
                "carrier",
                "1 expanded pathogenic allele, 1 expanded benign allele",
            ),
            (
                "potential_carrier",
                "potential carrier",
                "2 expanded alleles with >30% pathogenic kmers",
            ),
            ("affected", "affected", "2 expanded pathogenic alleles"),
        ];
        for (sample, call, description) in expected {
            let findings = run_seeking_mode(
                "rfc1_fixtures",
                &format!("rfc1_{sample}.bam"),
                "reference.fa.gz",
                MotifCompositionMode::AllLoci,
            );
            let rfc1 = &findings["RFC1"];
            let status = rfc1.rfc1_status.as_ref().unwrap();
            assert_eq!(
                (status.call.label(), status.description.as_str()),
                (call, description),
                "{sample}"
            );
            assert!(rfc1.motif_composition.is_some(), "{sample}");
        }
    }
}
