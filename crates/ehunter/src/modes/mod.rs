//! The analysis modes: how a locus's reads are collected and how the loci are spread over the worker threads.

pub mod motif_composition;
pub mod offtarget_read_pairs;
pub mod optimized_streaming;
pub mod seeking;

use crate::core::params::ProgramParameters;
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::locus::locus_analyzer::{GenotypingSettings, ReviewerOutputs};
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::{LocusSpecification, PlotPolicy};
use crate::locus::variant_findings::VariantFindings;
use crate::{Error, Result};

/// Whether the consensus sequences are built at a locus: to write them, or to get the longest pure segments from them,
/// which come with the motif composition of a locus's only repeat.
pub(crate) fn needs_consensus_sequences(
    params: &ProgramParameters,
    locus_spec: &LocusSpecification,
) -> bool {
    params.enable_consensus_sequences
        || (locus_spec.output_motif_composition()
            && locus_spec.only_repeat_variant_spec().is_some())
}

/// The genotyping settings of a locus, from the command line (the `LocusAnalyzer` constructor arguments of
/// `sample/HtsSeekingSampleAnalysis.cpp:446-450` and `analyze`'s sex and output prefix, `:657-658`).
pub fn genotyping_settings<'a>(
    params: &'a ProgramParameters,
    locus_spec: &LocusSpecification,
) -> GenotypingSettings<'a> {
    GenotypingSettings {
        sample_sex: params.sample.sex,
        heuristics: &params.heuristics,
        reviewer_outputs: ReviewerOutputs {
            allele_quality_metrics: params.enable_allele_quality_metrics,
            consensus_sequences: needs_consensus_sequences(params, locus_spec),
            flanking_variants: params.enable_flanking_variants,
            compressed_read_viz: params.enable_compressed_read_viz,
        },
        output_prefix: &params.output_paths.output_prefix,
        bamlet_output: params.enable_bamlet_output,
    }
}

/// The plot policy that `--disable-all-plots` and `--plot-all` give every locus; without either, the plot conditions of
/// each locus decide (`app/ExpansionHunter.cpp:297-311`, `applyPlotPolicyFromCommandLine`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:148-158`).
pub fn plot_policy(params: &ProgramParameters) -> PlotPolicy {
    if params.disable_all_plots {
        PlotPolicy::None
    } else if params.plot_all {
        PlotPolicy::All
    } else {
        PlotPolicy::Conditional
    }
}

/// Whether both alleles of a repeat genotype have the reference size (`isRepeatGenotypeHomRef`,
/// `sample/HtsLowMemStreamingHelpers.cpp:44-48`)
pub(crate) fn is_repeat_genotype_hom_ref(
    genotype: &RepeatGenotype,
    reference_size_in_units: i64,
) -> bool {
    i64::from(genotype.short_allele_size_in_units()) == reference_size_in_units
        && i64::from(genotype.long_allele_size_in_units()) == reference_size_in_units
}

/// Whether `--skip-hom-ref` / `--skip-missing-genotypes` leave a locus out: every variant is hom-ref (with
/// `skip_hom_ref`) or has no genotype (with `skip_missing`). A locus with no findings is kept. Port of
/// `shouldFilterLocus` (`sample/HtsLowMemStreamingHelpers.cpp:51-112`), which both modes use.
pub fn should_filter_locus(
    locus_spec: &LocusSpecification,
    locus_findings: &LocusFindings,
    skip_hom_ref: bool,
    skip_missing: bool,
) -> Result<bool> {
    if (!skip_hom_ref && !skip_missing) || locus_findings.findings_for_each_variant.is_empty() {
        return Ok(false);
    }
    for (variant_id, findings) in &locus_findings.findings_for_each_variant {
        let (has_genotype, is_hom_ref) = match findings {
            VariantFindings::Repeat(findings) => match &findings.genotype {
                Some(genotype) => {
                    let variant_spec = locus_spec.get_variant_spec_by_id(variant_id)?;
                    let repeat_unit = locus_spec.region_graph().node_seq(variant_spec.nodes()[0]);
                    if repeat_unit.is_empty() {
                        return Err(Error::msg(format!(
                            "Repeat unit sequence is empty for locus {} variant {variant_id}",
                            locus_spec.locus_id()
                        )));
                    }
                    let reference_size_in_units =
                        variant_spec.reference_locus().length() / repeat_unit.len() as i64;
                    (
                        true,
                        is_repeat_genotype_hom_ref(genotype, reference_size_in_units),
                    )
                }
                None => (false, false),
            },
            VariantFindings::Small(findings) => (
                findings.genotype.is_some(),
                findings
                    .genotype
                    .is_some_and(|genotype| genotype.is_hom_ref()),
            ),
        };
        let is_skippable = (skip_hom_ref && is_hom_ref) || (skip_missing && !has_genotype);
        if !is_skippable {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::core::common::{AlleleCount, ChromType};
    use crate::core::count_table::CountTable;
    use crate::core::genomic_region::GenomicRegion;
    use crate::core::locus_stats::LocusStats;
    use crate::core::params::GenotyperParameters;
    use crate::locus::variant_findings::{GenotypeFilter, RepeatFindings};
    use crate::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};

    /// A locus with two 10-unit CAG repeats
    fn locus_spec() -> LocusSpecification {
        let graph = region_graph("ATTCGA(CAG)*ATG(CAG)*ATGTCG");
        let mut locus_spec = LocusSpecification::new(
            "L".to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, 0, 2000)],
            graph,
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            Vec::new(),
            None,
            Vec::new(),
        );
        for (id, node, start) in [("A", 1, 1000), ("B", 3, 1033)] {
            locus_spec
                .add_variant_specification(
                    id.to_string(),
                    VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
                    GenomicRegion::new(0, start, start + 30),
                    vec![node],
                    Some(node),
                    1.0,
                )
                .unwrap();
        }
        locus_spec
    }

    fn findings(genotypes: [Option<[i32; 2]>; 2]) -> LocusFindings {
        let mut findings = LocusFindings::new(LocusStats::default());
        for (id, genotype) in ["A", "B"].into_iter().zip(genotypes) {
            let genotype = genotype.map(|sizes| RepeatGenotype::new(3, &sizes).unwrap());
            findings.findings_for_each_variant.insert(
                id.to_string(),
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
        findings
    }

    #[test]
    fn consensus_sequences_that_are_not_written_are_not_built_at_a_locus_with_several_repeats() {
        let mut spec = locus_spec();
        spec.set_output_motif_composition(true);
        let mut params = ProgramParameters::default();
        assert!(needs_consensus_sequences(&params, &spec));
        params.enable_consensus_sequences = false;
        assert!(!needs_consensus_sequences(&params, &spec));
    }

    #[test]
    fn a_locus_is_skipped_only_when_every_variant_is_skippable() {
        let spec = locus_spec();
        let hom_ref = findings([Some([10, 10]), Some([10, 10])]);
        let mixed = findings([Some([10, 10]), Some([10, 12])]);
        let hom_ref_and_missing = findings([Some([10, 10]), None]);
        let missing = findings([None, None]);
        let filter = |findings: &LocusFindings, skip_hom_ref, skip_missing| {
            should_filter_locus(&spec, findings, skip_hom_ref, skip_missing).unwrap()
        };

        assert!(!filter(&hom_ref, false, false));
        assert!(filter(&hom_ref, true, false));
        assert!(!filter(&mixed, true, true));
        assert!(!filter(&hom_ref_and_missing, true, false));
        assert!(!filter(&hom_ref_and_missing, false, true));
        assert!(filter(&hom_ref_and_missing, true, true));
        assert!(filter(&missing, false, true));
        assert!(!filter(&missing, true, false));
        assert!(!filter(&LocusFindings::default(), true, true));
    }
}
