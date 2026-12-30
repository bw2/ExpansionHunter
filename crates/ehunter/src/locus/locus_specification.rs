//! The full specification of a locus: its graph, the reference regions of the graph nodes, its variants and its
//! genotyping parameters (port of `LocusSpecification` in `locus/LocusSpecification.{hh,cpp}`).
//!
//! A specification is decoded from a [`LocusDescription`](crate::catalog::locus_description::LocusDescription) by
//! [`decode_locus_specification`](crate::catalog::spec_decoding::decode_locus_specification), configured with its
//! setters, and then shared read-only (in an `Arc`) by everything that genotypes and writes the locus.

use std::sync::Arc;

use graphtools::{Graph, NodeId};
use serde_json::{Map, Value};

use crate::catalog::locus_description::PlotReadVisualization;
use crate::core::common::ChromType;
use crate::core::genomic_region::GenomicRegion;
use crate::core::params::GenotyperParameters;
use crate::locus::variant_specification::{
    VariantClassification, VariantSpecification, VariantType,
};
use crate::{Error, Result};

/// Whether read visualizations are drawn for a locus (`locus/LocusSpecification.hh:48-53`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum PlotPolicy {
    /// For every locus (`--plot-all`)
    All,
    /// For no locus (`--disable-all-plots`)
    None,
    /// When one of the locus's PlotReadVisualization conditions holds (the default)
    #[default]
    Conditional,
}

/// The decoded catalog of a seeking-mode run, in catalog order (`locus/LocusSpecification.hh:301`).
pub type RegionCatalog = Vec<Arc<LocusSpecification>>;

/// A decoded catalog locus (`locus/LocusSpecification.hh:76-185`).
#[derive(Debug, Clone)]
pub struct LocusSpecification {
    locus_id: String,
    type_of_chrom_locus_located_on: ChromType,
    target_read_extraction_regions: Vec<GenomicRegion>,
    offtarget_read_extraction_regions: Vec<GenomicRegion>,
    region_graph: Graph,
    variant_specs: Vec<VariantSpecification>,
    /// Indexed by node id
    reference_regions: Vec<GenomicRegion>,
    reference_base_before_right_flank: u8,
    parameters: GenotyperParameters,
    use_rfc1_motif_analysis: bool,
    output_motif_composition: bool,
    offtarget_variant_index: Option<usize>,
    discover_offtarget_regions: bool,
    plot_conditions: Vec<PlotReadVisualization>,
    plot_policy: PlotPolicy,
    extra_fields: Option<Map<String, Value>>,
    known_motifs: Vec<String>,
}

// Specifications are shared read-only across worker threads
const _: () = {
    const fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<LocusSpecification>();
};

impl LocusSpecification {
    /// A locus without variants, off-target regions, off-target discovery or motif composition, whose reference bases
    /// next to the flanks are unknown ('N') and whose plot policy is [`PlotPolicy::Conditional`]. `reference_regions`
    /// holds the reference region of each graph node, indexed by node id. The arguments are those of the C++ constructor
    /// (`locus/LocusSpecification.cpp:55-73`).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        locus_id: String,
        type_of_chrom_locus_located_on: ChromType,
        target_read_extraction_regions: Vec<GenomicRegion>,
        region_graph: Graph,
        reference_regions: Vec<GenomicRegion>,
        genotyper_params: GenotyperParameters,
        use_rfc1_motif_analysis: bool,
        plot_conditions: Vec<PlotReadVisualization>,
        extra_fields: Option<Map<String, Value>>,
        known_motifs: Vec<String>,
    ) -> Self {
        Self {
            locus_id,
            type_of_chrom_locus_located_on,
            target_read_extraction_regions,
            offtarget_read_extraction_regions: Vec::new(),
            region_graph,
            variant_specs: Vec::new(),
            reference_regions,
            reference_base_before_right_flank: b'N',
            parameters: genotyper_params,
            use_rfc1_motif_analysis,
            output_motif_composition: false,
            offtarget_variant_index: None,
            discover_offtarget_regions: false,
            plot_conditions,
            plot_policy: PlotPolicy::default(),
            extra_fields,
            known_motifs,
        }
    }

    pub fn locus_id(&self) -> &str {
        &self.locus_id
    }

    pub fn type_of_chrom_locus_located_on(&self) -> ChromType {
        self.type_of_chrom_locus_located_on
    }

    /// The reference regions this graph describes, where the relevant reads are expected to align.
    pub fn target_read_extraction_regions(&self) -> &[GenomicRegion] {
        &self.target_read_extraction_regions
    }

    /// The catalog's OfftargetRegions: other regions where in-repeat read pairs of the locus's RareRepeat may be found.
    pub fn offtarget_read_extraction_regions(&self) -> &[GenomicRegion] {
        &self.offtarget_read_extraction_regions
    }

    pub fn set_offtarget_read_extraction_regions(&mut self, regions: Vec<GenomicRegion>) {
        self.offtarget_read_extraction_regions = regions;
    }

    pub fn region_graph(&self) -> &Graph {
        &self.region_graph
    }

    pub fn genotyper_parameters(&self) -> &GenotyperParameters {
        &self.parameters
    }

    pub fn variant_specs(&self) -> &[VariantSpecification] {
        &self.variant_specs
    }

    /// The locus's repeat variant, or None unless it has exactly one; small variants do not count
    /// (`findOnlyRepeatVariantSpec`, `locus/LocusAnalyzer.cpp:72-88`)
    pub fn only_repeat_variant_spec(&self) -> Option<&VariantSpecification> {
        let mut repeat_variant_specs = self.variant_specs.iter().filter(|variant_spec| {
            variant_spec.classification().variant_type == VariantType::Repeat
        });
        let repeat_variant_spec = repeat_variant_specs.next()?;
        repeat_variant_specs
            .next()
            .is_none()
            .then_some(repeat_variant_spec)
    }

    /// Adds a variant; fails if its definition is inconsistent (`locus/LocusSpecification.cpp:75-81`).
    pub fn add_variant_specification(
        &mut self,
        id: String,
        classification: VariantClassification,
        reference_locus: GenomicRegion,
        nodes: Vec<NodeId>,
        optional_ref_node: Option<NodeId>,
        reference_repeat_purity: f64,
    ) -> Result<()> {
        self.variant_specs.push(VariantSpecification::new(
            id,
            classification,
            reference_locus,
            nodes,
            optional_ref_node,
            reference_repeat_purity,
        )?);
        Ok(())
    }

    /// `locus/LocusSpecification.cpp:83-94`
    pub fn get_variant_spec_by_id(&self, variant_spec_id: &str) -> Result<&VariantSpecification> {
        self.variant_specs
            .iter()
            .find(|variant_spec| variant_spec.id() == variant_spec_id)
            .ok_or_else(|| {
                Error::msg(format!(
                    "There is no variant {variant_spec_id} in locus {}",
                    self.locus_id
                ))
            })
    }

    /// The reference region of each graph node, indexed by node id.
    pub fn reference_projection_of_nodes(&self) -> &[GenomicRegion] {
        &self.reference_regions
    }

    /// The reference base just before the right flank (the last base of the locus): the VCF anchor base of an indel
    /// at the very start of the right flank, for `--output-flanking-variants`. 'N' when the flanks were not added from the
    /// reference.
    pub fn reference_base_before_right_flank(&self) -> u8 {
        self.reference_base_before_right_flank
    }

    pub fn set_reference_base_before_right_flank(&mut self, base: u8) {
        self.reference_base_before_right_flank = base;
    }

    /// Which repeat also gets a genotype with off-target reads, if any does: the index of that variant in
    /// [`Self::variant_specs`] (see `LocusDescription::offtarget_variant_index`).
    pub fn offtarget_variant_index(&self) -> Option<usize> {
        self.offtarget_variant_index
    }

    pub fn set_offtarget_variant_index(&mut self, variant_index: Option<usize>) {
        self.offtarget_variant_index = variant_index;
    }

    /// Whether the off-target regions are discovered for each sample, rather than listed in the catalog
    /// ([`Self::offtarget_read_extraction_regions`]).
    pub fn discover_offtarget_regions(&self) -> bool {
        self.discover_offtarget_regions
    }

    pub fn set_discover_offtarget_regions(&mut self, discover_offtarget_regions: bool) {
        self.discover_offtarget_regions = discover_offtarget_regions;
    }

    pub fn use_rfc1_motif_analysis(&self) -> bool {
        self.use_rfc1_motif_analysis
    }

    /// Whether the locus gets a motif composition, if it qualifies for one (see
    /// `LocusDescription::output_motif_composition`).
    pub fn output_motif_composition(&self) -> bool {
        self.output_motif_composition
    }

    pub fn set_output_motif_composition(&mut self, output_motif_composition: bool) {
        self.output_motif_composition = output_motif_composition;
    }

    pub fn plot_conditions(&self) -> &[PlotReadVisualization] {
        &self.plot_conditions
    }

    pub fn has_plot_conditions(&self) -> bool {
        !self.plot_conditions.is_empty()
    }

    /// The catalog fields kept for `--copy-catalog-fields`, if there are any.
    pub fn extra_fields(&self) -> Option<&Map<String, Value>> {
        self.extra_fields.as_ref()
    }

    /// The catalog's KnownMotifs, as written, for the motif composition.
    pub fn known_motifs(&self) -> &[String] {
        &self.known_motifs
    }

    pub fn plot_policy(&self) -> PlotPolicy {
        self.plot_policy
    }

    pub fn set_plot_policy(&mut self, policy: PlotPolicy) {
        self.plot_policy = policy;
    }

    /// Whether the locus needs an alignment buffer for analyses after genotyping: the RFC1 motif analysis or a read
    /// visualization (`locus/LocusSpecification.hh:162-166`).
    pub fn requires_alignment_buffer(&self) -> bool {
        self.use_rfc1_motif_analysis
            || self.plot_policy == PlotPolicy::All
            || self.has_plot_conditions()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::locus_description::{PlotThresholdAppliedTo, PlotThresholdComparisonOp};
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::locus::variant_specification::VariantSubtype;

    // LocusSpecificationPlotTest.cpp

    fn create_test_locus_spec(
        use_rfc1_motif_analysis: bool,
        plot_conditions: Vec<PlotReadVisualization>,
    ) -> LocusSpecification {
        let graph = region_graph("ATTCGA(CAG)*ATGTCG");
        LocusSpecification::new(
            "TestLocus".to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(1, 100, 200)],
            graph,
            Vec::new(),
            GenotyperParameters::new(10.0),
            use_rfc1_motif_analysis,
            plot_conditions,
            None,
            Vec::new(),
        )
    }

    fn long_allele_at_least_50() -> PlotReadVisualization {
        PlotReadVisualization {
            applied_to: PlotThresholdAppliedTo::LongAllele,
            op: PlotThresholdComparisonOp::GreaterThanOrEqual,
            threshold: 50,
            apply_to: vec![true],
        }
    }

    #[test]
    fn default_plot_policy_is_conditional() {
        let locus_spec = create_test_locus_spec(false, Vec::new());
        assert_eq!(PlotPolicy::Conditional, locus_spec.plot_policy());
    }

    #[test]
    fn set_plot_policy_all() {
        let mut locus_spec = create_test_locus_spec(false, Vec::new());
        locus_spec.set_plot_policy(PlotPolicy::All);
        assert_eq!(PlotPolicy::All, locus_spec.plot_policy());
    }

    #[test]
    fn set_plot_policy_none() {
        let mut locus_spec = create_test_locus_spec(false, Vec::new());
        locus_spec.set_plot_policy(PlotPolicy::None);
        assert_eq!(PlotPolicy::None, locus_spec.plot_policy());
    }

    #[test]
    fn has_plot_conditions_false_when_empty() {
        let locus_spec = create_test_locus_spec(false, Vec::new());
        assert!(!locus_spec.has_plot_conditions());
    }

    #[test]
    fn has_plot_conditions_true_when_present() {
        let locus_spec = create_test_locus_spec(false, vec![long_allele_at_least_50()]);
        assert!(locus_spec.has_plot_conditions());
    }

    #[test]
    fn plot_conditions_returns_correct_conditions() {
        let conditions = vec![
            long_allele_at_least_50(),
            PlotReadVisualization {
                applied_to: PlotThresholdAppliedTo::ShortAllele,
                op: PlotThresholdComparisonOp::LessThan,
                threshold: 10,
                apply_to: vec![true],
            },
        ];
        let locus_spec = create_test_locus_spec(false, conditions);

        let returned_conditions = locus_spec.plot_conditions();
        assert_eq!(2, returned_conditions.len());

        assert_eq!(
            PlotThresholdAppliedTo::LongAllele,
            returned_conditions[0].applied_to
        );
        assert_eq!(
            PlotThresholdComparisonOp::GreaterThanOrEqual,
            returned_conditions[0].op
        );
        assert_eq!(50, returned_conditions[0].threshold);

        assert_eq!(
            PlotThresholdAppliedTo::ShortAllele,
            returned_conditions[1].applied_to
        );
        assert_eq!(
            PlotThresholdComparisonOp::LessThan,
            returned_conditions[1].op
        );
        assert_eq!(10, returned_conditions[1].threshold);
    }

    #[test]
    fn requires_alignment_buffer_true_when_rfc1_true() {
        let locus_spec = create_test_locus_spec(true, Vec::new());
        // Ensure we're testing the RFC1 path (not other conditions)
        assert_eq!(PlotPolicy::Conditional, locus_spec.plot_policy());
        assert!(!locus_spec.has_plot_conditions());
        assert!(locus_spec.requires_alignment_buffer());
    }

    #[test]
    fn requires_alignment_buffer_true_when_plot_policy_all() {
        let mut locus_spec = create_test_locus_spec(false, Vec::new());
        locus_spec.set_plot_policy(PlotPolicy::All);
        // Ensure we're testing the plot-policy path (not other conditions)
        assert!(!locus_spec.use_rfc1_motif_analysis());
        assert!(!locus_spec.has_plot_conditions());
        assert!(locus_spec.requires_alignment_buffer());
    }

    #[test]
    fn requires_alignment_buffer_true_when_has_plot_conditions() {
        let locus_spec = create_test_locus_spec(false, vec![long_allele_at_least_50()]);
        // Ensure we're testing the plot-conditions path (not other conditions)
        assert!(!locus_spec.use_rfc1_motif_analysis());
        assert_eq!(PlotPolicy::Conditional, locus_spec.plot_policy());
        assert!(locus_spec.requires_alignment_buffer());
    }

    #[test]
    fn requires_alignment_buffer_false_when_no_conditions() {
        let locus_spec = create_test_locus_spec(false, Vec::new());
        // Ensure none of the conditions are true
        assert!(!locus_spec.use_rfc1_motif_analysis());
        assert_eq!(PlotPolicy::Conditional, locus_spec.plot_policy());
        assert!(!locus_spec.has_plot_conditions());
        assert!(!locus_spec.requires_alignment_buffer());
    }

    // Rust-only tests

    #[test]
    fn variants_are_found_by_id_and_an_inconsistent_one_is_not_added() {
        let mut locus_spec = create_test_locus_spec(false, Vec::new());
        locus_spec
            .add_variant_specification(
                "TestLocus".to_string(),
                VariantClassification::new(VariantType::Repeat, VariantSubtype::RareRepeat),
                GenomicRegion::new(1, 100, 200),
                vec![1],
                Some(1),
                1.0,
            )
            .unwrap();
        assert_eq!(
            locus_spec
                .get_variant_spec_by_id("TestLocus")
                .unwrap()
                .nodes(),
            [1]
        );
        assert_eq!(
            locus_spec
                .get_variant_spec_by_id("Other")
                .unwrap_err()
                .to_string(),
            "There is no variant Other in locus TestLocus"
        );

        let error = locus_spec.add_variant_specification(
            "Bad".to_string(),
            VariantClassification::new(VariantType::SmallVariant, VariantSubtype::Deletion),
            GenomicRegion::new(1, 100, 200),
            vec![1],
            None,
            -1.0,
        );
        assert!(error.is_err());
        assert_eq!(locus_spec.variant_specs().len(), 1);
    }
}
