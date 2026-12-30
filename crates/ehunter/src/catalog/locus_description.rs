//! The compact per-locus record the catalog loader produces (port of `LocusDescription` and the catalog-related types
//! of `locus/LocusSpecification.{hh,cpp}`).

use serde_json::{Map, Value};

use crate::core::common::ChromType;
use crate::core::genomic_region::GenomicRegion;
use crate::{Error, Result};

/// The error of `std::vector::at` past the end, with the message of libstdc++ (the Linux standard library; macOS's
/// libc++ says only "vector").
fn vector_index_out_of_range(index: usize, size: usize) -> Error {
    Error::unusable_locus(
        "locus_definition_lists_dont_match",
        format!("vector::_M_range_check: __n (which is {index}) >= this->size() (which is {size})"),
    )
}

/// The `VariantType` of a catalog variant (`locus/LocusSpecification.hh:187-193`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum VariantTypeFromUser {
    /// "RareRepeat"
    RareRepeat,
    /// "Repeat"
    CommonRepeat,
    /// "SmallVariant"
    SmallVariant,
    /// "SMN"
    Smn,
}

/// Which allele a PlotReadVisualization condition looks at (`locus/LocusSpecification.hh:56`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PlotThresholdAppliedTo {
    ShortAllele,
    LongAllele,
}

/// The comparison of a PlotReadVisualization condition (`locus/LocusSpecification.hh:57-64`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PlotThresholdComparisonOp {
    LessThan,
    LessThanOrEqual,
    Equal,
    NotEqual,
    GreaterThanOrEqual,
    GreaterThan,
}

/// One condition under which the locus's read visualization is drawn (`locus/LocusSpecification.hh:67-71`).
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct PlotReadVisualization {
    pub applied_to: PlotThresholdAppliedTo,
    pub op: PlotThresholdComparisonOp,
    pub threshold: i32,
    /// Whether the condition applies to each variant of the locus (true only for repeats): it is met if the genotype
    /// of any of these repeats meets it
    pub apply_to: Vec<bool>,
}

/// The catalog fields of a locus, before its graph and flanks are built (`locus/LocusSpecification.hh:195-297`).
///
/// Kept compact because a genome-wide catalog holds millions of them: the fields almost every locus has are stored
/// inline, a single variant id equal to the LocusId and a single reference region equal to the locus core are implied
/// rather than stored, and the rarer fields live in a separately allocated block.
#[derive(Debug, Clone, PartialEq)]
pub struct LocusDescription {
    locus_id: Box<str>,
    locus_structure: Box<str>,
    locus_and_flanks_start: i64,
    locus_and_flanks_end: i64,
    locus_without_flanks_start: i64,
    locus_without_flanks_end: i64,
    locus_contig_index: i32,
    chrom_type: ChromType,
    single_variant_type: Option<VariantTypeFromUser>,
    use_rfc1_motif_analysis: bool,
    output_motif_composition: bool,
    offtarget_discovery_variant_index: Option<u8>,
    has_single_default_variant_id: bool,
    has_single_default_reference_region: bool,
    extended: Option<Box<ExtendedFields>>,
}

#[derive(Debug, Clone, Default, PartialEq)]
struct ExtendedFields {
    variant_ids: Vec<String>,
    reference_regions: Vec<GenomicRegion>,
    target_regions: Vec<GenomicRegion>,
    offtarget_regions: Vec<GenomicRegion>,
    variant_types_from_user: Vec<VariantTypeFromUser>,
    error_rate: Option<f64>,
    likelihood_ratio_threshold: Option<f64>,
    min_locus_coverage: Option<f64>,
    plot_conditions: Vec<PlotReadVisualization>,
    extra_fields: Option<Map<String, Value>>,
    known_motifs: Vec<String>,
}

/// The inputs of [`LocusDescription::new`] (the arguments of the C++ constructor,
/// `locus/LocusSpecification.cpp:129-230`).
#[derive(Debug, Clone, PartialEq)]
pub struct LocusDescriptionFields {
    pub locus_id: String,
    pub chrom_type: ChromType,
    pub locus_structure: String,
    pub locus_contig_index: i32,
    pub locus_and_flanks_start: i64,
    pub locus_and_flanks_end: i64,
    pub locus_without_flanks_start: i64,
    pub locus_without_flanks_end: i64,
    pub use_rfc1_motif_analysis: bool,
    pub variant_ids: Vec<String>,
    pub reference_regions: Vec<GenomicRegion>,
    pub target_regions: Vec<GenomicRegion>,
    pub offtarget_regions: Vec<GenomicRegion>,
    pub variant_types_from_user: Vec<VariantTypeFromUser>,
    pub error_rate: Option<f64>,
    pub likelihood_ratio_threshold: Option<f64>,
    pub min_locus_coverage: Option<f64>,
    pub plot_conditions: Vec<PlotReadVisualization>,
    /// Catalog fields kept for `--copy-catalog-fields`; an empty map is not stored
    pub extra_fields: Option<Map<String, Value>>,
    pub known_motifs: Vec<String>,
    pub output_motif_composition: bool,
    pub offtarget_discovery_variant_index: Option<u8>,
}

impl LocusDescription {
    /// Packs the fields (`locus/LocusSpecification.cpp:129-230`).
    pub fn new(fields: LocusDescriptionFields) -> Self {
        let mut extended = ExtendedFields::default();

        let has_single_default_variant_id =
            fields.variant_ids.len() == 1 && fields.variant_ids[0] == fields.locus_id;
        if !has_single_default_variant_id {
            extended.variant_ids = fields.variant_ids;
        }

        let has_single_default_reference_region = fields.reference_regions
            == [GenomicRegion::new(
                fields.locus_contig_index,
                fields.locus_without_flanks_start,
                fields.locus_without_flanks_end,
            )];
        if !has_single_default_reference_region {
            extended.reference_regions = fields.reference_regions;
        }

        let single_variant_type = match fields.variant_types_from_user[..] {
            [variant_type] => Some(variant_type),
            _ => {
                extended.variant_types_from_user = fields.variant_types_from_user;
                None
            }
        };

        extended.target_regions = fields.target_regions;
        extended.offtarget_regions = fields.offtarget_regions;
        extended.error_rate = fields.error_rate;
        extended.likelihood_ratio_threshold = fields.likelihood_ratio_threshold;
        extended.min_locus_coverage = fields.min_locus_coverage;
        extended.plot_conditions = fields.plot_conditions;
        extended.extra_fields = fields
            .extra_fields
            .filter(|extra_fields| !extra_fields.is_empty());
        extended.known_motifs = fields.known_motifs;

        Self {
            locus_id: fields.locus_id.into_boxed_str(),
            locus_structure: fields.locus_structure.into_boxed_str(),
            locus_and_flanks_start: fields.locus_and_flanks_start,
            locus_and_flanks_end: fields.locus_and_flanks_end,
            locus_without_flanks_start: fields.locus_without_flanks_start,
            locus_without_flanks_end: fields.locus_without_flanks_end,
            locus_contig_index: fields.locus_contig_index,
            chrom_type: fields.chrom_type,
            single_variant_type,
            use_rfc1_motif_analysis: fields.use_rfc1_motif_analysis,
            output_motif_composition: fields.output_motif_composition,
            offtarget_discovery_variant_index: fields.offtarget_discovery_variant_index,
            has_single_default_variant_id,
            has_single_default_reference_region,
            extended: (extended != ExtendedFields::default()).then(|| Box::new(extended)),
        }
    }

    /// The LocusId.
    pub fn locus_id(&self) -> &str {
        &self.locus_id
    }

    /// The chromosome type (pseudoautosomal for a chrX locus marked IsInsidePseudoautosomalRegion).
    pub fn chrom_type(&self) -> ChromType {
        self.chrom_type
    }

    /// The LocusStructure.
    pub fn locus_structure(&self) -> &str {
        &self.locus_structure
    }

    /// Contig index of the first reference region.
    pub fn locus_contig_index(&self) -> i32 {
        self.locus_contig_index
    }

    /// Start of the first reference region minus `--region-extension-length`.
    pub fn locus_and_flanks_start(&self) -> i64 {
        self.locus_and_flanks_start
    }

    /// End of the last reference region plus `--region-extension-length`.
    pub fn locus_and_flanks_end(&self) -> i64 {
        self.locus_and_flanks_end
    }

    /// Start of the first reference region.
    pub fn locus_without_flanks_start(&self) -> i64 {
        self.locus_without_flanks_start
    }

    /// End of the last reference region.
    pub fn locus_without_flanks_end(&self) -> i64 {
        self.locus_without_flanks_end
    }

    /// Whether the RFC1 motif analysis runs at this locus.
    pub fn use_rfc1_motif_analysis(&self) -> bool {
        self.use_rfc1_motif_analysis
    }

    /// Whether the locus gets a motif composition, if it qualifies for one: what `--output-motif-composition` says, or
    /// the catalog's OutputMotifComposition if that option isn't given.
    pub fn output_motif_composition(&self) -> bool {
        self.output_motif_composition
    }

    /// Whether off-target region discovery runs at the locus: the catalog's DiscoverOfftargetRegions, after
    /// `--discover-offtarget-regions` and `--disable-offtarget-discovery` are applied.
    pub fn discover_offtarget_regions(&self) -> bool {
        self.offtarget_discovery_variant_index.is_some()
    }

    /// The index, among the locus's variants, of the repeat that also gets a genotype with off-target reads: the
    /// RareRepeat of a locus that lists OfftargetRegions, or else the repeat that off-target region discovery runs for,
    /// if there is one.
    pub fn offtarget_variant_index(&self) -> Option<usize> {
        if self.offtarget_regions().is_empty() {
            return self.offtarget_discovery_variant_index.map(usize::from);
        }
        self.variant_types_from_user()
            .iter()
            .position(|&variant_type| variant_type == VariantTypeFromUser::RareRepeat)
    }

    /// Whether the locus lists OfftargetRegions and has a RareRepeat, the only variant type that uses them.
    pub fn lists_offtarget_regions(&self) -> bool {
        !self.offtarget_regions().is_empty()
            && self
                .variant_types_from_user()
                .contains(&VariantTypeFromUser::RareRepeat)
    }

    /// Number of reference regions (`locus/LocusSpecification.cpp:257-264`).
    pub fn num_reference_regions(&self) -> usize {
        if self.has_single_default_reference_region {
            1
        } else {
            self.extended
                .as_ref()
                .map_or(0, |extended| extended.reference_regions.len())
        }
    }

    /// One reference region, `None` past the last (`locus/LocusSpecification.cpp:266-281`).
    pub fn reference_region(&self, index: usize) -> Option<GenomicRegion> {
        if self.has_single_default_reference_region {
            (index == 0).then(|| self.core_region())
        } else {
            self.extended
                .as_ref()
                .and_then(|extended| extended.reference_regions.get(index).copied())
        }
    }

    /// The reference regions, in catalog order (`locus/LocusSpecification.cpp:300-307`).
    pub fn reference_regions(&self) -> Vec<GenomicRegion> {
        if self.has_single_default_reference_region {
            vec![self.core_region()]
        } else {
            self.extended
                .as_ref()
                .map_or_else(Vec::new, |extended| extended.reference_regions.clone())
        }
    }

    /// One variant id. Past the last, this fails with the message of the C++ `std::out_of_range`, which spec decoding
    /// reports for a catalog with fewer VariantIds than variants (`locus/LocusSpecification.cpp:283-298`).
    pub fn variant_id(&self, index: usize) -> Result<&str> {
        let out_of_range = || {
            Error::unusable_locus(
                "locus_definition_lists_dont_match",
                "LocusDescription::variantId index out of range",
            )
        };
        if self.has_single_default_variant_id {
            return if index == 0 {
                Ok(&self.locus_id)
            } else {
                Err(out_of_range())
            };
        }
        let variant_ids = &self.extended().ok_or_else(out_of_range)?.variant_ids;
        variant_ids
            .get(index)
            .map(String::as_str)
            .ok_or_else(|| vector_index_out_of_range(index, variant_ids.len()))
    }

    /// The variant types, in catalog order (`locus/LocusSpecification.cpp:321-343`).
    pub fn variant_types_from_user(&self) -> &[VariantTypeFromUser] {
        match &self.single_variant_type {
            Some(variant_type) => std::slice::from_ref(variant_type),
            None => self
                .extended()
                .map_or(&[], |extended| &extended.variant_types_from_user),
        }
    }

    /// The TargetRegion regions (empty if absent).
    pub fn target_regions(&self) -> &[GenomicRegion] {
        self.extended()
            .map_or(&[], |extended| &extended.target_regions)
    }

    /// The OfftargetRegions on contigs of the reads file (empty if absent).
    pub fn offtarget_regions(&self) -> &[GenomicRegion] {
        self.extended()
            .map_or(&[], |extended| &extended.offtarget_regions)
    }

    /// The catalog's ErrorRate, if given.
    pub fn error_rate(&self) -> Option<f64> {
        self.extended().and_then(|extended| extended.error_rate)
    }

    /// The catalog's LikelihoodRatioThreshold, if given.
    pub fn likelihood_ratio_threshold(&self) -> Option<f64> {
        self.extended()
            .and_then(|extended| extended.likelihood_ratio_threshold)
    }

    /// The catalog's MinimalLocusCoverage, if given.
    pub fn min_locus_coverage(&self) -> Option<f64> {
        self.extended()
            .and_then(|extended| extended.min_locus_coverage)
    }

    /// The PlotReadVisualization conditions (empty if absent).
    pub fn plot_conditions(&self) -> &[PlotReadVisualization] {
        self.extended()
            .map_or(&[], |extended| &extended.plot_conditions)
    }

    /// The catalog fields kept for `--copy-catalog-fields`, if there are any.
    pub fn extra_fields(&self) -> Option<&Map<String, Value>> {
        self.extended()
            .and_then(|extended| extended.extra_fields.as_ref())
    }

    /// The KnownMotifs, as written in the catalog (empty if absent).
    pub fn known_motifs(&self) -> &[String] {
        self.extended()
            .map_or(&[], |extended| &extended.known_motifs)
    }

    fn extended(&self) -> Option<&ExtendedFields> {
        self.extended.as_deref()
    }

    fn core_region(&self) -> GenomicRegion {
        GenomicRegion::new(
            self.locus_contig_index,
            self.locus_without_flanks_start,
            self.locus_without_flanks_end,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fields() -> LocusDescriptionFields {
        LocusDescriptionFields {
            locus_id: "L".to_string(),
            chrom_type: ChromType::Autosome,
            locus_structure: "(CAG)*".to_string(),
            locus_contig_index: 2,
            locus_and_flanks_start: 0,
            locus_and_flanks_end: 2030,
            locus_without_flanks_start: 1000,
            locus_without_flanks_end: 1030,
            use_rfc1_motif_analysis: false,
            variant_ids: vec!["L".to_string()],
            reference_regions: vec![GenomicRegion::new(2, 1000, 1030)],
            target_regions: Vec::new(),
            offtarget_regions: Vec::new(),
            variant_types_from_user: vec![VariantTypeFromUser::CommonRepeat],
            error_rate: None,
            likelihood_ratio_threshold: None,
            min_locus_coverage: None,
            plot_conditions: Vec::new(),
            extra_fields: Some(Map::new()),
            known_motifs: Vec::new(),
            output_motif_composition: false,
            offtarget_discovery_variant_index: None,
        }
    }

    #[test]
    fn a_typical_locus_needs_no_extended_fields() {
        let locus = LocusDescription::new(fields());
        assert!(locus.extended.is_none());
        assert_eq!(locus.variant_id(0), Ok("L"));
        assert_eq!(
            locus.variant_id(1).unwrap_err().to_string(),
            "LocusDescription::variantId index out of range"
        );
        assert_eq!(
            locus.reference_regions(),
            [GenomicRegion::new(2, 1000, 1030)]
        );
        assert_eq!(locus.reference_region(1), None);
        assert_eq!(locus.num_reference_regions(), 1);
        assert_eq!(
            locus.variant_types_from_user(),
            [VariantTypeFromUser::CommonRepeat]
        );
        assert_eq!(locus.extra_fields(), None);
    }

    #[test]
    fn other_values_are_kept_in_the_extended_fields() {
        let mut fields = fields();
        fields.variant_ids = vec!["L_a".to_string(), "L_b".to_string()];
        fields.reference_regions = vec![
            GenomicRegion::new(2, 1000, 1010),
            GenomicRegion::new(2, 1020, 1030),
        ];
        fields.variant_types_from_user =
            vec![VariantTypeFromUser::SmallVariant, VariantTypeFromUser::Smn];
        fields.error_rate = Some(0.05);
        let locus = LocusDescription::new(fields);
        assert_eq!(locus.variant_id(1), Ok("L_b"));
        assert_eq!(
            locus.variant_id(2).unwrap_err().to_string(),
            "vector::_M_range_check: __n (which is 2) >= this->size() (which is 2)"
        );
        assert_eq!(locus.num_reference_regions(), 2);
        assert_eq!(
            locus.reference_region(1),
            Some(GenomicRegion::new(2, 1020, 1030))
        );
        assert_eq!(
            locus.variant_types_from_user(),
            [VariantTypeFromUser::SmallVariant, VariantTypeFromUser::Smn]
        );
        assert_eq!(locus.error_rate(), Some(0.05));
        assert_eq!(locus.likelihood_ratio_threshold(), None);
    }
}
