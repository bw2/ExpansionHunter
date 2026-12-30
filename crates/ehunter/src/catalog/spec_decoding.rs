//! Decoding a locus description into a full locus specification: the flanks from the reference, the locus graph, the
//! reference region of every graph node, and the variants (port of `io/LocusSpecDecoding.{hh,cpp}` and of
//! `convertLocusDescriptionsToLocusSpecs`, `io/CatalogLoading.cpp:675-694`).
//!
//! A specification is decoded per locus, when it is needed, by [`decode_locus_specification`]; seeking mode decodes
//! the whole catalog up front, in catalog order, with [`convert_locus_descriptions_to_locus_specs`].

use std::sync::Arc;

use graphtools::NodeId;

use crate::catalog::blueprint::{
    decode_features_from_regex, does_feature_define_variant, GraphBlueprint, GraphBlueprintFeature,
    GraphBlueprintFeatureType,
};
use crate::catalog::loading::SkippedLoci;
use crate::catalog::locus_description::{LocusDescription, VariantTypeFromUser};
use crate::catalog::region_graph::make_region_graph;
use crate::core::genomic_region::{merge, GenomicRegion};
use crate::core::params::{GenotyperParameters, HeuristicParameters};
use crate::core::reference::FastaReference;
use crate::core::repeat_purity::compute_repeat_sequence_purity;
use crate::locus::locus_specification::{LocusSpecification, PlotPolicy, RegionCatalog};
use crate::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};
use crate::{Error, Result};

/// The most Ns the two flanks may contain together (`io/LocusSpecDecoding.cpp:94`)
const MAX_NS_ALLOWED_IN_FLANKS: usize = 5;
/// The reference regions of a locus must lie within this distance of one another (`io/LocusSpecDecoding.cpp:136`)
const MAX_MERGE_DISTANCE: i64 = 500;

pub(super) fn is_repeat(feature_type: GraphBlueprintFeatureType) -> bool {
    matches!(
        feature_type,
        GraphBlueprintFeatureType::SkippableRepeat | GraphBlueprintFeatureType::UnskippableRepeat
    )
}

/// The reference regions with a flank of `extension_length` bases before the first and after the last
/// (`io/LocusSpecDecoding.cpp:45-60`). The regions must not be empty.
fn add_flanking_regions(
    extension_length: i32,
    reference_regions: &[GenomicRegion],
) -> Vec<GenomicRegion> {
    let extension_length = i64::from(extension_length);
    let first_region = reference_regions[0];
    let last_region = reference_regions[reference_regions.len() - 1];
    let mut regions = Vec::with_capacity(reference_regions.len() + 2);
    regions.push(GenomicRegion::new(
        first_region.contig_index,
        first_region.start - extension_length,
        first_region.start,
    ));
    regions.extend_from_slice(reference_regions);
    regions.push(GenomicRegion::new(
        last_region.contig_index,
        last_region.end,
        last_region.end + extension_length,
    ));
    regions
}

/// A LocusStructure with the reference flanks added, and the reference base just before the right flank.
struct LocusStructureWithFlanks {
    locus_structure: String,
    reference_base_before_right_flank: u8,
}

/// Adds the sequences of the first and last regions (the flanks) to the LocusStructure. Fails if the flanks together
/// contain more than 5 Ns. Port of `extendLocusStructure` (`io/LocusSpecDecoding.cpp:69-106`).
fn extend_locus_structure(
    reference: &FastaReference,
    reference_regions: &[GenomicRegion],
    flankless_locus_structure: &str,
) -> Result<LocusStructureWithFlanks> {
    let left_flank = reference.get_region_sequence(&reference_regions[0])?;
    // Fetched together with the base before it, so that this base costs no extra reference lookup
    let right_flank_region = reference_regions[reference_regions.len() - 1];
    let right_flank_with_base = reference.get_region_sequence(&GenomicRegion::new(
        right_flank_region.contig_index,
        right_flank_region.start - 1,
        right_flank_region.end,
    ))?;
    let reference_base_before_right_flank = right_flank_with_base
        .as_bytes()
        .first()
        .copied()
        .unwrap_or(b'N');
    let right_flank = right_flank_with_base.get(1..).unwrap_or_default();

    let count_ns = |flank: &str| flank.bytes().filter(|&base| base == b'N').count();
    let num_ns = count_ns(&left_flank) + count_ns(right_flank);
    if num_ns > MAX_NS_ALLOWED_IN_FLANKS {
        return Err(Error::unusable_locus("too_many_Ns_in_flanks", format!(
            "Flanks can contain at most {MAX_NS_ALLOWED_IN_FLANKS} characters N but found {num_ns} Ns"
        )));
    }

    let mut locus_structure = left_flank;
    locus_structure.reserve(flankless_locus_structure.len() + right_flank.len());
    locus_structure.push_str(flankless_locus_structure);
    locus_structure.push_str(right_flank);
    Ok(LocusStructureWithFlanks {
        locus_structure,
        reference_base_before_right_flank,
    })
}

/// The reference region of each blueprint feature: the given regions in order for the flanks and variants, and the
/// gap between the regions of its neighbors for an interruption. Port of `addReferenceRegionsForInterruptions`
/// (`io/LocusSpecDecoding.cpp:108-132`).
///
/// Decoded without flanks, a LocusStructure that starts or ends with bases has a flank feature that the regions do
/// not account for, so the features after it run out of regions. C++ then reads past the end of the region vector
/// (undefined behavior); here such a feature gets an empty region at the end of the last region. Only the node
/// projections are made from these regions, and the program never reads the projections of a specification decoded
/// without flanks (only tests do).
fn add_reference_regions_for_interruptions(
    blueprint: &GraphBlueprint,
    reference_regions: &[GenomicRegion],
) -> Vec<GenomicRegion> {
    let region_at = |index: usize| {
        reference_regions.get(index).copied().unwrap_or_else(|| {
            let last_region = reference_regions[reference_regions.len() - 1];
            GenomicRegion::new(last_region.contig_index, last_region.end, last_region.end)
        })
    };
    let mut region_index = 0;
    blueprint
        .iter()
        .map(|feature| {
            if feature.feature_type == GraphBlueprintFeatureType::Interruption {
                // An interruption is never the first feature, so region_index has moved past the region of the feature
                // on its left
                let left_region = region_at(region_index - 1);
                let right_region = region_at(region_index);
                GenomicRegion::new(
                    left_region.contig_index,
                    left_region.end,
                    right_region.start,
                )
            } else {
                region_index += 1;
                region_at(region_index - 1)
            }
        })
        .collect()
}

/// The single region the reference regions merge into; fails if they are not all within 500 bp of one another
/// (`io/LocusSpecDecoding.cpp:134-151`).
fn merge_regions(regions: &[GenomicRegion]) -> Result<GenomicRegion> {
    let merged_regions = merge(regions.to_vec(), MAX_MERGE_DISTANCE);
    match merged_regions[..] {
        [merged_region] => Ok(merged_region),
        _ => {
            let listing: String = regions.iter().map(|region| format!("{region} ")).collect();
            Err(Error::unusable_locus("locus_definition_reference_regions_too_far_apart", format!(
                "Expected reference regions to be closer than {MAX_MERGE_DISTANCE} from one another: {listing}"
            )))
        }
    }
}

/// The reference region of each graph node, indexed by node id: the region of its feature from the region start, for
/// the length of the node. The node ids are those `decode_features_from_regex` assigns, consecutive in feature order.
/// Port of `associateNodesWithReferenceRegions` (`io/LocusSpecDecoding.cpp:153-175`).
fn associate_nodes_with_reference_regions(
    blueprint: &GraphBlueprint,
    reference_regions: &[GenomicRegion],
) -> Vec<GenomicRegion> {
    let mut reference_regions_of_graph_nodes = Vec::new();
    for (feature, reference_region) in blueprint.iter().zip(reference_regions) {
        for (&node_id, sequence) in feature.node_ids.iter().zip(&feature.sequences) {
            debug_assert_eq!(node_id as usize, reference_regions_of_graph_nodes.len());
            reference_regions_of_graph_nodes.push(GenomicRegion::new(
                reference_region.contig_index,
                reference_region.start,
                reference_region.start + sequence.len() as i64,
            ));
        }
    }
    reference_regions_of_graph_nodes
}

/// `io/LocusSpecDecoding.cpp:177-192`
fn determine_variant_type(feature_type: GraphBlueprintFeatureType) -> Result<VariantType> {
    match feature_type {
        GraphBlueprintFeatureType::InsertionOrDeletion | GraphBlueprintFeatureType::Swap => {
            Ok(VariantType::SmallVariant)
        }
        GraphBlueprintFeatureType::SkippableRepeat
        | GraphBlueprintFeatureType::UnskippableRepeat => Ok(VariantType::Repeat),
        _ => Err(Error::msg(format!(
            "Feature of type {feature_type} does not define a variant"
        ))),
    }
}

/// An insertion/deletion is an insertion if its reference region is empty, a swap is an SMN variant if the catalog
/// says so, and a repeat is a common or rare repeat as the catalog says (`io/LocusSpecDecoding.cpp:194-233`).
fn determine_variant_subtype(
    feature_type: GraphBlueprintFeatureType,
    variant_type_from_user: VariantTypeFromUser,
    reference_region: &GenomicRegion,
) -> Result<VariantSubtype> {
    match (feature_type, variant_type_from_user) {
        (GraphBlueprintFeatureType::InsertionOrDeletion, _) => {
            Ok(if reference_region.length() == 0 {
                VariantSubtype::Insertion
            } else {
                VariantSubtype::Deletion
            })
        }
        (GraphBlueprintFeatureType::Swap, VariantTypeFromUser::Smn) => Ok(VariantSubtype::Smn),
        (GraphBlueprintFeatureType::Swap, _) => Ok(VariantSubtype::Swap),
        (_, VariantTypeFromUser::CommonRepeat) => Ok(VariantSubtype::CommonRepeat),
        (_, VariantTypeFromUser::RareRepeat) => Ok(VariantSubtype::RareRepeat),
        _ => Err(Error::unusable_locus(
            "locus_definition_invalid_variant_type",
            format!("Feature {feature_type} does not correspond to variant"),
        )),
    }
}

/// The repeat node of a repeat; for another variant, the node whose sequence equals the reference sequence of the
/// variant's region, if any (`io/LocusSpecDecoding.cpp:235-259`). An insertion has none.
fn determine_reference_node(
    feature: &GraphBlueprintFeature,
    reference: &FastaReference,
    reference_region: &GenomicRegion,
) -> Result<Option<NodeId>> {
    if is_repeat(feature.feature_type) {
        return Ok(Some(feature.node_ids[0]));
    }
    if reference_region.length() == 0 {
        return Ok(None);
    }
    let ref_sequence = reference.get_region_sequence(reference_region)?;
    Ok(feature
        .sequences
        .iter()
        .position(|sequence| *sequence == ref_sequence)
        .map(|index| feature.node_ids[index]))
}

/// Checks that the LocusStructure parses and defines one variant per reference region and per variant type, and that
/// an RFC1 locus has a single Repeat. Port of `assertValidity` (`io/LocusSpecDecoding.cpp:389-431`).
fn assert_validity(locus_description: &LocusDescription) -> Result<()> {
    let blueprint = decode_features_from_regex(locus_description.locus_structure())?;
    let num_variants = blueprint
        .iter()
        .filter(|feature| does_feature_define_variant(feature.feature_type))
        .count();
    let locus_id = locus_description.locus_id();

    if num_variants == 0 {
        return Err(Error::unusable_locus(
            "locus_definition_invalid_locus_structure",
            format!(
                "Locus {locus_id} must encode at least one variant {}",
                locus_description.locus_structure()
            ),
        ));
    }
    if num_variants != locus_description.num_reference_regions() {
        return Err(Error::unusable_locus(
            "locus_definition_lists_dont_match",
            format!("Locus {locus_id} must specify reference regions for {num_variants} variants"),
        ));
    }
    let variant_types = locus_description.variant_types_from_user();
    if num_variants != variant_types.len() {
        return Err(Error::unusable_locus(
            "locus_definition_lists_dont_match",
            format!("Locus {locus_id} must specify variant types for {num_variants} variants"),
        ));
    }
    if locus_description.use_rfc1_motif_analysis()
        && (num_variants != 1 || variant_types[0] != VariantTypeFromUser::CommonRepeat)
    {
        return Err(Error::unusable_locus("locus_definition_invalid_variant_type", format!(
            "Locus {locus_id} has option 'useRFC1MotifAnalysis' enabled, which requires that exactly one variant of \
             type 'Repeat' is defined."
        )));
    }
    Ok(())
}

/// Builds the full specification of a locus. With `extend_flanks`, `--region-extension-length` bases of reference are
/// added on each side of the locus as flank nodes (failing if they contain more than 5 Ns); without it the graph is
/// built from the LocusStructure alone, which is cheaper and is enough where only the variants are needed. Every error
/// says "Error loading locus <LocusId>: " and why, and keeps its [`Error::locus_skipped_reason`]. Port of
/// `decodeLocusSpecification` (`io/LocusSpecDecoding.cpp:261-387`).
pub fn decode_locus_specification(
    locus_description: &LocusDescription,
    reference: &FastaReference,
    heuristic_params: &HeuristicParameters,
    extend_flanks: bool,
) -> Result<LocusSpecification> {
    decode(
        locus_description,
        reference,
        heuristic_params,
        extend_flanks,
    )
    .map_err(|error| {
        Error::unusable_locus(
            error.locus_skipped_reason(),
            format!(
                "Error loading locus {}: {error}",
                locus_description.locus_id()
            ),
        )
    })
}

/// The body of [`decode_locus_specification`], without the locus id added to errors.
fn decode(
    locus_description: &LocusDescription,
    reference: &FastaReference,
    heuristic_params: &HeuristicParameters,
    extend_flanks: bool,
) -> Result<LocusSpecification> {
    assert_validity(locus_description)?;

    let extension_length = heuristic_params.region_extension_length;
    let description_regions = locus_description.reference_regions();

    let (blueprint, reference_regions, reference_base_before_right_flank) = if extend_flanks {
        let reference_regions = add_flanking_regions(extension_length, &description_regions);
        let with_flanks = extend_locus_structure(
            reference,
            &reference_regions,
            locus_description.locus_structure(),
        )?;
        (
            decode_features_from_regex(&with_flanks.locus_structure)?,
            reference_regions,
            with_flanks.reference_base_before_right_flank,
        )
    } else {
        (
            decode_features_from_regex(locus_description.locus_structure())?,
            description_regions.clone(),
            b'N',
        )
    };

    let locus_graph = make_region_graph(&blueprint, locus_description.locus_id())?;
    let complete_reference_regions =
        add_reference_regions_for_interruptions(&blueprint, &reference_regions);

    let reference_region_for_entire_locus = merge_regions(&description_regions)?;

    let mut target_read_extraction_regions: Vec<GenomicRegion> = locus_description
        .target_regions()
        .iter()
        .map(|region| region.extend(extension_length))
        .collect();
    if target_read_extraction_regions.is_empty() {
        target_read_extraction_regions
            .push(reference_region_for_entire_locus.extend(extension_length));
    }

    let reference_regions_of_graph_nodes =
        associate_nodes_with_reference_regions(&blueprint, &complete_reference_regions);

    let mut parameters = GenotyperParameters::new(heuristic_params.min_locus_coverage);
    parameters.is_optimized_streaming_mode = heuristic_params.is_optimized_streaming_mode;
    if let Some(error_rate) = locus_description.error_rate() {
        parameters.error_rate = error_rate;
    }
    if let Some(likelihood_ratio_threshold) = locus_description.likelihood_ratio_threshold() {
        parameters.likelihood_ratio_threshold = likelihood_ratio_threshold;
    }
    if let Some(min_locus_coverage) = locus_description.min_locus_coverage() {
        parameters.min_locus_coverage = min_locus_coverage;
    }

    let mut locus_spec = LocusSpecification::new(
        locus_description.locus_id().to_string(),
        locus_description.chrom_type(),
        target_read_extraction_regions,
        locus_graph,
        reference_regions_of_graph_nodes,
        parameters,
        locus_description.use_rfc1_motif_analysis(),
        locus_description.plot_conditions().to_vec(),
        locus_description.extra_fields().cloned(),
        locus_description.known_motifs().to_vec(),
    );
    locus_spec
        .set_offtarget_read_extraction_regions(locus_description.offtarget_regions().to_vec());
    locus_spec.set_discover_offtarget_regions(locus_description.discover_offtarget_regions());
    locus_spec.set_offtarget_variant_index(locus_description.offtarget_variant_index());
    locus_spec.set_output_motif_composition(locus_description.output_motif_composition());
    locus_spec.set_reference_base_before_right_flank(reference_base_before_right_flank);

    let variant_types = locus_description.variant_types_from_user();
    let mut variant_index = 0;
    for feature in blueprint {
        if !does_feature_define_variant(feature.feature_type) {
            continue;
        }
        // assert_validity has checked that there are as many regions and types as variants
        let reference_region = description_regions[variant_index];
        let variant_description = variant_types[variant_index];
        let variant_id = locus_description.variant_id(variant_index)?;
        let variant_type = determine_variant_type(feature.feature_type)?;
        let variant_subtype = determine_variant_subtype(
            feature.feature_type,
            variant_description,
            &reference_region,
        )?;
        let optional_reference_node =
            determine_reference_node(&feature, reference, &reference_region)?;

        // For a repeat, how well the reference repeat region matches a perfect repeat of the catalog motif (in [0, 1]);
        // -1.0 for other variants, and with --disable-quality-metrics
        let mut reference_repeat_purity = -1.0;
        if is_repeat(feature.feature_type) {
            let ref_repeat_sequence = reference.get_region_sequence(&reference_region)?;
            let purity =
                compute_repeat_sequence_purity(&ref_repeat_sequence, &feature.sequences[0]);
            if heuristic_params.enable_reference_repeat_purity && purity.total_bases > 0 {
                reference_repeat_purity = purity.matched_bases as f64 / purity.total_bases as f64;
            }
        }

        locus_spec.add_variant_specification(
            variant_id.to_string(),
            VariantClassification::new(variant_type, variant_subtype),
            reference_region,
            feature.node_ids,
            optional_reference_node,
            reference_repeat_purity,
        )?;
        variant_index += 1;
    }
    Ok(locus_spec)
}

/// Decodes every locus, serially and in catalog order, with flanks, and gives each specification `plot_policy`. A
/// locus whose specification can't be decoded is logged as an error (C++ prints it to stdout) and is returned among the
/// skipped loci instead. Port of `convertLocusDescriptionsToLocusSpecs` (`io/CatalogLoading.cpp:675-694`) and of the
/// plot-policy loop that follows it in seeking mode (`app/ExpansionHunter.cpp:297-311`, which leaves the default
/// [`PlotPolicy::Conditional`] unless `--disable-all-plots` or `--plot-all` is given).
pub fn convert_locus_descriptions_to_locus_specs(
    locus_descriptions: &[LocusDescription],
    heuristic_params: &HeuristicParameters,
    reference: &FastaReference,
    plot_policy: PlotPolicy,
) -> (RegionCatalog, SkippedLoci) {
    let mut catalog = Vec::with_capacity(locus_descriptions.len());
    let mut skipped_loci = SkippedLoci::new();
    for locus_description in locus_descriptions {
        match decode_locus_specification(locus_description, reference, heuristic_params, true) {
            Ok(mut locus_spec) => {
                locus_spec.set_plot_policy(plot_policy);
                catalog.push(Arc::new(locus_spec));
            }
            Err(error) => {
                let locus_id = locus_description.locus_id();
                log::error!("Error on locus spec {locus_id}: {error}");
                skipped_loci.insert(locus_id.to_string(), error.locus_skipped_reason());
            }
        }
    }
    (catalog, skipped_loci)
}

#[cfg(test)]
#[path = "spec_decoding_tests.rs"]
mod tests;
