//! The streaming catalog loader: reads the catalog JSON array one locus record at a time, validates each record into
//! a compact [`LocusDescription`], applies the `--locus`, `--region`, `--start-with` and `--n-loci` filters, and sorts
//! (port of `io/CatalogLoading.{hh,cpp}`, the locus-description half).

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

use flate2::read::MultiGzDecoder;
use serde_json::{Map, Value};

use crate::catalog::blueprint::decode_features_from_regex;
use crate::catalog::locus_description::{
    LocusDescription, LocusDescriptionFields, PlotReadVisualization, PlotThresholdAppliedTo,
    PlotThresholdComparisonOp, VariantTypeFromUser,
};
use crate::catalog::read_length::{filter_loci_by_read_length, probe_typical_read_length};
use crate::catalog::spec_decoding::is_repeat;
use crate::core::common::ChromType;
use crate::core::contig_info::ReferenceContigInfo;
use crate::core::genomic_region::{decode, parse_region_string};
use crate::core::params::{MotifCompositionMode, ProgramParameters, SortCatalogBy};
use crate::util::strings::add_commas_at_thousands;
use crate::{Error, Result};

// nlohmann::json accessors, with its error messages

/// nlohmann's `type_name()`.
fn type_name(value: &Value) -> &'static str {
    match value {
        Value::Null => "null",
        Value::Bool(_) => "boolean",
        Value::Number(_) => "number",
        Value::String(_) => "string",
        Value::Array(_) => "array",
        Value::Object(_) => "object",
    }
}

/// nlohmann's compact `dump()` (keys are sorted in both).
fn dump(value: &Value) -> String {
    value.to_string()
}

/// `get<std::string>()`
fn get_string(value: &Value) -> Result<String> {
    value.as_str().map(str::to_string).ok_or_else(|| {
        Error::msg(format!(
            "[json.exception.type_error.302] type must be string, but is {}",
            type_name(value)
        ))
    })
}

/// `get<double>()`: any number.
fn get_f64(value: &Value) -> Result<f64> {
    value.as_f64().ok_or_else(|| {
        Error::msg(format!(
            "[json.exception.type_error.302] type must be number, but is {}",
            type_name(value)
        ))
    })
}

/// `get<int>()`: any number, converted with `static_cast<int>` (so 2.9 gives 2), or a boolean.
fn get_i32(value: &Value) -> Result<i32> {
    if let Some(number) = value.as_u64() {
        Ok(number as i32)
    } else if let Some(number) = value.as_i64() {
        Ok(number as i32)
    } else if let Some(number) = value.as_f64() {
        Ok(number as i32)
    } else if let Some(flag) = value.as_bool() {
        Ok(i32::from(flag))
    } else {
        Err(Error::msg(format!(
            "[json.exception.type_error.302] type must be number, but is {}",
            type_name(value)
        )))
    }
}

/// `assertFieldExists` (`io/CatalogLoading.cpp:72-80`)
fn required_field<'a>(record: &'a Value, field_name: &str) -> Result<&'a Value> {
    record.get(field_name).ok_or_else(|| {
        Error::msg(format!(
            "Field {field_name} must be present in {}",
            dump(record)
        ))
    })
}

/// `makeArray` (`io/CatalogLoading.cpp:92-98`): wraps a field's value in an array unless it is one.
fn make_array(record: &mut Value, field_name: &str) {
    if let Some(value) = record.get_mut(field_name) {
        if !value.is_array() {
            *value = Value::Array(vec![value.take()]);
        }
    }
}

/// The elements of a field that [`make_array`] has turned into an array.
fn array_field<'a>(record: &'a Value, field_name: &str) -> &'a [Value] {
    record
        .get(field_name)
        .and_then(Value::as_array)
        .map_or(&[], Vec::as_slice)
}

/// `io/CatalogLoading.cpp:100-122`
fn decode_variant_type_from_user(encoding: &str) -> Result<VariantTypeFromUser> {
    match encoding {
        "RareRepeat" => Ok(VariantTypeFromUser::RareRepeat),
        "Repeat" => Ok(VariantTypeFromUser::CommonRepeat),
        "SmallVariant" => Ok(VariantTypeFromUser::SmallVariant),
        "SMN" => Ok(VariantTypeFromUser::Smn),
        _ => Err(Error::msg(format!(
            "Encountered invalid variant type: {encoding}"
        ))),
    }
}

/// Decodes the "If" field of a PlotReadVisualization condition (`io/CatalogLoading.cpp:124-135`).
pub fn decode_plot_threshold_applied_to(encoding: &str) -> Result<PlotThresholdAppliedTo> {
    match encoding {
        "ShortAllele" => Ok(PlotThresholdAppliedTo::ShortAllele),
        "LongAllele" => Ok(PlotThresholdAppliedTo::LongAllele),
        _ => Err(Error::msg(format!(
            "PlotReadVisualization 'If' field must be 'ShortAllele' or 'LongAllele', got: {encoding}"
        ))),
    }
}

/// Decodes the "Is" field of a PlotReadVisualization condition (`io/CatalogLoading.cpp:137-164`).
pub fn decode_plot_threshold_comparison_op(encoding: &str) -> Result<PlotThresholdComparisonOp> {
    match encoding {
        "<" => Ok(PlotThresholdComparisonOp::LessThan),
        "<=" => Ok(PlotThresholdComparisonOp::LessThanOrEqual),
        "=" | "==" => Ok(PlotThresholdComparisonOp::Equal),
        "!=" | "<>" => Ok(PlotThresholdComparisonOp::NotEqual),
        ">=" => Ok(PlotThresholdComparisonOp::GreaterThanOrEqual),
        ">" => Ok(PlotThresholdComparisonOp::GreaterThan),
        _ => Err(Error::msg(format!(
            "PlotReadVisualization 'Is' field must be '<', '<=', '=', '==', '!=', '<>', '>=', or '>', got: {encoding}"
        ))),
    }
}

/// The optional "PlotReadVisualization" field: the allele-size conditions for drawing the locus's read visualization
/// (empty if absent). Fails unless it is an array of objects with valid "If", "Is" and "Threshold" fields
/// (`io/CatalogLoading.cpp:166-207`), and "ApplyTo" fields where they are needed ([`decode_apply_to`]).
pub fn decode_plot_read_visualization(
    locus_json: &Value,
    locus_id: &str,
    variant_types: &[VariantTypeFromUser],
) -> Result<Vec<PlotReadVisualization>> {
    const KEY: &str = "PlotReadVisualization";
    let Some(record) = locus_json.get(KEY) else {
        return Ok(Vec::new());
    };
    let Some(conditions) = record.as_array() else {
        return Err(Error::msg(format!(
            "Key '{KEY}' must be an array, observed value is '{}'",
            dump(record)
        )));
    };
    conditions
        .iter()
        .map(|condition| {
            if !condition.is_object() {
                return Err(Error::msg(format!(
                    "Each element in '{KEY}' must be an object with 'If', 'Is', and 'Threshold' fields, got: {}",
                    dump(condition)
                )));
            }
            let (Some(applied_to), Some(op), Some(threshold)) =
                (condition.get("If"), condition.get("Is"), condition.get("Threshold"))
            else {
                return Err(Error::msg(format!(
                    "Each element in '{KEY}' must have 'If', 'Is', and 'Threshold' fields, got: {}",
                    dump(condition)
                )));
            };
            Ok(PlotReadVisualization {
                applied_to: decode_plot_threshold_applied_to(&get_string(applied_to)?)?,
                op: decode_plot_threshold_comparison_op(&get_string(op)?)?,
                threshold: get_i32(threshold)?,
                apply_to: decode_apply_to(condition, locus_id, variant_types)?,
            })
        })
        .collect()
}

/// The "ApplyTo" field of a PlotReadVisualization condition: a list of one true or false per variant, which picks the
/// repeats whose genotypes the condition is checked against. A locus with several repeats needs it; elsewhere, the
/// condition applies to the locus's only repeat by default. Fails if the field is missing where it is needed, or is not
/// such a list with at least one true, all of them for repeats. (C++ has no such field: it checks the first repeat.)
fn decode_apply_to(
    condition: &Value,
    locus_id: &str,
    variant_types: &[VariantTypeFromUser],
) -> Result<Vec<bool>> {
    let repeats: Vec<bool> = variant_types
        .iter()
        .map(|variant_type| {
            matches!(
                variant_type,
                VariantTypeFromUser::CommonRepeat | VariantTypeFromUser::RareRepeat
            )
        })
        .collect();
    let Some(field) = condition.get("ApplyTo") else {
        if repeats.iter().filter(|&&is_repeat| is_repeat).count() > 1 {
            return Err(Error::msg(format!(
                "Locus {locus_id} has several repeats, so each of its PlotReadVisualization conditions needs an \
                 \"ApplyTo\" list of one true or false per variant, to tell which repeats it applies to (for example, \
                 \"ApplyTo\": [true, false]), but this one has none: {}",
                dump(condition)
            )));
        }
        return Ok(repeats);
    };
    field
        .as_array()
        .filter(|values| values.len() == repeats.len())
        .and_then(|values| values.iter().map(Value::as_bool).collect::<Option<Vec<bool>>>())
        .filter(|apply_to| {
            apply_to.contains(&true)
                && apply_to.iter().zip(&repeats).all(|(&applies, &is_repeat)| is_repeat || !applies)
        })
        .ok_or_else(|| {
            Error::msg(format!(
                "\"ApplyTo\" in a PlotReadVisualization condition of locus {locus_id} must be a list of one true or \
                 false per variant, with at least one true, and true only for repeats, not {}",
                dump(field)
            ))
        })
}

/// Variant ids for a locus without a VariantId field: the LocusId for a single reference region, otherwise
/// "<LocusId>_<region as written>" for each region (`io/CatalogLoading.cpp:209-223`).
fn generate_ids(locus_id: &str, region_encodings: &[Value]) -> Result<Vec<String>> {
    if region_encodings.len() == 1 {
        return Ok(vec![locus_id.to_string()]);
    }
    region_encodings
        .iter()
        .map(|encoding| Ok(format!("{locus_id}_{}", get_string(encoding)?)))
        .collect()
}

/// The optional "KnownMotifs" field, as written (empty if absent). Fails unless it is an array of strings
/// (`io/CatalogLoading.cpp:225-248`).
pub fn decode_known_motifs(locus_json: &Value, locus_id: &str) -> Result<Vec<String>> {
    const KEY: &str = "KnownMotifs";
    let Some(record) = locus_json.get(KEY) else {
        return Ok(Vec::new());
    };
    record
        .as_array()
        .and_then(|motifs| motifs.iter().map(|motif| motif.as_str().map(str::to_string)).collect())
        .ok_or_else(|| {
            Error::msg(format!(
                "Key '{KEY}' of locus {locus_id} must be an array of strings, observed value is '{}'",
                dump(record)
            ))
        })
}

/// The repeat region of the RFC1 locus in Illumina's hg38 catalog, and its liftover to hg19 and CHM13 v2.0, with and
/// without the "chr" prefix (`io/CatalogLoading.cpp:250-256`).
const RFC1_REFERENCE_REGIONS: [&str; 6] = [
    "chr4:39348424-39348479",
    "4:39348424-39348479", // hg38, GRCh38
    "chr4:39350044-39350099",
    "4:39350044-39350099", // hg19, GRCh37
    "chr4:39318077-39318132",
    "4:39318077-39318132", // CHM13 v2.0
];

/// The string a field holds on its own or as the only element of an array, or "" if the field is missing or holds
/// anything else (`io/CatalogLoading.cpp:258-276`).
fn single_string<'a>(locus_json: &'a Value, field_name: &str) -> &'a str {
    match locus_json.get(field_name) {
        Some(Value::String(value)) => value,
        Some(Value::Array(values)) if values.len() == 1 => values[0].as_str().unwrap_or(""),
        _ => "",
    }
}

/// Whether to run the RFC1 motif analysis at a locus: true for the RFC1 locus as defined in Illumina's catalog (a
/// single "Repeat" with LocusStructure "(AARRG)*" at one of the six known regions), unless the record sets
/// `"RFC1MotifAnalysis": false`. Other values of that field are ignored (`io/CatalogLoading.cpp:278-287`).
pub fn decode_use_rfc1_motif_analysis(locus_json: &Value) -> bool {
    let is_rfc1_locus = single_string(locus_json, "LocusStructure") == "(AARRG)*"
        && single_string(locus_json, "VariantType") == "Repeat"
        && RFC1_REFERENCE_REGIONS.contains(&single_string(locus_json, "ReferenceRegion"));
    let is_turned_off = locus_json.get("RFC1MotifAnalysis") == Some(&Value::Bool(false));
    is_rfc1_locus && !is_turned_off
}

/// The optional "IsInsidePseudoautosomalRegion" field (false if absent). Fails unless it is a boolean, and if it is
/// true at a locus whose contig is not chrX (`io/CatalogLoading.cpp:289-309`).
pub fn decode_is_inside_pseudoautosomal_region(
    locus_json: &Value,
    locus_id: &str,
    contig_chrom_type: ChromType,
) -> Result<bool> {
    let Some(field) = locus_json.get("IsInsidePseudoautosomalRegion") else {
        return Ok(false);
    };
    let Some(is_inside) = field.as_bool() else {
        return Err(Error::msg(format!(
            "IsInsidePseudoautosomalRegion of locus {locus_id} must be true or false, not {}",
            dump(field)
        )));
    };
    // Only chrX loci can be marked; marking a chrY copy would only add a second call of the same repeat
    if is_inside && contig_chrom_type != ChromType::X {
        return Err(Error::msg(format!(
            "Locus {locus_id} has \"IsInsidePseudoautosomalRegion\": true, but is not on chrX"
        )));
    }
    Ok(is_inside)
}

/// Off-target region discovery adds a genotype with off-target reads for one repeat of a locus. A locus that lists
/// OfftargetRegions is left out so the two kinds of off-target regions don't mix: its RareRepeat gets that genotype from
/// the listed regions (`io/CatalogLoading.cpp:311-320`, which leaves out every locus with a RareRepeat).
fn can_discover_offtarget_regions(locus_json: &Value, variant_type: VariantTypeFromUser) -> bool {
    matches!(
        variant_type,
        VariantTypeFromUser::CommonRepeat | VariantTypeFromUser::RareRepeat
    ) && locus_json.get("OfftargetRegions").is_none()
}

/// The optional "DiscoverOfftargetRegions" field, as the index of the variant whose repeat off-target region discovery
/// runs for (none if absent or false). The field is true or false (true only at a locus with a single variant), or a
/// list of one true or false per variant with at most one true. Fails if the value is anything else, or if it is true
/// for a variant that is not a repeat or past the first 256 (`LocusDescription` keeps the index in one byte), or at a
/// locus that lists OfftargetRegions (`io/CatalogLoading.cpp:322-368`).
pub fn decode_discover_offtarget_regions(
    locus_json: &Value,
    locus_id: &str,
    variant_types: &[VariantTypeFromUser],
) -> Result<Option<u8>> {
    let field = match locus_json.get("DiscoverOfftargetRegions") {
        None | Some(Value::Bool(false)) => return Ok(None),
        Some(field) => field,
    };
    if field.is_boolean() {
        if variant_types.len() != 1 || !can_discover_offtarget_regions(locus_json, variant_types[0])
        {
            return Err(Error::msg(format!(
                "Locus {locus_id} has \"DiscoverOfftargetRegions\": true, but only a locus whose only \
                 variant is a repeat and that has no OfftargetRegions can have it. A locus with several variants can \
                 list one true or false per variant instead"
            )));
        }
        return Ok(Some(0));
    }
    let flags: Option<Vec<bool>> = field
        .as_array()
        .filter(|values| values.len() == variant_types.len())
        .and_then(|values| values.iter().map(Value::as_bool).collect());
    let Some(flags) = flags else {
        return Err(Error::msg(format!(
            "DiscoverOfftargetRegions of locus {locus_id} must be true, false, or a list of one true or false per \
             variant, not {}",
            dump(field)
        )));
    };
    let mut variant_index = None;
    for index in (0..flags.len()).filter(|&index| flags[index]) {
        if variant_index.is_some() {
            return Err(Error::msg(format!(
                "DiscoverOfftargetRegions of locus {locus_id} can be true for only one variant"
            )));
        }
        variant_index = Some(
            u8::try_from(index)
                .ok()
                .filter(|_| can_discover_offtarget_regions(locus_json, variant_types[index]))
                .ok_or_else(|| {
                    Error::msg(format!(
                        "DiscoverOfftargetRegions of locus {locus_id} is true for variant {}, but only a repeat \
                         (one of the first 256 variants) at a locus with no OfftargetRegions can have it",
                        index + 1
                    ))
                })?,
        );
    }
    Ok(variant_index)
}

/// The optional "OutputMotifComposition" field (false if absent). Fails unless it is a boolean, and if it is true at a
/// locus that can't have a motif composition on reads of any length: one without exactly one repeat, or with a 1 bp motif.
/// A LocusStructure that does not parse is left for spec decoding to report.
pub fn decode_output_motif_composition(
    locus_json: &Value,
    locus_id: &str,
    locus_structure: &str,
) -> Result<bool> {
    let Some(field) = locus_json.get("OutputMotifComposition") else {
        return Ok(false);
    };
    let Some(output_motif_composition) = field.as_bool() else {
        return Err(Error::msg(format!(
            "OutputMotifComposition of locus {locus_id} must be true or false, not {}",
            dump(field)
        )));
    };
    if output_motif_composition {
        if let Ok(blueprint) = decode_features_from_regex(locus_structure) {
            let motif_lengths: Vec<usize> = blueprint
                .iter()
                .filter(|feature| is_repeat(feature.feature_type))
                .map(|feature| feature.sequences[0].len())
                .collect();
            if !matches!(motif_lengths[..], [motif_length] if motif_length >= 2) {
                return Err(Error::msg(format!(
                    "Locus {locus_id} has \"OutputMotifComposition\": true, but only a locus with a single repeat whose \
                     motif is 2 bp or longer can have it"
                )));
            }
        }
    }
    Ok(output_motif_composition)
}

/// The fields the loader interprets; any others are kept for `--copy-catalog-fields` (`io/CatalogLoading.cpp:497-503`).
const KNOWN_FIELDS: [&str; 16] = [
    "LocusId",
    "ReferenceRegion",
    "LocusStructure",
    "VariantType",
    "TargetRegion",
    "VariantId",
    "OfftargetRegions",
    "ErrorRate",
    "LikelihoodRatioThreshold",
    "MinimalLocusCoverage",
    "RFC1MotifAnalysis",
    "PlotReadVisualization",
    "KnownMotifs",
    "IsInsidePseudoautosomalRegion",
    "DiscoverOfftargetRegions",
    "OutputMotifComposition",
];

/// Validates one catalog record into a locus description (`loadLocusDescription`, `io/CatalogLoading.cpp:372-555`).
/// The fields are checked in the C++ order, so the same error is reported first. A contig missing from the reads
/// file in ReferenceRegion or TargetRegion gives [`Error::MissingContig`], which the caller turns into a skipped locus.
fn load_locus_description(
    locus_json: &mut Value,
    contig_info: &ReferenceContigInfo,
    params: &ProgramParameters,
) -> Result<LocusDescription> {
    let locus_id = get_string(required_field(locus_json, "LocusId")?)?;

    required_field(locus_json, "ReferenceRegion")?;
    make_array(locus_json, "ReferenceRegion");
    let reference_regions = array_field(locus_json, "ReferenceRegion")
        .iter()
        .map(|encoding| decode(contig_info, &get_string(encoding)?))
        .collect::<Result<Vec<_>>>()?;
    let (Some(&first_reference_region), Some(&last_reference_region)) =
        (reference_regions.first(), reference_regions.last())
    else {
        return Err(Error::msg(format!(
            "No ReferenceRegion specified for locus {locus_id}"
        )));
    };

    let locus_structure = get_string(required_field(locus_json, "LocusStructure")?)?;

    required_field(locus_json, "VariantType")?;
    make_array(locus_json, "VariantType");
    let variant_types_from_user = array_field(locus_json, "VariantType")
        .iter()
        .map(|encoding| decode_variant_type_from_user(&get_string(encoding)?))
        .collect::<Result<Vec<_>>>()?;

    make_array(locus_json, "TargetRegion");
    let target_regions = array_field(locus_json, "TargetRegion")
        .iter()
        .map(|encoding| decode(contig_info, &get_string(encoding)?))
        .collect::<Result<Vec<_>>>()?;

    let variant_ids = if locus_json.get("VariantId").is_some() {
        make_array(locus_json, "VariantId");
        array_field(locus_json, "VariantId")
            .iter()
            .map(get_string)
            .collect::<Result<Vec<_>>>()?
    } else {
        generate_ids(&locus_id, array_field(locus_json, "ReferenceRegion"))?
    };

    let mut offtarget_regions = Vec::new();
    if let Some(encodings) = locus_json.get("OfftargetRegions") {
        let Some(encodings) = encodings.as_array() else {
            return Err(Error::msg(format!(
                "Expected array but got this instead {}",
                dump(encodings)
            )));
        };
        // A region on a contig the reads file lacks (e.g. a decoy contig) can hold no reads, so it is dropped rather
        // than skipping the whole locus the way a missing ReferenceRegion contig does
        let mut dropped_regions = Vec::new();
        for encoding in encodings {
            let encoding = get_string(encoding)?;
            match decode(contig_info, &encoding) {
                Ok(region) => offtarget_regions.push(region),
                Err(Error::MissingContig(_)) => dropped_regions.push(encoding),
                Err(error) => return Err(error),
            }
        }
        if !dropped_regions.is_empty() {
            log::warn!(
                "Locus {}: ignoring {} of {} OfftargetRegions on contigs missing from the reads file: {}",
                locus_id,
                dropped_regions.len(),
                encodings.len(),
                dropped_regions.join(", ")
            );
        }
    }

    let optional_f64 = |field_name| locus_json.get(field_name).map(get_f64).transpose();
    let error_rate = optional_f64("ErrorRate")?;
    let likelihood_ratio_threshold = optional_f64("LikelihoodRatioThreshold")?;
    let min_locus_coverage = optional_f64("MinimalLocusCoverage")?;

    let use_rfc1_motif_analysis = decode_use_rfc1_motif_analysis(locus_json);
    let plot_conditions =
        decode_plot_read_visualization(locus_json, &locus_id, &variant_types_from_user)?;
    let known_motifs = decode_known_motifs(locus_json, &locus_id)?;

    // The catalog field is validated even when --output-motif-composition overrides it
    let catalog_output_motif_composition =
        decode_output_motif_composition(locus_json, &locus_id, &locus_structure)?;
    let output_motif_composition = match params.motif_composition_mode {
        MotifCompositionMode::FromCatalog => catalog_output_motif_composition,
        MotifCompositionMode::Never => false,
        MotifCompositionMode::AllLoci | MotifCompositionMode::LociWithNonRefMotifs => true,
        // The list counts as written, even if none of its motifs can be used
        MotifCompositionMode::LociWithKnownMotifs => !known_motifs.is_empty(),
    };

    // The catalog field is validated even when --disable-offtarget-discovery overrides it. --discover-offtarget-regions
    // adds discovery only at loci with a single variant: at a locus with several, a catalog list picks the repeat.
    let catalog_variant_index =
        decode_discover_offtarget_regions(locus_json, &locus_id, &variant_types_from_user)?;
    let offtarget_discovery_variant_index = if params.disable_offtarget_discovery {
        None
    } else {
        catalog_variant_index.or_else(|| {
            (params.discover_offtarget_regions
                && variant_types_from_user.len() == 1
                && can_discover_offtarget_regions(locus_json, variant_types_from_user[0]))
            .then_some(0)
        })
    };

    // Only needed for --copy-catalog-fields; otherwise these would be thrown away
    let extra_fields = params.copy_catalog_fields.then(|| {
        locus_json
            .as_object()
            .into_iter()
            .flatten()
            .filter(|(key, _)| !KNOWN_FIELDS.contains(&key.as_str()))
            .map(|(key, value)| (key.clone(), value.clone()))
            .collect::<Map<String, Value>>()
    });

    let extension_length = i64::from(params.heuristics.region_extension_length);
    let contig_chrom_type = contig_info.chrom_type(first_reference_region.contig_index);
    let chrom_type =
        if decode_is_inside_pseudoautosomal_region(locus_json, &locus_id, contig_chrom_type)? {
            ChromType::PseudoautosomalRegion
        } else {
            contig_chrom_type
        };

    Ok(LocusDescription::new(LocusDescriptionFields {
        locus_id,
        chrom_type,
        locus_structure,
        locus_contig_index: first_reference_region.contig_index,
        locus_and_flanks_start: first_reference_region.start - extension_length,
        locus_and_flanks_end: last_reference_region.end + extension_length,
        locus_without_flanks_start: first_reference_region.start,
        locus_without_flanks_end: last_reference_region.end,
        use_rfc1_motif_analysis,
        variant_ids,
        reference_regions,
        target_regions,
        offtarget_regions,
        variant_types_from_user,
        error_rate,
        likelihood_ratio_threshold,
        min_locus_coverage,
        plot_conditions,
        extra_fields,
        known_motifs,
        output_motif_composition,
        offtarget_discovery_variant_index,
    }))
}

/// C `isspace` in the "C" locale.
fn is_c_space(byte: u8) -> bool {
    matches!(byte, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

/// Reads the next object of the catalog's top-level array into `object`, tracking braces outside of strings. Returns
/// false at the closing ']'. Only '[', ',' and whitespace may come before an object; anything else (including a
/// byte-order mark) is an error, and so is the end of the input before the ']'. Port of `extractNextJsonObject`
/// (`io/CatalogLoading.cpp:558-640`).
fn extract_next_json_object(stream: &mut impl BufRead, object: &mut Vec<u8>) -> Result<bool> {
    object.clear();
    let read_error =
        |error: std::io::Error| Error::msg(format!("Failed to read the catalog: {error}"));

    // Skip whitespace and commas to find the start of the next object or the end of the array
    loop {
        let buffer = stream.fill_buf().map_err(read_error)?;
        if buffer.is_empty() {
            return Err(Error::msg(
                "Unexpected end of input in catalog JSON: stream ended before closing ']'",
            ));
        }
        let mut found_object = None;
        let mut consumed = 0;
        for &byte in buffer {
            consumed += 1;
            match byte {
                b'{' => found_object = Some(true),
                b']' => found_object = Some(false),
                b'[' | b',' => continue,
                _ if is_c_space(byte) => continue,
                _ => {
                    return Err(Error::msg(format!(
                        "Unexpected character in JSON array: {}",
                        char::from(byte)
                    )))
                }
            }
            break;
        }
        stream.consume(consumed);
        match found_object {
            Some(true) => break,
            Some(false) => return Ok(false),
            None => {}
        }
    }

    object.push(b'{');
    let mut brace_depth = 1;
    let mut in_string = false;
    let mut escape = false;
    while brace_depth > 0 {
        let buffer = stream.fill_buf().map_err(read_error)?;
        if buffer.is_empty() {
            return Err(Error::msg(format!(
                "Unexpected end of input in catalog JSON: stream ended mid-object (braceDepth={brace_depth})"
            )));
        }
        let mut consumed = 0;
        for &byte in buffer {
            consumed += 1;
            if escape {
                escape = false;
            } else if byte == b'\\' && in_string {
                escape = true;
            } else if byte == b'"' {
                in_string = !in_string;
            } else if !in_string && byte == b'{' {
                brace_depth += 1;
            } else if !in_string && byte == b'}' {
                brace_depth -= 1;
                if brace_depth == 0 {
                    break;
                }
            }
        }
        object.extend_from_slice(&buffer[..consumed]);
        stream.consume(consumed);
    }
    Ok(true)
}

/// Logs the `--locus` ids that no catalog record had (`io/CatalogLoading.cpp:643-672`).
fn print_message_if_locus_arg_not_fully_processed(
    locus_ids_from_arg: &[&str],
    processed_locus_ids: &[String],
    locus_arg: &str,
) {
    if locus_ids_from_arg.is_empty() || processed_locus_ids.len() >= locus_ids_from_arg.len() {
        return;
    }
    if processed_locus_ids.is_empty() {
        if locus_ids_from_arg.len() > 1 {
            log::error!(
                "ERROR: --locus arg: none of the locus ids {locus_arg} were found in the catalog"
            );
        } else {
            log::error!("ERROR: --locus arg: {locus_arg} not found in the catalog");
        }
        return;
    }
    let missing: Vec<&str> = locus_ids_from_arg
        .iter()
        .copied()
        .filter(|id| !processed_locus_ids.iter().any(|done| done == id))
        .collect();
    if missing.len() > 1 {
        log::warn!(
            "WARNING: --locus arg: {} locus ids were not found in the catalog: {}",
            missing.len(),
            missing.join(", ")
        );
    } else {
        log::warn!(
            "WARNING: --locus arg: 1 locus id was not found in the catalog: {}",
            missing.join(", ")
        );
    }
}

/// Sorts the catalog and applies `--start-with` and `--n-loci` (`sortAndFilterCatalog`,
/// `io/CatalogLoading.cpp:697-792`). The C++ second, flank-based `--region` filter is not ported: the core-based filter
/// in [`load_locus_descriptions`] is stricter and runs first, so it never removes anything.
fn sort_and_filter_catalog(catalog: &mut Vec<LocusDescription>, params: &ProgramParameters) {
    match params.sort_catalog_by {
        SortCatalogBy::Position => {
            log::info!("Sorting catalog by genomic coordinates");
            // Ties are broken by LocusId so the order does not depend on the sort algorithm
            catalog.sort_unstable_by(|a, b| {
                (
                    a.locus_contig_index(),
                    a.locus_and_flanks_start(),
                    a.locus_and_flanks_end(),
                    a.locus_id(),
                )
                    .cmp(&(
                        b.locus_contig_index(),
                        b.locus_and_flanks_start(),
                        b.locus_and_flanks_end(),
                        b.locus_id(),
                    ))
            });
        }
        SortCatalogBy::LocusId => {
            log::info!("Sorting catalog alphabetically by LocusId");
            catalog.sort_unstable_by(|a, b| a.locus_id().cmp(b.locus_id()));
        }
        SortCatalogBy::None => {}
    }

    if params.start_with > 0 {
        if params.start_with >= catalog.len() {
            log::warn!(
                "startWith value {} is greater than the number of loci ({}). Nothing to analyze.",
                add_commas_at_thousands(params.start_with),
                add_commas_at_thousands(catalog.len())
            );
            catalog.clear();
            return;
        }
        catalog.drain(..params.start_with);
    }
    if params.n_loci > 0 && params.n_loci < catalog.len() {
        catalog.truncate(params.n_loci);
    }
    if params.start_with > 0 || params.n_loci > 0 {
        log::info!(
            "Kept {} loci after applying --start-with {} and -n {}",
            add_commas_at_thousands(catalog.len()),
            params.start_with,
            params.n_loci
        );
    }
}

/// The `--region` filter: a contig, and for "chr:start-end" a range that the locus core must overlap.
#[derive(Debug, Clone, Copy)]
struct RegionFilter {
    contig_index: i32,
    range: Option<(i64, i64)>,
}

impl RegionFilter {
    /// `io/CatalogLoading.cpp:804-828`; `None` without `--region`.
    fn decode(region: &str, contig_info: &ReferenceContigInfo) -> Result<Option<Self>> {
        if region.is_empty() {
            return Ok(None);
        }
        let (contig, range) = if region.contains(':') {
            let (contig, start, end) = parse_region_string(region)?;
            (contig, Some((start, end)))
        } else {
            (region.to_string(), None)
        };
        let contig_index = contig_info.contig_id(&contig).map_err(|_| {
            Error::msg(format!(
                "{contig} is not a valid contig name in the reference"
            ))
        })?;
        Ok(Some(Self {
            contig_index,
            range,
        }))
    }

    /// Whether the locus is on the contig and its core overlaps the range (`io/CatalogLoading.cpp:866-880`).
    fn keeps(&self, locus: &LocusDescription) -> bool {
        locus.locus_contig_index() == self.contig_index
            && self.range.is_none_or(|(start, end)| {
                locus.locus_without_flanks_end() > start && locus.locus_without_flanks_start() < end
            })
    }
}

/// Opens the catalog, decompressing it if its name ends in "gz" (`io/CatalogLoading.cpp:899-921`).
fn open_catalog(catalog_path: &str) -> Result<Box<dyn BufRead>> {
    let file = File::open(catalog_path)
        .map_err(|_| Error::msg(format!("Failed to open catalog file {catalog_path}")))?;
    Ok(if catalog_path.ends_with("gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(file))))
    } else {
        Box::new(BufReader::new(file))
    })
}

/// The loci that get a JSON record without having been analyzed: their LocusIds and `LocusSkippedReason`s.
pub type SkippedLoci = BTreeMap<String, &'static str>;

/// Reads the catalog into locus descriptions, applying the `--locus` and `--region` filters while streaming, then
/// sorting and applying `--start-with` and `--n-loci`. Port of `loadLocusDescriptions`
/// (`io/CatalogLoading.cpp:795-954`).
///
/// A locus on a contig missing from the reads file, or whose flanked window runs past an end of its contig, is skipped
/// with a warning; any other problem with a record is an error. Duplicate LocusIds among the loci kept are an error.
///
/// Also returns the skipped loci to write to the JSON, which C++ leaves out. There are none with
/// `--skip-missing-genotypes`, nor with `--start-with` or `--n-loci`, since every part of a catalog that is split across
/// runs would have the same ones. For the same reason, `--region` leaves out those on missing contigs.
pub fn load_locus_descriptions(
    params: &ProgramParameters,
    contig_info: &ReferenceContigInfo,
) -> Result<(Vec<LocusDescription>, SkippedLoci)> {
    let catalog_path = &params.input_paths.catalog;
    let locus_ids_from_arg: Vec<&str> = if params.locus.is_empty() {
        Vec::new()
    } else {
        params.locus.split(',').collect()
    };
    let region_filter = RegionFilter::decode(&params.region, contig_info)?;

    let mut catalog = Vec::new();
    let mut skipped_loci = SkippedLoci::new();
    let mut processed_locus_ids = Vec::new();
    let mut total_parsed = 0usize;
    let mut stream = open_catalog(catalog_path)?;
    let mut object = Vec::new();
    while extract_next_json_object(&mut stream, &mut object)? {
        total_parsed += 1;
        let mut locus_json: Value =
            serde_json::from_slice(&object).map_err(|error| Error::msg(error.to_string()))?;

        if !locus_ids_from_arg.is_empty() {
            let locus_id = get_string(required_field(&locus_json, "LocusId")?)?;
            if !locus_ids_from_arg.contains(&locus_id.as_str()) {
                continue;
            }
            processed_locus_ids.push(locus_id);
        }

        let locus_description = match load_locus_description(&mut locus_json, contig_info, params) {
            Ok(locus_description) => locus_description,
            Err(error @ Error::MissingContig(_)) => {
                // e.g. catalog entries on alt contigs like chr1_KQ031383v1_fix
                log::warn!("Skipping locus: {error}");
                if region_filter.is_none() {
                    let locus_id = get_string(required_field(&locus_json, "LocusId")?)?;
                    skipped_loci.insert(locus_id, "contig_not_in_reads_file");
                }
                continue;
            }
            Err(error) => return Err(error),
        };

        if region_filter.is_some_and(|filter| !filter.keeps(&locus_description)) {
            continue;
        }

        // The full genotyper builds its locus graph from --region-extension-length bases of reference on each side of
        // the locus, so a locus closer than that to either end of its contig can't be genotyped in any mode
        let contig_index = locus_description.locus_contig_index();
        if locus_description.locus_and_flanks_start() < 0
            || locus_description.locus_and_flanks_end() > contig_info.contig_size(contig_index)
        {
            log::warn!(
                "Skipping locus {}: it is less than {} bp (--region-extension-length) from the end of {}",
                locus_description.locus_id(),
                params.heuristics.region_extension_length,
                contig_info.contig_name(contig_index)
            );
            skipped_loci.insert(
                locus_description.locus_id().to_string(),
                "too_close_to_contig_end",
            );
            continue;
        }

        catalog.push(locus_description);
    }

    if region_filter.is_some() {
        log::info!(
            "Parsed {} loci, kept {} after region filter",
            add_commas_at_thousands(total_parsed),
            add_commas_at_thousands(catalog.len())
        );
    } else {
        log::info!("Parsed {} loci", add_commas_at_thousands(total_parsed));
    }

    print_message_if_locus_arg_not_fully_processed(
        &locus_ids_from_arg,
        &processed_locus_ids,
        &params.locus,
    );

    sort_and_filter_catalog(&mut catalog, params);

    // Duplicate LocusIds break JSON object keys, the bamlet's per-locus tables, --resume checkpoints and multisample
    // merges
    let mut locus_ids: Vec<&str> = catalog.iter().map(LocusDescription::locus_id).collect();
    locus_ids.sort_unstable();
    if let Some(duplicate) = locus_ids.windows(2).find(|pair| pair[0] == pair[1]) {
        return Err(Error::msg(format!(
            "Duplicate LocusId '{}' in variant catalog {catalog_path}",
            duplicate[0]
        )));
    }

    if params.skip_missing_genotypes || params.start_with > 0 || params.n_loci > 0 {
        skipped_loci.clear();
    }
    skipped_loci.retain(|locus_id, _| locus_ids.binary_search(&locus_id.as_str()).is_err());
    Ok((catalog, skipped_loci))
}

/// Loads the catalog for a run and drops the loci the sample's reads are too short for, failing if no locus is left
/// after either step. Returns the loci, the skipped loci to write to the JSON (see [`load_locus_descriptions`]; those
/// that the reads are too short for are among them, except with `--skip-missing-genotypes`) and the typical read length
/// the probe found. Port of `app/ExpansionHunter.cpp:259-279`.
pub fn load_catalog_for_analysis(
    params: &ProgramParameters,
    contig_info: &ReferenceContigInfo,
) -> Result<(Vec<LocusDescription>, SkippedLoci, i32)> {
    let (mut catalog, mut skipped_loci) = load_locus_descriptions(params, contig_info)?;
    if catalog.is_empty() {
        return Err(Error::msg(
            "No loci to analyze: the variant catalog is empty (check the catalog file and any --locus / --region / \
             --start-with filters)",
        ));
    }

    let typical_read_length = probe_typical_read_length(&params.input_paths)?;
    let too_large_loci = filter_loci_by_read_length(
        &mut catalog,
        typical_read_length,
        params.max_locus_width_in_read_lengths,
    );
    if catalog.is_empty() {
        return Err(Error::msg(format!(
            "No loci to analyze: the motif or reference region of every catalog locus is too large for the \
             {typical_read_length} bp read length (see --max-locus-width-in-read-lengths)"
        )));
    }
    if !params.skip_missing_genotypes {
        skipped_loci.extend(too_large_loci);
    }
    Ok((catalog, skipped_loci, typical_read_length))
}

#[cfg(test)]
#[path = "loading_tests.rs"]
mod tests;
