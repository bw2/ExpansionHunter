//! Tests of the catalog loader: the ported C++ suites CatalogLoadingContigEdge, CatalogLoadingDiscoverOfftargetRegions,
//! CatalogLoadingKnownMotifs, CatalogLoadingPlot, CatalogLoadingPseudoautosomalRegion and
//! CatalogLoadingRFC1MotifAnalysis, followed by Rust-only tests of the loader.

use std::collections::BTreeMap;

use serde_json::{json, Value};

use super::*;
use crate::catalog::spec_decoding::decode_locus_specification;
use crate::core::common::{determine_expected_allele_count, AlleleCount, Sex};
use crate::core::genomic_region::GenomicRegion;
use crate::core::params::{HeuristicParameters, InputPaths};
use crate::core::reference::FastaReference;
use crate::locus::locus_specification::LocusSpecification;
use crate::util::temp_dir::TempDir;

const FIXTURE_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/data/parallel_processing_fixtures"
);

/// The contigs of the parallel_processing_fixtures reference (chr1 is 5,545 bp long)
fn fixture_contig_info() -> ReferenceContigInfo {
    ReferenceContigInfo::new(
        [
            ("chr1", 5545),
            ("chr2", 5036),
            ("chr3", 4230),
            ("chr4", 4975),
            ("chr5", 5000),
        ]
        .into_iter()
        .map(|(name, size)| (name.to_string(), size))
        .collect(),
    )
}

/// The parameters of the C++ tests: 1,000 bp flanks, minimum locus coverage 0.5.
fn params_for(catalog: &str) -> ProgramParameters {
    ProgramParameters {
        input_paths: InputPaths {
            hts_file: format!("{FIXTURE_DIR}/reads.bam"),
            reference: format!("{FIXTURE_DIR}/reference.fa"),
            catalog: catalog.to_string(),
            hts_index_file: String::new(),
        },
        heuristics: HeuristicParameters::new(1000, 0.5),
        ..ProgramParameters::default()
    }
}

fn locus_ids(catalog: &[LocusDescription]) -> Vec<&str> {
    catalog.iter().map(LocusDescription::locus_id).collect()
}

fn load_error(catalog_text: &str, params_update: impl FnOnce(&mut ProgramParameters)) -> String {
    let dir = TempDir::new();
    let catalog = dir.file("catalog.json", catalog_text);
    let mut params = params_for(&catalog);
    params_update(&mut params);
    load_locus_descriptions(&params, &fixture_contig_info())
        .unwrap_err()
        .to_string()
}

fn load_with_skipped_loci(
    catalog_text: &str,
    params_update: impl FnOnce(&mut ProgramParameters),
) -> (Vec<LocusDescription>, SkippedLoci) {
    let dir = TempDir::new();
    let catalog = dir.file("catalog.json", catalog_text);
    let mut params = params_for(&catalog);
    params_update(&mut params);
    load_locus_descriptions(&params, &fixture_contig_info()).unwrap()
}

fn load(
    catalog_text: &str,
    params_update: impl FnOnce(&mut ProgramParameters),
) -> Vec<LocusDescription> {
    load_with_skipped_loci(catalog_text, params_update).0
}

fn skipped_loci<const N: usize>(loci: [(&str, &'static str); N]) -> SkippedLoci {
    loci.map(|(locus_id, reason)| (locus_id.to_string(), reason))
        .into()
}

/// Decodes a locus specification with flanks from the fixture reference, as seeking mode does
fn decode_with_flanks(locus: &LocusDescription) -> Result<LocusSpecification> {
    let reference = FastaReference::new(
        &format!("{FIXTURE_DIR}/reference.fa"),
        fixture_contig_info(),
    )?;
    decode_locus_specification(
        locus,
        &reference,
        &HeuristicParameters::new(1000, 0.5),
        true,
    )
}

// CatalogLoadingContigEdgeTest.cpp
mod contig_edge {
    use super::*;

    #[test]
    fn loci_whose_flanks_extend_past_a_contig_end_are_skipped() {
        // The fixture's chr1 is 5,545 bp long, and the flanks are 1,000 bp
        let (catalog, skipped) = load_with_skipped_loci(
            r#"[
            {"LocusId": "PAST_START", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:999-1029", "VariantType": "Repeat"},
            {"LocusId": "AT_START", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:1000-1030", "VariantType": "Repeat"},
            {"LocusId": "AT_END", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:4515-4545", "VariantType": "Repeat"},
            {"LocusId": "PAST_END", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:4516-4546", "VariantType": "Repeat"}
        ]"#,
            |_| {},
        );
        assert_eq!(locus_ids(&catalog), ["AT_START", "AT_END"]);
        assert_eq!(
            skipped,
            skipped_loci([
                ("PAST_START", "too_close_to_contig_end"),
                ("PAST_END", "too_close_to_contig_end")
            ])
        );
        // and the reference has the full flanks the genotyper needs for the loci that are kept
        for locus in &catalog {
            assert!(decode_with_flanks(locus).is_ok(), "{}", locus.locus_id());
        }
    }

    #[test]
    fn offtarget_regions_on_missing_contigs_are_dropped_without_skipping_the_locus() {
        let catalog = load(
            r#"[
            {"LocusId": "SOME_MISSING", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:2000-2030", "VariantType": "RareRepeat",
             "OfftargetRegions": ["chr2:1000-1100", "chrUn_decoy:1-100", "chr3:2000-2100"]},
            {"LocusId": "ALL_MISSING", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:3000-3030", "VariantType": "RareRepeat",
             "OfftargetRegions": ["chrUn_decoy:1-100"]}
        ]"#,
            |_| {},
        );
        assert_eq!(catalog.len(), 2);
        assert_eq!(catalog[0].locus_id(), "SOME_MISSING");
        assert_eq!(
            catalog[0].offtarget_regions(),
            [
                GenomicRegion::new(1, 1000, 1100),
                GenomicRegion::new(2, 2000, 2100)
            ]
        );
        assert!(catalog[0].lists_offtarget_regions());

        // With none of its regions left, the locus is genotyped like a Repeat
        assert_eq!(catalog[1].locus_id(), "ALL_MISSING");
        assert!(catalog[1].offtarget_regions().is_empty());
        assert!(!catalog[1].lists_offtarget_regions());
        assert_eq!(catalog[1].offtarget_variant_index(), None);
    }

    #[test]
    fn only_a_rare_repeat_uses_the_offtarget_regions() {
        let catalog = load(
            r#"[
            {"LocusId": "REPEAT", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:2000-2030", "VariantType": "Repeat",
             "OfftargetRegions": ["chr2:1000-1100"]},
            {"LocusId": "SECOND_IS_RARE", "LocusStructure": "(CAG)*(CCG)*", "ReferenceRegion": ["chr1:3000-3030", "chr1:3030-3060"],
             "VariantType": ["Repeat", "RareRepeat"], "OfftargetRegions": ["chr2:1000-1100"]}
        ]"#,
            |_| {},
        );
        let offtarget_use: Vec<(bool, bool, Option<usize>)> = catalog
            .iter()
            .map(|locus| {
                (
                    locus.lists_offtarget_regions(),
                    locus.discover_offtarget_regions(),
                    locus.offtarget_variant_index(),
                )
            })
            .collect();
        assert_eq!(
            offtarget_use,
            [(false, false, None), (true, false, Some(1))]
        );
    }
}

// CatalogLoadingDiscoverOfftargetRegionsTest.cpp
mod discover_offtarget_regions {
    use super::*;

    const REPEAT: [VariantTypeFromUser; 1] = [VariantTypeFromUser::CommonRepeat];
    const TWO_REPEATS: [VariantTypeFromUser; 2] = [
        VariantTypeFromUser::CommonRepeat,
        VariantTypeFromUser::CommonRepeat,
    ];

    fn make_record_with_field(value: Value) -> Value {
        json!({"LocusId": "LOCUS", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:2000-2030",
               "VariantType": "Repeat", "DiscoverOfftargetRegions": value})
    }

    fn decode(value: Value, variant_types: &[VariantTypeFromUser]) -> Result<Option<u8>> {
        decode_discover_offtarget_regions(&make_record_with_field(value), "LOCUS", variant_types)
    }

    /// Loads a catalog with one locus of each kind under the given command-line options, as LocusId -> the index of
    /// the variant discovery runs for.
    fn discovery_by_locus_id(discover: bool, disable: bool) -> BTreeMap<String, Option<usize>> {
        let catalog = load(
            r#"[
            {"LocusId": "FLAGGED", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:2000-2030", "VariantType": "Repeat",
             "DiscoverOfftargetRegions": true},
            {"LocusId": "NOT_FLAGGED", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:3000-3030", "VariantType": "Repeat"},
            {"LocusId": "RARE_REPEAT", "LocusStructure": "(GGCCCC)*", "ReferenceRegion": "chr2:2000-2030",
             "VariantType": "RareRepeat", "OfftargetRegions": ["chr3:1000-1500"]},
            {"LocusId": "RARE_REPEAT_WITHOUT_REGIONS", "LocusStructure": "(GGCCCC)*", "ReferenceRegion": "chr3:2000-2030",
             "VariantType": "RareRepeat"},
            {"LocusId": "TWO_REPEATS", "LocusStructure": "(CAG)*(CCG)*", "ReferenceRegion": ["chr2:3000-3030", "chr2:3030-3060"],
             "VariantType": ["Repeat", "Repeat"]},
            {"LocusId": "TWO_REPEATS_LISTED", "LocusStructure": "(CAG)*(CCG)*",
             "ReferenceRegion": ["chr4:2000-2030", "chr4:2030-2060"], "VariantType": ["Repeat", "Repeat"],
             "DiscoverOfftargetRegions": [false, true]}
        ]"#,
            |params| {
                params.sort_catalog_by = SortCatalogBy::LocusId;
                params.discover_offtarget_regions = discover;
                params.disable_offtarget_discovery = disable;
            },
        );
        catalog
            .iter()
            .map(|locus| {
                // The variant index reaches the locus specification the genotyper uses, also at a RareRepeat with
                // OfftargetRegions, for which discovery never runs
                let locus_id = locus.locus_id();
                let locus_spec = decode_with_flanks(locus).unwrap();
                assert_eq!(
                    locus_spec.offtarget_variant_index(),
                    locus.offtarget_variant_index(),
                    "{locus_id}"
                );
                if locus_id == "RARE_REPEAT" {
                    assert_eq!(locus.offtarget_variant_index(), Some(0));
                }
                assert_eq!(
                    locus_spec.discover_offtarget_regions(),
                    locus.discover_offtarget_regions(),
                    "{locus_id}"
                );
                let discovery_variant_index = locus
                    .offtarget_variant_index()
                    .filter(|_| locus.discover_offtarget_regions());
                (locus_id.to_string(), discovery_variant_index)
            })
            .collect()
    }

    fn expected(values: [(&str, Option<usize>); 6]) -> BTreeMap<String, Option<usize>> {
        values
            .into_iter()
            .map(|(id, value)| (id.to_string(), value))
            .collect()
    }

    #[test]
    fn absent_field_means_false() {
        let mut record = make_record_with_field(json!(true));
        record
            .as_object_mut()
            .unwrap()
            .remove("DiscoverOfftargetRegions");
        assert_eq!(
            decode_discover_offtarget_regions(&record, "LOCUS", &REPEAT),
            Ok(None)
        );
    }

    #[test]
    fn true_and_false_are_accepted_at_a_single_repeat() {
        for variant_types in [REPEAT, [VariantTypeFromUser::RareRepeat]] {
            assert_eq!(decode(json!(true), &variant_types), Ok(Some(0)));
            assert_eq!(decode(json!(false), &variant_types), Ok(None));
        }
    }

    #[test]
    fn a_list_picks_the_variant() {
        assert_eq!(decode(json!([false, true]), &TWO_REPEATS), Ok(Some(1)));
        assert_eq!(decode(json!([true, false]), &TWO_REPEATS), Ok(Some(0)));
        assert_eq!(decode(json!([false, false]), &TWO_REPEATS), Ok(None));
        assert_eq!(decode(json!([true]), &REPEAT), Ok(Some(0)));
        for flags in [[true, false], [false, true]] {
            assert_eq!(
                decode(
                    json!(flags),
                    &[
                        VariantTypeFromUser::RareRepeat,
                        VariantTypeFromUser::CommonRepeat
                    ]
                ),
                Ok(Some(u8::from(flags[1])))
            );
        }
    }

    #[test]
    fn values_other_than_a_boolean_or_a_list_of_one_per_variant_are_an_error() {
        for value in [
            json!("true"),
            json!(1),
            Value::Null,
            json!([1, 0]),
            json!(["false", "true"]),
            json!([true]),
            json!([false, false, true]),
        ] {
            assert!(decode(value.clone(), &TWO_REPEATS).is_err(), "{value}");
        }
        assert_eq!(
            decode(json!(["false", "true"]), &TWO_REPEATS)
                .unwrap_err()
                .to_string(),
            r#"DiscoverOfftargetRegions of locus LOCUS must be true, false, or a list of one true or false per variant, not ["false","true"]"#
        );
    }

    #[test]
    fn a_list_with_more_than_one_true_is_an_error() {
        assert_eq!(
            decode(json!([true, true]), &TWO_REPEATS)
                .unwrap_err()
                .to_string(),
            "DiscoverOfftargetRegions of locus LOCUS can be true for only one variant"
        );
    }

    #[test]
    fn true_at_a_locus_that_is_not_a_single_repeat_is_an_error() {
        let variant_types_that_cannot_have_it = [
            vec![VariantTypeFromUser::SmallVariant],
            vec![
                VariantTypeFromUser::CommonRepeat,
                VariantTypeFromUser::CommonRepeat,
            ],
        ];
        for variant_types in variant_types_that_cannot_have_it {
            assert!(decode(json!(true), &variant_types).is_err());
            assert_eq!(decode(json!(false), &variant_types), Ok(None));
        }
    }

    #[test]
    fn true_in_a_list_for_a_variant_that_cannot_have_it_is_an_error() {
        let variant_types = [
            VariantTypeFromUser::CommonRepeat,
            VariantTypeFromUser::SmallVariant,
        ];
        assert_eq!(
            decode(json!([false, true]), &variant_types)
                .unwrap_err()
                .to_string(),
            "DiscoverOfftargetRegions of locus LOCUS is true for variant 2, but only a repeat (one of the first 256 \
             variants) at a locus with no OfftargetRegions can have it"
        );
    }

    #[test]
    fn true_at_a_locus_with_offtarget_regions_is_an_error() {
        for (value, variant_types) in [
            (json!(true), &REPEAT[..]),
            (json!([false, true]), &TWO_REPEATS[..]),
        ] {
            let mut record = make_record_with_field(value.clone());
            record["OfftargetRegions"] = json!(["chr2:1000-1500"]);
            assert!(
                decode_discover_offtarget_regions(&record, "LOCUS", variant_types).is_err(),
                "{value}"
            );
        }
        let mut record = make_record_with_field(json!(true));
        record["OfftargetRegions"] = json!(["chr2:1000-1500"]);
        assert_eq!(
            decode_discover_offtarget_regions(&record, "LOCUS", &REPEAT).unwrap_err().to_string(),
            "Locus LOCUS has \"DiscoverOfftargetRegions\": true, but only a locus whose only variant is a repeat \
             and that has no OfftargetRegions can have it. A locus with several variants can list one true or false \
             per variant instead"
        );
    }

    #[test]
    fn discovery_follows_the_catalog_field_by_default() {
        let expected = expected([
            ("FLAGGED", Some(0)),
            ("NOT_FLAGGED", None),
            ("RARE_REPEAT", None),
            ("RARE_REPEAT_WITHOUT_REGIONS", None),
            ("TWO_REPEATS", None),
            ("TWO_REPEATS_LISTED", Some(1)),
        ]);
        assert_eq!(discovery_by_locus_id(false, false), expected);
    }

    #[test]
    fn discover_offtarget_regions_option_turns_discovery_on_at_every_single_repeat() {
        // A RareRepeat with OfftargetRegions can't have discovery, and the option can't tell which of two repeats to
        // use, so it skips both. A list in the catalog still picks the repeat.
        let expected = expected([
            ("FLAGGED", Some(0)),
            ("NOT_FLAGGED", Some(0)),
            ("RARE_REPEAT", None),
            ("RARE_REPEAT_WITHOUT_REGIONS", Some(0)),
            ("TWO_REPEATS", None),
            ("TWO_REPEATS_LISTED", Some(1)),
        ]);
        assert_eq!(discovery_by_locus_id(true, false), expected);
    }

    #[test]
    fn disable_offtarget_discovery_option_overrides_the_catalog_field() {
        let expected = expected([
            ("FLAGGED", None),
            ("NOT_FLAGGED", None),
            ("RARE_REPEAT", None),
            ("RARE_REPEAT_WITHOUT_REGIONS", None),
            ("TWO_REPEATS", None),
            ("TWO_REPEATS_LISTED", None),
        ]);
        assert_eq!(discovery_by_locus_id(false, true), expected);
    }

    #[test]
    fn true_for_a_variant_past_the_first_256_is_an_error() {
        // LocusDescription keeps the index in one byte
        let mut flags = vec![json!(false); 257];
        let variant_types = [VariantTypeFromUser::CommonRepeat; 257];
        flags[255] = json!(true);
        assert_eq!(decode(json!(flags), &variant_types), Ok(Some(255)));
        flags[255] = json!(false);
        flags[256] = json!(true);
        assert_eq!(
            decode(json!(flags), &variant_types)
                .unwrap_err()
                .to_string(),
            "DiscoverOfftargetRegions of locus LOCUS is true for variant 257, but only a repeat (one of the first \
             256 variants) at a locus with no OfftargetRegions can have it"
        );
    }
}

mod output_motif_composition {
    use super::*;

    /// The loci that get a motif composition with the given command-line option
    fn chosen_loci(mode: MotifCompositionMode) -> Vec<String> {
        let catalog = load(
            r#"[
            {"LocusId": "ABSENT", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:2000-2030", "VariantType": "Repeat"},
            {"LocusId": "FALSE", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:3000-3030", "VariantType": "Repeat",
             "OutputMotifComposition": false},
            {"LocusId": "KNOWN_MOTIFS", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr2:2000-2030",
             "VariantType": "Repeat", "KnownMotifs": ["CAA"]},
            {"LocusId": "TRUE", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr2:3000-3030", "VariantType": "Repeat",
             "OutputMotifComposition": true}
        ]"#,
            |params| {
                params.sort_catalog_by = SortCatalogBy::LocusId;
                params.motif_composition_mode = mode;
                params.copy_catalog_fields = true;
            },
        );
        for locus in &catalog {
            // The setting reaches the locus specification the genotyper uses, and isn't copied like an unknown field
            assert_eq!(
                decode_with_flanks(locus)
                    .unwrap()
                    .output_motif_composition(),
                locus.output_motif_composition()
            );
            assert_eq!(locus.extra_fields(), None);
        }
        catalog
            .iter()
            .filter(|locus| locus.output_motif_composition())
            .map(|locus| locus.locus_id().to_string())
            .collect()
    }

    #[test]
    fn the_command_line_overrides_the_catalog() {
        let all_loci = vec!["ABSENT", "FALSE", "KNOWN_MOTIFS", "TRUE"];
        for (mode, expected) in [
            (MotifCompositionMode::FromCatalog, vec!["TRUE"]),
            (MotifCompositionMode::Never, vec![]),
            (MotifCompositionMode::AllLoci, all_loci.clone()),
            (MotifCompositionMode::LociWithNonRefMotifs, all_loci),
            (
                MotifCompositionMode::LociWithKnownMotifs,
                vec!["KNOWN_MOTIFS"],
            ),
        ] {
            assert_eq!(chosen_loci(mode), expected, "{mode}");
        }
    }

    #[test]
    fn true_needs_a_single_repeat_with_a_motif_of_2_bp_or_longer() {
        let decode = |value: Value, locus_structure: &str| {
            decode_output_motif_composition(
                &json!({"OutputMotifComposition": value}),
                "L",
                locus_structure,
            )
            .map_err(|error| error.to_string())
        };
        // A small variant beside the repeat doesn't matter, and spec decoding reports an invalid LocusStructure
        for locus_structure in ["(CA)*", "(A|T)CCCC(ATTCT)+", "(CAG"] {
            assert_eq!(
                decode(json!(true), locus_structure),
                Ok(true),
                "{locus_structure}"
            );
        }
        for locus_structure in ["(CAG)*CAACAG(CCG)*", "(A)*", "(A|T)"] {
            assert_eq!(
                decode(json!(true), locus_structure).unwrap_err(),
                "Locus L has \"OutputMotifComposition\": true, but only a locus with a single repeat whose motif is 2 bp \
                 or longer can have it",
                "{locus_structure}"
            );
            assert_eq!(decode(json!(false), locus_structure), Ok(false));
        }
        assert_eq!(
            decode(json!("true"), "(CAG)*").unwrap_err(),
            "OutputMotifComposition of locus L must be true or false, not \"true\""
        );
        // The field is checked even if the command line overrides it
        let error = load_error(
            r#"[{"LocusId": "L", "LocusStructure": "(A)*", "ReferenceRegion": "chr1:2000-2030", "VariantType": "Repeat",
                 "OutputMotifComposition": true}]"#,
            |params| params.motif_composition_mode = MotifCompositionMode::Never,
        );
        assert!(error.contains("OutputMotifComposition"), "{error}");
    }
}

// CatalogLoadingKnownMotifsTest.cpp
mod known_motifs {
    use super::*;

    #[test]
    fn array_of_strings_is_returned_as_written() {
        let locus = json!({"LocusId": "L", "KnownMotifs": ["CAG", "caa", "CCG"]});
        assert_eq!(
            decode_known_motifs(&locus, "L").unwrap(),
            ["CAG", "caa", "CCG"]
        );
    }

    #[test]
    fn missing_field_gives_an_empty_list() {
        assert!(decode_known_motifs(&json!({"LocusId": "L"}), "L")
            .unwrap()
            .is_empty());
    }

    #[test]
    fn value_that_is_not_an_array_of_strings_throws() {
        assert!(decode_known_motifs(&json!({"KnownMotifs": "CAG"}), "L").is_err());
        assert_eq!(
            decode_known_motifs(&json!({"KnownMotifs": ["CAG", 1]}), "L")
                .unwrap_err()
                .to_string(),
            r#"Key 'KnownMotifs' of locus L must be an array of strings, observed value is '["CAG",1]'"#
        );
    }
}

// CatalogLoadingPlotTest.cpp
mod plot {
    use super::*;
    use PlotThresholdAppliedTo::*;
    use PlotThresholdComparisonOp::*;

    /// The conditions of a locus with a single repeat
    fn decode_conditions(locus_json: &Value) -> Result<Vec<PlotReadVisualization>> {
        decode_plot_read_visualization(locus_json, "L", &[VariantTypeFromUser::CommonRepeat])
    }

    fn parse(text: &str) -> Value {
        serde_json::from_str(text).unwrap()
    }

    #[test]
    fn applied_to_short_allele() {
        assert_eq!(
            decode_plot_threshold_applied_to("ShortAllele"),
            Ok(ShortAllele)
        );
    }

    #[test]
    fn applied_to_long_allele() {
        assert_eq!(
            decode_plot_threshold_applied_to("LongAllele"),
            Ok(LongAllele)
        );
    }

    #[test]
    fn applied_to_invalid_value_throws() {
        for value in ["InvalidAllele", "shortallele", ""] {
            assert!(decode_plot_threshold_applied_to(value).is_err(), "{value}");
        }
    }

    #[test]
    fn comparison_op_less_than() {
        assert_eq!(decode_plot_threshold_comparison_op("<"), Ok(LessThan));
    }

    #[test]
    fn comparison_op_less_than_or_equal() {
        assert_eq!(
            decode_plot_threshold_comparison_op("<="),
            Ok(LessThanOrEqual)
        );
    }

    #[test]
    fn comparison_op_equal() {
        assert_eq!(decode_plot_threshold_comparison_op("="), Ok(Equal));
        assert_eq!(decode_plot_threshold_comparison_op("=="), Ok(Equal));
    }

    #[test]
    fn comparison_op_not_equal() {
        assert_eq!(decode_plot_threshold_comparison_op("!="), Ok(NotEqual));
        assert_eq!(decode_plot_threshold_comparison_op("<>"), Ok(NotEqual));
    }

    #[test]
    fn comparison_op_greater_than_or_equal() {
        assert_eq!(
            decode_plot_threshold_comparison_op(">="),
            Ok(GreaterThanOrEqual)
        );
    }

    #[test]
    fn comparison_op_greater_than() {
        assert_eq!(decode_plot_threshold_comparison_op(">"), Ok(GreaterThan));
    }

    #[test]
    fn comparison_op_invalid_value_throws() {
        for value in ["invalid", "", "<<"] {
            assert!(
                decode_plot_threshold_comparison_op(value).is_err(),
                "{value}"
            );
        }
    }

    #[test]
    fn single_condition_parsed_correctly() {
        let locus_json = parse(
            r#"{"PlotReadVisualization": [{"If": "LongAllele", "Is": ">=", "Threshold": 100}]}"#,
        );
        let conditions = decode_conditions(&locus_json).unwrap();
        assert_eq!(
            conditions,
            [PlotReadVisualization {
                applied_to: LongAllele,
                op: GreaterThanOrEqual,
                threshold: 100,
                apply_to: vec![true],
            }]
        );
    }

    #[test]
    fn multiple_conditions_parsed_correctly() {
        let locus_json = parse(
            r#"{"PlotReadVisualization": [
                {"If": "ShortAllele", "Is": "<", "Threshold": 10},
                {"If": "LongAllele", "Is": ">", "Threshold": 50}
            ]}"#,
        );
        let conditions = decode_conditions(&locus_json).unwrap();
        assert_eq!(
            conditions,
            [
                PlotReadVisualization {
                    applied_to: ShortAllele,
                    op: LessThan,
                    threshold: 10,
                    apply_to: vec![true],
                },
                PlotReadVisualization {
                    applied_to: LongAllele,
                    op: GreaterThan,
                    threshold: 50,
                    apply_to: vec![true],
                },
            ]
        );
    }

    #[test]
    fn missing_if_field_throws() {
        let locus_json = parse(r#"{"PlotReadVisualization": [{"Is": ">=", "Threshold": 100}]}"#);
        assert!(decode_conditions(&locus_json).is_err());
    }

    #[test]
    fn missing_is_field_throws() {
        let locus_json =
            parse(r#"{"PlotReadVisualization": [{"If": "LongAllele", "Threshold": 100}]}"#);
        assert!(decode_conditions(&locus_json).is_err());
    }

    #[test]
    fn missing_threshold_field_throws() {
        let locus_json = parse(r#"{"PlotReadVisualization": [{"If": "LongAllele", "Is": ">="}]}"#);
        assert_eq!(
            decode_conditions(&locus_json).unwrap_err().to_string(),
            r#"Each element in 'PlotReadVisualization' must have 'If', 'Is', and 'Threshold' fields, got: {"If":"LongAllele","Is":">="}"#
        );
    }

    #[test]
    fn not_an_array_throws() {
        let locus_json = parse(
            r#"{"PlotReadVisualization": {"If": "LongAllele", "Is": ">=", "Threshold": 100}}"#,
        );
        assert!(decode_conditions(&locus_json).is_err());
    }

    #[test]
    fn array_element_not_object_throws() {
        let locus_json = parse(r#"{"PlotReadVisualization": ["not an object"]}"#);
        assert!(decode_conditions(&locus_json).is_err());
    }

    #[test]
    fn no_plot_read_visualization_field_returns_empty() {
        let locus_json = parse(r#"{"LocusId": "TestLocus"}"#);
        assert!(decode_conditions(&locus_json).unwrap().is_empty());
    }

    #[test]
    fn empty_array_returns_empty() {
        let locus_json = parse(r#"{"PlotReadVisualization": []}"#);
        assert!(decode_conditions(&locus_json).unwrap().is_empty());
    }

    #[test]
    fn all_comparison_operators_parsed_correctly() {
        let locus_json = parse(
            r#"{"PlotReadVisualization": [
                {"If": "ShortAllele", "Is": "<", "Threshold": 1},
                {"If": "ShortAllele", "Is": "<=", "Threshold": 2},
                {"If": "ShortAllele", "Is": "=", "Threshold": 3},
                {"If": "ShortAllele", "Is": "==", "Threshold": 4},
                {"If": "ShortAllele", "Is": "!=", "Threshold": 5},
                {"If": "ShortAllele", "Is": "<>", "Threshold": 6},
                {"If": "ShortAllele", "Is": ">=", "Threshold": 7},
                {"If": "ShortAllele", "Is": ">", "Threshold": 8}
            ]}"#,
        );
        let ops: Vec<_> = decode_conditions(&locus_json)
            .unwrap()
            .iter()
            .map(|condition| condition.op)
            .collect();
        assert_eq!(
            ops,
            [
                LessThan,
                LessThanOrEqual,
                Equal,
                Equal,
                NotEqual,
                NotEqual,
                GreaterThanOrEqual,
                GreaterThan
            ]
        );
    }

    #[test]
    fn invalid_applied_to_throws() {
        let locus_json = parse(
            r#"{"PlotReadVisualization": [{"If": "InvalidAllele", "Is": ">=", "Threshold": 100}]}"#,
        );
        assert!(decode_conditions(&locus_json).is_err());
    }

    #[test]
    fn invalid_comparison_op_throws() {
        let locus_json = parse(
            r#"{"PlotReadVisualization": [{"If": "LongAllele", "Is": "invalid", "Threshold": 100}]}"#,
        );
        assert!(decode_conditions(&locus_json).is_err());
    }

    // Rust-only: nlohmann's get<int>() truncates a float and accepts a boolean
    #[test]
    fn thresholds_are_converted_like_nlohmann_get_int() {
        let locus_json = parse(
            r#"{"PlotReadVisualization": [
                {"If": "ShortAllele", "Is": "<", "Threshold": 2.9},
                {"If": "ShortAllele", "Is": "<", "Threshold": true}
            ]}"#,
        );
        let thresholds: Vec<_> = decode_conditions(&locus_json)
            .unwrap()
            .iter()
            .map(|condition| condition.threshold)
            .collect();
        assert_eq!(thresholds, [2, 1]);
        let locus_json = parse(
            r#"{"PlotReadVisualization": [{"If": "ShortAllele", "Is": "<", "Threshold": "5"}]}"#,
        );
        assert_eq!(
            decode_conditions(&locus_json).unwrap_err().to_string(),
            "[json.exception.type_error.302] type must be number, but is string"
        );
    }

    #[test]
    fn apply_to_picks_the_repeats_and_is_required_if_there_are_several() {
        use VariantTypeFromUser::{CommonRepeat, RareRepeat, SmallVariant};
        let decode = |apply_to: Option<Value>, variant_types: &[VariantTypeFromUser]| {
            let mut condition = json!({"If": "LongAllele", "Is": ">=", "Threshold": 66});
            if let Some(apply_to) = apply_to {
                condition["ApplyTo"] = apply_to;
            }
            decode_plot_read_visualization(
                &json!({"PlotReadVisualization": [condition]}),
                "FXN",
                variant_types,
            )
            .map(|conditions| conditions[0].apply_to.clone())
            .map_err(|error| error.to_string())
        };

        let two_repeats = [CommonRepeat, CommonRepeat];
        for apply_to in [[true, false], [false, true], [true, true]] {
            assert_eq!(
                decode(Some(json!(apply_to)), &two_repeats),
                Ok(apply_to.to_vec())
            );
        }
        for variant_types in [&two_repeats[..], &[CommonRepeat, SmallVariant, RareRepeat]] {
            let error = decode(None, variant_types).unwrap_err();
            assert!(
                error.starts_with("Locus FXN has several repeats, so each of its PlotReadVisualization conditions needs an \"ApplyTo\" list"),
                "{error}"
            );
        }

        // Optional at a locus with one repeat, where it can only pick that repeat
        for apply_to in [None, Some(json!([true]))] {
            assert_eq!(decode(apply_to, &[RareRepeat]), Ok(vec![true]));
        }
        for apply_to in [None, Some(json!([false, true]))] {
            assert_eq!(
                decode(apply_to, &[SmallVariant, CommonRepeat]),
                Ok(vec![false, true])
            );
        }
        assert_eq!(decode(None, &[SmallVariant]), Ok(vec![false]));

        for (apply_to, variant_types) in [
            (json!([true]), &two_repeats[..]),
            (json!([true, false, false]), &two_repeats),
            (json!([false, false]), &two_repeats),
            (json!([1, 0]), &two_repeats),
            (json!(true), &two_repeats),
            (json!(true), &[CommonRepeat]),
            (json!([true, true]), &[SmallVariant, CommonRepeat]),
        ] {
            let error = decode(Some(apply_to.clone()), variant_types).unwrap_err();
            assert!(
                error.starts_with(
                    "\"ApplyTo\" in a PlotReadVisualization condition of locus FXN must be a list"
                ),
                "{error}"
            );
            assert!(error.ends_with(&format!("not {apply_to}")), "{error}");
        }
    }
}

// CatalogLoadingPseudoautosomalRegionTest.cpp
mod pseudoautosomal_region {
    use super::*;

    fn make_record() -> Value {
        json!({"LocusId": "PAR_LOCUS", "LocusStructure": "(CAG)*", "ReferenceRegion": "chrX:3000-3036",
               "VariantType": "Repeat"})
    }

    fn make_record_with_field(value: Value) -> Value {
        let mut record = make_record();
        record["IsInsidePseudoautosomalRegion"] = value;
        record
    }

    #[test]
    fn absent_field_means_false() {
        assert!(!decode_is_inside_pseudoautosomal_region(
            &make_record(),
            "PAR_LOCUS",
            ChromType::X
        )
        .unwrap());
        assert!(!decode_is_inside_pseudoautosomal_region(
            &make_record(),
            "PAR_LOCUS",
            ChromType::Autosome
        )
        .unwrap());
    }

    #[test]
    fn true_is_accepted_on_chr_x() {
        let record = make_record_with_field(json!(true));
        assert!(
            decode_is_inside_pseudoautosomal_region(&record, "PAR_LOCUS", ChromType::X).unwrap()
        );
    }

    #[test]
    fn false_is_accepted_on_any_chromosome() {
        for contig_chrom_type in [ChromType::X, ChromType::Y, ChromType::Autosome] {
            let record = make_record_with_field(json!(false));
            assert!(!decode_is_inside_pseudoautosomal_region(
                &record,
                "PAR_LOCUS",
                contig_chrom_type
            )
            .unwrap());
        }
    }

    #[test]
    fn true_on_chr_y_or_an_autosome_is_an_error() {
        for contig_chrom_type in [ChromType::Y, ChromType::Autosome] {
            let record = make_record_with_field(json!(true));
            assert_eq!(
                decode_is_inside_pseudoautosomal_region(&record, "PAR_LOCUS", contig_chrom_type)
                    .unwrap_err()
                    .to_string(),
                "Locus PAR_LOCUS has \"IsInsidePseudoautosomalRegion\": true, but is not on chrX"
            );
        }
    }

    #[test]
    fn values_other_than_true_or_false_are_an_error() {
        for value in [json!("true"), json!(1), Value::Null, json!([true])] {
            let record = make_record_with_field(value.clone());
            assert!(
                decode_is_inside_pseudoautosomal_region(&record, "PAR_LOCUS", ChromType::X)
                    .is_err(),
                "{value}"
            );
        }
    }

    #[test]
    fn pseudoautosomal_loci_have_two_alleles_in_every_sample() {
        assert_eq!(
            AlleleCount::Two,
            determine_expected_allele_count(ChromType::PseudoautosomalRegion, Sex::Male)
        );
        assert_eq!(
            AlleleCount::Two,
            determine_expected_allele_count(ChromType::PseudoautosomalRegion, Sex::Female)
        );
    }
}

// CatalogLoadingRFC1MotifAnalysisTest.cpp
mod rfc1_motif_analysis {
    use super::*;

    /// The RFC1 record of Illumina's hg38 catalog, with its ReferenceRegion replaced
    fn make_rfc1_record(reference_region: &str) -> Value {
        json!({"LocusId": "RFC1", "LocusStructure": "(AARRG)*", "ReferenceRegion": reference_region,
               "VariantType": "Repeat"})
    }

    #[test]
    fn rfc1_locus_is_recognized_in_each_reference_with_and_without_chr_prefix() {
        for reference_region in [
            "chr4:39348424-39348479",
            "4:39348424-39348479",
            "chr4:39350044-39350099",
            "4:39350044-39350099",
            "chr4:39318077-39318132",
            "4:39318077-39318132",
        ] {
            assert!(
                decode_use_rfc1_motif_analysis(&make_rfc1_record(reference_region)),
                "{reference_region}"
            );
        }
    }

    #[test]
    fn one_element_arrays_are_recognized_like_strings() {
        // load_locus_description turns ReferenceRegion and VariantType into arrays before deciding
        let mut record = make_rfc1_record("chr4:39348424-39348479");
        record["ReferenceRegion"] = json!(["chr4:39348424-39348479"]);
        record["VariantType"] = json!(["Repeat"]);
        assert!(decode_use_rfc1_motif_analysis(&record));
    }

    #[test]
    fn false_turns_the_analysis_off() {
        let mut record = make_rfc1_record("chr4:39348424-39348479");
        record["RFC1MotifAnalysis"] = json!(false);
        assert!(!decode_use_rfc1_motif_analysis(&record));
    }

    #[test]
    fn other_values_of_the_field_are_ignored() {
        for value in [json!(true), json!({}), json!("yes"), json!(0)] {
            let mut rfc1_record = make_rfc1_record("chr4:39348424-39348479");
            rfc1_record["RFC1MotifAnalysis"] = value.clone();
            assert!(decode_use_rfc1_motif_analysis(&rfc1_record), "{value}");

            let mut other_record = make_rfc1_record("chr4:1000-1055");
            other_record["RFC1MotifAnalysis"] = value.clone();
            assert!(!decode_use_rfc1_motif_analysis(&other_record), "{value}");
        }
    }

    #[test]
    fn other_definitions_at_the_rfc1_coordinates_are_not_recognized() {
        let mut reference_motif = make_rfc1_record("chr4:39348424-39348479");
        reference_motif["LocusStructure"] = json!("(AAAAG)*");
        assert!(!decode_use_rfc1_motif_analysis(&reference_motif));

        let mut rare_repeat = make_rfc1_record("chr4:39348424-39348479");
        rare_repeat["VariantType"] = json!("RareRepeat");
        assert!(!decode_use_rfc1_motif_analysis(&rare_repeat));

        let shifted_by_one_base = make_rfc1_record("chr4:39348423-39348479");
        assert!(!decode_use_rfc1_motif_analysis(&shifted_by_one_base));

        let mut two_repeats = make_rfc1_record("chr4:39348424-39348479");
        two_repeats["LocusStructure"] = json!("(AARRG)*(AAGGG)*");
        two_repeats["ReferenceRegion"] =
            json!(["chr4:39348424-39348479", "chr4:39348479-39348483"]);
        two_repeats["VariantType"] = json!(["Repeat", "Repeat"]);
        assert!(!decode_use_rfc1_motif_analysis(&two_repeats));
    }
}

// Rust-only tests of the loader

mod loader {
    use super::*;
    use std::io::Write;

    fn record(locus_id: &str, region: &str) -> String {
        format!(
            r#"{{"LocusId": "{locus_id}", "LocusStructure": "(CAG)*", "ReferenceRegion": "{region}", "VariantType": "Repeat"}}"#
        )
    }

    #[test]
    fn a_minified_array_is_read_to_the_end() {
        let catalog = load(
            &format!(
                "[{},{}]",
                record("A", "chr1:2000-2030"),
                record("B", "chr1:3000-3030")
            ),
            |_| {},
        );
        assert_eq!(locus_ids(&catalog), ["A", "B"]);
    }

    #[test]
    fn braces_and_quotes_inside_strings_do_not_end_a_record() {
        let text = r#"[{"LocusId": "A{\"}", "Note": "} { \\", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:2000-2030",
                       "VariantType": "Repeat"}]"#;
        let catalog = load(text, |params| params.copy_catalog_fields = true);
        assert_eq!(locus_ids(&catalog), ["A{\"}"]);
        assert_eq!(catalog[0].extra_fields().unwrap()["Note"], json!("} { \\"));
    }

    #[test]
    fn whatever_follows_the_closing_bracket_is_ignored() {
        let catalog = load(
            &format!("\n [ \t{} ] trailing text", record("A", "chr1:2000-2030")),
            |_| {},
        );
        assert_eq!(locus_ids(&catalog), ["A"]);
        assert!(load("[]", |_| {}).is_empty());
    }

    #[test]
    fn malformed_arrays_are_errors() {
        let truncated = "Unexpected end of input in catalog JSON: stream ended before closing ']'";
        assert_eq!(load_error("", |_| {}), truncated);
        assert_eq!(
            load_error(&format!("[{}", record("A", "chr1:2000-2030")), |_| {}),
            truncated
        );
        assert_eq!(
            load_error(r#"[{"LocusId": {"#, |_| {}),
            "Unexpected end of input in catalog JSON: stream ended mid-object (braceDepth=2)"
        );
        assert_eq!(
            load_error(
                &format!("\u{feff}[{}]", record("A", "chr1:2000-2030")),
                |_| {}
            ),
            "Unexpected character in JSON array: \u{ef}"
        );
        assert_eq!(
            load_error(&format!("[{} x]", record("A", "chr1:2000-2030")), |_| {}),
            "Unexpected character in JSON array: x"
        );
        assert!(load_error(r#"[{"LocusId": "A",}]"#, |_| {}).contains("trailing comma"));
    }

    #[test]
    fn gzipped_catalogs_are_decompressed_including_concatenated_members() {
        let compress = |text: &str| {
            let mut encoder =
                flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
            encoder.write_all(text.as_bytes()).unwrap();
            encoder.finish().unwrap()
        };
        let text = format!(
            "[{},{}]",
            record("A", "chr1:2000-2030"),
            record("B", "chr1:3000-3030")
        );
        let (first_half, second_half) = text.split_at(text.len() / 2);
        let compressed = [compress(first_half), compress(second_half)].concat();
        let dir = TempDir::new();
        let catalog_file = dir.file("catalog.json.gz", compressed);
        let (catalog, _) =
            load_locus_descriptions(&params_for(&catalog_file), &fixture_contig_info()).unwrap();
        assert_eq!(locus_ids(&catalog), ["A", "B"]);
    }

    #[test]
    fn a_missing_catalog_file_is_an_error() {
        let mut params = ProgramParameters::default();
        params.input_paths.catalog = "/nonexistent/catalog.json".to_string();
        assert_eq!(
            load_locus_descriptions(&params, &fixture_contig_info())
                .unwrap_err()
                .to_string(),
            "Failed to open catalog file /nonexistent/catalog.json"
        );
    }

    #[test]
    fn invalid_records_are_fatal() {
        assert_eq!(
            load_error(r#"[{"ReferenceRegion": "chr1:2000-2030"}]"#, |_| {}),
            r#"Field LocusId must be present in {"ReferenceRegion":"chr1:2000-2030"}"#
        );
        // Fields are checked in order, after ReferenceRegion has become an array
        assert_eq!(
            load_error(
                r#"[{"LocusId": "A", "ReferenceRegion": "chr1:2000-2030"}]"#,
                |_| {}
            ),
            r#"Field LocusStructure must be present in {"LocusId":"A","ReferenceRegion":["chr1:2000-2030"]}"#
        );
        assert_eq!(
            load_error(
                r#"[{"LocusId": 7, "ReferenceRegion": "chr1:2000-2030"}]"#,
                |_| {}
            ),
            "[json.exception.type_error.302] type must be string, but is number"
        );
        assert_eq!(
            load_error(
                r#"[{"LocusId": "A", "ReferenceRegion": [], "LocusStructure": "(CAG)*"}]"#,
                |_| {}
            ),
            "No ReferenceRegion specified for locus A"
        );
        assert_eq!(
            load_error(
                r#"[{"LocusId": "A", "ReferenceRegion": "HLA-A:2000-2030", "LocusStructure": "(CAG)*", "VariantType": "Repeat"}]"#,
                |_| {}
            ),
            "Unexpected range format: HLA-A:2000-2030"
        );
        assert_eq!(
            load_error(
                &format!(
                    "[{}]",
                    record("A", "chr1:2000-2030").replace("\"Repeat\"", "\"Rpt\"")
                ),
                |_| {}
            ),
            "Encountered invalid variant type: Rpt"
        );
        let with_field = |field: &str| {
            format!(
                "[{}, {field}}}]",
                record("A", "chr1:2000-2030").trim_end_matches('}')
            )
        };
        assert_eq!(
            load_error(&with_field(r#""ErrorRate": "high""#), |_| {}),
            "[json.exception.type_error.302] type must be number, but is string"
        );
        assert_eq!(
            load_error(&with_field(r#""OfftargetRegions": "chr2:1-100""#), |_| {}),
            r#"Expected array but got this instead "chr2:1-100""#
        );
        assert_eq!(
            load_error(&with_field(r#""OfftargetRegions": ["chr2:1,000-2,000"]"#), |_| {}),
            "Invalid coordinates in chr2:1,000-2,000: the start and end must be whole numbers without commas or spaces, \
             with start <= end <= 2147483647"
        );
    }

    #[test]
    fn loci_on_contigs_missing_from_the_reads_file_are_skipped() {
        let with_target = r#"{"LocusId": "MISSING_TARGET", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:3000-3030",
                 "TargetRegion": ["chr1:2900-3100", "chrUn:1-100"], "VariantType": "Repeat"}"#;
        // The missing contig is found before the invalid VariantType is
        let missing_reference = r#"{"LocusId": "MISSING_REF", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr9:3000-3030", "VariantType": "Bad"}"#;
        let (catalog, skipped) = load_with_skipped_loci(
            &format!(
                "[{}, {with_target}, {missing_reference}]",
                record("A", "1:2000-2030")
            ),
            |_| {},
        );
        assert_eq!(locus_ids(&catalog), ["A"]);
        assert_eq!(
            skipped,
            skipped_loci([
                ("MISSING_REF", "contig_not_in_reads_file"),
                ("MISSING_TARGET", "contig_not_in_reads_file")
            ])
        );
        assert_eq!(
            catalog[0].reference_regions(),
            [GenomicRegion::new(0, 2000, 2030)]
        );
    }

    #[test]
    fn skipped_loci_are_returned_unless_an_option_leaves_them_out() {
        let text = format!(
            "[{}, {}, {}, {}]",
            record("KEPT", "chr1:2000-2030"),
            record("NEAR_END", "chr1:4600-4630"),
            record("NEAR_START", "chr2:10-40"),
            record("NO_CONTIG", "chr9:2000-2030")
        );
        let skipped = |params_update: fn(&mut ProgramParameters)| {
            let (catalog, skipped) = load_with_skipped_loci(&text, params_update);
            assert_eq!(locus_ids(&catalog), ["KEPT"]);
            skipped
        };
        let near_end = ("NEAR_END", "too_close_to_contig_end");
        let no_contig = ("NO_CONTIG", "contig_not_in_reads_file");
        assert_eq!(
            skipped(|_| {}),
            skipped_loci([
                near_end,
                ("NEAR_START", "too_close_to_contig_end"),
                no_contig
            ])
        );
        assert_eq!(
            skipped(|params| params.locus = "NO_CONTIG,KEPT".to_string()),
            skipped_loci([no_contig])
        );
        assert_eq!(
            skipped(|params| params.region = "chr1".to_string()),
            skipped_loci([near_end])
        );
        let updates_without_records: [fn(&mut ProgramParameters); 3] = [
            |params| params.region = "chr1:1000-3000".to_string(),
            |params| params.n_loci = 1,
            |params| params.skip_missing_genotypes = true,
        ];
        for params_update in updates_without_records {
            assert_eq!(skipped(params_update), SkippedLoci::new());
        }
        let (_, skipped) = load_with_skipped_loci(&text, |params| params.start_with = 1);
        assert_eq!(skipped, SkippedLoci::new());
    }

    #[test]
    fn a_skipped_locus_with_the_id_of_a_kept_one_is_not_returned() {
        let text = format!(
            "[{}, {}, {}, {}]",
            record("A", "chr9:2000-2030"),
            record("A", "chr1:2000-2030"),
            record("B", "chr9:2000-2030"),
            record("B", "chr1:10-40")
        );
        let (catalog, skipped) = load_with_skipped_loci(&text, |_| {});
        assert_eq!(locus_ids(&catalog), ["A"]);
        // Both records of B are skipped, and the reason is the last one's
        assert_eq!(skipped, skipped_loci([("B", "too_close_to_contig_end")]));
    }

    #[test]
    fn record_fields_are_decoded() {
        let text = r#"[
            {"LocusId": "MULTI", "LocusStructure": "(A|T)CCCC(ATTCT)*", "ReferenceRegion": ["chr4:1400-1401", "chr4:1405-1475"],
             "VariantType": ["SmallVariant", "Repeat"], "TargetRegion": "chr4:1300-1500", "ErrorRate": 0.05,
             "LikelihoodRatioThreshold": 1000, "MinimalLocusCoverage": 4, "KnownMotifs": ["ATTCT", "ATTCC"],
             "PlotReadVisualization": [{"If": "LongAllele", "Is": ">", "Threshold": 20}]},
            {"LocusId": "NAMED", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:2000-2030", "VariantType": "SMN",
             "VariantId": "rs123"}
        ]"#;
        let catalog = load(text, |params| params.sort_catalog_by = SortCatalogBy::None);
        let multi = &catalog[0];
        assert_eq!(multi.locus_contig_index(), 3);
        assert_eq!(
            (multi.locus_and_flanks_start(), multi.locus_and_flanks_end()),
            (400, 2475)
        );
        assert_eq!(
            (
                multi.locus_without_flanks_start(),
                multi.locus_without_flanks_end()
            ),
            (1400, 1475)
        );
        assert_eq!(multi.variant_id(0), Ok("MULTI_chr4:1400-1401"));
        assert_eq!(multi.variant_id(1), Ok("MULTI_chr4:1405-1475"));
        assert_eq!(multi.num_reference_regions(), 2);
        assert_eq!(
            multi.variant_types_from_user(),
            [
                VariantTypeFromUser::SmallVariant,
                VariantTypeFromUser::CommonRepeat
            ]
        );
        assert_eq!(multi.target_regions(), [GenomicRegion::new(3, 1300, 1500)]);
        assert_eq!(
            (
                multi.error_rate(),
                multi.likelihood_ratio_threshold(),
                multi.min_locus_coverage()
            ),
            (Some(0.05), Some(1000.0), Some(4.0))
        );
        assert_eq!(multi.known_motifs(), ["ATTCT", "ATTCC"]);
        assert_eq!(multi.plot_conditions().len(), 1);
        assert_eq!(multi.plot_conditions()[0].apply_to, [false, true]);
        assert_eq!(multi.chrom_type(), ChromType::Autosome);
        assert_eq!(multi.locus_structure(), "(A|T)CCCC(ATTCT)*");
        assert!(!multi.use_rfc1_motif_analysis());

        let named = &catalog[1];
        assert_eq!(named.variant_id(0), Ok("rs123"));
        assert_eq!(named.variant_types_from_user(), [VariantTypeFromUser::Smn]);
        assert_eq!(named.error_rate(), None);
        assert_eq!(named.extra_fields(), None);
    }

    #[test]
    fn extra_fields_are_kept_only_for_copy_catalog_fields_and_in_sorted_key_order() {
        let text = r#"[{"LocusId": "A", "Gene": "HTT", "LocusStructure": "(CAG)*", "Diseases": ["HD"],
                        "ReferenceRegion": "chr1:2000-2030", "VariantType": "Repeat", "ErrorRate": 0.1}]"#;
        assert_eq!(load(text, |_| {})[0].extra_fields(), None);
        let catalog = load(text, |params| params.copy_catalog_fields = true);
        let extra_fields = catalog[0].extra_fields().unwrap();
        // serde_json must not have preserve_order on: the keys come out sorted, like nlohmann's std::map
        assert_eq!(
            extra_fields.keys().collect::<Vec<_>>(),
            ["Diseases", "Gene"]
        );
        assert_eq!(
            Value::Object(extra_fields.clone()).to_string(),
            r#"{"Diseases":["HD"],"Gene":"HTT"}"#
        );
    }

    #[test]
    fn sex_chromosomes_and_pseudoautosomal_loci_get_their_chromosome_types() {
        let contig_info = ReferenceContigInfo::new(vec![
            ("chrX".to_string(), 10000),
            ("chrY".to_string(), 10000),
        ]);
        let dir = TempDir::new();
        let catalog_file = dir.file(
            "catalog.json",
            format!(
                "[{}, {}, {}]",
                record("X_LOCUS", "chrX:3000-3030"),
                record("Y_LOCUS", "chrY:3000-3030"),
                record("PAR_LOCUS", "chrX:5000-5030")
                    .replace('}', r#", "IsInsidePseudoautosomalRegion": true}"#)
            ),
        );
        let (catalog, _) =
            load_locus_descriptions(&params_for(&catalog_file), &contig_info).unwrap();
        let chrom_types: Vec<_> = catalog.iter().map(LocusDescription::chrom_type).collect();
        assert_eq!(
            chrom_types,
            [ChromType::X, ChromType::PseudoautosomalRegion, ChromType::Y]
        );
    }

    #[test]
    fn the_rfc1_locus_gets_the_motif_analysis() {
        let contig_info = ReferenceContigInfo::new(vec![("chr4".to_string(), 190_214_555)]);
        let rfc1 = r#"{"LocusId": "RFC1", "LocusStructure": "(AARRG)*", "ReferenceRegion": "chr4:39348424-39348479", "VariantType": "Repeat"}"#;
        let dir = TempDir::new();
        let catalog_file = dir.file(
            "catalog.json",
            format!("[{rfc1}, {}]", record("OTHER", "chr4:5000-5030")),
        );
        let (catalog, _) =
            load_locus_descriptions(&params_for(&catalog_file), &contig_info).unwrap();
        assert_eq!(locus_ids(&catalog), ["OTHER", "RFC1"]);
        assert!(!catalog[0].use_rfc1_motif_analysis());
        assert!(catalog[1].use_rfc1_motif_analysis());
    }

    #[test]
    fn the_locus_option_keeps_the_listed_loci() {
        let text = format!(
            "[{}, {}, {}]",
            record("A", "chr1:2000-2030"),
            record("B", "chr1:3000-3030"),
            record("C", "chr2:2000-2030")
        );
        let catalog = load(&text, |params| params.locus = "C,A,MISSING".to_string());
        assert_eq!(locus_ids(&catalog), ["A", "C"]);
        assert!(load(&text, |params| params.locus = "MISSING".to_string()).is_empty());
        assert_eq!(
            load_error(r#"[{"ReferenceRegion": "chr1:1-2"}]"#, |params| params
                .locus =
                "A".to_string()),
            r#"Field LocusId must be present in {"ReferenceRegion":"chr1:1-2"}"#
        );
    }

    #[test]
    fn the_region_option_filters_on_the_locus_core() {
        let text = format!(
            "[{}, {}, {}]",
            record("A", "chr1:2000-2030"),
            record("B", "chr1:3000-3030"),
            record("C", "chr2:2000-2030")
        );
        assert_eq!(
            locus_ids(&load(&text, |params| params.region = "chr1:2030-3001".to_string())),
            ["B"]
        );
        assert_eq!(
            locus_ids(&load(&text, |params| params.region = "chr1:2029-3000".to_string())),
            ["A"]
        );
        assert_eq!(
            locus_ids(&load(&text, |params| params.region = "1".to_string())),
            ["A", "B"]
        );
        assert_eq!(
            locus_ids(&load(&text, |params| params.region =
                "chr2:1,000-10,000".to_string())),
            ["C"]
        );
        assert_eq!(
            load_error(&text, |params| params.region = "chr9".to_string()),
            "chr9 is not a valid contig name in the reference"
        );
        assert_eq!(
            load_error(&text, |params| params.region = "chrZ:1-100".to_string()),
            "chrZ is not a valid contig name in the reference"
        );
    }

    #[test]
    fn start_with_and_n_loci_apply_after_sorting() {
        let text = format!(
            "[{}, {}, {}, {}]",
            record("D", "chr2:2000-2030"),
            record("C", "chr1:3000-3030"),
            record("B", "chr1:2500-2530"),
            record("A", "chr1:2000-2030")
        );
        assert_eq!(
            locus_ids(&load(&text, |params| params.start_with = 1)),
            ["B", "C", "D"]
        );
        assert_eq!(
            locus_ids(&load(&text, |params| params.n_loci = 2)),
            ["A", "B"]
        );
        assert_eq!(
            locus_ids(&load(&text, |params| {
                params.start_with = 1;
                params.n_loci = 2;
            })),
            ["B", "C"]
        );
        assert_eq!(
            locus_ids(&load(&text, |params| params.n_loci = 10)),
            ["A", "B", "C", "D"]
        );
        assert!(load(&text, |params| params.start_with = 4).is_empty());
    }

    #[test]
    fn sorting_by_position_breaks_ties_by_locus_id() {
        let text = format!(
            "[{}, {}, {}, {}]",
            record("Z_SAME_WINDOW", "chr1:2000-2030"),
            record("ON_CHR2", "chr2:2000-2030"),
            record("A_SAME_WINDOW", "chr1:2000-2030"),
            record("LATER", "chr1:2001-2030")
        );
        assert_eq!(
            locus_ids(&load(&text, |_| {})),
            ["A_SAME_WINDOW", "Z_SAME_WINDOW", "LATER", "ON_CHR2"]
        );
        assert_eq!(
            locus_ids(&load(&text, |params| params.sort_catalog_by =
                SortCatalogBy::LocusId)),
            ["A_SAME_WINDOW", "LATER", "ON_CHR2", "Z_SAME_WINDOW"]
        );
        assert_eq!(
            locus_ids(&load(&text, |params| params.sort_catalog_by = SortCatalogBy::None)),
            ["Z_SAME_WINDOW", "ON_CHR2", "A_SAME_WINDOW", "LATER"]
        );
    }

    #[test]
    fn duplicate_locus_ids_are_an_error() {
        let text = format!(
            "[{}, {}, {}]",
            record("B", "chr1:2000-2030"),
            record("A", "chr1:3000-3030"),
            record("B", "chr2:2000-2030")
        );
        let dir = TempDir::new();
        let catalog_file = dir.file("catalog.json", &text);
        let error = load_locus_descriptions(&params_for(&catalog_file), &fixture_contig_info())
            .unwrap_err();
        assert_eq!(
            error.to_string(),
            format!("Duplicate LocusId 'B' in variant catalog {catalog_file}")
        );
        // Only the loci that are kept are checked
        let catalog = load(&text, |params| params.n_loci = 2);
        assert_eq!(locus_ids(&catalog), ["B", "A"]);
    }

    #[test]
    fn loading_for_analysis_needs_loci_before_and_after_the_read_length_filter() {
        assert_eq!(
            load_error_for_analysis("[]"),
            "No loci to analyze: the variant catalog is empty (check the catalog file and any --locus / --region / \
             --start-with filters)"
        );
        // The fixture's reads are 150 bp long, so a 301 bp locus core is too wide
        assert_eq!(
            load_error_for_analysis(&format!("[{}]", record("WIDE", "chr1:2000-2301"))),
            "No loci to analyze: the motif or reference region of every catalog locus is too large for the 150 bp read \
             length (see --max-locus-width-in-read-lengths)"
        );
        let dir = TempDir::new();
        let catalog_file = dir.file(
            "catalog.json",
            format!(
                "[{}, {}, {}]",
                record("WIDE", "chr1:2000-2301"),
                record("NARROW", "chr2:2000-2030"),
                record("NO_CONTIG", "chr9:2000-2030")
            ),
        );
        let mut params = params_for(&catalog_file);
        let (catalog, skipped, read_length) =
            load_catalog_for_analysis(&params, &fixture_contig_info()).unwrap();
        assert_eq!(locus_ids(&catalog), ["NARROW"]);
        let too_wide = ("WIDE", "reference_region_is_too_wide");
        let no_contig = ("NO_CONTIG", "contig_not_in_reads_file");
        assert_eq!(skipped, skipped_loci([no_contig, too_wide]));
        assert_eq!(read_length, 150);

        // Unlike the loci skipped before --n-loci is applied, each part of a split catalog has its own wide loci
        params.n_loci = 2;
        let (_, skipped, _) = load_catalog_for_analysis(&params, &fixture_contig_info()).unwrap();
        assert_eq!(skipped, skipped_loci([too_wide]));
        params.skip_missing_genotypes = true;
        let (_, skipped, _) = load_catalog_for_analysis(&params, &fixture_contig_info()).unwrap();
        assert_eq!(skipped, SkippedLoci::new());

        params.max_locus_width_in_read_lengths = 0.0;
        let (catalog, _, _) = load_catalog_for_analysis(&params, &fixture_contig_info()).unwrap();
        assert_eq!(locus_ids(&catalog), ["WIDE", "NARROW"]);
    }

    fn load_error_for_analysis(catalog_text: &str) -> String {
        let dir = TempDir::new();
        let catalog = dir.file("catalog.json", catalog_text);
        load_catalog_for_analysis(&params_for(&catalog), &fixture_contig_info())
            .unwrap_err()
            .to_string()
    }
}
