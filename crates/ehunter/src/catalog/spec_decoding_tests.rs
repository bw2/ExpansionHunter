//! Tests of locus spec decoding: the ported C++ suite LocusSpecDecoding, followed by Rust-only tests.

use serde_json::{json, Map};

use super::*;
use crate::catalog::locus_description::{
    LocusDescriptionFields, PlotReadVisualization, PlotThresholdAppliedTo,
    PlotThresholdComparisonOp,
};
use crate::core::common::ChromType;
use crate::core::contig_info::ReferenceContigInfo;
use crate::core::repeat_purity::compute_repeat_sequence_purity;
use crate::util::temp_dir::TempDir;

const FIXTURE_REFERENCE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/data/parallel_processing_fixtures/reference.fa"
);

/// The parallel_processing_fixtures reference (chr1 is 5,545 bp long)
fn fixture_reference() -> FastaReference {
    let contig_info = ReferenceContigInfo::new(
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
    );
    FastaReference::new(FIXTURE_REFERENCE, contig_info).unwrap()
}

/// 1,000 bp flanks, minimum locus coverage 0.5, as in the C++ tests
fn heuristics() -> HeuristicParameters {
    HeuristicParameters::new(1000, 0.5)
}

/// The fields of a locus whose variants are at `regions` (on one contig), with 1,000 bp flanks
fn fields(
    locus_structure: &str,
    regions: &[GenomicRegion],
    variant_types: &[VariantTypeFromUser],
) -> LocusDescriptionFields {
    let (first, last) = (regions[0], regions[regions.len() - 1]);
    LocusDescriptionFields {
        locus_id: "LOCUS".to_string(),
        chrom_type: ChromType::Autosome,
        locus_structure: locus_structure.to_string(),
        locus_contig_index: first.contig_index,
        locus_and_flanks_start: first.start - 1000,
        locus_and_flanks_end: last.end + 1000,
        locus_without_flanks_start: first.start,
        locus_without_flanks_end: last.end,
        use_rfc1_motif_analysis: false,
        variant_ids: if regions.len() == 1 {
            vec!["LOCUS".to_string()]
        } else {
            (0..regions.len())
                .map(|index| format!("V{index}"))
                .collect()
        },
        reference_regions: regions.to_vec(),
        target_regions: Vec::new(),
        offtarget_regions: Vec::new(),
        variant_types_from_user: variant_types.to_vec(),
        error_rate: None,
        likelihood_ratio_threshold: None,
        min_locus_coverage: None,
        plot_conditions: Vec::new(),
        extra_fields: None,
        known_motifs: Vec::new(),
        output_motif_composition: false,
        offtarget_discovery_variant_index: None,
    }
}

fn decode(fields: LocusDescriptionFields, extend_flanks: bool) -> Result<LocusSpecification> {
    decode_locus_specification(
        &LocusDescription::new(fields),
        &fixture_reference(),
        &heuristics(),
        extend_flanks,
    )
}

fn decode_error(fields: LocusDescriptionFields, extend_flanks: bool) -> Error {
    decode(fields, extend_flanks).unwrap_err()
}

fn sequence(start: i64, end: i64) -> String {
    fixture_reference()
        .get_sequence("chr1", start, end)
        .unwrap()
}

const REPEAT: VariantTypeFromUser = VariantTypeFromUser::CommonRepeat;
const SMALL_VARIANT: VariantTypeFromUser = VariantTypeFromUser::SmallVariant;

// LocusSpecDecodingTest.cpp

#[test]
fn interruption_node_spans_the_gap_between_the_repeats_around_it() {
    // Laid out like HTT's (CAG)*CAACAG(CCG)*: the CAACAG interruption sits between the two repeats' regions
    let locus = LocusDescription::new(LocusDescriptionFields {
        locus_id: "HTT_LIKE".to_string(),
        variant_ids: vec!["CAG".to_string(), "CCG".to_string()],
        ..fields(
            "(CAG)*CAACAG(CCG)*",
            &[
                GenomicRegion::new(0, 2000, 2030),
                GenomicRegion::new(0, 2036, 2060),
            ],
            &[
                VariantTypeFromUser::RareRepeat,
                VariantTypeFromUser::RareRepeat,
            ],
        )
    });
    let reference = fixture_reference();

    for extend_flanks in [true, false] {
        let locus_spec =
            decode_locus_specification(&locus, &reference, &heuristics(), extend_flanks).unwrap();
        let interruption_node = locus_spec.get_variant_spec_by_id("CAG").unwrap().nodes()[0] + 1;
        assert_eq!(
            locus_spec.region_graph().node_seq(interruption_node),
            "CAACAG",
            "{extend_flanks}"
        );
        assert_eq!(
            locus_spec.reference_projection_of_nodes()[interruption_node as usize],
            GenomicRegion::new(0, 2030, 2036),
            "{extend_flanks}"
        );
    }
}

// Rust-only tests

#[test]
fn a_repeat_gets_reference_flanks_and_the_purity_of_its_reference_sequence() {
    let region = GenomicRegion::new(0, 2000, 2030);
    let locus_spec = decode(fields("(CAG)*", &[region], &[REPEAT]), true).unwrap();

    let graph = locus_spec.region_graph();
    assert_eq!(graph.graph_id(), "LOCUS");
    assert_eq!(graph.num_nodes(), 3);
    assert_eq!(graph.node_seq(0), sequence(1000, 2000));
    assert_eq!(graph.node_seq(1), "CAG");
    assert_eq!(graph.node_seq(2), sequence(2030, 3030));
    assert_eq!(graph.num_edges(), 4);
    assert!(
        graph.has_edge(0, 1)
            && graph.has_edge(0, 2)
            && graph.has_edge(1, 1)
            && graph.has_edge(1, 2)
    );

    assert_eq!(
        locus_spec.reference_projection_of_nodes(),
        [
            GenomicRegion::new(0, 1000, 2000),
            GenomicRegion::new(0, 2000, 2003),
            GenomicRegion::new(0, 2030, 3030)
        ]
    );
    assert_eq!(
        locus_spec.target_read_extraction_regions(),
        [GenomicRegion::new(0, 1000, 3030)]
    );
    assert_eq!(
        locus_spec.reference_base_before_right_flank(),
        sequence(2029, 2030).as_bytes()[0]
    );

    let [variant_spec] = locus_spec.variant_specs() else {
        panic!("expected one variant");
    };
    assert_eq!(variant_spec.id(), "LOCUS");
    assert_eq!(variant_spec.classification().to_string(), "Repeat/Repeat");
    assert_eq!(*variant_spec.reference_locus(), region);
    assert_eq!(variant_spec.nodes(), [1]);
    assert_eq!(variant_spec.optional_ref_node(), Some(1));
    let purity = compute_repeat_sequence_purity(&sequence(2000, 2030), "CAG");
    assert_eq!(
        variant_spec.reference_repeat_purity(),
        purity.matched_bases as f64 / 30.0
    );

    let parameters = locus_spec.genotyper_parameters();
    assert_eq!(parameters.min_locus_coverage, 0.5);
    assert_eq!(parameters.error_rate, 0.02);
    assert!(!parameters.is_optimized_streaming_mode);
    assert_eq!(locus_spec.plot_policy(), PlotPolicy::Conditional);
    assert_eq!(locus_spec.offtarget_variant_index(), None);
    assert!(!locus_spec.discover_offtarget_regions());
}

#[test]
fn without_flanks_the_graph_holds_only_the_locus_structure() {
    let region = GenomicRegion::new(0, 2000, 2030);
    let locus_spec = decode(fields("(CAG)*", &[region], &[REPEAT]), false).unwrap();
    assert_eq!(locus_spec.region_graph().num_nodes(), 1);
    assert_eq!(
        locus_spec.reference_projection_of_nodes(),
        [GenomicRegion::new(0, 2000, 2003)]
    );
    assert_eq!(locus_spec.reference_base_before_right_flank(), b'N');
    assert_eq!(
        locus_spec.target_read_extraction_regions(),
        [GenomicRegion::new(0, 1000, 3030)]
    );
    assert_eq!(locus_spec.variant_specs()[0].nodes(), [0]);
}

#[test]
fn bases_around_the_variants_without_flanks_get_defined_projections() {
    // C++ reads past the end of its region vector here. The repeat feature gets an empty region at the end of the last
    // region (2030), and its node's projection extends from there by the length of the motif.
    let region = GenomicRegion::new(0, 2000, 2030);
    let locus_spec = decode(fields("CAG(CAG)*", &[region], &[REPEAT]), false).unwrap();
    assert_eq!(
        locus_spec.reference_projection_of_nodes(),
        [
            GenomicRegion::new(0, 2000, 2003),
            GenomicRegion::new(0, 2030, 2033)
        ]
    );
    assert_eq!(locus_spec.variant_specs()[0].nodes(), [1]);
    assert_eq!(*locus_spec.variant_specs()[0].reference_locus(), region);

    let locus_spec = decode(fields("CAG(CAG)*", &[region], &[REPEAT]), true).unwrap();
    assert_eq!(
        locus_spec.reference_projection_of_nodes()[1],
        GenomicRegion::new(0, 2000, 2003)
    );
}

#[test]
fn small_variants_get_the_node_that_matches_the_reference() {
    let base = sequence(2000, 2001);
    let other_base = if base == "A" { "C" } else { "A" };

    let swap = decode(
        fields(
            &format!("({other_base}|{base})"),
            &[GenomicRegion::new(0, 2000, 2001)],
            &[SMALL_VARIANT],
        ),
        true,
    )
    .unwrap();
    let variant_spec = &swap.variant_specs()[0];
    assert_eq!(
        variant_spec.classification().to_string(),
        "SmallVariant/Swap"
    );
    assert_eq!(variant_spec.nodes(), [1, 2]);
    assert_eq!(variant_spec.optional_ref_node(), Some(2));
    assert_eq!(variant_spec.reference_repeat_purity(), -1.0);

    let smn = decode(
        fields(
            &format!("({base}|{other_base})"),
            &[GenomicRegion::new(0, 2000, 2001)],
            &[VariantTypeFromUser::Smn],
        ),
        true,
    )
    .unwrap();
    assert_eq!(
        smn.variant_specs()[0].classification().to_string(),
        "SmallVariant/SMN"
    );
    assert_eq!(smn.variant_specs()[0].optional_ref_node(), Some(1));

    let deletion = decode(
        fields(
            &format!("({})?", sequence(2000, 2010)),
            &[GenomicRegion::new(0, 2000, 2010)],
            &[SMALL_VARIANT],
        ),
        false,
    )
    .unwrap();
    assert_eq!(
        deletion.variant_specs()[0].classification().to_string(),
        "SmallVariant/Deletion"
    );
    assert_eq!(deletion.variant_specs()[0].optional_ref_node(), Some(0));

    let insertion = decode(
        fields(
            "(ACGTACGT)?",
            &[GenomicRegion::new(0, 2000, 2000)],
            &[SMALL_VARIANT],
        ),
        true,
    )
    .unwrap();
    assert_eq!(
        insertion.variant_specs()[0].classification().to_string(),
        "SmallVariant/Insertion"
    );
    assert_eq!(insertion.variant_specs()[0].optional_ref_node(), None);
}

#[test]
fn small_variants_that_disagree_with_the_reference_are_errors() {
    let reference_bases = sequence(2000, 2010);
    let other_first_base = if reference_bases.starts_with('A') {
        'C'
    } else {
        'A'
    };
    let mismatched_deletion = format!("({other_first_base}{})?", &reference_bases[1..]);
    assert_eq!(
        decode_error(
            fields(&mismatched_deletion, &[GenomicRegion::new(0, 2000, 2010)], &[SMALL_VARIANT]),
            true
        ),
        Error::unusable_locus("locus_definition_ref_bases_mismatch_reference",
            "Error loading locus LOCUS: Definition of variant ID=LOCUS;classification=SmallVariant/Deletion;\
             ReferenceLocus=(0):2000-2010;optionalRefNode=None is inconsistent"
        )
    );
}

/// C++ rejects this insertion, since it takes the base before an empty region for the reference sequence of the region
#[test]
fn an_insertion_of_the_base_before_it_has_no_reference_node() {
    let base_before = sequence(1999, 2000);
    let insertion = decode(
        fields(
            &format!("({base_before})?"),
            &[GenomicRegion::new(0, 2000, 2000)],
            &[SMALL_VARIANT],
        ),
        true,
    )
    .unwrap();
    let variant_spec = &insertion.variant_specs()[0];
    assert_eq!(
        variant_spec.classification().to_string(),
        "SmallVariant/Insertion"
    );
    assert_eq!(variant_spec.optional_ref_node(), None);
}

#[test]
fn invalid_descriptions_are_errors() {
    let region = GenomicRegion::new(0, 2000, 2030);
    let two_regions = [region, GenomicRegion::new(0, 2030, 2060)];
    let cases = [
        (
            fields("ACGT", &[region], &[REPEAT]),
            "locus_definition_invalid_locus_structure",
            "Error loading locus LOCUS: Locus LOCUS must encode at least one variant ACGT",
        ),
        (
            fields("(CAG)*(CCG)*", &[region], &[REPEAT]),
            "locus_definition_lists_dont_match",
            "Error loading locus LOCUS: Locus LOCUS must specify reference regions for 2 variants",
        ),
        (
            fields("(CAG)*(CCG)*", &two_regions, &[REPEAT]),
            "locus_definition_lists_dont_match",
            "Error loading locus LOCUS: Locus LOCUS must specify variant types for 2 variants",
        ),
        (
            fields("(CAG)*(cag)*", &[region], &[REPEAT]),
            "locus_definition_invalid_locus_structure",
            "Error loading locus LOCUS: Could not parse the token (cag)*",
        ),
        (
            fields("(CAG)*", &[region], &[SMALL_VARIANT]),
            "locus_definition_invalid_variant_type",
            "Error loading locus LOCUS: Feature GraphBlueprintFeatureType::kSkippableRepeat does not correspond to \
             variant",
        ),
        (
            fields(
                "(CAG)*(CCG)*",
                &[region, GenomicRegion::new(0, 2600, 2630)],
                &[REPEAT, REPEAT],
            ),
            "locus_definition_reference_regions_too_far_apart",
            "Error loading locus LOCUS: Expected reference regions to be closer than 500 from one another: \
             (0):2000-2030 (0):2600-2630 ",
        ),
        (
            LocusDescriptionFields {
                variant_ids: vec!["only_one".to_string()],
                ..fields("(CAG)*(CCG)*", &two_regions, &[REPEAT, REPEAT])
            },
            "locus_definition_lists_dont_match",
            "Error loading locus LOCUS: vector::_M_range_check: __n (which is 1) >= this->size() (which is 1)",
        ),
        (
            LocusDescriptionFields {
                use_rfc1_motif_analysis: true,
                ..fields("(CAG)*", &[region], &[VariantTypeFromUser::RareRepeat])
            },
            "locus_definition_invalid_variant_type",
            "Error loading locus LOCUS: Locus LOCUS has option 'useRFC1MotifAnalysis' enabled, which requires that \
             exactly one variant of type 'Repeat' is defined.",
        ),
    ];
    for (fields, reason, expected) in cases {
        for extend_flanks in [true, false] {
            assert_eq!(
                decode_error(fields.clone(), extend_flanks),
                Error::unusable_locus(reason, expected)
            );
        }
    }
}

#[test]
fn flanks_must_lie_within_the_contig_and_its_fasta_sequence() {
    let past_end = fields("(CAG)*", &[GenomicRegion::new(0, 4516, 4546)], &[REPEAT]);
    assert_eq!(
        decode_error(past_end.clone(), true),
        Error::unusable_locus(
            "contig_not_in_reference_fasta",
            format!(
            "Error loading locus LOCUS: Unable to extract chr1:4545-5546 from {FIXTURE_REFERENCE}"
        )
        )
    );
    assert!(decode(past_end, false).is_ok());

    // A contig of the reads file that the FASTA lacks
    let contig_info = ReferenceContigInfo::new(vec![("chrZ".to_string(), 10000)]);
    let reference = FastaReference::new(FIXTURE_REFERENCE, contig_info).unwrap();
    let locus = LocusDescription::new(fields(
        "(CAG)*",
        &[GenomicRegion::new(0, 2000, 2030)],
        &[REPEAT],
    ));
    for extend_flanks in [true, false] {
        assert_eq!(
            decode_locus_specification(&locus, &reference, &heuristics(), extend_flanks)
                .unwrap_err(),
            Error::unusable_locus(
                "contig_not_in_reference_fasta",
                "Error loading locus LOCUS: Invalid contig name chrZ"
            )
        );
    }
}

#[test]
fn flanks_may_contain_at_most_five_ns_when_they_are_added() {
    // A 3,030 bp contig with the locus at 2000-2030 between two 1,000 bp flanks. The bases next to the flanks on the
    // locus side are N but are not counted, and lower-case n counts.
    let sequence_with_ns = |num_ns_in_flanks: usize| {
        let mut bases = vec![b'A'; 3030];
        bases[2000] = b'N';
        bases[2029] = b'N';
        let flank_positions = [1000, 1500, 1999, 2030, 2500, 3029];
        for &position in &flank_positions[..num_ns_in_flanks] {
            bases[position] = b'n';
        }
        String::from_utf8(bases).unwrap()
    };
    let locus = LocusDescription::new(fields(
        "(CAG)*",
        &[GenomicRegion::new(0, 2000, 2030)],
        &[REPEAT],
    ));

    let dir = TempDir::new();
    let reference_with_ns = |num_ns_in_flanks: usize| {
        let path = dir.file(
            &format!("{num_ns_in_flanks}_ns.fa"),
            format!(">chr1\n{}\n", sequence_with_ns(num_ns_in_flanks)),
        );
        let contig_info = ReferenceContigInfo::new(vec![("chr1".to_string(), 3030)]);
        FastaReference::new(&path, contig_info).unwrap()
    };

    let locus_spec =
        decode_locus_specification(&locus, &reference_with_ns(5), &heuristics(), true).unwrap();
    assert_eq!(locus_spec.reference_base_before_right_flank(), b'N');
    assert_eq!(
        locus_spec.region_graph().node_seq(0).matches('N').count(),
        3
    );

    let six_ns = reference_with_ns(6);
    assert_eq!(
        decode_locus_specification(&locus, &six_ns, &heuristics(), true).unwrap_err(),
        Error::unusable_locus(
            "too_many_Ns_in_flanks",
            "Error loading locus LOCUS: Flanks can contain at most 5 characters N but found 6 Ns"
        )
    );
    assert!(decode_locus_specification(&locus, &six_ns, &heuristics(), false).is_ok());
}

#[test]
fn catalog_fields_and_overrides_reach_the_specification() {
    let plot_condition = PlotReadVisualization {
        applied_to: PlotThresholdAppliedTo::LongAllele,
        op: PlotThresholdComparisonOp::GreaterThan,
        threshold: 40,
        apply_to: vec![true],
    };
    let mut extra_fields = Map::new();
    extra_fields.insert("Gene".to_string(), json!("HTT"));
    let locus_fields = LocusDescriptionFields {
        chrom_type: ChromType::X,
        target_regions: vec![
            GenomicRegion::new(0, 2000, 2030),
            GenomicRegion::new(1, 500, 600),
        ],
        offtarget_regions: vec![GenomicRegion::new(2, 100, 200)],
        error_rate: Some(0.05),
        likelihood_ratio_threshold: Some(20.0),
        min_locus_coverage: Some(3.0),
        plot_conditions: vec![plot_condition.clone()],
        extra_fields: Some(extra_fields.clone()),
        known_motifs: vec!["CAG".to_string(), "CAA".to_string()],
        output_motif_composition: false,
        offtarget_discovery_variant_index: Some(0),
        ..fields(
            "(CAG)*",
            &[GenomicRegion::new(0, 2000, 2030)],
            &[VariantTypeFromUser::RareRepeat],
        )
    };
    let mut heuristics = heuristics();
    heuristics.is_optimized_streaming_mode = true;
    let locus_spec = decode_locus_specification(
        &LocusDescription::new(locus_fields),
        &fixture_reference(),
        &heuristics,
        true,
    )
    .unwrap();

    assert_eq!(locus_spec.type_of_chrom_locus_located_on(), ChromType::X);
    assert_eq!(
        locus_spec.target_read_extraction_regions(),
        [
            GenomicRegion::new(0, 1000, 3030),
            GenomicRegion::new(1, 0, 1600)
        ]
    );
    assert_eq!(
        locus_spec.offtarget_read_extraction_regions(),
        [GenomicRegion::new(2, 100, 200)]
    );
    assert_eq!(locus_spec.offtarget_variant_index(), Some(0));
    assert!(locus_spec.discover_offtarget_regions());
    let parameters = locus_spec.genotyper_parameters();
    assert_eq!(
        (
            parameters.error_rate,
            parameters.likelihood_ratio_threshold,
            parameters.min_locus_coverage
        ),
        (0.05, 20.0, 3.0)
    );
    assert!(parameters.is_optimized_streaming_mode);
    assert_eq!(locus_spec.plot_conditions(), [plot_condition]);
    assert_eq!(locus_spec.extra_fields(), Some(&extra_fields));
    assert_eq!(locus_spec.known_motifs(), ["CAG", "CAA"]);
    assert_eq!(
        locus_spec.variant_specs()[0].classification().to_string(),
        "Repeat/RareRepeat"
    );
}

#[test]
fn the_catalog_is_decoded_in_order_without_the_loci_that_fail() {
    let reference = fixture_reference();
    let descriptions: Vec<LocusDescription> = [("A", 2000), ("BAD", 4516), ("C", 3000)]
        .into_iter()
        .map(|(locus_id, start)| {
            LocusDescription::new(LocusDescriptionFields {
                locus_id: locus_id.to_string(),
                variant_ids: vec![locus_id.to_string()],
                ..fields(
                    "(CAG)*",
                    &[GenomicRegion::new(0, start, start + 30)],
                    &[REPEAT],
                )
            })
        })
        .collect();

    let (catalog, skipped_loci) = convert_locus_descriptions_to_locus_specs(
        &descriptions,
        &heuristics(),
        &reference,
        PlotPolicy::All,
    );
    let locus_ids: Vec<&str> = catalog
        .iter()
        .map(|locus_spec| locus_spec.locus_id())
        .collect();
    assert_eq!(locus_ids, ["A", "C"]);
    assert_eq!(
        skipped_loci,
        SkippedLoci::from([("BAD".to_string(), "contig_not_in_reference_fasta")])
    );
    assert!(catalog
        .iter()
        .all(|locus_spec| locus_spec.plot_policy() == PlotPolicy::All));
    assert_eq!(catalog[1].region_graph().num_nodes(), 3);
}
