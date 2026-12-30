//! The VCF header: field descriptions and contig lines (port of `io/VcfHeader.{hh,cpp}` and of `contigsWithLoci` and
//! `vcfDocumentHeader`, `io/IterativeVcfWriter.cpp:50-86`).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use crate::catalog::locus_description::LocusDescription;
use crate::core::contig_info::ReferenceContigInfo;
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::{LocusSpecification, RegionCatalog};
use crate::locus::variant_findings::VariantFindings;
use crate::locus::variant_specification::{VariantSpecification, VariantSubtype};
use crate::output::vcf_writer::write_body_header;
use crate::Result;

/// The kind of a header line (`FieldType`, `io/VcfHeader.hh:37-43`). The order of the variants is the order of the
/// header sections.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum FieldType {
    Info,
    Filter,
    Format,
    Alt,
}

impl fmt::Display for FieldType {
    /// `io/VcfHeader.cpp:202-221`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            FieldType::Alt => "ALT",
            FieldType::Format => "FORMAT",
            FieldType::Info => "INFO",
            FieldType::Filter => "FILTER",
        })
    }
}

/// One header line (`FieldDescription`, `io/VcfHeader.hh:45-54`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FieldDescription {
    pub field_type: FieldType,
    pub id: String,
    pub number: String,
    pub content_type: String,
    pub description: String,
}

impl fmt::Display for FieldDescription {
    /// `##INFO=<ID=..,Number=..,Type=..,Description="..">` (also FORMAT), or `##ALT=<ID=..,Description="..">` (also
    /// FILTER) (`io/VcfHeader.cpp:223-241`)
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.field_type {
            FieldType::Info | FieldType::Format => write!(
                f,
                "##{}=<ID={},Number={},Type={},Description=\"{}\">",
                self.field_type, self.id, self.number, self.content_type, self.description
            ),
            FieldType::Alt | FieldType::Filter => write!(
                f,
                "##{}=<ID={},Description=\"{}\">",
                self.field_type, self.id, self.description
            ),
        }
    }
}

/// The header lines by kind and ID, in header order: by kind, then by ID as a string (so `STR10` comes before `STR2`)
/// (`FieldDescriptionCatalog`, `io/VcfHeader.hh:56-57`).
pub type FieldDescriptionCatalog = BTreeMap<(FieldType, String), FieldDescription>;

/// Adds a line unless one with the same kind and ID is present (`tryAddFieldDescription`, `io/VcfHeader.cpp:35-44`)
fn try_add_field_description(
    catalog: &mut FieldDescriptionCatalog,
    field_type: FieldType,
    id: &str,
    number: &str,
    content_type: &str,
    description: &str,
) {
    catalog
        .entry((field_type, id.to_string()))
        .or_insert_with(|| FieldDescription {
            field_type,
            id: id.to_string(),
            number: number.to_string(),
            content_type: content_type.to_string(),
            description: description.to_string(),
        });
}

/// The lines every record needs (`addCommonFieldDescriptions`, `io/VcfHeader.cpp:48-57`)
pub fn add_common_field_descriptions(catalog: &mut FieldDescriptionCatalog) {
    try_add_field_description(
        catalog,
        FieldType::Info,
        "VARID",
        "1",
        "String",
        "Variant identifier as specified in the variant catalog",
    );
    try_add_field_description(catalog, FieldType::Format, "GT", "1", "String", "Genotype");
    try_add_field_description(
        catalog,
        FieldType::Format,
        "LC",
        "1",
        "Float",
        "Locus coverage",
    );
    try_add_field_description(
        catalog,
        FieldType::Filter,
        "PASS",
        "",
        "",
        "All filters passed",
    );
    try_add_field_description(
        catalog,
        FieldType::Filter,
        "LowDepth",
        "",
        "",
        "The overall locus depth is below 10x or number of reads spanning one or both breakends is below 5",
    );
}

/// The lines of repeat records (`addRepeatFieldDescriptions`, `io/VcfHeader.cpp:59-80`)
pub fn add_repeat_field_descriptions(catalog: &mut FieldDescriptionCatalog) {
    let info_lines = [
        ("SVTYPE", "1", "String", "Type of structural variant"),
        ("END", "1", "Integer", "End position of the variant"),
        ("REF", "1", "Integer", "Reference copy number"),
        ("RL", "1", "Integer", "Reference length in bp"),
        (
            "RU",
            "1",
            "String",
            "Repeat unit in the reference orientation",
        ),
        (
            "REPID",
            "1",
            "String",
            "Repeat identifier as specified in the variant catalog",
        ),
    ];
    for (id, number, content_type, description) in info_lines {
        try_add_field_description(
            catalog,
            FieldType::Info,
            id,
            number,
            content_type,
            description,
        );
    }
    let format_lines = [
        (
            "SO",
            "Type of reads that support the allele; can be SPANNING, FLANKING, or INREPEAT meaning that the reads span, \
             flank, or are fully contained in the repeat",
        ),
        ("REPCN", "Number of repeat units spanned by the allele"),
        ("REPCI", "Confidence interval for REPCN"),
        ("ADFL", "Number of flanking reads consistent with the allele"),
        ("ADSP", "Number of spanning reads consistent with the allele"),
        ("ADIR", "Number of in-repeat reads consistent with the allele"),
    ];
    for (id, description) in format_lines {
        try_add_field_description(catalog, FieldType::Format, id, "1", "String", description);
    }
}

/// The lines of the genotype with off-target reads (not in C++)
pub fn add_offtarget_field_descriptions(catalog: &mut FieldDescriptionCatalog) {
    let format_lines = [
        (
            "REPCN_OT",
            "String",
            "Number of repeat units spanned by the allele when in-repeat read pairs that did not align to the locus \
             are also counted",
        ),
        ("REPCI_OT", "String", "Confidence interval for REPCN_OT"),
        (
            "RP_OT",
            "Integer",
            "Number of in-repeat read pairs found in off-target regions, or placed at the locus without aligning to it",
        ),
    ];
    for (id, content_type, description) in format_lines {
        try_add_field_description(
            catalog,
            FieldType::Format,
            id,
            "1",
            content_type,
            description,
        );
    }
}

/// The lines of small-variant records (`addSmallVariantFieldDescriptions`, `io/VcfHeader.cpp:82-86`)
pub fn add_small_variant_field_descriptions(catalog: &mut FieldDescriptionCatalog) {
    try_add_field_description(
        catalog,
        FieldType::Format,
        "AD",
        ".",
        "Integer",
        "Allelic depths for the ref and alt alleles in the order listed",
    );
}

/// The DST and RPL lines of SMN records (`addSmnFieldDescriptions`, `io/VcfHeader.cpp:88-94`)
pub fn add_smn_field_descriptions(catalog: &mut FieldDescriptionCatalog) {
    try_add_field_description(
        catalog,
        FieldType::Format,
        "RPL",
        "1",
        "Float",
        "Log-Likelihood ratio for the presence of the reference allele",
    );
    try_add_field_description(
        catalog,
        FieldType::Format,
        "DST",
        "1",
        "Character",
        "Result ('+' detected, '-' undetected, '?' undetermined) of the test represented by the variant",
    );
}

/// Adds the lines the record of one variant needs: for a repeat, the repeat lines, those of the genotype with
/// off-target reads if it uses off-target regions, and an `##ALT` line for each genotyped allele size that differs from
/// the reference size; for a small variant (genotyped or not), the small-variant lines and, for an SMN variant, DST and
/// RPL. Port of `FieldDescriptionWriter` (`io/VcfHeader.cpp:96-151`).
pub fn add_field_descriptions_of_variant(
    catalog: &mut FieldDescriptionCatalog,
    locus_spec: &LocusSpecification,
    variant_spec: &VariantSpecification,
    findings: &VariantFindings,
) {
    add_common_field_descriptions(catalog);
    match findings {
        VariantFindings::Repeat(findings) => {
            add_repeat_field_descriptions(catalog);
            if findings.count_of_offtarget_read_pairs.is_some() {
                add_offtarget_field_descriptions(catalog);
            }
            let repeat_unit = locus_spec.region_graph().node_seq(variant_spec.nodes()[0]);
            let reference_size = variant_spec.reference_locus().length() / repeat_unit.len() as i64;
            if let Some(genotype) = &findings.genotype {
                for allele_size in [
                    genotype.short_allele_size_in_units(),
                    genotype.long_allele_size_in_units(),
                ] {
                    if i64::from(allele_size) != reference_size {
                        try_add_field_description(
                            catalog,
                            FieldType::Alt,
                            &format!("STR{allele_size}"),
                            "",
                            "",
                            &format!("Allele comprised of {allele_size} repeat units"),
                        );
                    }
                }
            }
        }
        VariantFindings::Small(_) => {
            add_small_variant_field_descriptions(catalog);
            if variant_spec.classification().subtype == VariantSubtype::Smn {
                add_smn_field_descriptions(catalog);
            }
        }
    }
}

/// Appends `##fileformat` and the lines of the fields of the given findings: a seeking-mode header declares only what
/// its records use, including their `##ALT` lines (`outputVcfHeader`, `io/VcfHeader.cpp:163-191`).
pub fn output_vcf_header(
    out: &mut String,
    catalog: &RegionCatalog,
    sample_findings: &[LocusFindings],
) -> Result<()> {
    out.push_str("##fileformat=VCFv4.1\n");
    let mut descriptions = FieldDescriptionCatalog::new();
    for (locus_spec, locus_findings) in catalog.iter().zip(sample_findings) {
        for (variant_id, findings) in &locus_findings.findings_for_each_variant {
            let variant_spec = locus_spec.get_variant_spec_by_id(variant_id)?;
            add_field_descriptions_of_variant(
                &mut descriptions,
                locus_spec,
                variant_spec,
                findings,
            );
        }
    }
    for description in descriptions.values() {
        out.push_str(&format!("{description}\n"));
    }
    Ok(())
}

/// Appends a `##contig=<ID=..,length=..>` line for each contig index, in reads-header order, with the name and length
/// of the reads header (`outputVcfContigLines`, `io/VcfHeader.cpp:193-200`).
pub fn output_vcf_contig_lines(
    out: &mut String,
    contig_info: &ReferenceContigInfo,
    contig_indices: &BTreeSet<i32>,
) {
    for &contig_index in contig_indices {
        out.push_str(&format!(
            "##contig=<ID={},length={}>\n",
            contig_info.contig_name(contig_index),
            contig_info.contig_size(contig_index)
        ));
    }
}

/// The contigs of the catalog's loci, which an optimized-streaming VCF header declares (`contigsWithLoci`,
/// `io/IterativeVcfWriter.cpp:50-60`).
pub fn contigs_with_loci(catalog: &[LocusDescription]) -> BTreeSet<i32> {
    catalog
        .iter()
        .map(LocusDescription::locus_contig_index)
        .collect()
}

/// The header of an optimized-streaming VCF, written before any record: every common, repeat, off-target, small-variant
/// and SMN field, no `##ALT` lines, the given contigs and the column line (`vcfDocumentHeader`,
/// `io/IterativeVcfWriter.cpp:62-86`).
pub fn vcf_document_header(
    sample_id: &str,
    contig_info: &ReferenceContigInfo,
    header_contigs: &BTreeSet<i32>,
) -> String {
    let mut header = String::from("##fileformat=VCFv4.1\n");
    let mut descriptions = FieldDescriptionCatalog::new();
    add_common_field_descriptions(&mut descriptions);
    add_repeat_field_descriptions(&mut descriptions);
    add_offtarget_field_descriptions(&mut descriptions);
    add_small_variant_field_descriptions(&mut descriptions);
    add_smn_field_descriptions(&mut descriptions);
    for description in descriptions.values() {
        header.push_str(&format!("{description}\n"));
    }
    output_vcf_contig_lines(&mut header, contig_info, header_contigs);
    write_body_header(&mut header, sample_id);
    header
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::core::common::{AlleleCount, ChromType};
    use crate::core::genomic_region::GenomicRegion;
    use crate::core::params::GenotyperParameters;
    use crate::locus::variant_findings::SmallVariantFindings;
    use crate::locus::variant_specification::{VariantClassification, VariantType};
    use crate::output::test_support::make_locus;

    // VcfHeaderTest.cpp

    fn contig_info() -> ReferenceContigInfo {
        ReferenceContigInfo::new(vec![
            ("chr1".to_string(), 248956422),
            ("chr2".to_string(), 242193529),
            ("chrX".to_string(), 156040895),
        ])
    }

    #[test]
    fn contig_lines_are_written_in_bam_header_order_with_their_lengths() {
        let mut out = String::new();
        output_vcf_contig_lines(&mut out, &contig_info(), &BTreeSet::from([2, 0]));
        assert_eq!(
            out,
            "##contig=<ID=chr1,length=248956422>\n##contig=<ID=chrX,length=156040895>\n"
        );
    }

    #[test]
    fn iterative_header_declares_only_the_contigs_that_have_loci_in_the_catalog() {
        let catalog = vec![
            make_locus("A", 2, 5000),
            make_locus("B", 0, 1000),
            make_locus("C", 2, 9000),
        ];
        assert_eq!(contigs_with_loci(&catalog), BTreeSet::from([0, 2]));

        let header = vcf_document_header("sample", &contig_info(), &contigs_with_loci(&catalog));
        assert!(header.contains(
            "##contig=<ID=chr1,length=248956422>\n##contig=<ID=chrX,length=156040895>\n#CHROM\t"
        ));
        assert!(!header.contains("chr2"));
    }

    #[test]
    fn field_description_writer_declares_the_fields_of_an_ungenotyped_small_variant_record() {
        // A low-depth small variant has no genotype, but its record still carries GT:AD:DST:RPL:LC (DST/RPL for SMN),
        // VARID and FILTER=LowDepth
        let mut locus_spec = LocusSpecification::new(
            "SMN".to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, 100, 113)],
            region_graph("ATTCGA(C|T)ATGTCG"),
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            Vec::new(),
            None,
            Vec::new(),
        );
        locus_spec
            .add_variant_specification(
                "SMN".to_string(),
                VariantClassification::new(VariantType::SmallVariant, VariantSubtype::Smn),
                GenomicRegion::new(0, 106, 107),
                vec![1, 2],
                Some(1),
                -1.0,
            )
            .unwrap();
        let findings = VariantFindings::Small(SmallVariantFindings::low_depth(AlleleCount::Two));

        let mut catalog = FieldDescriptionCatalog::new();
        let variant_spec = locus_spec.get_variant_spec_by_id("SMN").unwrap();
        add_field_descriptions_of_variant(&mut catalog, &locus_spec, variant_spec, &findings);

        for (field_type, id) in [
            (FieldType::Format, "GT"),
            (FieldType::Format, "AD"),
            (FieldType::Format, "DST"),
            (FieldType::Format, "RPL"),
            (FieldType::Format, "LC"),
            (FieldType::Info, "VARID"),
            (FieldType::Filter, "LowDepth"),
        ] {
            assert!(catalog.contains_key(&(field_type, id.to_string())), "{id}");
        }
    }

    // Rust-only

    #[test]
    fn header_sections_come_in_kind_order_with_ids_sorted_as_strings() {
        let mut catalog = FieldDescriptionCatalog::new();
        try_add_field_description(&mut catalog, FieldType::Alt, "STR2", "", "", "two");
        try_add_field_description(&mut catalog, FieldType::Alt, "STR10", "", "", "ten");
        add_common_field_descriptions(&mut catalog);
        let lines: Vec<String> = catalog.values().map(ToString::to_string).collect();
        assert_eq!(
            lines,
            [
                "##INFO=<ID=VARID,Number=1,Type=String,Description=\"Variant identifier as specified in the variant \
                 catalog\">",
                "##FILTER=<ID=LowDepth,Description=\"The overall locus depth is below 10x or number of reads spanning \
                 one or both breakends is below 5\">",
                "##FILTER=<ID=PASS,Description=\"All filters passed\">",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "##FORMAT=<ID=LC,Number=1,Type=Float,Description=\"Locus coverage\">",
                "##ALT=<ID=STR10,Description=\"ten\">",
                "##ALT=<ID=STR2,Description=\"two\">",
            ]
        );
    }
}
