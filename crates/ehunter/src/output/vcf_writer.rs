//! The VCF records (port of `io/VcfWriter.{hh,cpp}` and `io/VcfWriterHelpers.{hh,cpp}`).

use std::collections::{BTreeSet, VecDeque};

use crate::core::common::{AlleleCount, NumericInterval, ReadType};
use crate::core::count_table::CountTable;
use crate::core::read_support::ReadSupportCalculator;
use crate::core::reference::FastaReference;
use crate::genotyping::allele_checker::AlleleStatus;
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::{LocusSpecification, RegionCatalog};
use crate::locus::variant_findings::{
    GenotypeFilter, RepeatFindings, SmallVariantFindings, VariantFindings,
};
use crate::locus::variant_specification::{VariantSpecification, VariantSubtype};
use crate::output::vcf_header::{output_vcf_contig_lines, output_vcf_header};
use crate::output::TextOutput;
use crate::util::strings::{format_like_ostream, format_like_std_to_string};
use crate::{Error, Result};

/// "PASS", or "LowDepth" (`computeFilterSymbol`, `io/VcfWriter.cpp:49-65`)
pub fn compute_filter_symbol(filter: GenotypeFilter) -> &'static str {
    match filter {
        GenotypeFilter::Pass => "PASS",
        GenotypeFilter::LowDepth => "LowDepth",
    }
}

/// Appends the column line (`writeBodyHeader`, `io/VcfWriter.cpp:67-70`)
pub fn write_body_header(out: &mut String, sample_name: &str) {
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
    out.push_str(sample_name);
    out.push('\n');
}

/// The contigs of the catalog's variants, every value the CHROM column can take (`contigsWithVariants`,
/// `io/VcfWriter.cpp:72-84`)
fn contigs_with_variants(catalog: &RegionCatalog) -> BTreeSet<i32> {
    catalog
        .iter()
        .flat_map(|locus_spec| locus_spec.variant_specs())
        .map(|variant_spec| variant_spec.reference_locus().contig_index)
        .collect()
}

/// `<STRn>` (`createRepeatAlleleSymbol`, `io/VcfWriter.cpp:156`)
fn create_repeat_allele_symbol(repeat_size: i32) -> String {
    format!("<STR{repeat_size}>")
}

/// The ALT column of a repeat: the symbols of the genotyped alleles that differ from the reference size, or "."
/// (`computeAltSymbol`, `io/VcfWriter.cpp:158-185`)
fn compute_alt_symbol(findings: &RepeatFindings, reference_size_in_units: i32) -> String {
    let Some(genotype) = &findings.genotype else {
        return ".".to_string();
    };
    let short_size = genotype.short_allele_size_in_units();
    let long_size = genotype.long_allele_size_in_units();
    let mut allele_encodings = Vec::new();
    if short_size != reference_size_in_units {
        allele_encodings.push(create_repeat_allele_symbol(short_size));
    }
    if long_size != reference_size_in_units && short_size != long_size {
        allele_encodings.push(create_repeat_allele_symbol(long_size));
    }
    if allele_encodings.is_empty() {
        ".".to_string()
    } else {
        allele_encodings.join(",")
    }
}

/// The INFO column of a repeat (`computeInfoFields`, `io/VcfWriter.cpp:187-203`)
fn compute_info_fields(variant_spec: &VariantSpecification, repeat_unit: &str) -> String {
    let reference_locus = variant_spec.reference_locus();
    let reference_size_in_bp = reference_locus.length();
    let reference_size_in_units = reference_size_in_bp / repeat_unit.len() as i64;
    [
        "SVTYPE=STR".to_string(),
        format!("END={}", reference_locus.end),
        format!("REF={reference_size_in_units}"),
        format!("RL={reference_size_in_bp}"),
        format!("RU={repeat_unit}"),
        format!("VARID={}", variant_spec.id()),
        format!("REPID={}", variant_spec.id()),
    ]
    .join(";")
}

/// SPANNING if a spanning read has the allele's size, else FLANKING if a flanking read does, else INREPEAT
/// (`determineSupportType`, `io/VcfWriter.cpp:205-217`)
fn determine_support_type(
    spanning: &CountTable,
    flanking: &CountTable,
    repeat_size: i32,
) -> ReadType {
    if spanning.count_of(repeat_size) != 0 {
        ReadType::Spanning
    } else if flanking.count_of(repeat_size) != 0 {
        ReadType::Flanking
    } else {
        ReadType::Repeat
    }
}

/// The per-allele sample fields of a repeat record: each allele's GT number and values, with an allele of the reference
/// size first, as GT 0 (`VcfAlleleFields`, `io/VcfWriterHelpers.{hh,cpp}`)
struct VcfAlleleFields {
    reference_size: i32,
    alleles: VecDeque<(i32, AlleleFields)>,
}

/// One allele's values, in the order of the sample fields
struct AlleleFields {
    size: i32,
    source: ReadType,
    confidence_interval: NumericInterval,
    spanning_read_count: i32,
    flanking_read_count: i32,
    repeat_read_count: i32,
}

impl VcfAlleleFields {
    fn new(reference_size: i32) -> Self {
        Self {
            reference_size,
            alleles: VecDeque::new(),
        }
    }

    /// A reference-size allele goes first with GT 0; any other allele goes last, numbered 1, 2 in order of size
    /// (`addAlleleInfo`, `addRefAlleleInfo` and `addAltAlleleInfo`, `io/VcfWriterHelpers.cpp:69-122`). Fails if an
    /// allele is shorter than the allele before it.
    fn add_allele_info(&mut self, allele: AlleleFields) -> Result<()> {
        if allele.size == self.reference_size {
            self.alleles.push_front((0, allele));
            return Ok(());
        }

        let previous_allele_size = self
            .alleles
            .back()
            .map_or(-1, |(_, previous)| previous.size);
        if allele.size < previous_allele_size {
            return Err(Error::msg(format!(
                "Allele of size {} cannot follow allele of size {previous_allele_size}",
                allele.size
            )));
        }
        let haplotype_number = match self.alleles.back() {
            None => 1,
            Some(&(previous, _)) if previous_allele_size == allele.size => previous,
            Some(&(previous, _)) => previous + 1,
        };
        self.alleles.push_back((haplotype_number, allele));
        Ok(())
    }

    /// GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR, each a "/"-separated list (`encode`, `io/VcfWriterHelpers.cpp:41-67`)
    fn encode(&self) -> String {
        let join = |field: fn(&(i32, AlleleFields)) -> String| {
            self.alleles.iter().map(field).collect::<Vec<_>>().join("/")
        };
        [
            join(|(number, _)| number.to_string()),
            join(|(_, allele)| allele.source.to_string()),
            join(|(_, allele)| allele.size.to_string()),
            join(|(_, allele)| allele.confidence_interval.to_string()),
            join(|(_, allele)| allele.spanning_read_count.to_string()),
            join(|(_, allele)| allele.flanking_read_count.to_string()),
            join(|(_, allele)| allele.repeat_read_count.to_string()),
        ]
        .join(":")
    }
}

/// The GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR values of a repeat, or their missing values (`computeAlleleFields`,
/// `io/VcfWriter.cpp:219-270`)
fn compute_allele_fields(
    variant_spec: &VariantSpecification,
    repeat_unit: &str,
    findings: &RepeatFindings,
) -> Result<String> {
    let Some(genotype) = &findings.genotype else {
        return Ok(if findings.allele_count == AlleleCount::One {
            ".:.:.:.:.:.:.".to_string()
        } else {
            "./.:./.:./.:./.:./.:./.:.".to_string()
        });
    };
    let reference_size_in_units =
        (variant_spec.reference_locus().length() / repeat_unit.len() as i64) as i32;
    let read_support = ReadSupportCalculator::new(
        &findings.counts_of_spanning_reads,
        &findings.counts_of_flanking_reads,
        &findings.counts_of_inrepeat_reads,
    );
    let allele_fields = |size: i32, confidence_interval: NumericInterval| AlleleFields {
        size,
        source: determine_support_type(
            &findings.counts_of_spanning_reads,
            &findings.counts_of_flanking_reads,
            size,
        ),
        confidence_interval,
        spanning_read_count: read_support.get_count_of_consistent_spanning_reads(size),
        flanking_read_count: read_support.get_count_of_consistent_flanking_reads(size),
        repeat_read_count: read_support.get_count_of_consistent_repeat_reads(size),
    };

    let mut fields = VcfAlleleFields::new(reference_size_in_units);
    fields.add_allele_info(allele_fields(
        genotype.short_allele_size_in_units(),
        genotype.short_allele_size_in_units_ci(),
    ))?;
    if genotype.num_alleles() == 2 {
        fields.add_allele_info(allele_fields(
            genotype.long_allele_size_in_units(),
            genotype.long_allele_size_in_units_ci(),
        ))?;
    }
    Ok(fields.encode())
}

/// The REPCN_OT:REPCI_OT values of a repeat that uses off-target regions, or their missing values: the genotype with
/// off-target reads, its alleles in the order of REPCN, whose alleles are those of the regular genotype (not in C++)
fn compute_offtarget_allele_fields(
    findings: &RepeatFindings,
    reference_size_in_units: i32,
) -> String {
    let (Some(genotype), Some(genotype_with_offtarget_reads)) =
        (&findings.genotype, &findings.genotype_with_offtarget_reads)
    else {
        return if findings.allele_count == AlleleCount::One {
            ".:.".to_string()
        } else {
            "./.:./.".to_string()
        };
    };
    let short_size = genotype_with_offtarget_reads.short_allele_size_in_units();
    let short_ci = genotype_with_offtarget_reads.short_allele_size_in_units_ci();
    if genotype_with_offtarget_reads.num_alleles() == 1 {
        return format!("{short_size}:{short_ci}");
    }
    let long_size = genotype_with_offtarget_reads.long_allele_size_in_units();
    let long_ci = genotype_with_offtarget_reads.long_allele_size_in_units_ci();
    // REPCN starts with the long allele if that one has the reference size, also where both alleles do
    if genotype.long_allele_size_in_units() == reference_size_in_units {
        format!("{long_size}/{short_size}:{long_ci}/{short_ci}")
    } else {
        format!("{short_size}/{long_size}:{short_ci}/{long_ci}")
    }
}

/// The columns of a repeat record: POS is the base before the repeat, REF that base, and the sample column
/// GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC, where LC is the locus depth as `%f` (`buildRepeatVcfRecordElements`,
/// `io/VcfWriter.cpp:272-303`), followed by REPCN_OT:REPCI_OT:RP_OT if the repeat uses off-target regions. Fails if the
/// reference base can't be read.
pub fn build_repeat_vcf_record_elements(
    reference: &FastaReference,
    locus_spec: &LocusSpecification,
    locus_depth: f64,
    variant_spec: &VariantSpecification,
    findings: &RepeatFindings,
) -> Result<Vec<String>> {
    let reference_locus = variant_spec.reference_locus();
    let repeat_unit = locus_spec.region_graph().node_seq(variant_spec.nodes()[0]);
    let reference_size_in_units = (reference_locus.length() / repeat_unit.len() as i64) as i32;
    let contig_name = reference
        .contig_info()
        .contig_name(reference_locus.contig_index);
    let left_flanking_base = reference.get_sequence(
        contig_name,
        reference_locus.start - 1,
        reference_locus.start,
    )?;
    let mut format = "GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC".to_string();
    let mut sample_fields = format!(
        "{}:{}",
        compute_allele_fields(variant_spec, repeat_unit, findings)?,
        format_like_std_to_string(locus_depth)
    );
    if let Some(count) = findings.count_of_offtarget_read_pairs {
        format.push_str(":REPCN_OT:REPCI_OT:RP_OT");
        sample_fields.push_str(&format!(
            ":{}:{count}",
            compute_offtarget_allele_fields(findings, reference_size_in_units)
        ));
    }
    Ok(vec![
        contig_name.to_string(),
        reference_locus.start.to_string(),
        ".".to_string(),
        left_flanking_base,
        compute_alt_symbol(findings, reference_size_in_units),
        ".".to_string(),
        compute_filter_symbol(findings.genotype_filter).to_string(),
        compute_info_fields(variant_spec, repeat_unit),
        format,
        sample_fields,
    ])
}

/// The columns of a small-variant record: swaps and SMN variants as the reference and alternate node sequences,
/// deletions and insertions anchored on the base before them; the sample column GT:AD:LC, or GT:AD:DST:RPL:LC for an
/// SMN variant, with "." or "./." for a missing genotype (`buildSmallVariantVcfRecordElements`,
/// `io/VcfWriter.cpp:305-420`). Fails if a reference base can't be read.
pub fn build_small_variant_vcf_record_elements(
    reference: &FastaReference,
    locus_spec: &LocusSpecification,
    locus_depth: f64,
    variant_spec: &VariantSpecification,
    findings: &SmallVariantFindings,
) -> Result<Vec<String>> {
    let reference_locus = variant_spec.reference_locus();
    let contig_name = reference
        .contig_info()
        .contig_name(reference_locus.contig_index);
    let graph = locus_spec.region_graph();
    let subtype = variant_spec.classification().subtype;
    let reference_base_before = || {
        reference.get_sequence(
            contig_name,
            reference_locus.start - 1,
            reference_locus.start,
        )
    };
    let (ref_sequence, alt_sequence, start_position) = match subtype {
        VariantSubtype::Swap | VariantSubtype::Smn => {
            // Specification decoding gives these a reference node
            let ref_node = variant_spec.optional_ref_node().ok_or_else(|| {
                Error::msg(format!(
                    "Variant {} has no reference node",
                    variant_spec.id()
                ))
            })?;
            let nodes = variant_spec.nodes();
            let (ref_node_id, alt_node_id) = if ref_node == nodes[0] {
                (nodes[0], nodes[1])
            } else {
                (nodes[1], nodes[0])
            };
            (
                graph.node_seq(ref_node_id).to_string(),
                graph.node_seq(alt_node_id).to_string(),
                // 0-based to 1-based
                reference_locus.start + 1,
            )
        }
        VariantSubtype::Deletion => {
            let flanking_base = reference_base_before()?;
            (
                format!("{flanking_base}{}", graph.node_seq(variant_spec.nodes()[0])),
                flanking_base,
                reference_locus.start,
            )
        }
        VariantSubtype::Insertion => {
            let flanking_base = reference_base_before()?;
            (
                flanking_base.clone(),
                format!("{flanking_base}{}", graph.node_seq(variant_spec.nodes()[0])),
                reference_locus.start,
            )
        }
        VariantSubtype::CommonRepeat | VariantSubtype::RareRepeat => {
            return Err(Error::msg(format!(
                "Unable to generate VCF record for {}",
                variant_spec.classification()
            )));
        }
    };

    let mut sample_fields = vec!["GT", "AD"];
    let mut sample_values = vec![
        match &findings.genotype {
            Some(genotype) => genotype.to_string(),
            None if findings.allele_count == AlleleCount::One => ".".to_string(),
            None => "./.".to_string(),
        },
        format!("{},{}", findings.num_ref_reads, findings.num_alt_reads),
    ];
    if subtype == VariantSubtype::Smn {
        let ref_allele_status = &findings.ref_allele_presence_status;
        sample_fields.extend(["DST", "RPL"]);
        sample_values.push(
            match ref_allele_status.status {
                AlleleStatus::Absent => "+",
                AlleleStatus::Present => "-",
                AlleleStatus::Uncertain => "?",
            }
            .to_string(),
        );
        sample_values.push(format_like_ostream(ref_allele_status.log_likelihood_ratio));
    }
    sample_fields.push("LC");
    sample_values.push(format_like_std_to_string(locus_depth));

    Ok(vec![
        contig_name.to_string(),
        start_position.to_string(),
        ".".to_string(),
        ref_sequence,
        alt_sequence,
        ".".to_string(),
        compute_filter_symbol(findings.genotype_filter).to_string(),
        format!("VARID={}", variant_spec.id()),
        sample_fields.join(":"),
        sample_values.join(":"),
    ])
}

/// The columns of one variant's record (`VariantVcfWriter`, `io/VcfWriter.cpp:422-434`)
pub fn build_vcf_record_elements(
    reference: &FastaReference,
    locus_spec: &LocusSpecification,
    locus_depth: f64,
    variant_spec: &VariantSpecification,
    findings: &VariantFindings,
) -> Result<Vec<String>> {
    match findings {
        VariantFindings::Repeat(findings) => build_repeat_vcf_record_elements(
            reference,
            locus_spec,
            locus_depth,
            variant_spec,
            findings,
        ),
        VariantFindings::Small(findings) => build_small_variant_vcf_record_elements(
            reference,
            locus_spec,
            locus_depth,
            variant_spec,
            findings,
        ),
    }
}

/// Writes the VCF output of a seeking-mode run: `catalog[i]` was genotyped into `sample_findings[i]`. The header
/// declares the fields the records use, and a `##contig` line for each contig with a variant of the catalog; the
/// records follow in order of contig, start and end of the variant (then locus index and VariantId). Port of
/// `VcfWriter` (`io/VcfWriter.cpp:86-154`).
pub fn write_vcf(
    out: &mut impl TextOutput,
    sample_id: &str,
    reference: &FastaReference,
    catalog: &RegionCatalog,
    sample_findings: &[LocusFindings],
) -> Result<()> {
    let mut text = String::new();
    output_vcf_header(&mut text, catalog, sample_findings)?;
    output_vcf_contig_lines(
        &mut text,
        reference.contig_info(),
        &contigs_with_variants(catalog),
    );
    write_body_header(&mut text, sample_id);
    out.write_text(&text)?;

    // getSortedIdPairs (io/VcfWriter.cpp:125-154)
    let mut records = Vec::new();
    for (locus_index, (locus_spec, locus_findings)) in
        catalog.iter().zip(sample_findings).enumerate()
    {
        for (variant_id, findings) in &locus_findings.findings_for_each_variant {
            let variant_spec = locus_spec.get_variant_spec_by_id(variant_id)?;
            let region = variant_spec.reference_locus();
            records.push((
                region.contig_index,
                region.start,
                region.end,
                locus_index,
                variant_id,
                variant_spec,
                findings,
            ));
        }
    }
    records.sort_by(|left, right| {
        (left.0, left.1, left.2, left.3, left.4).cmp(&(right.0, right.1, right.2, right.3, right.4))
    });

    for (_, _, _, locus_index, _, variant_spec, findings) in records {
        let elements = build_vcf_record_elements(
            reference,
            &catalog[locus_index],
            sample_findings[locus_index].stats.depth(),
            variant_spec,
            findings,
        )?;
        text.clear();
        text.push_str(&elements.join("\t"));
        text.push('\n');
        out.write_text(&text)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyping::repeat_genotype::RepeatGenotype;

    fn repeat_findings(allele_sizes: &[i32], allele_count: AlleleCount) -> RepeatFindings {
        let genotype = (!allele_sizes.is_empty()).then(|| {
            let mut genotype = RepeatGenotype::new(3, allele_sizes).unwrap();
            genotype.set_short_allele_size_in_units_ci(allele_sizes[0] - 1, allele_sizes[0]);
            if let [_, long] = allele_sizes {
                genotype.set_long_allele_size_in_units_ci(*long, long + 1);
            }
            genotype
        });
        RepeatFindings::new(
            CountTable::from(
                [(8, 3), (10, 5)]
                    .into_iter()
                    .collect::<std::collections::BTreeMap<_, _>>(),
            ),
            CountTable::from(
                [(4, 1), (9, 2)]
                    .into_iter()
                    .collect::<std::collections::BTreeMap<_, _>>(),
            ),
            CountTable::from(
                [(12, 4)]
                    .into_iter()
                    .collect::<std::collections::BTreeMap<_, _>>(),
            ),
            allele_count,
            genotype,
            GenotypeFilter::Pass,
        )
    }

    fn variant_spec() -> VariantSpecification {
        use crate::core::genomic_region::GenomicRegion;
        use crate::locus::variant_specification::{VariantClassification, VariantType};
        // A 10-unit CAG repeat
        VariantSpecification::new(
            "V".to_string(),
            VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
            GenomicRegion::new(0, 1000, 1030),
            vec![1],
            Some(1),
            1.0,
        )
        .unwrap()
    }

    #[test]
    fn an_allele_of_the_reference_size_comes_first() {
        // 8/10 at a 10-unit reference: GT 0/1 and REPCN 10/8
        let fields = compute_allele_fields(
            &variant_spec(),
            "CAG",
            &repeat_findings(&[8, 10], AlleleCount::Two),
        );
        assert_eq!(
            fields.unwrap(),
            "0/1:SPANNING/SPANNING:10/8:10-11/7-8:5/3:3/1:0/0"
        );
        let findings = repeat_findings(&[12, 12], AlleleCount::Two);
        assert_eq!(
            compute_allele_fields(&variant_spec(), "CAG", &findings).unwrap(),
            "1/1:INREPEAT/INREPEAT:12/12:11-12/12-13:0/0:3/3:4/4"
        );
        assert_eq!(compute_alt_symbol(&findings, 10), "<STR12>");
        let findings = repeat_findings(&[9, 12], AlleleCount::Two);
        assert_eq!(
            compute_allele_fields(&variant_spec(), "CAG", &findings).unwrap(),
            "1/2:FLANKING/INREPEAT:9/12:8-9/12-13:0/0:3/3:0/4"
        );
        assert_eq!(compute_alt_symbol(&findings, 10), "<STR9>,<STR12>");
        assert_eq!(
            compute_alt_symbol(&repeat_findings(&[10, 10], AlleleCount::Two), 10),
            "."
        );
    }

    #[test]
    fn missing_genotypes_have_one_missing_value_per_allele() {
        assert_eq!(
            compute_allele_fields(
                &variant_spec(),
                "CAG",
                &repeat_findings(&[], AlleleCount::One)
            )
            .unwrap(),
            ".:.:.:.:.:.:."
        );
        assert_eq!(
            compute_allele_fields(
                &variant_spec(),
                "CAG",
                &repeat_findings(&[], AlleleCount::Two)
            )
            .unwrap(),
            "./.:./.:./.:./.:./.:./.:."
        );
        assert_eq!(
            compute_alt_symbol(&repeat_findings(&[], AlleleCount::Two), 10),
            "."
        );
        // A haploid call
        assert_eq!(
            compute_allele_fields(
                &variant_spec(),
                "CAG",
                &repeat_findings(&[10], AlleleCount::One)
            )
            .unwrap(),
            "0:SPANNING:10:9-10:5:3:0"
        );
    }

    #[test]
    fn the_genotype_with_offtarget_reads_has_its_alleles_in_the_order_of_repcn() {
        // The sizes of the regular genotype and of the genotype with off-target reads, and the values expected
        for (allele_sizes, sizes_with_offtarget_reads, repcn, expected) in [
            (vec![8, 12], vec![8, 40], "8/12", "8/40:7-8/40-41"),
            (vec![10, 12], vec![10, 40], "10/12", "10/40:9-10/40-41"),
            // The long allele has the reference size (10) in the regular genotype, so it comes first
            (vec![8, 10], vec![8, 40], "10/8", "40/8:40-41/7-8"),
            (vec![10, 10], vec![10, 40], "10/10", "40/10:40-41/9-10"),
            (vec![10], vec![40], "10", "40:39-40"),
            (vec![], vec![], "./.", "./.:./."),
        ] {
            let allele_count = if allele_sizes.len() == 1 {
                AlleleCount::One
            } else {
                AlleleCount::Two
            };
            let mut findings = repeat_findings(&allele_sizes, allele_count);
            findings.genotype_with_offtarget_reads =
                repeat_findings(&sizes_with_offtarget_reads, allele_count).genotype;
            let allele_fields = compute_allele_fields(&variant_spec(), "CAG", &findings).unwrap();
            assert_eq!(allele_fields.split(':').nth(2), Some(repcn));
            assert_eq!(compute_offtarget_allele_fields(&findings, 10), expected);

            // Where no off-target reads were added, the values are those of REPCN and REPCI
            findings.genotype_with_offtarget_reads = findings.genotype.clone();
            let repcn_and_repci: Vec<&str> = allele_fields.split(':').skip(2).take(2).collect();
            assert_eq!(
                compute_offtarget_allele_fields(&findings, 10),
                repcn_and_repci.join(":")
            );
        }
        assert_eq!(
            compute_offtarget_allele_fields(&repeat_findings(&[], AlleleCount::One), 10),
            ".:."
        );
    }

    #[test]
    fn info_fields_describe_the_reference_repeat() {
        assert_eq!(
            compute_info_fields(&variant_spec(), "CAG"),
            "SVTYPE=STR;END=1030;REF=10;RL=30;RU=CAG;VARID=V;REPID=V"
        );
    }

    #[test]
    fn a_shorter_allele_cannot_follow_a_longer_one() {
        let allele = |size| AlleleFields {
            size,
            source: ReadType::Spanning,
            confidence_interval: NumericInterval {
                start: size,
                end: size,
            },
            spanning_read_count: 0,
            flanking_read_count: 0,
            repeat_read_count: 0,
        };
        let mut fields = VcfAlleleFields::new(10);
        fields.add_allele_info(allele(12)).unwrap();
        assert_eq!(
            fields.add_allele_info(allele(11)).unwrap_err().to_string(),
            "Allele of size 11 cannot follow allele of size 12"
        );
    }
}
