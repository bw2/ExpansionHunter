//! The writers of optimized-streaming mode, which add each locus's records as soon as the locus is genotyped (port of
//! `io/IterativeJsonWriter.{hh,cpp}` and `io/IterativeVcfWriter.{hh,cpp}`). Every analysis writes them to per-contig
//! temp files, which [`crate::output::streaming_output_merge`] joins into the final outputs. With `--resume` a writer can
//! continue a temp file that an interrupted run left, and reports the file's size after each locus.

use std::collections::BTreeSet;

use gqmodel::GenotypeQualityModel;
use serde_json::{json, Value};

use crate::core::contig_info::ReferenceContigInfo;
use crate::core::params::SampleParameters;
use crate::core::reference::FastaReference;
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::LocusSpecification;
use crate::output::json_format::{
    write_json_string, write_json_value, write_json_value_inlining_motif_counts,
};
use crate::output::json_writer::{
    build_locus_record, build_run_stats_record, build_skipped_record,
};
use crate::output::vcf_header::vcf_document_header;
use crate::output::vcf_writer::build_vcf_record_elements;
use crate::output::{OutputFile, TextOutput};
use crate::Result;

/// The text a JSON writer writes before its first record: the opening brace, SampleParameters and the start of
/// LocusResults. A per-contig temp file has no RunInfo; the merge adds the run's. Port of `jsonDocumentHeader`
/// (`io/IterativeJsonWriter.cpp:109-120`) without the RunInfo argument, which only the dropped single-file path used.
pub fn json_document_header(sample: &SampleParameters) -> String {
    let mut header = String::from("{\n  \"SampleParameters\": ");
    write_json_value(
        &mut header,
        &json!({"SampleId": sample.id, "Sex": sample.sex.to_string()}),
        2,
    );
    header.push_str(",\n  \"LocusResults\": {");
    header
}

/// Appends a locus's record, `"<LocusId>": <record>` on a new line, without the ", " that separates it from the record
/// before it. The record is laid out as `dump(2)` writes it with every line after the first indented by 4 more spaces,
/// except that the count objects of the motifs are on one line (see [`write_json_value_inlining_motif_counts`]).
pub fn write_json_record(text: &mut String, locus_id: &str, record: &Value) {
    text.push_str("\n    ");
    write_json_string(text, locus_id);
    text.push_str(": ");
    write_json_value_inlining_motif_counts(text, record, 4);
}

/// Writes the VCF records of every variant of the locus in order of start, then end, then VariantId (the VariantId tie
/// break is mirrored by oracle patch P3). When the record of one variant fails, those before it have
/// been written, as in C++. Port of `addRecord` and `addRecords` (`io/IterativeVcfWriter.cpp:116-162`).
pub fn write_vcf_records(
    out: &mut impl TextOutput,
    reference: &FastaReference,
    locus_spec: &LocusSpecification,
    locus_findings: &LocusFindings,
) -> Result<()> {
    // In VariantId order; the stable sort keeps it among variants with the same coordinates
    let mut variants = Vec::with_capacity(locus_findings.findings_for_each_variant.len());
    for (variant_id, findings) in &locus_findings.findings_for_each_variant {
        variants.push((locus_spec.get_variant_spec_by_id(variant_id)?, findings));
    }
    variants.sort_by_key(|(variant_spec, _)| {
        let region = variant_spec.reference_locus();
        (region.start, region.end)
    });
    for (variant_spec, findings) in variants {
        let elements = build_vcf_record_elements(
            reference,
            locus_spec,
            locus_findings.stats.depth(),
            variant_spec,
            findings,
        )?;
        let mut line = elements.join("\t");
        line.push('\n');
        out.write_text(&line)?;
    }
    Ok(())
}

/// How a writer opens its file: truncated, with a new document header, or appended to after the header and records that
/// an interrupted run left (`JsonOutputMode` / `VcfOutputMode`, `io/IterativeJsonWriter.hh:37-41`,
/// `io/IterativeVcfWriter.hh:43-47`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputMode {
    Truncate,
    /// `has_records`: whether the file already holds a JSON record, so that the next needs a separator
    AppendAfterHeader {
        has_records: bool,
    },
}

impl OutputMode {
    fn open(self, path: &str) -> Result<OutputFile> {
        match self {
            OutputMode::Truncate => OutputFile::create(path),
            OutputMode::AppendAfterHeader { .. } => OutputFile::append(path),
        }
    }
}

/// Writes the JSON records of the loci one at a time, in the order they are added (`IterativeJsonWriter`,
/// `io/IterativeJsonWriter.hh:56-89`). With a genotype-quality model, the repeat alleles get its predictions.
/// [`Self::close`] completes the document.
pub struct IterativeJsonWriter<'a> {
    contig_info: &'a ReferenceContigInfo,
    file: OutputFile,
    first_record: bool,
    copy_catalog_fields: bool,
    write_consensus_sequences: bool,
    quality_model: Option<&'a GenotypeQualityModel>,
    started_epoch: i64,
    /// The text of the record being written, a buffer reused from record to record
    record_text: String,
}

impl<'a> IterativeJsonWriter<'a> {
    /// Creates (or truncates) the file and writes the document header, or appends to what an interrupted run left
    /// (`io/IterativeJsonWriter.cpp:122-158`).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        sample: &SampleParameters,
        contig_info: &'a ReferenceContigInfo,
        output_file_path: &str,
        copy_catalog_fields: bool,
        write_consensus_sequences: bool,
        quality_model: Option<&'a GenotypeQualityModel>,
        started_epoch: i64,
        output_mode: OutputMode,
    ) -> Result<Self> {
        let mut file = output_mode.open(output_file_path)?;
        if output_mode == OutputMode::Truncate {
            file.write_text(&json_document_header(sample))?;
        }
        Ok(Self {
            contig_info,
            file,
            first_record: !matches!(
                output_mode,
                OutputMode::AppendAfterHeader { has_records: true }
            ),
            copy_catalog_fields,
            write_consensus_sequences,
            quality_model,
            started_epoch,
            record_text: String::new(),
        })
    }

    /// Writes a locus's record (see [`write_json_record`]) after a ", " separator unless it is the first record.
    fn write_record(&mut self, locus_id: &str, record: &Value) -> Result<()> {
        let text = &mut self.record_text;
        text.clear();
        text.push_str(if self.first_record { "" } else { ", " });
        write_json_record(text, locus_id, record);
        self.first_record = false;
        self.file.write_text(&self.record_text)
    }

    /// Adds a genotyped locus's record (`addRecord`, `io/IterativeJsonWriter.cpp:178-187`).
    pub fn add_record(
        &mut self,
        locus_spec: &LocusSpecification,
        locus_findings: &LocusFindings,
    ) -> Result<()> {
        let record = build_locus_record(
            self.contig_info,
            locus_spec,
            locus_findings,
            self.copy_catalog_fields,
            self.write_consensus_sequences,
            self.quality_model,
        )?;
        self.write_record(locus_spec.locus_id(), &record)
    }

    /// Adds the record of a locus that was not genotyped (see [`build_skipped_record`]).
    pub fn add_skipped_record(&mut self, locus_id: &str, reason: &str) -> Result<()> {
        self.write_record(locus_id, &build_skipped_record(locus_id, reason))
    }

    /// Writes the records added so far through to the file and returns its size (`flushAndGetFileSize`,
    /// `io/IterativeJsonWriter.cpp:203-212`).
    pub fn flush_and_get_file_size(&mut self) -> Result<u64> {
        self.file.flush_and_get_file_size()
    }

    /// Closes LocusResults, appends RunStats and closes the document; fails if any of the writing failed
    /// (`close`, `io/IterativeJsonWriter.cpp:214-251`).
    pub fn close(mut self) -> Result<()> {
        let mut text = String::from("\n  },\n  \"RunStats\": ");
        write_json_value(&mut text, &build_run_stats_record(self.started_epoch), 2);
        text.push_str("\n}\n");
        self.file.write_text(&text)?;
        self.file.finish()
    }
}

/// Writes the VCF records of the loci one locus at a time (`IterativeVcfWriter`,
/// `io/IterativeVcfWriter.hh:84-118`). [`Self::close`] completes the file.
pub struct IterativeVcfWriter {
    file: OutputFile,
}

impl IterativeVcfWriter {
    /// Creates (or truncates) the file and writes the header, which declares `header_contigs`, or appends to what an
    /// interrupted run left (`io/IterativeVcfWriter.cpp:88-114`).
    pub fn new(
        sample_id: &str,
        contig_info: &ReferenceContigInfo,
        header_contigs: &BTreeSet<i32>,
        output_file_path: &str,
        output_mode: OutputMode,
    ) -> Result<Self> {
        let mut file = output_mode.open(output_file_path)?;
        if output_mode == OutputMode::Truncate {
            file.write_text(&vcf_document_header(sample_id, contig_info, header_contigs))?;
        }
        Ok(Self { file })
    }

    /// Writes the records added so far through to the file and returns its size (`flushAndGetFileSize`,
    /// `io/IterativeVcfWriter.cpp:165-174`).
    pub fn flush_and_get_file_size(&mut self) -> Result<u64> {
        self.file.flush_and_get_file_size()
    }

    /// Writes the records of every variant of the locus (see [`write_vcf_records`]).
    pub fn add_records(
        &mut self,
        reference: &FastaReference,
        locus_spec: &LocusSpecification,
        locus_findings: &LocusFindings,
    ) -> Result<()> {
        write_vcf_records(&mut self.file, reference, locus_spec, locus_findings)
    }

    /// Completes the file; fails if any of the writing failed (`close`, `io/IterativeVcfWriter.cpp:174-195`).
    pub fn close(self) -> Result<()> {
        self.file.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::common::Sex;
    use crate::util::temp_dir::TempDir;

    #[test]
    fn records_are_separated_and_the_document_is_completed() {
        let dir = TempDir::new();
        let path = dir.path("out.json");
        let sample = SampleParameters {
            id: "s1".to_string(),
            sex: Sex::Female,
        };
        let contig_info = ReferenceContigInfo::new(Vec::new());
        let mut writer = IterativeJsonWriter::new(
            &sample,
            &contig_info,
            &path,
            false,
            true,
            None,
            0,
            OutputMode::Truncate,
        )
        .unwrap();
        writer
            .add_skipped_record("L1", "unexpected_error_during_genotyping")
            .unwrap();
        writer.add_skipped_record("L2", "only_quick").unwrap();
        writer.close().unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let expected_start = "{\n  \"SampleParameters\": {\n    \"SampleId\": \"s1\",\n    \"Sex\": \"Female\"\n  },\n  \
             \"LocusResults\": {\n    \"L1\": {\n      \"LocusId\": \"L1\",\n      \
             \"LocusSkippedReason\": \"unexpected_error_during_genotyping\"\n    }, \n    \"L2\": {\n      \"LocusId\": \"L2\",\n      \
             \"LocusSkippedReason\": \"only_quick\"\n    }\n  },\n  \
             \"RunStats\": {\n    \"Completed\": ";
        assert!(text.starts_with(expected_start), "{text}");
        assert!(text.ends_with("\n  }\n}\n"));
    }
}
