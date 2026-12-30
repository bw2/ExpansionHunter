//! `ResumeTest.cpp`: the processed-loci list, cutting the temp files back, the run signature, and the writers' append
//! mode and file sizes. Each test works in a directory of its own, since the tests run in parallel.

use super::*;
use crate::catalog::loading::load_locus_descriptions;
use crate::core::common::Sex;
use crate::core::params::{HeuristicParameters, InputPaths};
use crate::output::iterative_writers::{IterativeJsonWriter, IterativeVcfWriter, OutputMode};
use crate::output::test_support::make_locus;
use crate::util::temp_dir::TempDir;

const SIGNATURE: &str = r#"{"Catalog":"catalog.json","SampleId":"sample"}"#;

/// The four loci of most tests: two on contig 0, one each on contigs 1 and 2
fn make_catalog() -> Vec<LocusDescription> {
    vec![
        make_locus("L1", 0, 1000),
        make_locus("L2", 0, 5000),
        make_locus("L3", 1, 2000),
        make_locus("L4", 2, 3000),
    ]
}

/// A JSON record shaped like those the JSON writer writes
fn json_record_for(locus_id: &str) -> String {
    format!("\n    \"{locus_id}\": {{\n      \"LocusId\": \"{locus_id}\",\n      \"Coverage\": 30.0\n    }}")
}

/// A VCF line shaped like the one the VCF writer writes for the locus's variant
fn vcf_line_for(locus_id: &str) -> String {
    format!("chr\t100\t.\tA\t.\t.\tPASS\tEND=130;VARID={locus_id};REPID={locus_id}\tGT\t0/0\n")
}

fn read_file(path: &str) -> String {
    std::fs::read_to_string(path).unwrap_or_default()
}

fn append_to_file(path: &str, text: &str) {
    let mut file = OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
        .unwrap();
    file.write_all(text.as_bytes()).unwrap();
}

fn read_lines(path: &str) -> Vec<String> {
    read_file(path).lines().map(str::to_string).collect()
}

fn set_file_size(path: &str, size: usize) {
    OpenOptions::new()
        .write(true)
        .open(path)
        .unwrap()
        .set_len(size as u64)
        .unwrap();
}

/// A directory of the test's own, kept until the test ends, and the files' prefix in it
struct ResumeTest {
    _dir: TempDir,
    prefix: String,
    sample: SampleParameters,
    contig_info: ReferenceContigInfo,
}

impl ResumeTest {
    fn new() -> Self {
        let dir = TempDir::new();
        Self {
            prefix: dir.path("ResumeTest_tmp"),
            _dir: dir,
            sample: SampleParameters {
                id: "sample".to_string(),
                sex: Sex::Female,
            },
            contig_info: ReferenceContigInfo::new(vec![
                ("chr1".to_string(), 10000),
                ("chr2".to_string(), 10000),
                ("chr3".to_string(), 10000),
            ]),
        }
    }

    fn json_path(&self, contig_index: i32) -> String {
        contig_temp_json_path(&self.prefix, contig_index)
    }

    fn vcf_path(&self, contig_index: i32) -> String {
        contig_temp_vcf_path(&self.prefix, contig_index)
    }

    fn list_path(&self) -> String {
        processed_loci_path(&self.prefix)
    }

    fn json_header(&self) -> String {
        json_document_header(&self.sample)
    }

    fn vcf_header(&self) -> String {
        vcf_document_header(
            &self.sample.id,
            &self.contig_info,
            &contigs_with_loci(&make_catalog()),
        )
    }

    fn writer(&self, append: bool) -> ResumeCheckpointWriter {
        ResumeCheckpointWriter::new(&self.prefix, SIGNATURE, append, 0).unwrap()
    }

    /// Appends a locus's output to its contig's temp files as the writers do (a new file starts with the headers, and
    /// every JSON record but the first follows ", "), then lists the locus with the files' new sizes
    fn finish_locus(
        &self,
        writer: &ResumeCheckpointWriter,
        locus_id: &str,
        contig_index: i32,
        writes_record: bool,
    ) {
        let (json_path, vcf_path) = (self.json_path(contig_index), self.vcf_path(contig_index));
        if !std::path::Path::new(&json_path).exists() {
            append_to_file(&json_path, &self.json_header());
            append_to_file(&vcf_path, &self.vcf_header());
        }
        if writes_record {
            let first_record = read_file(&json_path) == self.json_header();
            append_to_file(
                &json_path,
                &format!(
                    "{}{}",
                    if first_record { "" } else { ", " },
                    json_record_for(locus_id)
                ),
            );
            append_to_file(&vcf_path, &vcf_line_for(locus_id));
        }
        writer
            .record_locus(
                locus_id,
                std::fs::metadata(&json_path).unwrap().len(),
                std::fs::metadata(&vcf_path).unwrap().len(),
            )
            .unwrap();
    }

    /// Lists L1 and L2 (contig 0) and L3 (contig 1) as finished, as an interrupted run leaves them
    fn finish_three_loci(&self) {
        let writer = self.writer(false);
        self.finish_locus(&writer, "L1", 0, true);
        self.finish_locus(&writer, "L2", 0, true);
        self.finish_locus(&writer, "L3", 1, true);
    }

    fn load_checkpoint_from(
        &self,
        catalog: &[LocusDescription],
    ) -> std::result::Result<ResumeLoadResult, CheckpointError> {
        load_resume_checkpoint(&self.prefix, &self.sample, &self.contig_info, catalog)
    }

    fn load_checkpoint(&self) -> std::result::Result<ResumeLoadResult, CheckpointError> {
        self.load_checkpoint_from(&make_catalog())
    }
}

fn ids(names: &[&str]) -> BTreeSet<String> {
    names.iter().map(|name| name.to_string()).collect()
}

fn is_corrupt<T>(result: std::result::Result<T, CheckpointError>) -> bool {
    matches!(result, Err(CheckpointError::Corrupt(_)))
}

#[test]
fn paths_are_derived_from_the_output_prefix() {
    assert_eq!(processed_loci_path("out"), "out.processed_loci.txt");
    assert_eq!(contig_temp_json_path("out", 3), "out.contig3.json");
    assert_eq!(contig_temp_vcf_path("out", 3), "out.contig3.vcf");
}

#[test]
fn the_list_is_what_marks_a_checkpoint() {
    let test = ResumeTest::new();
    assert!(!resume_checkpoint_exists(&test.prefix));
    let _writer = test.writer(false);
    assert!(resume_checkpoint_exists(&test.prefix));
}

#[test]
fn all_finished_loci_are_recovered() {
    let test = ResumeTest::new();
    test.finish_three_loci();
    let (contig0_json, contig0_vcf) = (read_file(&test.json_path(0)), read_file(&test.vcf_path(0)));

    let loaded = test.load_checkpoint().unwrap();

    assert_eq!(loaded.done_locus_ids, ids(&["L1", "L2", "L3"]));
    // Contigs 0 (L1, L2) and 1 (L3) have finished loci; contig 2 (L4) has none
    assert_eq!(loaded.resumed_contigs.len(), 2);
    assert!(loaded.resumed_contigs[&0].has_json_records);
    assert!(loaded.resumed_contigs[&1].has_json_records);
    // Nothing followed the last finished locus, so nothing is cut off
    assert_eq!(read_file(&test.json_path(0)), contig0_json);
    assert_eq!(read_file(&test.vcf_path(0)), contig0_vcf);
}

#[test]
fn temp_files_are_cut_back_to_the_last_finished_locus() {
    let test = ResumeTest::new();
    test.finish_three_loci();
    let expected_json = format!(
        "{}{}, {}",
        test.json_header(),
        json_record_for("L1"),
        json_record_for("L2")
    );
    let expected_vcf = format!(
        "{}{}{}",
        test.vcf_header(),
        vcf_line_for("L1"),
        vcf_line_for("L2")
    );

    // What a kill part way through the next locus leaves: half a record in each file
    append_to_file(&test.json_path(0), ", \n    \"L9\": {\n      \"LocusId\": ");
    append_to_file(&test.vcf_path(0), "chr\t500\t.\tA");

    test.load_checkpoint().unwrap();

    assert_eq!(read_file(&test.json_path(0)), expected_json);
    assert_eq!(read_file(&test.vcf_path(0)), expected_vcf);
}

#[test]
fn a_locus_that_wrote_nothing_is_still_finished() {
    let test = ResumeTest::new();
    {
        let writer = test.writer(false);
        test.finish_locus(&writer, "L1", 0, false); // e.g. dropped by --skip-hom-ref
        test.finish_locus(&writer, "L3", 1, true);
    }

    let loaded = test.load_checkpoint().unwrap();

    assert_eq!(loaded.done_locus_ids, ids(&["L1", "L3"]));
    // Contig 0 is resumed, but its JSON temp file holds only the header, so the next record needs no separator
    assert!(!loaded.resumed_contigs[&0].has_json_records);
    assert_eq!(read_file(&test.json_path(0)), test.json_header());
}

#[test]
fn loci_whose_output_is_not_on_disk_are_redone_from_there_on_their_contig_only() {
    let test = ResumeTest::new();
    test.finish_three_loci();
    // A machine crash can lose bytes the list already counts: here contig 0 loses L2's record
    let contig0_json_after_l1 = format!("{}{}", test.json_header(), json_record_for("L1"));
    set_file_size(&test.json_path(0), contig0_json_after_l1.len());

    let loaded = test.load_checkpoint().unwrap();

    // L2 is redone; L3 is on another contig and unaffected
    assert_eq!(loaded.done_locus_ids, ids(&["L1", "L3"]));
    assert_eq!(read_file(&test.json_path(0)), contig0_json_after_l1);
    assert_eq!(
        read_file(&test.vcf_path(0)),
        format!("{}{}", test.vcf_header(), vcf_line_for("L1"))
    );

    // The list no longer names L2, so a later resume cannot count it as finished either
    let lines = read_lines(&test.list_path());
    assert_eq!(lines.len(), 3);
    assert!(lines[1].starts_with("L1\t"));
    assert!(lines[2].starts_with("L3\t"));
}

#[test]
fn a_missing_temp_file_means_its_contig_is_redone() {
    let test = ResumeTest::new();
    test.finish_three_loci();
    std::fs::remove_file(test.json_path(0)).unwrap();

    let loaded = test.load_checkpoint().unwrap();

    assert_eq!(loaded.done_locus_ids, ids(&["L3"]));
    assert!(!loaded.resumed_contigs.contains_key(&0));
}

#[test]
fn a_partly_written_last_list_line_is_ignored() {
    let test = ResumeTest::new();
    test.finish_three_loci();
    append_to_file(&test.list_path(), "L4\t12"); // killed before the line was complete

    let loaded = test.load_checkpoint().unwrap();

    assert_eq!(loaded.done_locus_ids, ids(&["L1", "L2", "L3"]));
    // Rewritten without it, so the resumed run's first line is not glued onto the fragment
    let list = read_file(&test.list_path());
    assert!(!list.contains("L4"));
    assert!(list.ends_with('\n'));
}

#[test]
fn a_malformed_list_line_is_rejected_as_corrupt() {
    let test = ResumeTest::new();
    test.finish_three_loci();
    append_to_file(&test.list_path(), "L4\tnot-a-size\t12\n");

    assert!(is_corrupt(test.load_checkpoint()));
}

#[test]
fn a_list_without_a_signature_line_is_rejected_as_corrupt() {
    let test = ResumeTest::new();
    append_to_file(&test.list_path(), "L1\t100\t200\n");

    assert!(is_corrupt(read_checkpoint_run_signature(&test.prefix)));
    assert!(is_corrupt(test.load_checkpoint()));
}

#[test]
fn a_locus_missing_from_the_catalog_is_rejected() {
    let test = ResumeTest::new();
    test.finish_three_loci();
    let mut catalog = make_catalog();
    catalog.remove(1); // L2

    // A checkpoint from a different run must be reported, not discarded as corrupt
    assert!(matches!(
        test.load_checkpoint_from(&catalog),
        Err(CheckpointError::Fatal(_))
    ));
}

#[test]
fn a_resumed_list_can_be_appended_to_and_resumed_again() {
    let test = ResumeTest::new();
    test.finish_three_loci();
    test.load_checkpoint().unwrap();
    {
        let writer = test.writer(true);
        test.finish_locus(&writer, "L4", 2, true);
    }

    let loaded = test.load_checkpoint().unwrap();

    assert_eq!(loaded.done_locus_ids, ids(&["L1", "L2", "L3", "L4"]));
    assert_eq!(read_lines(&test.list_path()).len(), 5);
}

#[test]
fn run_signature_mismatches_are_described() {
    let describe =
        |expected: &str, found: &str| describe_signature_mismatch(expected, found).unwrap();
    assert_eq!(
        describe(
            r#"{"Catalog":"a","Threads":2}"#,
            r#"{"Catalog":"a","Threads":2}"#
        ),
        ""
    );

    let changed_value = describe(r#"{"Catalog":"a"}"#, r#"{"Catalog":"b"}"#);
    assert!(changed_value.contains("Catalog"));
    assert!(changed_value.contains("\"b\""));
    assert_eq!(
        changed_value,
        r#"Catalog: checkpoint has "b", this run has "a""#
    );

    assert!(describe(r#"{"A":1,"B":2}"#, r#"{"A":1}"#).contains('B'));
    assert!(describe(r#"{"A":1}"#, r#"{"A":1,"B":2}"#).contains('B'));
}

#[test]
fn an_unreadable_run_signature_is_rejected_as_corrupt() {
    // Corrupt rather than a different run's, so the caller starts over instead of stopping with an error
    for found in [r#"{"Catalog":"#, "not json", "[1, 2]", "null"] {
        assert!(
            is_corrupt(describe_signature_mismatch(SIGNATURE, found)),
            "{found}"
        );
    }
}

#[test]
fn the_run_signature_survives_repeated_resumes() {
    let test = ResumeTest::new();
    test.finish_three_loci();
    for _ in 0..3 {
        test.load_checkpoint().unwrap();
        assert_eq!(
            read_checkpoint_run_signature(&test.prefix).unwrap(),
            SIGNATURE
        );
    }
}

#[test]
fn an_oversized_run_signature_is_still_readable() {
    // The signature quotes options verbatim, so a long --locus list makes it very long
    let test = ResumeTest::new();
    let signature = json!({"Catalog": "catalog.json", "Locus": "x".repeat(200 * 1024)}).to_string();
    {
        let writer = ResumeCheckpointWriter::new(&test.prefix, &signature, false, 0).unwrap();
        test.finish_locus(&writer, "L1", 0, true);
    }

    assert_eq!(
        describe_signature_mismatch(
            &signature,
            &read_checkpoint_run_signature(&test.prefix).unwrap()
        )
        .unwrap(),
        ""
    );
}

#[test]
fn a_multi_line_run_signature_is_refused() {
    let test = ResumeTest::new();
    assert!(ResumeCheckpointWriter::new(&test.prefix, "{\n}", false, 0).is_err());
}

#[test]
fn writers_report_their_file_size_after_flushing() {
    let test = ResumeTest::new();
    let (json_path, vcf_path) = (test.json_path(0), test.vcf_path(0));
    let header_contigs = contigs_with_loci(&make_catalog());
    let json_size_after_l1 = {
        let mut json_writer = IterativeJsonWriter::new(
            &test.sample,
            &test.contig_info,
            &json_path,
            false,
            true,
            None,
            0,
            OutputMode::Truncate,
        )
        .unwrap();
        let mut vcf_writer = IterativeVcfWriter::new(
            &test.sample.id,
            &test.contig_info,
            &header_contigs,
            &vcf_path,
            OutputMode::Truncate,
        )
        .unwrap();
        assert_eq!(
            json_writer.flush_and_get_file_size().unwrap(),
            test.json_header().len() as u64
        );
        assert_eq!(
            vcf_writer.flush_and_get_file_size().unwrap(),
            test.vcf_header().len() as u64
        );

        json_writer
            .add_skipped_record("L1", "unexpected_error_during_genotyping")
            .unwrap();
        let size = json_writer.flush_and_get_file_size().unwrap();
        assert_eq!(size, read_file(&json_path).len() as u64);
        assert!(size > test.json_header().len() as u64);
        json_writer.close().unwrap();
        vcf_writer.close().unwrap();
        size
    };

    // Reopened in append mode, as a resumed run reopens a temp file it cut back: before anything new is written, the
    // size counts what the file already holds
    set_file_size(&json_path, json_size_after_l1 as usize);
    let mut json_writer = IterativeJsonWriter::new(
        &test.sample,
        &test.contig_info,
        &json_path,
        false,
        true,
        None,
        0,
        OutputMode::AppendAfterHeader { has_records: true },
    )
    .unwrap();
    let mut vcf_writer = IterativeVcfWriter::new(
        &test.sample.id,
        &test.contig_info,
        &header_contigs,
        &vcf_path,
        OutputMode::AppendAfterHeader { has_records: false },
    )
    .unwrap();
    assert_eq!(
        json_writer.flush_and_get_file_size().unwrap(),
        json_size_after_l1
    );
    assert_eq!(
        vcf_writer.flush_and_get_file_size().unwrap(),
        test.vcf_header().len() as u64
    );

    json_writer
        .add_skipped_record("L2", "unexpected_error_during_genotyping")
        .unwrap();
    assert_eq!(
        json_writer.flush_and_get_file_size().unwrap(),
        read_file(&json_path).len() as u64
    );
    assert!(read_file(&json_path).contains("}, \n    \"L2\""));
}

#[test]
fn completed_loci_are_removed_from_the_catalog() {
    let mut catalog = make_catalog();
    remove_completed_loci(&mut catalog, &ids(&["L2", "L4"]));
    let locus_ids: Vec<&str> = catalog.iter().map(LocusDescription::locus_id).collect();
    assert_eq!(locus_ids, ["L1", "L3"]);
}

#[test]
fn removing_completed_loci_from_an_empty_finished_set_changes_nothing() {
    let mut catalog = make_catalog();
    remove_completed_loci(&mut catalog, &BTreeSet::new());
    assert_eq!(catalog.len(), 4);
}

#[test]
fn iterative_json_writer_escapes_special_characters_in_locus_id() {
    let test = ResumeTest::new();
    let json_path = test.json_path(0);
    let tricky_id = "L1\"quote\\slash";
    let mut json_writer = IterativeJsonWriter::new(
        &test.sample,
        &test.contig_info,
        &json_path,
        false,
        true,
        None,
        0,
        OutputMode::Truncate,
    )
    .unwrap();
    json_writer.add_skipped_record(tricky_id, "reason").unwrap();
    json_writer.close().unwrap();
    let parsed: Value = serde_json::from_str(&read_file(&json_path)).unwrap();
    assert_eq!(parsed["LocusResults"][tricky_id]["LocusId"], tricky_id);
}

#[test]
fn catalog_loading_rejects_duplicate_locus_ids() {
    let test = ResumeTest::new();
    let catalog_path = format!("{}_dup_catalog.json", test.prefix);
    std::fs::write(
        &catalog_path,
        r#"[
            {"LocusId": "DUP1", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:1000-1030", "VariantType": "Repeat"},
            {"LocusId": "DUP1", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:2000-2030", "VariantType": "Repeat"}
        ]"#,
    )
    .unwrap();
    let heuristics = HeuristicParameters::new(1000, 0.5);
    assert_eq!(heuristics.min_locus_coverage, 0.5);
    let params = ProgramParameters {
        input_paths: InputPaths {
            hts_file: "reads.bam".to_string(),
            reference: "ref.fa".to_string(),
            catalog: catalog_path,
            hts_index_file: String::new(),
        },
        heuristics,
        analysis_mode: crate::core::params::AnalysisMode::OptimizedStreaming,
        ..ProgramParameters::default()
    };
    assert!(load_locus_descriptions(&params, &test.contig_info).is_err());
}

// Rust-only tests

#[test]
fn the_run_signature_lists_the_options_that_change_the_output() {
    let mut params = ProgramParameters {
        sample: SampleParameters {
            id: "s1".to_string(),
            sex: Sex::Male,
        },
        ..ProgramParameters::default()
    };
    params.input_paths.catalog = "/nonexistent/catalog.json".to_string();
    let signature = build_run_signature(&params, Some("model-v1"));
    assert!(!signature.contains('\n'));
    let value: Value = serde_json::from_str(&signature).unwrap();
    assert_eq!(value["SampleId"], "s1");
    assert_eq!(value["Sex"], "Male");
    assert_eq!(value["CatalogSize"], "unknown");
    assert_eq!(value["AnalysisMode"], "seeking");
    assert_eq!(value["MinLocusCoverage"], 4.0);
    assert_eq!(value["GenotypeQualityModelVersion"], "model-v1");
    assert_eq!(value["MaxLocusWidthInReadLengths"], 2.0);
    assert_eq!(value.as_object().unwrap().len(), 34);
    // --threads and -z (which adds .gz to the output paths) may change between an interrupted run and its resume
    let mut other_params = params.clone();
    other_params.thread_count = 8;
    other_params.output_paths.vcf = "out.vcf.gz".to_string();
    other_params.output_paths.json = "out.json.gz".to_string();
    assert_eq!(
        describe_signature_mismatch(
            &signature,
            &build_run_signature(&other_params, Some("model-v1"))
        )
        .unwrap(),
        ""
    );
    other_params.skip_hom_ref = true;
    assert_eq!(
        describe_signature_mismatch(
            &signature,
            &build_run_signature(&other_params, Some("model-v1"))
        )
        .unwrap(),
        "SkipHomRef: checkpoint has true, this run has false"
    );
}

#[test]
fn list_sizes_are_parsed_like_stoull_of_the_whole_field() {
    assert_eq!(parse_whole_unsigned("12"), Some(12));
    assert_eq!(parse_whole_unsigned(" +12"), Some(12));
    assert_eq!(parse_whole_unsigned("-1"), Some(u64::MAX));
    assert_eq!(parse_whole_unsigned("18446744073709551615"), Some(u64::MAX));
    for text in [
        "",
        " ",
        "12 ",
        "1x",
        "0x10",
        "18446744073709551616",
        "+",
        "1\t2",
    ] {
        assert_eq!(parse_whole_unsigned(text), None, "{text:?}");
    }
}
