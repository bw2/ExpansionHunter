//! `--resume`: an interrupted optimized-streaming run picks up where it left off (port of `io/ResumeCheckpoint.{hh,cpp}`).
//!
//! Optimized-streaming mode genotypes into per-contig temp files (`<prefix>.contig<N>.json` / `.vcf`). With `--resume`
//! it flushes them after every locus, keeps them when the run fails, and keeps one more file beside them,
//! `<prefix>.processed_loci.txt`. Its first line is `#` followed by the run signature ([`build_run_signature`]). Every
//! other line is `<LocusId>\t<jsonFileSize>\t<vcfFileSize>`: a finished locus, followed by the sizes in bytes of its
//! contig's JSON and VCF temp files right after that locus's output was flushed to them. A line is appended only after
//! that flush, so a killed process always leaves the listed bytes on disk. Loci that wrote nothing (dropped by
//! `--skip-hom-ref` / `--skip-missing-genotypes`, or failed) are listed too, so a resume does not genotype them again.
//!
//! On resume each contig's temp files are cut back to the sizes listed for its last finished locus, which also drops a
//! record the interrupted run was part way through writing, and the genotyping writers append from there. The final
//! output comes from the same end-of-run merge as a run without `--resume`, so it is the same.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, Write};
use std::sync::Mutex;

use serde_json::{json, Value};

use crate::catalog::locus_description::LocusDescription;
use crate::core::contig_info::ReferenceContigInfo;
use crate::core::params::{ProgramParameters, SampleParameters, SortCatalogBy};
use crate::output::iterative_writers::json_document_header;
use crate::output::vcf_header::{contigs_with_loci, vcf_document_header};
use crate::output::{os_error_text, write_error};
use crate::util::strings::add_commas_at_thousands;
use crate::{Error, Result, COMMIT_SHA};

/// Why a checkpoint cannot be resumed: it cannot be parsed at all (the run warns and starts from the beginning), or it
/// parses but does not belong to this run, or a file operation failed (the run stops rather than silently discard an
/// interrupted run's work). `ResumeCheckpointCorruptError` and `std::runtime_error` in C++
/// (`io/ResumeCheckpoint.hh:57-69`).
#[derive(Debug, Clone, PartialEq)]
pub enum CheckpointError {
    Corrupt(String),
    Fatal(Error),
}

impl From<Error> for CheckpointError {
    fn from(error: Error) -> Self {
        CheckpointError::Fatal(error)
    }
}

/// `<output_prefix>.processed_loci.txt` (`processedLociPath`, `io/ResumeCheckpoint.cpp:181-184`)
pub fn processed_loci_path(output_prefix: &str) -> String {
    format!("{output_prefix}.processed_loci.txt")
}

/// The per-contig JSON temp file (`contigTempJsonPath`, `io/ResumeCheckpoint.cpp:186-189`)
pub fn contig_temp_json_path(output_prefix: &str, contig_index: i32) -> String {
    format!("{output_prefix}.contig{contig_index}.json")
}

/// The per-contig VCF temp file (`contigTempVcfPath`, `io/ResumeCheckpoint.cpp:191-194`)
pub fn contig_temp_vcf_path(output_prefix: &str, contig_index: i32) -> String {
    format!("{output_prefix}.contig{contig_index}.vcf")
}

/// Whether an interrupted run left a processed-loci list for this output prefix (`resumeCheckpointExists`,
/// `io/ResumeCheckpoint.cpp:196`).
pub fn resume_checkpoint_exists(output_prefix: &str) -> bool {
    std::path::Path::new(&processed_loci_path(output_prefix)).exists()
}

/// The catalog file's size, which tells that it changed between an interrupted run and its resume, or "unknown"; not
/// its modification time, which changes whenever a pipeline localizes the catalog afresh (`catalogStamp`,
/// `io/ResumeCheckpoint.cpp:157-166`).
fn catalog_stamp(path: &str) -> String {
    std::fs::metadata(path).map_or_else(
        |_| "unknown".to_string(),
        |metadata| metadata.len().to_string(),
    )
}

/// `sortCatalogByToString` (`io/ResumeCheckpoint.cpp:168-177`)
fn sort_catalog_by_to_string(sort_catalog_by: SortCatalogBy) -> &'static str {
    match sort_catalog_by {
        SortCatalogBy::Position => "position",
        SortCatalogBy::LocusId => "id",
        SortCatalogBy::None => "none",
    }
}

/// A one-line JSON object, with sorted keys, of every parameter that has to match for a checkpoint to be resumable: the
/// sample, the analysis mode, the build, the catalog, and each option that changes which loci are emitted or what is
/// written for them. `--threads` and `-z` are left out: the temp files are per contig and uncompressed, so either may
/// change between the two runs. `genotype_quality_model_version` is the version of the genotype-quality model the run
/// uses, as RunInfo reports it (none, with quality metrics off: the field is empty). Port of `buildRunSignature`
/// (`io/ResumeCheckpoint.cpp:198-237`); the build is the port's commit, so a C++ checkpoint is rejected.
pub fn build_run_signature(
    params: &ProgramParameters,
    genotype_quality_model_version: Option<&str>,
) -> String {
    // The fixed `qualityCutoffForGoodBaseCall` and the DAG aligner's `AlignerType` value
    const QUALITY_CUTOFF_FOR_GOOD_BASE_CALL: i32 = 20;
    const DAG_ALIGNER_TYPE: i32 = 1;
    json!({
        "Commit": COMMIT_SHA,
        "SampleId": params.sample.id,
        "Sex": params.sample.sex.to_string(),
        "AnalysisMode": params.analysis_mode.to_string(),
        "Reads": params.input_paths.hts_file,
        "Reference": params.input_paths.reference,
        "Catalog": params.input_paths.catalog,
        "CatalogSize": catalog_stamp(&params.input_paths.catalog),
        "SortCatalogBy": sort_catalog_by_to_string(params.sort_catalog_by),
        "Locus": params.locus,
        "Region": params.region,
        "StartWith": params.start_with,
        "NLoci": params.n_loci,
        "MaxLocusWidthInReadLengths": params.max_locus_width_in_read_lengths,
        "SkipHomRef": params.skip_hom_ref,
        "SkipMissingGenotypes": params.skip_missing_genotypes,
        "GenotypingApproach": params.genotyping_approach.to_string(),
        "MaxDepth": params.max_depth,
        "QualityMetrics": params.enable_allele_quality_metrics,
        "ConsensusSequences": params.enable_consensus_sequences,
        "CompressedReadViz": params.enable_compressed_read_viz,
        "CopyCatalogFields": params.copy_catalog_fields,
        "PlotAll": params.plot_all,
        "DisableAllPlots": params.disable_all_plots,
        "DiscoverOfftargetRegions": params.discover_offtarget_regions,
        "DisableOfftargetDiscovery": params.disable_offtarget_discovery,
        "RegionExtensionLength": params.heuristics.region_extension_length,
        "MinLocusCoverage": params.heuristics.min_locus_coverage,
        "QualityCutoffForGoodBaseCall": QUALITY_CUTOFF_FOR_GOOD_BASE_CALL,
        "AlignerType": DAG_ALIGNER_TYPE,
        "OutputGenotypeTiming": params.output_genotype_timing,
        "MotifComposition": params.motif_composition_mode.to_string(),
        "FlankingVariants": params.enable_flanking_variants,
        "GenotypeQualityModelVersion": genotype_quality_model_version.unwrap_or_default(),
    })
    .to_string()
}

/// The first field that differs between two signatures, described for the user, or an empty string when they match.
/// Fails as corrupt when `found` is not a JSON object. Port of `describeSignatureMismatch`
/// (`io/ResumeCheckpoint.cpp:239-277`).
pub fn describe_signature_mismatch(
    expected: &str,
    found: &str,
) -> std::result::Result<String, CheckpointError> {
    let corrupt = |message: &str| CheckpointError::Corrupt(message.to_string());
    let expected: Value = serde_json::from_str(expected)
        .map_err(|error| CheckpointError::Fatal(Error::msg(error.to_string())))?;
    let found: Value = serde_json::from_str(found)
        .map_err(|_| corrupt("the checkpoint's run signature could not be parsed"))?;
    // Every signature is an object, so anything else was not written by a run at all
    let Some(found) = found.as_object() else {
        return Err(corrupt(
            "the checkpoint's run signature is not a JSON object",
        ));
    };
    let expected = expected.as_object().cloned().unwrap_or_default();
    for (key, value) in &expected {
        match found.get(key) {
            None => return Ok(format!("{key} is missing from the checkpoint")),
            Some(found_value) if found_value != value => {
                return Ok(format!(
                    "{key}: checkpoint has {found_value}, this run has {value}"
                ))
            }
            Some(_) => {}
        }
    }
    Ok(found
        .keys()
        .find(|key| !expected.contains_key(*key))
        .map(|key| format!("{key} is in the checkpoint but not in this run"))
        .unwrap_or_default())
}

/// Reads a line ending in a newline, without it; None at the end of the file or for a last line without a newline
/// (`std::getline` followed by an `eof()` check).
fn read_complete_line(reader: &mut impl BufRead) -> std::io::Result<Option<String>> {
    let mut line = Vec::new();
    reader.read_until(b'\n', &mut line)?;
    if line.last() != Some(&b'\n') {
        return Ok(None);
    }
    line.pop();
    Ok(Some(String::from_utf8_lossy(&line).into_owned()))
}

/// The run signature on the first line, which must be `#` and the signature followed by a newline
/// (`readSignatureLine`, `io/ResumeCheckpoint.cpp:79-89`).
fn read_signature_line(
    reader: &mut impl BufRead,
    path: &str,
) -> std::result::Result<String, CheckpointError> {
    match read_complete_line(reader) {
        Ok(Some(line)) if line.starts_with('#') => Ok(line[1..].to_string()),
        _ => Err(CheckpointError::Corrupt(format!(
            "no run signature on the first line of {path}"
        ))),
    }
}

/// `std::stoull` of a whole field: leading whitespace, an optional sign (a minus negates modulo 2^64) and at least one
/// digit, with nothing after them; None if that is not the whole field or it is out of range.
fn parse_whole_unsigned(text: &str) -> Option<u64> {
    let unsigned = text.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
    let (negative, digits) = match unsigned.as_bytes().first() {
        Some(b'-') => (true, &unsigned[1..]),
        Some(b'+') => (false, &unsigned[1..]),
        _ => (false, unsigned),
    };
    if digits.is_empty() || !digits.bytes().all(|byte| byte.is_ascii_digit()) {
        return None;
    }
    let value: u64 = digits.parse().ok()?;
    Some(if negative {
        value.wrapping_neg()
    } else {
        value
    })
}

/// One processed-loci entry: a finished locus and the sizes of its contig's temp files after its output was flushed
/// (`ProcessedLocus`, `io/ResumeCheckpoint.cpp:57-62`).
#[derive(Debug, Clone, PartialEq, Eq)]
struct ProcessedLocus {
    locus_id: String,
    json_file_size: u64,
    vcf_file_size: u64,
}

/// `formatProcessedLocusLine` (`io/ResumeCheckpoint.cpp:72-75`)
fn format_processed_locus_line(locus_id: &str, json_file_size: u64, vcf_file_size: u64) -> String {
    format!("{locus_id}\t{json_file_size}\t{vcf_file_size}\n")
}

/// The run signature and the finished loci of a processed-loci list; a last line without a newline (the interrupted
/// run was killed while writing it) is not a finished locus. Fails as corrupt if the file cannot be read or a line is
/// malformed (`readProcessedLoci`, `io/ResumeCheckpoint.cpp:91-146`).
fn read_processed_loci(
    path: &str,
) -> std::result::Result<(String, Vec<ProcessedLocus>), CheckpointError> {
    let file =
        File::open(path).map_err(|_| CheckpointError::Corrupt(format!("cannot open {path}")))?;
    let mut reader = BufReader::new(file);
    let run_signature = read_signature_line(&mut reader, path)?;
    let mut loci = Vec::new();
    while let Some(line) = read_complete_line(&mut reader)
        .map_err(|_| CheckpointError::Corrupt(format!("cannot read {path}")))?
    {
        let malformed = || {
            CheckpointError::Corrupt(format!("malformed processed-loci entry in {path}: {line}"))
        };
        let (locus_id, sizes) = line.split_once('\t').ok_or_else(malformed)?;
        let (json_size, vcf_size) = sizes.split_once('\t').ok_or_else(malformed)?;
        if locus_id.is_empty() {
            return Err(malformed());
        }
        loci.push(ProcessedLocus {
            locus_id: locus_id.to_string(),
            json_file_size: parse_whole_unsigned(json_size).ok_or_else(malformed)?,
            vcf_file_size: parse_whole_unsigned(vcf_size).ok_or_else(malformed)?,
        });
    }
    Ok((run_signature, loci))
}

/// The run signature on the first line of an existing processed-loci list; fails as corrupt when there is none
/// (`readCheckpointRunSignature`, `io/ResumeCheckpoint.cpp:279-288`).
pub fn read_checkpoint_run_signature(
    output_prefix: &str,
) -> std::result::Result<String, CheckpointError> {
    let path = processed_loci_path(output_prefix);
    let file =
        File::open(&path).map_err(|_| CheckpointError::Corrupt(format!("cannot open {path}")))?;
    read_signature_line(&mut BufReader::new(file), &path)
}

/// A contig whose temp files hold finished loci (`ResumedContig`, `io/ResumeCheckpoint.hh:89-94`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResumedContig {
    /// Whether the JSON temp file holds a record, so that the next record needs a separator
    pub has_json_records: bool,
}

/// What a resume starts from (`ResumeLoadResult`, `io/ResumeCheckpoint.hh:96-104`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ResumeLoadResult {
    /// The loci not to genotype again
    pub done_locus_ids: BTreeSet<String>,
    /// The contigs whose temp files hold finished loci, which the run appends to and must merge, even if none of
    /// their loci is left
    pub resumed_contigs: BTreeMap<i32, ResumedContig>,
}

/// The size of a file, 0 if it can't be read (`fileSizeOrZero`, `io/ResumeCheckpoint.cpp:148-153`)
fn file_size_or_zero(path: &str) -> u64 {
    std::fs::metadata(path).map_or(0, |metadata| metadata.len())
}

/// Reads the processed-loci list, cuts each contig's temp files back to the sizes listed for its last finished locus,
/// and rewrites the list to the loci it kept. A listed locus whose sizes are not all in its contig's temp files lost
/// writes to a crashing machine: it and every later locus on its contig are genotyped again (with a warning).
/// `catalog` is the whole catalog, before the finished loci are removed, and `contig_info` the reads file's contigs:
/// together they give the headers the temp files start with. Fails as corrupt if the list cannot be parsed; fails
/// otherwise if it names a locus that is not in the catalog (it does not belong to this run) or a file can't be
/// rewritten. Port of `loadResumeCheckpoint` (`io/ResumeCheckpoint.cpp:290-428`).
pub fn load_resume_checkpoint(
    output_prefix: &str,
    sample: &SampleParameters,
    contig_info: &ReferenceContigInfo,
    catalog: &[LocusDescription],
) -> std::result::Result<ResumeLoadResult, CheckpointError> {
    let list_path = processed_loci_path(output_prefix);
    let (run_signature, loci) = read_processed_loci(&list_path)?;

    let contig_of_locus: BTreeMap<&str, i32> = catalog
        .iter()
        .map(|locus| (locus.locus_id(), locus.locus_contig_index()))
        .collect();
    // Without its contig there is no temp file to find a listed locus's output in
    if let Some(locus) = loci
        .iter()
        .find(|locus| !contig_of_locus.contains_key(locus.locus_id.as_str()))
    {
        return Err(Error::msg(format!(
            "checkpoint locus {} is not in the catalog, so the checkpoint does not belong to this run",
            locus.locus_id
        ))
        .into());
    }

    // A contig's first record comes right after its header, so no listed size is smaller than the headers
    let json_header_size = json_document_header(sample).len() as u64;
    let vcf_header_size =
        vcf_document_header(&sample.id, contig_info, &contigs_with_loci(catalog)).len() as u64;

    struct ContigProgress {
        json_size_on_disk: u64,
        vcf_size_on_disk: u64,
        /// The sizes listed for the last locus kept so far (the headers until one is kept)
        json_file_size: u64,
        vcf_file_size: u64,
        any_locus_kept: bool,
        still_keeping: bool,
    }
    let mut contigs: BTreeMap<i32, ContigProgress> = BTreeMap::new();
    let mut kept_loci: Vec<&ProcessedLocus> = Vec::with_capacity(loci.len());
    for locus in &loci {
        let contig_index = contig_of_locus[locus.locus_id.as_str()];
        let progress = contigs
            .entry(contig_index)
            .or_insert_with(|| ContigProgress {
                json_size_on_disk: file_size_or_zero(&contig_temp_json_path(
                    output_prefix,
                    contig_index,
                )),
                vcf_size_on_disk: file_size_or_zero(&contig_temp_vcf_path(
                    output_prefix,
                    contig_index,
                )),
                json_file_size: json_header_size,
                vcf_file_size: vcf_header_size,
                any_locus_kept: false,
                still_keeping: true,
            });
        // A contig's files only grow, so once one locus's sizes are not all on disk, it and every later locus on its
        // contig are redone: its writer can only append after the last locus that is
        progress.still_keeping = progress.still_keeping
            && locus.json_file_size >= progress.json_file_size
            && locus.vcf_file_size >= progress.vcf_file_size
            && locus.json_file_size <= progress.json_size_on_disk
            && locus.vcf_file_size <= progress.vcf_size_on_disk;
        if !progress.still_keeping {
            continue;
        }
        progress.json_file_size = locus.json_file_size;
        progress.vcf_file_size = locus.vcf_file_size;
        progress.any_locus_kept = true;
        kept_loci.push(locus);
    }

    if kept_loci.len() < loci.len() {
        log::warn!(
            "Resume: {} of the {} loci listed in {list_path} are missing output from their contig's temp files and \
             will be genotyped again",
            add_commas_at_thousands(loci.len() - kept_loci.len()),
            add_commas_at_thousands(loci.len())
        );
    }

    // Rewrite the list to exactly the kept loci, through a sibling file and a rename: it must not go on naming a locus
    // whose output is about to be cut off, and a partly written last line has to be gone before the run appends
    let trimmed_list_path = format!("{list_path}.trimmed");
    let mut trimmed_text = format!("#{run_signature}\n");
    for locus in &kept_loci {
        trimmed_text.push_str(&format_processed_locus_line(
            &locus.locus_id,
            locus.json_file_size,
            locus.vcf_file_size,
        ));
    }
    let mut trimmed = File::create(&trimmed_list_path).map_err(|_| {
        Error::msg(format!(
            "Failed to open file for writing: {trimmed_list_path}"
        ))
    })?;
    trimmed
        .write_all(trimmed_text.as_bytes())
        .map_err(|error| write_error(&trimmed_list_path, &error))?;
    drop(trimmed);
    std::fs::rename(&trimmed_list_path, &list_path).map_err(|error| {
        Error::msg(format!(
            "Failed to replace {list_path} with {trimmed_list_path} ({})",
            os_error_text(&error)
        ))
    })?;

    let mut result = ResumeLoadResult {
        done_locus_ids: kept_loci
            .iter()
            .map(|locus| locus.locus_id.clone())
            .collect(),
        resumed_contigs: BTreeMap::new(),
    };
    for (contig_index, progress) in contigs {
        // Every locus of a contig with none kept is genotyped again, into a freshly truncated file
        if !progress.any_locus_kept {
            continue;
        }
        // Cuts off whatever followed the last kept locus: a record the interrupted run was part way through writing,
        // the records of the loci dropped above, or the closing footer of a contig that was completed before the run was
        // interrupted
        for (path, size) in [
            (
                contig_temp_json_path(output_prefix, contig_index),
                progress.json_file_size,
            ),
            (
                contig_temp_vcf_path(output_prefix, contig_index),
                progress.vcf_file_size,
            ),
        ] {
            OpenOptions::new()
                .write(true)
                .open(&path)
                .and_then(|file| file.set_len(size))
                .map_err(|error| {
                    Error::msg(format!(
                        "Failed to resize {path} to {size} bytes ({})",
                        os_error_text(&error)
                    ))
                })?;
        }
        result.resumed_contigs.insert(
            contig_index,
            ResumedContig {
                has_json_records: progress.json_file_size > json_header_size,
            },
        );
    }
    Ok(result)
}

/// Drops the finished loci from the catalog, keeping the order of the rest (`removeCompletedLoci`,
/// `io/ResumeCheckpoint.cpp:430-443`).
pub fn remove_completed_loci(
    catalog: &mut Vec<LocusDescription>,
    done_locus_ids: &BTreeSet<String>,
) {
    if done_locus_ids.is_empty() {
        return;
    }
    catalog.retain(|locus| !done_locus_ids.contains(locus.locus_id()));
}

/// Appends finished loci to the processed-loci list; safe to use from several genotyping threads at once
/// (`ResumeCheckpointWriter`, `io/ResumeCheckpoint.hh:131-156`).
pub struct ResumeCheckpointWriter {
    path: String,
    state: Mutex<CheckpointFile>,
    abort_after_loci: usize,
}

struct CheckpointFile {
    file: File,
    recorded_locus_count: usize,
}

impl ResumeCheckpointWriter {
    /// Starts a new list headed by `run_signature`, which must be a single line, or with `append` continues an existing
    /// (already trimmed) one. `abort_after_loci` is the `--internal-abort-after-loci` test hook (0: off). Port of
    /// `io/ResumeCheckpoint.cpp:445-471`.
    pub fn new(
        output_prefix: &str,
        run_signature: &str,
        append: bool,
        abort_after_loci: usize,
    ) -> Result<Self> {
        let path = processed_loci_path(output_prefix);
        if run_signature.contains('\n') {
            return Err(Error::msg("the run signature must be a single line"));
        }
        // A fresh list discards anything left by an earlier run that this one is not resuming
        let mut file = OpenOptions::new()
            .write(true)
            .create(true)
            .append(append)
            .truncate(!append)
            .open(&path)
            .map_err(|_| {
                Error::msg(format!(
                    "Failed to open checkpoint file for writing: {path}"
                ))
            })?;
        if !append {
            file.write_all(format!("#{run_signature}\n").as_bytes())
                .map_err(|error| write_error(&path, &error))?;
        }
        Ok(Self {
            path,
            state: Mutex::new(CheckpointFile {
                file,
                recorded_locus_count: 0,
            }),
            abort_after_loci,
        })
    }

    /// Lists a locus once its output is flushed to its contig's temp files, with their sizes; the line is written
    /// through before this returns. With the test hook, the process then exits with code 137 without unwinding once
    /// that many loci are listed, as an external kill would leave it (`recordLocus`, `io/ResumeCheckpoint.cpp:473-494`).
    pub fn record_locus(
        &self,
        locus_id: &str,
        json_file_size: u64,
        vcf_file_size: u64,
    ) -> Result<()> {
        let mut state = self
            .state
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        state
            .file
            .write_all(
                format_processed_locus_line(locus_id, json_file_size, vcf_file_size).as_bytes(),
            )
            .map_err(|error| write_error(&self.path, &error))?;
        state.recorded_locus_count += 1;
        if self.abort_after_loci != 0 && state.recorded_locus_count >= self.abort_after_loci {
            log::warn!(
                "Aborting after {} checkpointed loci (--internal-abort-after-loci)",
                state.recorded_locus_count
            );
            let _ = std::io::stdout().flush();
            // SAFETY: _exit ends the process at once, which is the point of the hook.
            unsafe { libc::_exit(137) };
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "resume_checkpoint_tests.rs"]
mod tests;
