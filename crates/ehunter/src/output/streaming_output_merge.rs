//! Joins the per-contig temp files of an optimized-streaming run into the final JSON and VCF (port of
//! `io/StreamingOutputMerge.{hh,cpp}`).

use std::ffi::CString;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::ptr::NonNull;

use rust_htslib::htslib;

use crate::catalog::loading::SkippedLoci;
use crate::output::iterative_writers::write_json_record;
use crate::output::json_writer::build_skipped_record;
use crate::output::os_error_text;
use crate::{Error, Result};

/// The output of a merge, written through one htslib BGZF handle: BGZF blocks (gzip-compatible) when the path ends
/// in "gz", compressed on up to 12 threads, and plain bytes otherwise (`MergedOutputSink`,
/// `io/StreamingOutputMerge.cpp:41-110`).
struct MergedOutputSink {
    path: String,
    bgzf: Option<NonNull<htslib::BGZF>>,
}

impl MergedOutputSink {
    fn create(path: &str, compression_threads: usize) -> Result<Self> {
        let open_error = || Error::msg(format!("Failed to open file: {path}"));
        let is_gzip = path.ends_with("gz");
        let c_path = CString::new(path).map_err(|_| open_error())?;
        let mode = if is_gzip { c"w" } else { c"wu" };
        // SAFETY: both strings are valid and NUL-terminated.
        let bgzf = NonNull::new(unsafe { htslib::bgzf_open(c_path.as_ptr(), mode.as_ptr()) })
            .ok_or_else(open_error)?;
        let mut sink = Self {
            path: path.to_string(),
            bgzf: Some(bgzf),
        };
        let threads = compression_threads.clamp(1, 12) as i32;
        // SAFETY: the handle is open.
        if is_gzip && threads > 1 && unsafe { htslib::bgzf_mt(bgzf.as_ptr(), threads, 256) } != 0 {
            sink.close_handle();
            return Err(Error::msg(format!(
                "Failed to initialize BGZF thread pool for: {path}"
            )));
        }
        Ok(sink)
    }

    fn write(&mut self, data: &[u8]) -> Result<()> {
        let Some(bgzf) = self.bgzf else {
            return Err(self.write_error());
        };
        if data.is_empty() {
            return Ok(());
        }
        // SAFETY: the handle is open and data is valid for data.len() bytes.
        let written =
            unsafe { htslib::bgzf_write(bgzf.as_ptr(), data.as_ptr().cast(), data.len()) };
        if written < 0 || written as usize != data.len() {
            return Err(self.write_error());
        }
        Ok(())
    }

    /// Copies bytes `begin..end` of a file opened from `path` (`copyRange`, `io/StreamingOutputMerge.cpp:123-147`): a
    /// region file holds a whole contig's records, so it is streamed through rather than read into memory.
    fn copy_range(&mut self, file: &mut File, path: &str, begin: u64, end: u64) -> Result<()> {
        let read_error = |remaining: u64| {
            Error::msg(format!("Failed to read {remaining} more bytes from {path}"))
        };
        file.seek(SeekFrom::Start(begin))
            .map_err(|_| read_error(end - begin))?;
        let mut chunk = vec![0u8; 1 << 20];
        let mut remaining = end.saturating_sub(begin);
        while remaining > 0 {
            let wanted = remaining.min(chunk.len() as u64) as usize;
            let got = file.read(&mut chunk[..wanted]).unwrap_or(0);
            if got == 0 {
                return Err(read_error(remaining));
            }
            self.write(&chunk[..got])?;
            remaining -= got as u64;
        }
        Ok(())
    }

    fn write_error(&self) -> Error {
        Error::msg(format!(
            "Failed to write {} ({})",
            self.path,
            os_error_text(&std::io::Error::last_os_error())
        ))
    }

    /// Closes the handle, returning `bgzf_close`'s code (0 on success).
    fn close_handle(&mut self) -> i32 {
        match self.bgzf.take() {
            // SAFETY: the handle came from bgzf_open and is closed only here.
            Some(bgzf) => unsafe { htslib::bgzf_close(bgzf.as_ptr()) },
            None => 0,
        }
    }

    /// Flushes and closes the file; fails if the last blocks could not be written.
    fn close(mut self) -> Result<()> {
        if self.close_handle() != 0 {
            return Err(self.write_error());
        }
        Ok(())
    }
}

impl Drop for MergedOutputSink {
    fn drop(&mut self) {
        self.close_handle();
    }
}

fn open_region_file(path: &str) -> Result<(File, u64)> {
    let open_error = || Error::msg(format!("Failed to open file: {path}"));
    let file = File::open(path).map_err(|_| open_error())?;
    let size = file.metadata().map_err(|_| open_error())?.len();
    Ok((file, size))
}

/// Up to `count` bytes of the file from `position`.
fn read_bytes(file: &mut File, position: u64, count: u64) -> Vec<u8> {
    let mut buffer = Vec::new();
    if file.seek(SeekFrom::Start(position)).is_ok() {
        let _ = file.take(count).read_to_end(&mut buffer);
    }
    buffer
}

fn find_bytes(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack
        .windows(needle.len())
        .position(|window| window == needle)
}

fn rfind_bytes(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack
        .windows(needle.len())
        .rposition(|window| window == needle)
}

fn read_error(path: &str, error: &std::io::Error) -> Error {
    Error::msg(format!("Failed to read {path} ({})", os_error_text(error)))
}

/// The POS of a VCF record. `path` is the file it is from.
fn record_position(record: &[u8], path: &str) -> Result<u64> {
    record
        .split(|&byte| byte == b'\t')
        .nth(1)
        .and_then(|pos| std::str::from_utf8(pos).ok()?.parse().ok())
        .ok_or_else(|| Error::msg(format!("Found a VCF record without a valid POS in {path}")))
}

/// Where the records of a VCF file start (its header lines start with '#'), and whether they are sorted by POS.
fn scan_vcf_records(file: &mut File, path: &str) -> Result<(u64, bool)> {
    let mut reader = BufReader::new(file);
    let mut header_size = 0;
    let mut last_position = 0;
    let mut line = Vec::new();
    loop {
        line.clear();
        let length = reader
            .read_until(b'\n', &mut line)
            .map_err(|error| read_error(path, &error))?;
        if length == 0 {
            return Ok((header_size, true));
        }
        if line[0] == b'#' {
            header_size += length as u64;
            continue;
        }
        let position = record_position(&line, path)?;
        if position < last_position {
            return Ok((header_size, false));
        }
        last_position = position;
    }
}

/// Joins per-contig VCFs (with the same header) in the given order into `final_path`: the header of the first file, then
/// the records of each file, sorted by POS. The output is BGZF when `final_path` ends in "gz". Port of
/// `mergeRegionVcfFiles` (`io/StreamingOutputMerge.cpp:151-197`), which didn't sort the records: they are written locus
/// by locus, so they are out of order where a locus with several variants overlaps another locus.
pub fn merge_region_vcf_files(
    final_path: &str,
    region_temp_paths: &[String],
    compression_threads: usize,
) -> Result<()> {
    let mut sink = MergedOutputSink::create(final_path, compression_threads)?;
    for (file_index, path) in region_temp_paths.iter().enumerate() {
        let (mut file, file_size) = open_region_file(path)?;
        let (header_size, is_sorted) = scan_vcf_records(&mut file, path)?;
        if file_index == 0 {
            sink.copy_range(&mut file, path, 0, header_size)?;
        }
        if is_sorted {
            sink.copy_range(&mut file, path, header_size, file_size)?;
            continue;
        }
        let mut body = vec![0u8; (file_size - header_size) as usize];
        file.seek(SeekFrom::Start(header_size))
            .and_then(|_| file.read_exact(&mut body))
            .map_err(|error| read_error(path, &error))?;
        let mut records = body
            .split_inclusive(|&byte| byte == b'\n')
            .map(|record| Ok((record_position(record, path)?, record)))
            .collect::<Result<Vec<_>>>()?;
        // A stable sort, so records with the same POS stay in catalog order
        records.sort_by_key(|&(position, _)| position);
        for (_, record) in records {
            sink.write(record)?;
        }
    }
    sink.close()
}

/// Joins per-contig JSON documents (as an `IterativeJsonWriter` writes them, without RunInfo) in the given order into
/// `final_path`: the first file's SampleParameters, then `run_info_json`, the LocusResults bodies joined with ", "
/// (skipping empty ones), the records of `skipped_loci`, which C++ doesn't write, and `run_stats_json` in place of every
/// file's own RunStats. RunInfo and RunStats are formatted as top level values. The output is BGZF when `final_path` ends
/// in "gz". Only the two ends of each file are searched for the markers, and the body is streamed through. Port of
/// `mergeRegionJsonFiles` (`io/StreamingOutputMerge.cpp:199-277`).
pub fn merge_region_json_files(
    final_path: &str,
    region_temp_paths: &[String],
    skipped_loci: &SkippedLoci,
    run_info_json: &str,
    run_stats_json: &str,
    compression_threads: usize,
) -> Result<()> {
    const BODY_START_MARKER: &[u8] = b"\"LocusResults\": {";
    const BODY_END_MARKER: &[u8] = b"\n  },\n  \"RunStats\"";
    // The header (SampleParameters, whose SampleId is at most 10,000 characters) and the footer (RunStats) fit
    const MARKER_WINDOW: u64 = 64 * 1024;

    let mut sink = MergedOutputSink::create(final_path, compression_threads)?;
    let mut wrote_any_body = false;
    for (file_index, path) in region_temp_paths.iter().enumerate() {
        let (mut file, file_size) = open_region_file(path)?;
        let header = read_bytes(&mut file, 0, file_size.min(MARKER_WINDOW));
        let marker_position = find_bytes(&header, BODY_START_MARKER).ok_or_else(|| {
            Error::msg(format!("Missing \"LocusResults\" marker in file: {path}"))
        })?;
        let body_start = (marker_position + BODY_START_MARKER.len()) as u64;

        let footer_start = body_start.max(file_size.saturating_sub(MARKER_WINDOW));
        let footer = read_bytes(&mut file, footer_start, file_size - footer_start);
        let footer_marker_position = rfind_bytes(&footer, BODY_END_MARKER)
            .ok_or_else(|| Error::msg(format!("Missing closing markers in file: {path}")))?;
        let body_end = footer_start + footer_marker_position as u64;

        if file_index == 0 {
            sink.write(&header[..marker_position])?;
            sink.write(b"\"RunInfo\": ")?;
            sink.write(run_info_json.as_bytes())?;
            sink.write(b",\n  ")?;
            sink.write(BODY_START_MARKER)?;
        }
        if body_end > body_start {
            if wrote_any_body {
                sink.write(b", ")?;
            }
            sink.copy_range(&mut file, path, body_start, body_end)?;
            wrote_any_body = true;
        }
    }
    for (locus_id, reason) in skipped_loci {
        let mut text = String::from(if wrote_any_body { ", " } else { "" });
        write_json_record(&mut text, locus_id, &build_skipped_record(locus_id, reason));
        sink.write(text.as_bytes())?;
        wrote_any_body = true;
    }
    sink.write(b"\n  },\n  \"RunStats\": ")?;
    sink.write(run_stats_json.as_bytes())?;
    sink.write(b"\n}\n")?;
    sink.close()
}

#[cfg(test)]
mod tests {
    use std::io::Read;

    use super::*;
    use crate::util::temp_dir::TempDir;

    // StreamingOutputMergeTest.cpp (the ClampedContigRegion case is in modes::optimized_streaming)

    fn read_file(path: &str) -> String {
        std::fs::read_to_string(path).unwrap()
    }

    /// The format of a per-contig JSON temp file; its own RunStats ("Runtime": "1s") is replaced by the merge
    fn json_region_file(body: &str) -> String {
        format!(
            "{{\n  \"SampleParameters\": {{\n    \"SampleId\": \"s\"\n  }},\n  \"LocusResults\": {{{body}\n  }},\n  \
             \"RunStats\": {{\n    \"Runtime\": \"1s\"\n  }}\n}}\n"
        )
    }

    const TEST_RUN_INFO: &str = "{\n    \"Threads\": 99\n  }";
    const TEST_RUN_STATS: &str = "{\n    \"Runtime\": \"99s\"\n  }";

    fn merged_header() -> String {
        format!(
            "{{\n  \"SampleParameters\": {{\n    \"SampleId\": \"s\"\n  }},\n  \"RunInfo\": {TEST_RUN_INFO},\n  \
             \"LocusResults\": {{"
        )
    }

    fn merged_footer() -> String {
        format!("\n  }},\n  \"RunStats\": {TEST_RUN_STATS}\n}}\n")
    }

    #[test]
    fn ascending_bodies_joined_skipping_empty() {
        let dir = TempDir::new();
        let paths = vec![
            dir.file("0.json", json_region_file("\n    \"L0\": {\"a\": 0}")),
            dir.file("1.json", json_region_file("")),
            dir.file("2.json", json_region_file("\n    \"L2\": {\"a\": 2}")),
        ];
        let merged = dir.path("merged.json");
        merge_region_json_files(
            &merged,
            &paths,
            &SkippedLoci::new(),
            TEST_RUN_INFO,
            TEST_RUN_STATS,
            1,
        )
        .unwrap();
        let out = read_file(&merged);
        let expected = merged_header()
            + "\n    \"L0\": {\"a\": 0}, \n    \"L2\": {\"a\": 2}"
            + &merged_footer();
        assert_eq!(out, expected);

        // The order of the paths is the order of the bodies
        let swapped = dir.path("swapped.json");
        let reversed: Vec<String> = paths.iter().rev().cloned().collect();
        merge_region_json_files(
            &swapped,
            &reversed,
            &SkippedLoci::new(),
            TEST_RUN_INFO,
            TEST_RUN_STATS,
            1,
        )
        .unwrap();
        assert_ne!(read_file(&swapped), out);
    }

    #[test]
    fn leading_empty_file_still_supplies_sample_parameters() {
        let dir = TempDir::new();
        let paths = vec![
            dir.file("0.json", json_region_file("")),
            dir.file("1.json", json_region_file("\n    \"L1\": {\"a\": 1}")),
        ];
        let merged = dir.path("merged.json");
        merge_region_json_files(
            &merged,
            &paths,
            &SkippedLoci::new(),
            TEST_RUN_INFO,
            TEST_RUN_STATS,
            1,
        )
        .unwrap();
        assert_eq!(
            read_file(&merged),
            merged_header() + "\n    \"L1\": {\"a\": 1}" + &merged_footer()
        );
    }

    #[test]
    fn single_file_body_kept_run_stats_replaced() {
        let dir = TempDir::new();
        let paths = vec![dir.file("0.json", json_region_file("\n    \"L0\": {\"a\": 0}"))];
        let merged = dir.path("merged.json");
        merge_region_json_files(
            &merged,
            &paths,
            &SkippedLoci::new(),
            TEST_RUN_INFO,
            TEST_RUN_STATS,
            1,
        )
        .unwrap();
        assert_eq!(
            read_file(&merged),
            merged_header() + "\n    \"L0\": {\"a\": 0}" + &merged_footer()
        );
    }

    #[test]
    fn first_file_verbatim_rest_records_only() {
        let dir = TempDir::new();
        let paths = vec![
            dir.file(
                "0.vcf",
                "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr1\t10\tL0\n",
            ),
            dir.file("1.vcf", "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\n"),
            dir.file(
                "2.vcf",
                "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr2\t20\tL2\n",
            ),
        ];
        let merged = dir.path("merged.vcf");
        merge_region_vcf_files(&merged, &paths, 1).unwrap();
        assert_eq!(
            read_file(&merged),
            "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr1\t10\tL0\nchr2\t20\tL2\n"
        );
    }

    #[test]
    fn parallel_bgzf_output_decompresses_identically_to_plain() {
        let dir = TempDir::new();
        let paths = vec![
            dir.file(
                "0.vcf",
                "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr1\t10\tL0\nchr1\t20\tL1\n",
            ),
            dir.file(
                "1.vcf",
                "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\nchr2\t30\tL2\n",
            ),
        ];
        let merged_plain = dir.path("merged.vcf");
        let merged_gz = dir.path("merged.vcf.gz");
        merge_region_vcf_files(&merged_plain, &paths, 1).unwrap();
        merge_region_vcf_files(&merged_gz, &paths, 4).unwrap();

        // The file is BGZF (a gzip member whose extra field holds the "BC" block size), not plain text
        let compressed = std::fs::read(&merged_gz).unwrap();
        assert_eq!(&compressed[..4], &[0x1f, 0x8b, 8, 4]);
        assert_eq!(&compressed[12..14], b"BC");
        let mut decompressed = String::new();
        flate2::read::MultiGzDecoder::new(&compressed[..])
            .read_to_string(&mut decompressed)
            .unwrap();
        assert_eq!(decompressed, read_file(&merged_plain));
    }

    // Rust-only tests

    #[test]
    fn records_of_each_contig_are_sorted_by_position() {
        let dir = TempDir::new();
        let header = "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\n";
        // In both files, a locus with two variants (A) overlaps the next locus (B). POS is compared as a number, and
        // records with the same POS stay in the order they were in.
        let paths = vec![
            dir.file(
                "0.vcf",
                format!("{header}chr1\t90\tA1\nchr1\t200\tA2\nchr1\t100\tB\nchr1\t200\tC\n"),
            ),
            dir.file(
                "1.vcf",
                format!("{header}chr2\t50\tA1\nchr2\t70\tA2\nchr2\t60\tB\n"),
            ),
        ];
        let merged = dir.path("merged.vcf");
        merge_region_vcf_files(&merged, &paths, 1).unwrap();
        assert_eq!(
            read_file(&merged),
            format!(
                "{header}chr1\t90\tA1\nchr1\t100\tB\nchr1\t200\tA2\nchr1\t200\tC\n\
                 chr2\t50\tA1\nchr2\t60\tB\nchr2\t70\tA2\n"
            )
        );
    }

    #[test]
    fn skipped_loci_are_added_after_the_last_contig() {
        let dir = TempDir::new();
        let skipped_loci = SkippedLoci::from([
            ("S2".to_string(), "too_close_to_contig_end"),
            ("S1".to_string(), "contig_not_in_reads_file"),
        ]);
        let skipped_records = "\n    \"S1\": {\n      \"LocusId\": \"S1\",\n      \
             \"LocusSkippedReason\": \"contig_not_in_reads_file\"\n    }, \
             \n    \"S2\": {\n      \"LocusId\": \"S2\",\n      \
             \"LocusSkippedReason\": \"too_close_to_contig_end\"\n    }";
        // With --skip-hom-ref, no contig may have a record
        for (body, separator) in [("\n    \"L0\": {\"a\": 0}", ", "), ("", "")] {
            let paths = vec![dir.file("0.json", json_region_file(body))];
            let merged = dir.path("merged.json");
            merge_region_json_files(
                &merged,
                &paths,
                &skipped_loci,
                TEST_RUN_INFO,
                TEST_RUN_STATS,
                1,
            )
            .unwrap();
            assert_eq!(
                read_file(&merged),
                merged_header() + body + separator + skipped_records + &merged_footer()
            );
        }
    }

    #[test]
    fn a_vcf_record_without_a_position_is_an_error() {
        let dir = TempDir::new();
        let merged = dir.path("merged.vcf");
        for record in ["chr1\n", "chr1\tx\tL0\n"] {
            let paths = vec![dir.file("0.vcf", format!("#CHROM\tPOS\tID\n{record}"))];
            assert_eq!(
                merge_region_vcf_files(&merged, &paths, 1)
                    .unwrap_err()
                    .to_string(),
                format!("Found a VCF record without a valid POS in {}", paths[0])
            );
        }
    }

    #[test]
    fn a_file_without_markers_is_an_error() {
        let dir = TempDir::new();
        let merged = dir.path("merged.json");
        let no_start = vec![dir.file("0.json", "{\n}\n")];
        assert_eq!(
            merge_region_json_files(&merged, &no_start, &SkippedLoci::new(), "{}", "{}", 1)
                .unwrap_err()
                .to_string(),
            format!("Missing \"LocusResults\" marker in file: {}", no_start[0])
        );
        let no_end = vec![dir.file("1.json", "{\n  \"LocusResults\": {\n}\n")];
        assert_eq!(
            merge_region_json_files(&merged, &no_end, &SkippedLoci::new(), "{}", "{}", 1)
                .unwrap_err()
                .to_string(),
            format!("Missing closing markers in file: {}", no_end[0])
        );
        let missing = vec![dir.path("missing.json")];
        assert_eq!(
            merge_region_json_files(&merged, &missing, &SkippedLoci::new(), "{}", "{}", 1)
                .unwrap_err()
                .to_string(),
            format!("Failed to open file: {}", missing[0])
        );
    }
}
