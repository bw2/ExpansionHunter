//! The JSON and VCF outputs (port of `io/{JsonWriter,VcfHeader,VcfWriter,VcfWriterHelpers,IterativeJsonWriter,
//! IterativeVcfWriter,StreamingOutputMerge}` and of `writeToFile`, `app/ExpansionHunter.cpp:164-191`).

pub mod bamlet_writer;
pub mod iterative_writers;
pub mod json_format;
pub mod json_writer;
pub mod resume_checkpoint;
pub mod streaming_output_merge;
pub mod vcf_header;
pub mod vcf_writer;

use std::fs::File;
use std::io::{BufWriter, Write};
use std::os::fd::IntoRawFd;

use flate2::write::GzEncoder;
use flate2::Compression;

use crate::{Error, Result};

/// Where the writers put their text: an [`OutputFile`], or a `String` (in tests and parity tools).
pub trait TextOutput {
    fn write_text(&mut self, text: &str) -> Result<()>;
}

impl TextOutput for String {
    fn write_text(&mut self, text: &str) -> Result<()> {
        self.push_str(text);
        Ok(())
    }
}

enum FileWriter {
    Plain(BufWriter<File>),
    Gzip(GzEncoder<BufWriter<File>>),
}

/// An output file, gzip-compressed when its name ends in "gz", as `writeToFile` writes it
/// (`app/ExpansionHunter.cpp:164-191`). [`OutputFile::finish`] completes it; errors name the file and the system's
/// reason, as in C++.
pub struct OutputFile {
    path: String,
    writer: FileWriter,
}

impl OutputFile {
    /// Creates (or truncates) the file. Fails with "Failed to open <path> for writing (<reason>)".
    pub fn create(path: &str) -> Result<Self> {
        Self::open(path, false)
    }

    /// Opens the file to write after its end (creating it if it is missing), as `--resume` continues a temp file.
    /// Fails like [`Self::create`].
    pub fn append(path: &str) -> Result<Self> {
        Self::open(path, true)
    }

    fn open(path: &str, append: bool) -> Result<Self> {
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create(true)
            .append(append)
            .truncate(!append)
            .open(path)
            .map_err(|error| {
                Error::msg(format!(
                    "Failed to open {path} for writing ({})",
                    os_error_text(&error)
                ))
            })?;
        let file = BufWriter::new(file);
        let writer = if path.ends_with("gz") {
            FileWriter::Gzip(GzEncoder::new(file, Compression::default()))
        } else {
            FileWriter::Plain(file)
        };
        Ok(Self {
            path: path.to_string(),
            writer,
        })
    }

    /// Writes everything written so far through to the file and returns the file's size; fails with "Failed to write
    /// <path> (<reason>)" (`flushAndGetFileSize`, `io/IterativeJsonWriter.cpp:203-212`).
    pub fn flush_and_get_file_size(&mut self) -> Result<u64> {
        let flushed = match &mut self.writer {
            FileWriter::Plain(file) => file.flush(),
            FileWriter::Gzip(encoder) => encoder.flush(),
        };
        flushed
            .and_then(|()| std::fs::metadata(&self.path))
            .map(|metadata| metadata.len())
            .map_err(|error| write_error(&self.path, &error))
    }

    /// Writes out everything buffered, and the gzip trailer of a compressed file, and closes the file. Fails with
    /// "Failed to write <path> (<reason>)", for example on a full disk, or when an upload fails as the file is closed
    /// (as on gcsfuse).
    pub fn finish(self) -> Result<()> {
        let path = self.path;
        let file = match self.writer {
            FileWriter::Plain(file) => file,
            FileWriter::Gzip(encoder) => encoder
                .finish()
                .map_err(|error| write_error(&path, &error))?,
        };
        file.into_inner()
            .map_err(|error| error.into_error())
            .and_then(close_file)
            .map_err(|error| write_error(&path, &error))
    }
}

/// Closes a file and returns the error close(2) reports, which dropping a [`File`] ignores.
fn close_file(file: File) -> std::io::Result<()> {
    // SAFETY: into_raw_fd gives up the File's ownership of the descriptor, so it is closed only here.
    if unsafe { libc::close(file.into_raw_fd()) } != 0 {
        return Err(std::io::Error::last_os_error());
    }
    Ok(())
}

impl TextOutput for OutputFile {
    fn write_text(&mut self, text: &str) -> Result<()> {
        let written = match &mut self.writer {
            FileWriter::Plain(file) => file.write_all(text.as_bytes()),
            FileWriter::Gzip(encoder) => encoder.write_all(text.as_bytes()),
        };
        written.map_err(|error| write_error(&self.path, &error))
    }
}

/// Removes temp files when it is dropped, whether the analysis succeeded or not, unless removal is turned off (as
/// `--resume` does for the files its checkpoint lists, until the final output is complete). A file that is already
/// gone is fine; any other failure is a warning (`TempFileRemover`, `sample/HtsLowMemStreamingSampleAnalysis.cpp:1425-1447`).
pub(crate) struct TempFileRemover {
    paths: Vec<String>,
    pub enabled: bool,
}

impl TempFileRemover {
    pub fn new(paths: Vec<String>) -> Self {
        Self {
            paths,
            enabled: true,
        }
    }
}

impl Drop for TempFileRemover {
    fn drop(&mut self) {
        if !self.enabled {
            return;
        }
        for path in &self.paths {
            if let Err(error) = std::fs::remove_file(path) {
                if error.kind() != std::io::ErrorKind::NotFound {
                    log::warn!("Could not remove temporary file {path}");
                }
            }
        }
    }
}

fn write_error(path: &str, error: &std::io::Error) -> Error {
    Error::msg(format!("Failed to write {path} ({})", os_error_text(error)))
}

/// The system's description of an I/O error, as C++ `strerror` gives it (without Rust's " (os error N)" suffix).
pub(crate) fn os_error_text(error: &std::io::Error) -> String {
    let text = error.to_string();
    match error.raw_os_error() {
        Some(code) => text
            .strip_suffix(&format!(" (os error {code})"))
            .unwrap_or(&text)
            .to_string(),
        None => text,
    }
}

#[cfg(test)]
mod test_support {
    use crate::catalog::locus_description::{
        LocusDescription, LocusDescriptionFields, VariantTypeFromUser,
    };
    use crate::core::common::ChromType;
    use crate::core::genomic_region::GenomicRegion;

    /// A locus on `contig_index` whose one variant is named after it, as the catalog loader makes a single-region locus
    pub(super) fn make_locus(locus_id: &str, contig_index: i32, start: i64) -> LocusDescription {
        LocusDescription::new(LocusDescriptionFields {
            locus_id: locus_id.to_string(),
            chrom_type: ChromType::Autosome,
            locus_structure: "(CAG)*".to_string(),
            locus_contig_index: contig_index,
            locus_and_flanks_start: start - 1000,
            locus_and_flanks_end: start + 1000,
            locus_without_flanks_start: start,
            locus_without_flanks_end: start + 30,
            use_rfc1_motif_analysis: false,
            variant_ids: vec![locus_id.to_string()],
            reference_regions: vec![GenomicRegion::new(contig_index, start, start + 30)],
            target_regions: Vec::new(),
            offtarget_regions: Vec::new(),
            variant_types_from_user: vec![VariantTypeFromUser::CommonRepeat],
            error_rate: None,
            likelihood_ratio_threshold: None,
            min_locus_coverage: None,
            plot_conditions: Vec::new(),
            extra_fields: None,
            known_motifs: Vec::new(),
            output_motif_composition: false,
            offtarget_discovery_variant_index: None,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::io::Read;
    use std::os::fd::FromRawFd;

    use super::*;
    use crate::util::temp_dir::TempDir;

    #[test]
    fn files_ending_in_gz_are_gzip_compressed() {
        let dir = TempDir::new();
        for name in ["out.json", "out.json.gz"] {
            let path = dir.path(name);
            let mut file = OutputFile::create(&path).unwrap();
            file.write_text("{\n").unwrap();
            file.write_text("}\n").unwrap();
            file.finish().unwrap();
            let bytes = std::fs::read(&path).unwrap();
            let mut text = String::new();
            if name.ends_with("gz") {
                flate2::read::MultiGzDecoder::new(&bytes[..])
                    .read_to_string(&mut text)
                    .unwrap();
            } else {
                text = String::from_utf8(bytes).unwrap();
            }
            assert_eq!(text, "{\n}\n");
        }
    }

    #[test]
    fn a_file_that_cannot_be_created_is_reported_with_the_reason() {
        let error = OutputFile::create("/nonexistent-directory/out.vcf")
            .err()
            .unwrap();
        assert_eq!(
            error.to_string(),
            "Failed to open /nonexistent-directory/out.vcf for writing (No such file or directory)"
        );
    }

    #[test]
    fn an_error_reported_only_by_close_is_a_write_error() {
        // No process can have this many files open, so close fails with EBADF. Nothing is written, so nothing fails
        // before the close.
        // SAFETY: the descriptor is not open, so no other owner's file can be affected.
        let file = unsafe { File::from_raw_fd(i32::MAX) };
        let output_file = OutputFile {
            path: "out.json".to_string(),
            writer: FileWriter::Plain(BufWriter::new(file)),
        };
        assert_eq!(
            output_file.finish().unwrap_err().to_string(),
            "Failed to write out.json (Bad file descriptor)"
        );
    }
}
