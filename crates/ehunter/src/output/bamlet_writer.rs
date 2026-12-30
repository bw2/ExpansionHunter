//! The bamlet (`--enable-bamlet-output`, `<prefix>_realigned.bam`): a BAM file with the reads of every aligned pair
//! that a locus's graph aligner placed at the locus, each with its graph alignment in the XG tag (port of
//! `io/BamletWriter.{hh,cpp}`).
//!
//! The records are written in a deterministic order with bounded memory (C++ writes them from every
//! worker thread through one queue, in no set order): by locus index, then fragment id, read 1 before read 2. Seeking
//! mode's workers each write the loci they genotype, in increasing locus index, to a file of their own (the final
//! bamlet when there is one worker); optimized-streaming mode writes one file per contig. Each file records how many
//! records each locus wrote, and [`merge_bamlets`] interleaves the files by locus index. Within a locus the analyzer
//! gives its pairs in fragment-id order, read 1 first.

use std::ffi::{c_char, CString};
use std::ptr;

use graphtools::graphcore::graph_reference_mapping::{GraphReferenceMapping, ReferenceInterval};
use graphtools::GraphAlignment;
use rust_htslib::htslib;

use crate::core::contig_info::ReferenceContigInfo;
use crate::locus::locus_specification::LocusSpecification;
use crate::{Error, Result};

/// The tag holding a record's graph alignment: `<graph id>,<path start>,<graph CIGAR>` (`graphAlignmentBamTag`,
/// `io/BamletWriter.cpp:259`).
const GRAPH_ALIGNMENT_TAG: &[u8; 2] = b"XG";

/// One read of an aligned pair, as the bamlet writes it: the read oriented as it was aligned, its mate number and
/// strands, and its graph alignment (the arguments of `BamletWriter::write`, `io/BamletWriter.hh:56-58`).
#[derive(Debug, Clone)]
pub struct BamletAlignment {
    pub fragment_name: String,
    pub query: String,
    pub is_first_mate: bool,
    pub is_reversed: bool,
    pub is_mate_reversed: bool,
    pub alignment: GraphAlignment,
}

/// The records of one locus in a worker's bamlet: its locus index and how many records it wrote.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LocusRecords {
    pub locus_index: usize,
    pub num_records: usize,
}

/// `<graph id>,<path start>,<graph CIGAR>` (`summarizeAlignment`, `io/BamletWriter.cpp:250-257`)
fn summarize_alignment(graph_id: &str, alignment: &GraphAlignment) -> String {
    format!(
        "{graph_id},{},{}",
        alignment.path().start_position(),
        alignment.generate_cigar()
    )
}

/// The base qualities of a read: 40 for an uppercase base, 0 for any other (`extractQualityScores`,
/// `io/BamletWriter.cpp:261-275`).
fn extract_quality_scores(query: &str) -> Vec<u8> {
    query
        .bytes()
        .map(|base| if base.is_ascii_uppercase() { 40 } else { 0 })
        .collect()
}

/// A BAM header holding only `@HD VN:1.4 SO:unknown` as text and the contigs of `contig_info` as its reference list
/// (`writeHeader`, `io/BamletWriter.cpp:193-216`).
fn new_header(contig_info: &ReferenceContigInfo) -> Result<*mut htslib::sam_hdr_t> {
    const TEXT: &str = "@HD\tVN:1.4\tSO:unknown\n";
    let allocation_error = || Error::msg("Failed to allocate the bamlet header");
    let num_contigs = contig_info.num_contigs();
    // SAFETY: the header's buffers are allocated with malloc/calloc, which sam_hdr_destroy frees with free; each is
    // checked before it is stored, and the header is destroyed on every error path after it is created.
    unsafe {
        let header = htslib::sam_hdr_init();
        if header.is_null() {
            return Err(allocation_error());
        }
        let text = CString::new(TEXT).map_err(|_| allocation_error())?;
        let fill = || -> Option<()> {
            (*header).text = libc::strdup(text.as_ptr());
            if (*header).text.is_null() {
                return None;
            }
            (*header).l_text = TEXT.len();
            let count = num_contigs.max(0) as usize;
            (*header).target_len = libc::calloc(count.max(1), size_of::<u32>()).cast();
            (*header).target_name = libc::calloc(count.max(1), size_of::<*mut c_char>()).cast();
            if (*header).target_len.is_null() || (*header).target_name.is_null() {
                return None;
            }
            (*header).n_targets = num_contigs;
            for index in 0..num_contigs {
                let name = CString::new(contig_info.contig_name(index)).ok()?;
                let copy = libc::strdup(name.as_ptr());
                if copy.is_null() {
                    return None;
                }
                *(*header).target_name.add(index as usize) = copy;
                *(*header).target_len.add(index as usize) = contig_info.contig_size(index) as u32;
            }
            Some(())
        };
        if fill().is_none() {
            htslib::sam_hdr_destroy(header);
            return Err(allocation_error());
        }
        Ok(header)
    }
}

/// An open BAM file and its header.
struct BamFile {
    path: String,
    file: *mut htslib::htsFile,
    header: *mut htslib::sam_hdr_t,
}

impl BamFile {
    /// Creates (or truncates) a BAM file and writes the bamlet header. Fails with "Failed to open bamlet output file:
    /// <path>" if the file cannot be created, as `BamletWriterImpl`'s constructor does (`io/BamletWriter.cpp:67-102`).
    fn create(path: &str, contig_info: &ReferenceContigInfo) -> Result<Self> {
        let open_error = || Error::msg(format!("Failed to open bamlet output file: {path}"));
        let c_path = CString::new(path).map_err(|_| open_error())?;
        // SAFETY: both strings are NUL-terminated.
        let file = unsafe { htslib::hts_open(c_path.as_ptr(), c"wb".as_ptr()) };
        if file.is_null() {
            return Err(open_error());
        }
        let mut bam_file = Self {
            path: path.to_string(),
            file,
            header: ptr::null_mut(),
        };
        bam_file.header = new_header(contig_info)?;
        // SAFETY: the file is open for writing and the header is valid.
        if unsafe { htslib::sam_hdr_write(bam_file.file, bam_file.header) } != 0 {
            return Err(Error::msg("Failed to write header"));
        }
        Ok(bam_file)
    }

    /// Opens a BAM file for reading and reads its header.
    fn open(path: &str) -> Result<Self> {
        let open_error = || Error::msg(format!("Failed to read BAM file {path}"));
        let c_path = CString::new(path).map_err(|_| open_error())?;
        // SAFETY: both strings are NUL-terminated.
        let file = unsafe { htslib::hts_open(c_path.as_ptr(), c"r".as_ptr()) };
        if file.is_null() {
            return Err(open_error());
        }
        let mut bam_file = Self {
            path: path.to_string(),
            file,
            header: ptr::null_mut(),
        };
        // SAFETY: the file is open for reading.
        bam_file.header = unsafe { htslib::sam_hdr_read(bam_file.file) };
        if bam_file.header.is_null() {
            return Err(Error::msg(format!("Failed to read header of {path}")));
        }
        Ok(bam_file)
    }

    /// Writes a record; false if it could not be written.
    fn write(&mut self, record: *const htslib::bam1_t) -> bool {
        // SAFETY: the file is open for writing with this header, and the record is valid.
        unsafe { htslib::sam_write1(self.file, self.header, record) >= 0 }
    }

    /// Closes the file, which writes the last BGZF block and the end-of-file marker; false if that failed.
    fn close(&mut self) -> bool {
        let file = std::mem::replace(&mut self.file, ptr::null_mut());
        // SAFETY: the file came from hts_open and is closed only here.
        file.is_null() || unsafe { htslib::hts_close(file) } == 0
    }
}

impl Drop for BamFile {
    fn drop(&mut self) {
        self.close();
        if !self.header.is_null() {
            // SAFETY: the header came from sam_hdr_init or sam_hdr_read and is destroyed only here.
            unsafe { htslib::sam_hdr_destroy(self.header) };
        }
    }
}

/// A record buffer (`bam1_t`).
struct BamRecord(*mut htslib::bam1_t);

impl BamRecord {
    fn new() -> Result<Self> {
        // SAFETY: bam_init1 returns a zeroed record or null.
        let record = unsafe { htslib::bam_init1() };
        if record.is_null() {
            return Err(Error::msg("Failed to allocate a BAM record"));
        }
        Ok(Self(record))
    }
}

impl Drop for BamRecord {
    fn drop(&mut self) {
        // SAFETY: the record came from bam_init1 and is destroyed only here.
        unsafe { htslib::bam_destroy1(self.0) };
    }
}

/// Writes the bamlet records of the loci one worker genotypes, to one BAM file (port of `BamletWriterImpl`,
/// `io/BamletWriter.{hh,cpp}`, without its writer thread and per-locus registry: each call gives the locus's
/// specification). A record that cannot be written is reported by [`BamletWriter::finish`], as C++ reports a failure
/// of its writer thread; nothing more is written after it.
pub struct BamletWriter {
    bam_file: BamFile,
    record: BamRecord,
    contig_info: ReferenceContigInfo,
    /// The locus whose records are being written
    locus_index: usize,
    locus_records: Vec<LocusRecords>,
    write_failed: bool,
}

// SAFETY: the htslib handles are not tied to the thread that created them, and a BamletWriter is used by one thread at
// a time (it is not Sync).
unsafe impl Send for BamletWriter {}

impl BamletWriter {
    /// Creates the file and writes the header, which lists the contigs of the reads file.
    pub fn create(path: &str, contig_info: &ReferenceContigInfo) -> Result<Self> {
        Ok(Self {
            bam_file: BamFile::create(path, contig_info)?,
            record: BamRecord::new()?,
            contig_info: contig_info.clone(),
            locus_index: 0,
            locus_records: Vec::new(),
            write_failed: false,
        })
    }

    /// The records written from now on belong to the locus with this catalog index; loci must be started in
    /// increasing index order.
    pub fn start_locus(&mut self, locus_index: usize) {
        self.locus_index = locus_index;
    }

    /// Writes one record per read: placed where the start of its graph path projects onto the reference (by the
    /// locus's node-to-reference projection), flagged as unmapped and paired with an unmapped mate, with the read's
    /// strand and mate number, no CIGAR, qualities 40 for uppercase bases and 0 for the others, and the graph alignment
    /// in the XG tag. Fails, as C++ throws, if the path start cannot be projected (for example a path starting at the
    /// end of its first node) or a projected contig is not in the header (`BamletWriterImpl::write`,
    /// `io/BamletWriter.cpp:218-351`).
    pub fn write_alignments(
        &mut self,
        locus_spec: &LocusSpecification,
        alignments: &[BamletAlignment],
    ) -> Result<()> {
        if alignments.is_empty() {
            return Ok(());
        }
        let graph = locus_spec.region_graph();
        // `initLocusSpec` (`io/BamletWriter.cpp:104-124`)
        let mut reference_mapping = GraphReferenceMapping::new();
        for (node_id, region) in locus_spec
            .reference_projection_of_nodes()
            .iter()
            .enumerate()
        {
            let interval = ReferenceInterval::new(
                self.contig_info.contig_name(region.contig_index),
                region.start as i32,
                region.end as i32,
            )?;
            reference_mapping.add_mapping(graph, node_id as _, interval)?;
        }

        for alignment in alignments {
            // An alignment whose path maps nowhere gets the empty interval, which C++ cannot build: "Invalid Interval"
            let interval = match reference_mapping.map_path(graph, alignment.alignment.path())? {
                Some(interval) => interval,
                None => ReferenceInterval::new("", -1, -1)?,
            };
            let tid = self
                .contig_info
                .contig_id(interval.contig())
                .map_err(|_| Error::msg(format!("Unknown contig name {}", interval.contig())))?;
            self.write_record(tid, interval.start(), graph.graph_id(), alignment);
        }
        Ok(())
    }

    /// Builds and writes one record (`io/BamletWriter.cpp:277-351`); a failure is kept for [`Self::finish`].
    fn write_record(
        &mut self,
        tid: i32,
        position: i32,
        graph_id: &str,
        alignment: &BamletAlignment,
    ) {
        if self.write_failed {
            return;
        }
        let mut flag = htslib::BAM_FUNMAP + htslib::BAM_FPAIRED + htslib::BAM_FMUNMAP;
        if alignment.is_reversed {
            flag += htslib::BAM_FREVERSE;
        }
        if alignment.is_mate_reversed {
            flag += htslib::BAM_FMREVERSE;
        }
        flag += if alignment.is_first_mate {
            htslib::BAM_FREAD1
        } else {
            htslib::BAM_FREAD2
        };
        let qualities = extract_quality_scores(&alignment.query);
        let mut encoding = summarize_alignment(graph_id, &alignment.alignment).into_bytes();
        encoding.push(0);
        let record = self.record.0;
        // SAFETY: the record is valid; the name, sequence and quality buffers are valid for the lengths given; the tag
        // value is NUL-terminated and valid for its length.
        let written = unsafe {
            htslib::bam_set1(
                record,
                alignment.fragment_name.len(),
                alignment.fragment_name.as_ptr().cast(),
                flag as u16,
                tid,
                i64::from(position),
                0,
                0,
                ptr::null(),
                -1,
                -1,
                0,
                alignment.query.len(),
                alignment.query.as_ptr().cast(),
                qualities.as_ptr().cast(),
                encoding.len(),
            ) >= 0
                && {
                    // C++ leaves the bin at 0
                    (*record).core.bin = 0;
                    htslib::bam_aux_append(
                        record,
                        GRAPH_ALIGNMENT_TAG.as_ptr().cast(),
                        b'Z' as c_char,
                        encoding.len() as i32,
                        encoding.as_ptr(),
                    ) == 0
                }
                && self.bam_file.write(record)
        };
        if written {
            match self.locus_records.last_mut() {
                Some(last) if last.locus_index == self.locus_index => last.num_records += 1,
                _ => self.locus_records.push(LocusRecords {
                    locus_index: self.locus_index,
                    num_records: 1,
                }),
            }
        } else {
            self.write_failed = true;
        }
    }

    /// Completes the file and returns how many records each locus wrote, in locus order. Fails with "Cannot write
    /// alignment" if a record could not be written, and with "Failed to finish writing bamlet output file <path>" if
    /// closing the file (which writes its last block and end-of-file marker) failed (`finish`,
    /// `io/BamletWriter.cpp:132-162`).
    pub fn finish(mut self) -> Result<Vec<LocusRecords>> {
        if self.write_failed {
            return Err(Error::msg("Cannot write alignment"));
        }
        if !self.bam_file.close() {
            return Err(Error::msg(format!(
                "Failed to finish writing bamlet output file {}",
                self.bam_file.path
            )));
        }
        Ok(self.locus_records)
    }
}

/// Writes the bamlet at `output_path` from the workers' bamlets, each given with the records of its loci (as
/// [`BamletWriter::finish`] returns them): the loci's records in increasing locus index, each locus's records in the
/// order they were written. Every locus is in one worker's bamlet, so this interleaves the files without holding more
/// than one record in memory.
pub fn merge_bamlets(
    output_path: &str,
    contig_info: &ReferenceContigInfo,
    parts: &[(String, Vec<LocusRecords>)],
) -> Result<()> {
    let mut output = BamFile::create(output_path, contig_info)?;
    let mut inputs = parts
        .iter()
        .map(|(path, _)| BamFile::open(path))
        .collect::<Result<Vec<_>>>()?;
    let mut runs: Vec<(LocusRecords, usize)> = parts
        .iter()
        .enumerate()
        .flat_map(|(part_index, (_, locus_records))| {
            locus_records
                .iter()
                .map(move |records| (*records, part_index))
        })
        .collect();
    runs.sort_by_key(|(records, _)| records.locus_index);

    let record = BamRecord::new()?;
    for (records, part_index) in runs {
        let input = &mut inputs[part_index];
        for _ in 0..records.num_records {
            // SAFETY: the file is open for reading with its header, and the record is valid.
            if unsafe { htslib::sam_read1(input.file, input.header, record.0) } < 0 {
                return Err(Error::msg(format!(
                    "Failed to read a record from {}",
                    input.path
                )));
            }
            if !output.write(record.0) {
                return Err(Error::msg("Cannot write alignment"));
            }
        }
    }
    if !output.close() {
        return Err(Error::msg(format!(
            "Failed to finish writing bamlet output file {output_path}"
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    //! `BamletWriterTest.cpp`, then Rust-only tests of the record fields and the merge.

    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
    use rust_htslib::bam::{self, Read as _};

    use super::*;
    use crate::catalog::blueprint::decode_features_from_regex;
    use crate::catalog::region_graph::make_region_graph;
    use crate::core::common::ChromType;
    use crate::core::genomic_region::GenomicRegion;
    use crate::core::params::GenotyperParameters;
    use crate::util::temp_dir::TempDir;

    const LOCUS_ID: &str = "TestLocus";
    /// (flag, tid, pos, mtid, mpos, qualities, XG tag) of a record
    type RecordSummary = (u16, i32, i64, i32, i64, Vec<u8>, String);
    /// The record names written for each locus index of a worker's bamlet
    type LociRecordNames<'a> = Vec<(usize, Vec<&'a str>)>;
    /// An odd length, so the last byte of each record's 4-bit-per-base sequence holds a single base
    const QUERY: &str = "ATTCGACAG";

    fn contig_info() -> ReferenceContigInfo {
        ReferenceContigInfo::new(vec![("chr1".to_string(), 1000)])
    }

    /// ATTCGA(CAG)*ATGTCG at chr1:94-112, whose first node alone projects onto the reference, at chr1:100-106
    fn locus_spec(locus_id: &str, projection: Vec<GenomicRegion>) -> LocusSpecification {
        LocusSpecification::new(
            locus_id.to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, 94, 112)],
            make_region_graph(
                &decode_features_from_regex("ATTCGA(CAG)*ATGTCG").unwrap(),
                locus_id,
            )
            .unwrap(),
            projection,
            GenotyperParameters::new(10.0),
            false,
            Vec::new(),
            None,
            Vec::new(),
        )
    }

    fn test_locus_spec() -> LocusSpecification {
        locus_spec(LOCUS_ID, vec![GenomicRegion::new(0, 100, 106)])
    }

    fn alignment(locus_spec: &LocusSpecification, fragment_name: &str) -> BamletAlignment {
        BamletAlignment {
            fragment_name: fragment_name.to_string(),
            query: QUERY.to_string(),
            is_first_mate: true,
            is_reversed: false,
            is_mate_reversed: false,
            alignment: decode_graph_alignment(0, "0[6M]1[3M]", locus_spec.region_graph()).unwrap(),
        }
    }

    /// The records of a finished bamlet
    fn read_records(path: &str) -> Vec<bam::Record> {
        let mut reader = bam::Reader::from_path(path).unwrap();
        reader.records().map(|record| record.unwrap()).collect()
    }

    /// Runs `child` in a copy of this test process that runs only the test `test_name` (so that lowering the file size
    /// limit there affects no other test), and checks that it succeeds.
    fn run_in_child_process(test_name: &str, child: impl FnOnce()) {
        const CHILD_VARIABLE: &str = "EH_BAMLET_WRITER_TEST_CHILD";
        if std::env::var(CHILD_VARIABLE).as_deref() == Ok(test_name) {
            child();
            return;
        }
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                &format!("output::bamlet_writer::tests::{test_name}"),
                "--test-threads",
                "1",
            ])
            .env(CHILD_VARIABLE, test_name)
            .output()
            .unwrap();
        // The child must have run the test, and it passed
        assert!(
            output.status.success()
                && String::from_utf8_lossy(&output.stdout).contains("test result: ok. 1 passed"),
            "{}",
            String::from_utf8_lossy(&output.stdout)
        );
    }

    /// Lowers the process's file size limit to `max_file_size` bytes, so that writes past it fail with EFBIG, as on a
    /// full disk, instead of raising SIGXFSZ (`FileSizeLimit`, `BamletWriterTest.cpp:48-70`)
    fn limit_file_size(max_file_size: u64) {
        // SAFETY: plain calls with a valid limit structure.
        unsafe {
            libc::signal(libc::SIGXFSZ, libc::SIG_IGN);
            let mut limit = libc::rlimit {
                rlim_cur: 0,
                rlim_max: 0,
            };
            libc::getrlimit(libc::RLIMIT_FSIZE, &mut limit);
            limit.rlim_cur = max_file_size;
            libc::setrlimit(libc::RLIMIT_FSIZE, &limit);
        }
    }

    #[test]
    fn the_unused_half_of_an_odd_length_reads_last_sequence_byte_is_zero() {
        let dir = TempDir::new();
        let bamlet = dir.path("out.bam");
        let spec = test_locus_spec();
        let mut writer = BamletWriter::create(&bamlet, &contig_info()).unwrap();
        let fragment_name = "x".repeat(40);
        for _ in 0..20 {
            writer
                .write_alignments(&spec, &[alignment(&spec, &fragment_name)])
                .unwrap();
        }
        writer.finish().unwrap();

        // A=1, C=2, G=4, T=8, two bases per byte, first base in the high nibble
        let records = read_records(&bamlet);
        assert_eq!(records.len(), 20);
        for record in records {
            assert_eq!(record.seq().encoded, [0x18, 0x82, 0x41, 0x21, 0x40]);
        }
    }

    #[test]
    fn finish_completes_the_file() {
        let dir = TempDir::new();
        let bamlet = dir.path("out.bam");
        let spec = test_locus_spec();
        let mut writer = BamletWriter::create(&bamlet, &contig_info()).unwrap();
        writer
            .write_alignments(&spec, &[alignment(&spec, "fragment")])
            .unwrap();
        writer.finish().unwrap();

        let c_path = CString::new(bamlet.as_str()).unwrap();
        // SAFETY: the path is NUL-terminated; the handle is checked and closed.
        unsafe {
            let file = htslib::bgzf_open(c_path.as_ptr(), c"r".as_ptr());
            assert!(!file.is_null());
            assert_eq!(htslib::bgzf_check_EOF(file), 1);
            htslib::bgzf_close(file);
        }
        assert_eq!(read_records(&bamlet).len(), 1);
    }

    #[test]
    fn finish_reports_a_failed_close() {
        run_in_child_process("finish_reports_a_failed_close", || {
            let dir = TempDir::new();
            let bamlet = dir.path("out.bam");
            let spec = test_locus_spec();
            let mut writer = BamletWriter::create(&bamlet, &contig_info()).unwrap();
            writer
                .write_alignments(&spec, &[alignment(&spec, "fragment")])
                .unwrap();
            // The record is still buffered, so nothing fails until closing writes it and the end-of-file marker
            limit_file_size(std::fs::metadata(&bamlet).unwrap().len());
            let error = writer.finish().unwrap_err();
            assert_eq!(
                error.to_string(),
                format!("Failed to finish writing bamlet output file {}", bamlet)
            );
        });
    }

    #[test]
    fn finish_reports_a_failed_record_write() {
        run_in_child_process("finish_reports_a_failed_record_write", || {
            let dir = TempDir::new();
            let bamlet = dir.path("out.bam");
            let spec = test_locus_spec();
            let mut writer = BamletWriter::create(&bamlet, &contig_info()).unwrap();
            limit_file_size(std::fs::metadata(&bamlet).unwrap().len());
            // Many BGZF blocks' worth, so a write fails part way through, and records keep coming after that
            for read_index in 0..20000 {
                writer
                    .write_alignments(&spec, &[alignment(&spec, &format!("fragment{read_index}"))])
                    .unwrap();
            }
            assert_eq!(
                writer.finish().unwrap_err().to_string(),
                "Cannot write alignment"
            );
        });
    }

    /// Adapted from `AlignmentsOfARemovedLocusAreNotWritten`: the writer keeps no table of loci (each call gives its
    /// locus), so the property checked is that each locus's records are placed by its own projection and counted for
    /// it.
    #[test]
    fn alignments_are_placed_by_the_projection_of_the_locus_they_are_written_with() {
        let dir = TempDir::new();
        let bamlet = dir.path("out.bam");
        let first = test_locus_spec();
        let second = locus_spec("OtherLocus", vec![GenomicRegion::new(0, 500, 506)]);
        let mut writer = BamletWriter::create(&bamlet, &contig_info()).unwrap();
        writer.start_locus(3);
        writer
            .write_alignments(&first, &[alignment(&first, "kept")])
            .unwrap();
        writer.start_locus(7);
        writer
            .write_alignments(
                &second,
                &[alignment(&second, "other1"), alignment(&second, "other2")],
            )
            .unwrap();
        writer.write_alignments(&second, &[]).unwrap();
        assert_eq!(
            writer.finish().unwrap(),
            [
                LocusRecords {
                    locus_index: 3,
                    num_records: 1
                },
                LocusRecords {
                    locus_index: 7,
                    num_records: 2
                }
            ]
        );
        let positions: Vec<(Vec<u8>, i64)> = read_records(&bamlet)
            .iter()
            .map(|record| (record.qname().to_vec(), record.pos()))
            .collect();
        assert_eq!(
            positions,
            [
                (b"kept".to_vec(), 100),
                (b"other1".to_vec(), 500),
                (b"other2".to_vec(), 500)
            ]
        );
    }

    // Rust-only tests

    /// The fields of `BamletWriterImpl::write` (`io/BamletWriter.cpp:277-351`)
    #[test]
    fn records_are_unmapped_pairs_placed_at_the_path_start_with_the_graph_alignment() {
        let dir = TempDir::new();
        let bamlet = dir.path("out.bam");
        let spec = test_locus_spec();
        let mut writer = BamletWriter::create(&bamlet, &contig_info()).unwrap();
        let mut read2 = alignment(&spec, "pair");
        read2.query = "ATTcGACAg".to_string();
        read2.is_first_mate = false;
        read2.is_reversed = true;
        read2.alignment =
            decode_graph_alignment(2, "0[4M]1[3M]2[2M]", spec.region_graph()).unwrap();
        writer
            .write_alignments(&spec, &[alignment(&spec, "pair"), read2])
            .unwrap();
        writer.finish().unwrap();

        let mut reader = bam::Reader::from_path(&bamlet).unwrap();
        assert_eq!(reader.header().target_count(), 1);
        assert_eq!(reader.header().tid2name(0), b"chr1");
        assert_eq!(reader.header().target_len(0), Some(1000));
        let records: Vec<bam::Record> = reader.records().map(|record| record.unwrap()).collect();
        let summary: Vec<RecordSummary> = records
            .iter()
            .map(|record| {
                let bam::record::Aux::String(tag) = record.aux(b"XG").unwrap() else {
                    panic!("XG is not a string");
                };
                (
                    record.flags(),
                    record.tid(),
                    record.pos(),
                    record.mtid(),
                    record.mpos(),
                    record.qual().to_vec(),
                    tag.to_string(),
                )
            })
            .collect();
        assert_eq!(
            summary,
            [
                (
                    1 + 4 + 8 + 64,
                    0,
                    100,
                    -1,
                    -1,
                    vec![40; 9],
                    "TestLocus,0,0[6M]1[3M]".to_string()
                ),
                (
                    1 + 4 + 8 + 16 + 128,
                    0,
                    102,
                    -1,
                    -1,
                    vec![40, 40, 40, 0, 40, 40, 40, 40, 0],
                    "TestLocus,2,0[4M]1[3M]2[2M]".to_string()
                ),
            ]
        );
        assert!(records
            .iter()
            .all(|record| record.cigar_len() == 0 && record.mapq() == 0));
    }

    #[test]
    fn a_path_that_starts_on_a_node_without_a_projection_cannot_be_placed() {
        let dir = TempDir::new();
        let bamlet = dir.path("out.bam");
        let spec = test_locus_spec();
        let mut writer = BamletWriter::create(&bamlet, &contig_info()).unwrap();
        let mut unplaced = alignment(&spec, "unplaced");
        unplaced.alignment = decode_graph_alignment(0, "1[3M]2[6M]", spec.region_graph()).unwrap();
        // C++ builds the interval ("", -1, -1), which its constructor rejects
        assert_eq!(
            writer
                .write_alignments(&spec, &[unplaced])
                .unwrap_err()
                .to_string(),
            "Invalid Interval"
        );
        assert!(writer.finish().unwrap().is_empty());
    }

    #[test]
    fn merging_interleaves_the_workers_bamlets_by_locus_index() {
        let spec = test_locus_spec();
        let dir = TempDir::new();
        let parts: [(&str, LociRecordNames); 3] = [
            ("worker0.bam", vec![(0, vec!["a1", "a2"]), (3, vec!["d1"])]),
            (
                "worker1.bam",
                vec![(1, vec!["b1"]), (2, vec!["c1", "c2"]), (5, vec!["f1"])],
            ),
            ("worker2.bam", Vec::new()),
        ];
        let mut finished = Vec::new();
        for (file_name, loci) in parts {
            let bamlet = dir.path(file_name);
            let mut writer = BamletWriter::create(&bamlet, &contig_info()).unwrap();
            for (locus_index, names) in loci {
                writer.start_locus(locus_index);
                let alignments: Vec<BamletAlignment> =
                    names.iter().map(|name| alignment(&spec, name)).collect();
                writer.write_alignments(&spec, &alignments).unwrap();
            }
            finished.push((bamlet, writer.finish().unwrap()));
        }
        let merged = dir.path("merged.bam");
        merge_bamlets(&merged, &contig_info(), &finished).unwrap();
        let names: Vec<String> = read_records(&merged)
            .iter()
            .map(|record| String::from_utf8_lossy(record.qname()).into_owned())
            .collect();
        assert_eq!(names, ["a1", "a2", "b1", "c1", "c2", "d1", "f1"]);
    }
}
