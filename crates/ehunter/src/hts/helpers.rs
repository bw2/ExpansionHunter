//! Path handling for BAM/CRAM files and their indexes, and decoding of BAM records into reads (port of
//! `core/HtsHelpers.{hh,cpp}`).

use std::ffi::CStr;

use rust_htslib::htslib;

use crate::core::read::{FullRead, LinearAlignmentStats, MateNumber, Read, ReadId};
use crate::Result;

/// htslib's `seq_nt16_str`: the base of each 4-bit BAM code.
const SEQ_NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// `seq_nt16_str` in lower case (`Cache_seq_nt16_str_lc`, `core/HtsHelpers.cpp:221-236`).
const SEQ_NT16_STR_LOWER: &[u8; 16] = b"=acmgrsvtwyhkdbn";
/// Bases with a quality at or below this are lowercased (`core/HtsHelpers.cpp:259-260`).
const LOW_BASE_QUALITY_CUTOFF: u8 = 20;

/// Splits a path or URL into the part before the first '?' or '#' and the rest (a URL query string or fragment, kept
/// unchanged so that a presigned URL's signature survives). Any path containing '?' or '#' is split, local ones too.
/// Port of `splitPathAndUrlSuffix` (`core/HtsHelpers.cpp:53-61`).
pub fn split_path_and_url_suffix(path_or_url: &str) -> (&str, &str) {
    match path_or_url.find(['?', '#']) {
        Some(suffix_start) => path_or_url.split_at(suffix_start),
        None => (path_or_url, ""),
    }
}

/// Whether a local path or URL, ignoring any query string or fragment, ends in ".cram". Port of `hasCramExtension`
/// (`core/HtsHelpers.cpp:112-118`).
pub fn has_cram_extension(hts_file_path: &str) -> bool {
    split_path_and_url_suffix(hts_file_path)
        .0
        .ends_with(".cram")
}

/// The index paths tried, in order, before htslib's own search when no index path is given: `<file>.bai` (or
/// `.crai`) appended to the path, then the `.bam` (or `.cram`) extension replaced, if the path has it. A URL's query
/// string or fragment is moved to the end of each. Attempts 1 and 2 of `openHtsIndex` (`core/HtsHelpers.cpp:68-110`).
pub fn candidate_index_paths(hts_file_path: &str, is_cram: bool) -> Vec<String> {
    let (index_extension, data_extension) = if is_cram {
        (".crai", ".cram")
    } else {
        (".bai", ".bam")
    };
    let (path_component, url_suffix) = split_path_and_url_suffix(hts_file_path);
    let mut paths = vec![format!("{path_component}{index_extension}{url_suffix}")];
    if let Some(stem) = path_component.strip_suffix(data_extension) {
        paths.push(format!("{stem}{index_extension}{url_suffix}"));
    }
    paths
}

/// A read-only view of a BAM record that htslib has filled in.
#[derive(Clone, Copy)]
pub struct RecordView<'a> {
    record: &'a htslib::bam1_t,
}

impl<'a> RecordView<'a> {
    pub(crate) fn new(record: &'a htslib::bam1_t) -> Self {
        Self { record }
    }

    /// The contig index of the alignment (-1 if unplaced).
    pub fn contig_id(&self) -> i32 {
        self.record.core.tid
    }

    /// The 0-based alignment start.
    pub fn position(&self) -> i64 {
        self.record.core.pos
    }

    /// The contig index of the mate (-1 if unplaced).
    pub fn mate_contig_id(&self) -> i32 {
        self.record.core.mtid
    }

    /// The 0-based alignment start of the mate.
    pub fn mate_position(&self) -> i64 {
        self.record.core.mpos
    }

    /// The SAM flag.
    pub fn flag(&self) -> u16 {
        self.record.core.flag
    }

    /// Whether any of the given bits (htslib's `BAM_F*`) is set in the SAM flag.
    fn has_any_flag(&self, bits: u32) -> bool {
        u32::from(self.flag()) & bits != 0
    }

    /// Whether the read is paired (flag 0x1); `HtsFileStreamer::currentIsPaired` (`sample/HtsFileStreamer.hh:97`).
    pub fn is_paired(&self) -> bool {
        self.has_any_flag(htslib::BAM_FPAIRED)
    }

    /// Neither secondary nor supplementary. Port of `isPrimaryAlignment` (`core/HtsHelpers.cpp:184-187`).
    pub fn is_primary_alignment(&self) -> bool {
        !self.has_any_flag(htslib::BAM_FSECONDARY | htslib::BAM_FSUPPLEMENTARY)
    }

    /// The record's data: name, CIGAR, bases, qualities and tags.
    fn data(&self) -> &'a [u8] {
        match usize::try_from(self.record.l_data) {
            // SAFETY: htslib keeps l_data bytes at data for as long as the record is not read into again, which the
            // borrow of the record prevents.
            Ok(length) if length > 0 && !self.record.data.is_null() => unsafe {
                std::slice::from_raw_parts(self.record.data, length)
            },
            _ => &[],
        }
    }

    /// The read name, up to its terminating NUL.
    fn qname(&self) -> &'a [u8] {
        let data = self.data();
        let name = &data[..usize::from(self.record.core.l_qname).min(data.len())];
        CStr::from_bytes_until_nul(name).map_or(name, CStr::to_bytes)
    }

    fn cigar_offset(&self) -> usize {
        usize::from(self.record.core.l_qname)
    }

    fn seq_offset(&self) -> usize {
        self.cigar_offset() + 4 * self.record.core.n_cigar as usize
    }

    fn read_length(&self) -> usize {
        usize::try_from(self.record.core.l_qseq).unwrap_or(0)
    }

    /// The fragment id and mate number (mate 1 if flag 0x40 is set, else mate 2). Fails on an empty name. Port of
    /// `decodeReadId` (`core/HtsHelpers.cpp:238-247`).
    pub fn decode_read_id(&self) -> Result<ReadId> {
        let mate_number = if self.has_any_flag(htslib::BAM_FREAD1) {
            MateNumber::FirstMate
        } else {
            MateNumber::SecondMate
        };
        ReadId::new(
            String::from_utf8_lossy(self.qname()).into_owned(),
            mate_number,
        )
    }

    /// The read with its bases, those with a base quality of 20 or less in lower case. Fails on an empty name or
    /// sequence. Port of `decodeRead` (`core/HtsHelpers.cpp:249-275`).
    pub fn decode_read(&self) -> Result<Read> {
        let read_id = self.decode_read_id()?;
        let data = self.data();
        let read_length = self.read_length();
        let seq_offset = self.seq_offset();
        let packed_bases = &data[seq_offset..seq_offset + read_length.div_ceil(2)];
        let quals = &data[seq_offset + read_length.div_ceil(2)..][..read_length];
        let bases: Vec<u8> = (0..read_length)
            .map(|index| {
                // bam_seqi: the high nibble holds the even positions
                let code = (packed_bases[index >> 1] >> ((!index & 1) << 2)) & 0xf;
                let converter = if quals[index] <= LOW_BASE_QUALITY_CUTOFF {
                    SEQ_NT16_STR_LOWER
                } else {
                    SEQ_NT16_STR
                };
                converter[usize::from(code)]
            })
            .collect();
        let bases = String::from_utf8(bases).expect("the base tables are ASCII");
        Read::new(read_id, bases, self.has_any_flag(htslib::BAM_FREVERSE))
    }

    /// The alignment's positions, MAPQ, flags and (for a mapped read) CIGAR. Positions are truncated to 32 bits as in
    /// C++. Port of `decodeAlignmentStats` (`core/HtsHelpers.cpp:156-182`).
    pub fn decode_alignment_stats(&self) -> LinearAlignmentStats {
        let core = &self.record.core;
        let is_mapped = !self.has_any_flag(htslib::BAM_FUNMAP);
        let cigar = if is_mapped && core.n_cigar > 0 {
            let data = self.data();
            let start = self.cigar_offset();
            data[start..start + 4 * core.n_cigar as usize]
                .chunks_exact(4)
                .map(|bytes| u32::from_ne_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]))
                .collect()
        } else {
            Vec::new()
        };
        LinearAlignmentStats {
            chrom_id: core.tid,
            pos: core.pos as i32,
            mapq: i32::from(core.qual),
            mate_chrom_id: core.mtid,
            mate_pos: core.mpos as i32,
            is_paired: self.is_paired(),
            is_mapped,
            is_mate_mapped: !self.has_any_flag(htslib::BAM_FMUNMAP),
            is_supplementary_alignment: self.has_any_flag(htslib::BAM_FSUPPLEMENTARY),
            is_secondary_alignment: self.has_any_flag(htslib::BAM_FSECONDARY),
            is_flagged_as_duplicate: self.has_any_flag(htslib::BAM_FDUP),
            is_flagged_as_failing_quality_checks: self.has_any_flag(htslib::BAM_FQCFAIL),
            cigar,
        }
    }

    /// The read with its alignment. Port of the `decodeRead(LinearAlignmentStats&)` methods of the readers
    /// (`sample/HtsFileSeeker.cpp:158-162`, `sample/HtsFileStreamer.cpp:192-196`).
    pub fn decode_full_read(&self) -> Result<FullRead> {
        let s = self.decode_alignment_stats();
        Ok(FullRead {
            r: self.decode_read()?,
            s,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn url_suffixes_are_split_off() {
        assert_eq!(
            split_path_and_url_suffix("https://host/a.bam?X-Sig=1#frag"),
            ("https://host/a.bam", "?X-Sig=1#frag")
        );
        assert_eq!(
            split_path_and_url_suffix("gs://bucket/a.cram#x?y"),
            ("gs://bucket/a.cram", "#x?y")
        );
        assert_eq!(
            split_path_and_url_suffix("/data/a.bam"),
            ("/data/a.bam", "")
        );
        // A local path is split too
        assert_eq!(
            split_path_and_url_suffix("/data/a?b.bam"),
            ("/data/a", "?b.bam")
        );
    }

    #[test]
    fn cram_extensions_are_recognized_before_any_url_suffix() {
        assert!(has_cram_extension("/data/sample.cram"));
        assert!(has_cram_extension("https://host/sample.cram?sig=a.bam"));
        assert!(!has_cram_extension("https://host/sample.bam?x=.cram"));
        assert!(!has_cram_extension("/data/sample.cram.bam"));
        assert!(!has_cram_extension("cram"));
    }

    #[test]
    fn index_candidates_keep_the_url_suffix() {
        assert_eq!(
            candidate_index_paths("/data/reads.bam", false),
            ["/data/reads.bam.bai", "/data/reads.bai"]
        );
        assert_eq!(
            candidate_index_paths("/data/reads.cram", true),
            ["/data/reads.cram.crai", "/data/reads.crai"]
        );
        assert_eq!(
            candidate_index_paths("https://host/reads.bam?X-Goog-Signature=ab.bam#f", false),
            [
                "https://host/reads.bam.bai?X-Goog-Signature=ab.bam#f",
                "https://host/reads.bai?X-Goog-Signature=ab.bam#f"
            ]
        );
        // The extension is replaced only if the path component has the data extension of the file's format
        assert_eq!(
            candidate_index_paths("s3://bucket/reads?part=1", false),
            ["s3://bucket/reads.bai?part=1"]
        );
        assert_eq!(
            candidate_index_paths("/data/reads.bam", true),
            ["/data/reads.bam.crai"]
        );
    }
}
