//! One open BAM/CRAM file: the htslib handles behind every reader (the shared parts of `sample/HtsFileSeeker.cpp`,
//! `sample/HtsFileStreamer.cpp`, `sample/MateExtractor.cpp` and `core/HtsHelpers.cpp`).
//!
//! htslib is called directly: the readers need `sam_index_load3` with explicit index paths, `CRAM_OPT_REQUIRED_FIELDS`,
//! the CRAM end-of-file checks and the exact `sam_itr_next`/`sam_read1` return codes, which rust-htslib's readers do
//! not expose. A path containing "://" is opened by htslib as a URL (gs://, s3://, http(s)://), exactly as given.

use std::ffi::{c_int, CStr, CString};
use std::ptr;

use rust_htslib::htslib;

use crate::core::contig_info::ReferenceContigInfo;
use crate::core::genomic_region::GenomicRegion;
use crate::hts::helpers::{candidate_index_paths, RecordView};
use crate::{Error, Result};

/// An open BAM/CRAM file with its header, an optional index and region iterator, and one record that each read fills.
/// Not shared between threads: each worker opens its own.
pub struct ReadSource {
    path: String,
    file: *mut htslib::htsFile,
    header: *mut htslib::sam_hdr_t,
    record: *mut htslib::bam1_t,
    index: *mut htslib::hts_idx_t,
    iterator: *mut htslib::hts_itr_t,
    contig_info: ReferenceContigInfo,
}

// SAFETY: htslib handles are not tied to the thread that created them. ReadSource is not Sync, so they are never used
// from two threads at once.
unsafe impl Send for ReadSource {}

impl Drop for ReadSource {
    /// Releases the handles in the order of `HtsFileStreamer::releaseHandles` (`sample/HtsFileStreamer.cpp:198-235`).
    fn drop(&mut self) {
        // SAFETY: each non-null pointer was created by the matching htslib function and is released only here.
        unsafe {
            if !self.record.is_null() {
                htslib::bam_destroy1(self.record);
            }
            if !self.iterator.is_null() {
                htslib::hts_itr_destroy(self.iterator);
            }
            if !self.index.is_null() {
                htslib::hts_idx_destroy(self.index);
            }
            if !self.header.is_null() {
                htslib::sam_hdr_destroy(self.header);
            }
            if !self.file.is_null() {
                htslib::hts_close(self.file);
            }
        }
    }
}

/// The fields `restrictCramDecodingToUsedFields` asks htslib to decode (`core/HtsHelpers.cpp:120-124`).
const CRAM_REQUIRED_FIELDS: u32 = htslib::sam_fields_SAM_QNAME
    | htslib::sam_fields_SAM_FLAG
    | htslib::sam_fields_SAM_RNAME
    | htslib::sam_fields_SAM_POS
    | htslib::sam_fields_SAM_MAPQ
    | htslib::sam_fields_SAM_CIGAR
    | htslib::sam_fields_SAM_RNEXT
    | htslib::sam_fields_SAM_PNEXT
    | htslib::sam_fields_SAM_SEQ
    | htslib::sam_fields_SAM_QUAL;

impl ReadSource {
    /// Opens a file or URL, sets the reference for CRAM decoding, restricts CRAM decoding to the fields the read
    /// decoders use, and reads the header. Port of `openFile`/`openHtsFile` and `loadHeader`
    /// (`sample/HtsFileSeeker.cpp:70-98`, `sample/HtsFileStreamer.cpp:32-77`, `sample/MateExtractor.cpp:424-452`).
    ///
    /// The decompression thread pool of `HtsFileStreamer` is not ported: every C++ caller gets a single thread (the
    /// `--threads 1` path passes `min(threadCount, 12)`, `sample/HtsLowMemStreamingSampleAnalysis.cpp:500, 1279-1309,
    /// 1355-1356, 1480-1481`), and with a pool htslib (1.19.1, the bundled 1.23 and 1.25 alike) can hang in
    /// `bgzf_check_EOF` on a truncated BAM.
    pub fn open(hts_file_path: &str, reference_path: &str) -> Result<Self> {
        let mut source = Self {
            path: hts_file_path.to_string(),
            file: ptr::null_mut(),
            header: ptr::null_mut(),
            record: ptr::null_mut(),
            index: ptr::null_mut(),
            iterator: ptr::null_mut(),
            contig_info: ReferenceContigInfo::new(Vec::new()),
        };
        let open_failed = || Error::msg(format!("Failed to read BAM file {hts_file_path}"));
        let c_path = CString::new(hts_file_path).map_err(|_| open_failed())?;
        // SAFETY: both strings are NUL-terminated.
        source.file = unsafe { htslib::hts_open(c_path.as_ptr(), c"r".as_ptr()) };
        if source.file.is_null() {
            return Err(open_failed());
        }

        // Required for parsing some CRAMs
        let set_reference_failed =
            || Error::msg(format!("Failed to set index of: {reference_path}"));
        let c_reference = CString::new(reference_path).map_err(|_| set_reference_failed())?;
        // SAFETY: the file is open and htslib copies the string.
        if unsafe { htslib::hts_set_fai_filename(source.file, c_reference.as_ptr()) } != 0 {
            return Err(set_reference_failed());
        }
        // htslib applies this to CRAM files only; C++ ignores the return code
        // SAFETY: CRAM_OPT_REQUIRED_FIELDS takes one int.
        unsafe {
            htslib::hts_set_opt(
                source.file,
                htslib::hts_fmt_option_CRAM_OPT_REQUIRED_FIELDS,
                CRAM_REQUIRED_FIELDS as c_int,
            )
        };

        // SAFETY: the file is open.
        source.header = unsafe { htslib::sam_hdr_read(source.file) };
        if source.header.is_null() {
            return Err(Error::msg(format!(
                "Failed to read header of {hts_file_path}"
            )));
        }
        // SAFETY: the header was just read.
        source.contig_info = decode_contig_info(unsafe { &*source.header });
        // SAFETY: bam_init1 only allocates.
        source.record = unsafe { htslib::bam_init1() };
        if source.record.is_null() {
            return Err(Error::msg("Failed to allocate a BAM record"));
        }
        Ok(source)
    }

    /// Opens a file or URL as [`Self::open`] does, and loads its index as [`Self::load_index`] does.
    pub fn open_with_index(
        hts_file_path: &str,
        index_path: &str,
        reference_path: &str,
    ) -> Result<Self> {
        let mut source = Self::open(hts_file_path, reference_path)?;
        source.load_index(index_path)?;
        Ok(source)
    }

    /// The path or URL the file was opened from.
    pub fn path(&self) -> &str {
        &self.path
    }

    /// The contigs of the file's header.
    pub fn contig_info(&self) -> &ReferenceContigInfo {
        &self.contig_info
    }

    fn file(&self) -> &htslib::htsFile {
        // SAFETY: the file stays open for the lifetime of self.
        unsafe { &*self.file }
    }

    /// Whether the file is a CRAM.
    pub fn is_cram(&self) -> bool {
        self.file().format.format == htslib::htsExactFormat_cram
    }

    /// Whether an index is loaded.
    pub fn has_index(&self) -> bool {
        !self.index.is_null()
    }

    /// Loads the index: the given index path or URL, or else `<file>.bai`/`.crai`, then the file name with its
    /// extension replaced, then whatever htslib's own search finds (the only way a .csi is found). A URL's query string
    /// or fragment is kept. Fails with "Failed to read index of <path>" if no index is found. Port of `openHtsIndex`
    /// (`core/HtsHelpers.cpp:68-110`).
    pub fn load_index(&mut self, hts_index_path: &str) -> Result<()> {
        let load_failed = || Error::msg(format!("Failed to read index of {}", self.path));
        let c_path = CString::new(self.path.as_str()).map_err(|_| load_failed())?;
        let load = |index_path: Option<&str>, flags: u32| -> *mut htslib::hts_idx_t {
            let c_index_path = match index_path.map(CString::new) {
                Some(Ok(c_index_path)) => Some(c_index_path),
                Some(Err(_)) => return ptr::null_mut(),
                None => None,
            };
            // SAFETY: the file is open and the strings are NUL-terminated (or the index path is null, which asks htslib
            // to search for the index).
            unsafe {
                htslib::sam_index_load3(
                    self.file,
                    c_path.as_ptr(),
                    c_index_path
                        .as_ref()
                        .map_or(ptr::null(), |path| path.as_ptr()),
                    flags as c_int,
                )
            }
        };

        let index = if !hts_index_path.is_empty() {
            load(Some(hts_index_path), htslib::HTS_IDX_SAVE_REMOTE)
        } else {
            // The first two attempts don't log a miss (for a BAM; htslib's CRAM index loader always logs), since one is
            // expected whenever the index has the other name. The last one reports the failure if nothing is found.
            candidate_index_paths(&self.path, self.is_cram())
                .iter()
                .map(|index_path| {
                    load(
                        Some(index_path),
                        htslib::HTS_IDX_SAVE_REMOTE | htslib::HTS_IDX_SILENT_FAIL,
                    )
                })
                .find(|index| !index.is_null())
                .unwrap_or_else(|| load(None, htslib::HTS_IDX_SAVE_REMOTE))
        };
        if !self.index.is_null() {
            // SAFETY: the old index came from sam_index_load3 and is no longer referenced.
            unsafe { htslib::hts_idx_destroy(self.index) };
        }
        self.index = index;
        if index.is_null() {
            return Err(load_failed());
        }
        Ok(())
    }

    /// The format of the loaded index (`HTS_FMT_*`), if any.
    pub fn index_format(&self) -> Option<i32> {
        // SAFETY: the index came from sam_index_load3.
        (!self.index.is_null()).then(|| unsafe { htslib::hts_idx_fmt(self.index) })
    }

    /// Releases the region iterator, if any.
    pub fn close_region(&mut self) {
        if !self.iterator.is_null() {
            // SAFETY: the iterator came from sam_itr_queryi and is released only here or on drop.
            unsafe { htslib::hts_itr_destroy(self.iterator) };
            self.iterator = ptr::null_mut();
        }
    }

    /// Replaces the region iterator with one over the reads overlapping the region (`sam_itr_queryi`). Returns false if
    /// htslib can't create one, for example for an end before the start, or if no index is loaded.
    pub fn query_region(&mut self, region: &GenomicRegion) -> bool {
        self.close_region();
        if self.index.is_null() {
            return false;
        }
        // SAFETY: the index belongs to the open file.
        self.iterator = unsafe {
            htslib::sam_itr_queryi(self.index, region.contig_index, region.start, region.end)
        };
        !self.iterator.is_null()
    }

    /// Reads the next record of the region into the current record, returning `sam_itr_next`'s code: >= 0 on success,
    /// -1 at the end of the region, < -1 on failure (also when there is no region iterator).
    pub fn read_next_in_region(&mut self) -> i32 {
        let file = self.file();
        if (file.is_bgzf() == 0 && file.is_cram() == 0) || self.iterator.is_null() {
            return -2;
        }
        // SAFETY: the iterator belongs to the open file, and sam_itr_next is this inline function of htslib/sam.h.
        unsafe {
            if (*self.iterator).multi() != 0 {
                htslib::hts_itr_multi_next(self.file, self.iterator, self.record.cast())
            } else {
                let bgzf = if file.is_bgzf() != 0 {
                    file.fp.bgzf
                } else {
                    ptr::null_mut()
                };
                htslib::hts_itr_next(bgzf, self.iterator, self.record.cast(), self.file.cast())
            }
        }
    }

    /// Reads records of the region until the current one is a primary alignment or a read returns a negative code, and
    /// returns the last code (see [`Self::read_next_in_region`]).
    pub fn read_next_primary_in_region(&mut self) -> i32 {
        loop {
            let return_code = self.read_next_in_region();
            if return_code < 0 || self.current().is_primary_alignment() {
                return return_code;
            }
        }
    }

    /// Reads the next record of the file into the current record, returning `sam_read1`'s code: >= 0 on success, -1
    /// at the end of the file, < -1 on failure.
    pub fn read_next_in_file(&mut self) -> i32 {
        // SAFETY: the file, header and record are valid.
        unsafe { htslib::sam_read1(self.file, self.header, self.record) }
    }

    /// The current record (all zeros before the first read).
    pub fn current(&self) -> RecordView<'_> {
        // SAFETY: the record is allocated for the lifetime of self, and the returned view borrows self, so no read can
        // change it meanwhile.
        RecordView::new(unsafe { &*self.record })
    }

    /// Whether a `sam_itr_next`/`sam_read1` return code means that a read failed (for example because the connection
    /// to a remote file dropped) rather than the normal end of the region or file: a code below -1, or, for a CRAM, -1
    /// with `cram_eof` at 2 (a failed read of the next container's header). Port of `isReadFailure`
    /// (`core/HtsHelpers.cpp:189-199`).
    pub fn is_read_failure(&self, return_code: i32) -> bool {
        if return_code < -1 {
            return true;
        }
        // SAFETY: for a CRAM, fp holds its cram_fd.
        return_code == -1 && self.is_cram() && unsafe { htslib::cram_eof(self.file().fp.cram) } == 2
    }

    /// Like [`Self::is_read_failure`], for `sam_read1` reading a whole file: a CRAM of version 2.1 or later must also
    /// end with its EOF container (with a thread pool, htslib sets `cram_eof` to 1 even after a failed read). Port of
    /// `isWholeFileReadFailure` (`core/HtsHelpers.cpp:201-219`).
    pub fn is_whole_file_read_failure(&self, return_code: i32) -> bool {
        if self.is_read_failure(return_code) {
            return true;
        }
        if return_code != -1 || !self.is_cram() {
            return false;
        }
        // SAFETY: for a CRAM, fp holds its cram_fd.
        unsafe {
            let cram = self.file().fp.cram;
            let (major, minor) = (htslib::cram_major_vers(cram), htslib::cram_minor_vers(cram));
            let ends_with_eof_container = major > 2 || (major == 2 && minor >= 1);
            ends_with_eof_container && htslib::cram_container_is_empty(cram) == 0
        }
    }
}

/// The contig names and lengths of a header, in its order. Port of `decodeContigInfo` (`core/HtsHelpers.cpp:277-291`),
/// which reads the 32-bit `target_len` array.
fn decode_contig_info(header: &htslib::sam_hdr_t) -> ReferenceContigInfo {
    let num_contigs = usize::try_from(header.n_targets).unwrap_or(0);
    let names_and_sizes = (0..num_contigs)
        .map(|contig_index| {
            // SAFETY: the header holds n_targets NUL-terminated names and lengths.
            unsafe {
                let name = CStr::from_ptr(*header.target_name.add(contig_index));
                (
                    name.to_string_lossy().into_owned(),
                    i64::from(*header.target_len.add(contig_index)),
                )
            }
        })
        .collect();
    ReferenceContigInfo::new(names_and_sizes)
}
