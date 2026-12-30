//! Reference genome access through htslib's FASTA index (port of `core/Reference.{hh,cpp}`).
//!
//! htslib is called directly through `rust_htslib::htslib` rather than through `rust_htslib::faidx`, whose reader
//! accepts a failed `fai_load`, wraps htslib-allocated memory in a `Vec`, and does not report failed fetches.

use std::cell::Cell;
use std::ffi::{CStr, CString};
use std::ops::Range;
use std::ptr::NonNull;

use rust_htslib::htslib;

use crate::core::contig_info::ReferenceContigInfo;
use crate::core::genomic_region::GenomicRegion;
use crate::util::LookupMap;
use crate::{Error, Result};

/// Cached windows of a contig less than this many bases apart are read as one window: reading through the gap costs
/// less than another seek (in a bgzipped FASTA, every seek decompresses a block of up to 64 KiB).
const MAX_GAP_READ_THROUGH: i64 = 65_536;

/// A FASTA reference read through htslib (`FastaReference`, `core/Reference.hh:62-93`). Sequences are returned in
/// upper case. Windows of a contig (or all of it) can be loaded into a cache keyed by the contig's exact name; ranges
/// inside a window are then served from memory, and the others are still read from the file.
///
/// Contig indexes in [`GenomicRegion`]s refer to the reads-header contig list passed to [`FastaReference::new`]; names
/// are translated to the FASTA's own index, also trying the name with "chr" added or removed.
pub struct FastaReference {
    reference_path: String,
    fai: NonNull<htslib::faidx_t>,
    fasta_contig_info: ReferenceContigInfo,
    contig_info: ReferenceContigInfo,
    contig_cache: LookupMap<String, CachedContig>,
    /// Requests on a cached contig that no cached window holds, since the cache was last cleared
    num_reads_outside_cached_windows: Cell<usize>,
}

// SAFETY: a faidx_t is not tied to the thread that opened it. FastaReference is not Sync, so its faidx_t is never used
// from two threads at once.
unsafe impl Send for FastaReference {}

impl Drop for FastaReference {
    fn drop(&mut self) {
        // SAFETY: fai came from fai_load and is destroyed only here.
        unsafe { htslib::fai_destroy(self.fai.as_ptr()) };
    }
}

impl FastaReference {
    /// Loads the FASTA index of a file or URL (htslib builds a missing `.fai` for a local file). `contig_info` is the
    /// contig list of the reads file. Port of `core/Reference.cpp:37-59`.
    pub fn new(reference_path: &str, contig_info: ReferenceContigInfo) -> Result<Self> {
        let failed = || Error::msg(format!("Failed to load FASTA index for {reference_path}"));
        let c_path = CString::new(reference_path).map_err(|_| failed())?;
        // SAFETY: c_path is a valid NUL-terminated string.
        let fai = NonNull::new(unsafe { htslib::fai_load(c_path.as_ptr()) }).ok_or_else(failed)?;
        let mut reference = Self {
            reference_path: reference_path.to_string(),
            fai,
            fasta_contig_info: ReferenceContigInfo::new(Vec::new()),
            contig_info,
            contig_cache: LookupMap::new(),
            num_reads_outside_cached_windows: Cell::new(0),
        };

        // SAFETY: indexes below faidx_nseq name sequences of the index, whose names are NUL-terminated strings.
        let num_sequences = unsafe { htslib::faidx_nseq(fai.as_ptr()) };
        let names_and_sizes = (0..num_sequences)
            .map(|index| unsafe {
                let name = htslib::faidx_iseq(fai.as_ptr(), index);
                (
                    CStr::from_ptr(name).to_string_lossy().into_owned(),
                    htslib::faidx_seq_len64(fai.as_ptr(), name),
                )
            })
            .collect();
        reference.fasta_contig_info = ReferenceContigInfo::new(names_and_sizes);
        Ok(reference)
    }

    /// The contig list of the reads file.
    pub fn contig_info(&self) -> &ReferenceContigInfo {
        &self.contig_info
    }

    /// The sequence of `contig_name` from `start` (0-based, inclusive) to `end` (exclusive), in upper case. Fails if the
    /// range does not lie within the contig. Port of `core/Reference.cpp:72-116`, including its quirk for an empty
    /// range (`start == end`): it is empty on a cached contig, but on an uncached one it is a single base, the one
    /// before `start` (the first base when `start` is 0), because htslib moves the start of an empty range back by
    /// one.
    pub fn get_sequence(&self, contig_name: &str, start: i64, end: i64) -> Result<String> {
        let extraction_error = || {
            Error::unusable_locus(
                "contig_not_in_reference_fasta",
                format!(
                    "Unable to extract {contig_name}:{start}-{end} from {}",
                    self.reference_path
                ),
            )
        };

        if let Some(contig) = self.contig_cache.get(contig_name) {
            // Fail like the uncached path below, rather than truncating at the contig end
            if start < 0 || end < start || end > contig.size {
                return Err(extraction_error());
            }
            if start == end {
                return Ok(String::new());
            }
            if let Some(sequence) = contig.get(start, end) {
                return Ok(sequence.to_string());
            }
            // Outside the cached windows: the file has the same bases
            self.num_reads_outside_cached_windows
                .set(self.num_reads_outside_cached_windows.get() + 1);
        }

        let fasta_index = self.fasta_contig_info.contig_id(contig_name)?;
        // htslib's coordinates are 0-based closed
        self.fetch(fasta_index, start, end - 1)
            .filter(|sequence| sequence.len() as i64 >= end - start)
            .map(|sequence| sequence.to_string())
            .ok_or_else(extraction_error)
    }

    /// The sequence of a region whose contig index refers to the reads-file contig list (`core/Reference.cpp:154-157`);
    /// an empty region behaves as described at [`Self::get_sequence`].
    pub fn get_region_sequence(&self, region: &GenomicRegion) -> Result<String> {
        self.get_sequence(
            self.contig_info.contig_name(region.contig_index),
            region.start,
            region.end,
        )
    }

    /// Reads `windows` of a contig (clamped to the contig; `0..i64::MAX` is the whole contig) into memory, so later
    /// [`Self::get_sequence`] calls with exactly this name are served from there when a window holds the range, and
    /// read from the file otherwise. C++ caches the whole contig (`core/Reference.cpp:120-147`). The windows are kept
    /// in the buffers htslib read them into. Fails, as reading the whole contig would, if the file ends before the
    /// contig does.
    pub fn load_contig_into_cache(
        &mut self,
        contig_name: &str,
        windows: &[Range<i64>],
    ) -> Result<()> {
        if self.contig_cache.contains_key(contig_name) {
            return Err(Error::msg(format!(
                "Contig {contig_name} is already in the cache"
            )));
        }
        let fasta_index = self.fasta_contig_info.contig_id(contig_name)?;
        let size = self.fasta_contig_info.contig_size(fasta_index);
        let load_error = || {
            Error::msg(format!(
                "Unable to load contig {contig_name} from {}",
                self.reference_path
            ))
        };

        let mut clamped_windows: Vec<Range<i64>> = windows
            .iter()
            .map(|window| window.start.max(0)..window.end.min(size))
            .filter(|window| !window.is_empty())
            .collect();
        clamped_windows.sort_unstable_by_key(|window| window.start);
        let mut merged_windows: Vec<Range<i64>> = Vec::new();
        for window in clamped_windows {
            match merged_windows.last_mut() {
                Some(last) if window.start - last.end < MAX_GAP_READ_THROUGH => {
                    last.end = last.end.max(window.end)
                }
                _ => merged_windows.push(window),
            }
        }

        // Reading the last base fails where reading the whole contig would because the file is cut short
        if size > 0
            && self
                .fetch(fasta_index, size - 1, size - 1)
                .is_none_or(|base| base.len() != 1)
        {
            return Err(load_error());
        }
        let windows = merged_windows
            .into_iter()
            .map(|window| {
                self.fetch(fasta_index, window.start, window.end - 1)
                    .filter(|bases| bases.len() as i64 >= window.end - window.start)
                    .map(|bases| (window.start, bases))
                    .ok_or_else(load_error)
            })
            .collect::<Result<_>>()?;
        self.contig_cache
            .insert(contig_name.to_string(), CachedContig { size, windows });
        Ok(())
    }

    /// Empties the contig cache (`core/Reference.cpp:149-152`).
    pub fn clear_contig_cache(&mut self) {
        let num_reads = self.num_reads_outside_cached_windows.replace(0);
        if num_reads > 0 {
            log::debug!(
                "Read {num_reads} reference ranges outside the cached windows from the file"
            );
        }
        self.contig_cache.clear();
    }

    /// Bases `start..=end_inclusive` of the FASTA contig with the given index, as htslib returns them (it clamps the
    /// range to the contig), in upper case (C `toupper`); `None` if htslib reports an error or the bases are not UTF-8.
    fn fetch(&self, fasta_index: i32, start: i64, end_inclusive: i64) -> Option<FetchedBases> {
        let mut length: htslib::hts_pos_t = 0;
        // SAFETY: fasta_index is a valid sequence index (it came from fasta_contig_info). htslib returns a malloc'ed
        // buffer of `length` bases (or NULL), which FetchedBases owns from here on.
        let fetched = unsafe {
            let name = htslib::faidx_iseq(self.fai.as_ptr(), fasta_index);
            let bases = htslib::faidx_fetch_seq64(
                self.fai.as_ptr(),
                name,
                start,
                end_inclusive,
                &mut length,
            );
            FetchedBases {
                bases: NonNull::new(bases.cast())?,
                length: usize::try_from(length).unwrap_or(0),
            }
        };
        if length < 0 {
            return None;
        }
        // SAFETY: the buffer holds `length` initialized bytes, and nothing else refers to it.
        let bases =
            unsafe { std::slice::from_raw_parts_mut(fetched.bases.as_ptr(), fetched.length) };
        bases.make_ascii_uppercase();
        std::str::from_utf8(bases).is_ok().then_some(fetched)
    }
}

/// The cached windows of a contig.
struct CachedContig {
    /// The contig's length in the FASTA
    size: i64,
    /// The start and bases of each window, sorted by start and not overlapping
    windows: Vec<(i64, FetchedBases)>,
}

impl CachedContig {
    /// Bases `start..end` (a non-empty range), if one window holds them all.
    fn get(&self, start: i64, end: i64) -> Option<&str> {
        let index = self
            .windows
            .partition_point(|&(window_start, _)| window_start <= start)
            .checked_sub(1)?;
        let (window_start, bases) = &self.windows[index];
        bases.get((start - window_start) as usize..(end - window_start) as usize)
    }
}

/// Upper-case bases in the buffer htslib fetched them into, freed on drop. Keeping htslib's buffer rather than a copy
/// of it means a cached contig is never in memory twice (C++ copies it into a string, `core/Reference.cpp:142-144`).
struct FetchedBases {
    /// Allocated by htslib with malloc; holds `length` initialized bytes, which are UTF-8
    bases: NonNull<u8>,
    length: usize,
}

// SAFETY: FetchedBases owns its buffer, which nothing else refers to.
unsafe impl Send for FetchedBases {}

impl Drop for FetchedBases {
    fn drop(&mut self) {
        // SAFETY: bases was allocated by htslib with malloc and is freed only here.
        unsafe { libc::free(self.bases.as_ptr().cast()) };
    }
}

impl std::ops::Deref for FetchedBases {
    type Target = str;

    fn deref(&self) -> &str {
        // SAFETY: the buffer holds `length` initialized bytes, checked to be UTF-8 when fetched.
        unsafe {
            std::str::from_utf8_unchecked(std::slice::from_raw_parts(
                self.bases.as_ptr(),
                self.length,
            ))
        }
    }
}

#[cfg(test)]
mod tests {
    use graphtools::test_support::Rng;

    use super::*;
    use crate::util::temp_dir::TempDir;

    // ReferenceTest.cpp. The fixture's chr1 is 5,545 bp long.
    const REFERENCE_PATH: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/data/parallel_processing_fixtures/reference.fa"
    );
    const WHOLE_CONTIG: Range<i64> = 0..i64::MAX;

    #[test]
    fn a_cached_contig_gives_the_same_sequence_as_an_uncached_one() {
        let mut reference =
            FastaReference::new(REFERENCE_PATH, ReferenceContigInfo::new(Vec::new())).unwrap();
        let uncached = reference.get_sequence("chr1", 5500, 5545).unwrap();
        reference
            .load_contig_into_cache("chr1", &[WHOLE_CONTIG])
            .unwrap();

        assert_eq!(uncached.len(), 45);
        assert_eq!(
            reference.get_sequence("chr1", 5500, 5545).unwrap(),
            uncached
        );
    }

    #[test]
    fn a_range_outside_the_contig_is_rejected_whether_or_not_the_contig_is_cached() {
        let mut reference =
            FastaReference::new(REFERENCE_PATH, ReferenceContigInfo::new(Vec::new())).unwrap();
        for cached in [false, true] {
            if cached {
                reference
                    .load_contig_into_cache("chr1", &[WHOLE_CONTIG])
                    .unwrap();
            }
            assert!(
                reference.get_sequence("chr1", 5500, 5546).is_err(),
                "cached: {cached}"
            );
            assert!(
                reference.get_sequence("chr1", -1, 10).is_err(),
                "cached: {cached}"
            );
        }
    }

    // Rust-only tests

    #[test]
    fn sequences_are_upper_case_and_found_with_or_without_chr() {
        let contig_info = ReferenceContigInfo::new(vec![("1".to_string(), 5545)]);
        let mut reference = FastaReference::new(REFERENCE_PATH, contig_info).unwrap();
        let sequence = reference
            .get_region_sequence(&GenomicRegion::new(0, 1000, 1100))
            .unwrap();
        assert_eq!(
            sequence,
            reference.get_sequence("chr1", 1000, 1100).unwrap()
        );
        assert_eq!(sequence.len(), 100);
        assert!(
            sequence.bytes().all(|base| b"ACGTN".contains(&base)),
            "{sequence}"
        );
        assert_eq!(
            reference
                .get_sequence("chr1", 5500, 5546)
                .unwrap_err()
                .to_string(),
            format!("Unable to extract chr1:5500-5546 from {REFERENCE_PATH}")
        );
        assert_eq!(
            reference.get_sequence("chr9", 0, 10),
            Err(Error::MissingContig("chr9".to_string()))
        );
        reference
            .load_contig_into_cache("chr2", &[WHOLE_CONTIG])
            .unwrap();
        assert_eq!(
            reference
                .load_contig_into_cache("chr2", &[WHOLE_CONTIG])
                .unwrap_err()
                .to_string(),
            "Contig chr2 is already in the cache"
        );
        reference.clear_contig_cache();
        reference.load_contig_into_cache("chr2", &[]).unwrap();
        assert_eq!(
            reference.load_contig_into_cache("chr9", &[WHOLE_CONTIG]),
            Err(Error::MissingContig("chr9".to_string()))
        );
    }

    /// A FASTA of mixed-case bases with 60-base lines, written plain and bgzipped (several BGZF blocks) into a new
    /// directory. htslib builds the indexes when the files are opened.
    struct SyntheticFasta {
        dir: TempDir,
        /// The name and upper-case sequence of each contig
        contigs: Vec<(&'static str, String)>,
    }

    impl SyntheticFasta {
        fn new() -> Self {
            let dir = TempDir::new();
            let mut rng = Rng(7);
            let mut text = String::new();
            let mut contigs = Vec::new();
            for (contig, size) in [("chrA", 200_003), ("chrB", 1), ("chrC", 70_001)] {
                let bases: String = (0..size).map(|_| rng.pick(b"ACGTNacgtn") as char).collect();
                text.push_str(&format!(">{contig} description\n"));
                for line in bases.as_bytes().chunks(60) {
                    text.push_str(std::str::from_utf8(line).unwrap());
                    text.push('\n');
                }
                contigs.push((contig, bases.to_ascii_uppercase()));
            }
            dir.file("reference.fa", &text);
            let mut writer =
                rust_htslib::bgzf::Writer::from_path(dir.path("reference.fa.gz")).unwrap();
            std::io::Write::write_all(&mut writer, text.as_bytes()).unwrap();
            drop(writer);
            Self { dir, contigs }
        }

        fn path(&self, file_name: &str) -> String {
            self.dir.path(file_name)
        }

        fn open(&self, file_name: &str) -> FastaReference {
            FastaReference::new(&self.path(file_name), ReferenceContigInfo::new(Vec::new()))
                .unwrap()
        }
    }

    #[test]
    fn cached_windows_give_the_bases_and_errors_of_the_whole_cached_contig() {
        let fasta = SyntheticFasta::new();
        for file_name in ["reference.fa", "reference.fa.gz"] {
            let uncached = fasta.open(file_name);
            let mut whole = fasta.open(file_name);
            let mut windowed = fasta.open(file_name);
            // chrA: a window cut at the contig start, two merged across a short gap, one cut at the contig end;
            // chrB: its only base; chrC: no window, so every request is read from the file
            let windows = [
                (
                    "chrA",
                    vec![199_990..300_000, 70_600..70_700, -50..30, 70_000..70_500],
                ),
                ("chrB", vec![WHOLE_CONTIG]),
                ("chrC", vec![]),
            ];
            for (contig, contig_windows) in &windows {
                whole
                    .load_contig_into_cache(contig, &[WHOLE_CONTIG])
                    .unwrap();
                windowed
                    .load_contig_into_cache(contig, contig_windows)
                    .unwrap();
            }
            assert_eq!(windowed.contig_cache.get("chrA").unwrap().windows.len(), 3);
            assert_eq!(
                windowed.get_sequence("chrA", 70_400, 70_650).unwrap(),
                fasta.contigs[0].1[70_400..70_650]
            );
            assert_eq!(windowed.num_reads_outside_cached_windows.get(), 0);

            if file_name.ends_with(".gz") {
                // htslib indexed the BGZF blocks after the first, so seeks go through the .gzi index
                let gzi_size = std::fs::metadata(fasta.path("reference.fa.gz.gzi"))
                    .unwrap()
                    .len();
                assert!(gzi_size > 8, "{gzi_size}");
            }

            let mut rng = Rng(11);
            for _ in 0..10_000 {
                let (contig, truth) = &fasta.contigs[rng.integer(0, 2) as usize];
                let size = truth.len() as i64;
                let start = rng.integer(-3, size + 2);
                let end = start + rng.integer(-2, 2_999);
                let expected = whole.get_sequence(contig, start, end);
                assert_eq!(
                    windowed.get_sequence(contig, start, end),
                    expected,
                    "{file_name} {contig}:{start}-{end}"
                );
                if 0 <= start && start <= end && end <= size {
                    assert_eq!(expected.unwrap(), truth[start as usize..end as usize]);
                } else {
                    assert!(expected.is_err(), "{file_name} {contig}:{start}-{end}");
                }
                if start < end {
                    assert_eq!(
                        uncached.get_sequence(contig, start, end).ok(),
                        whole.get_sequence(contig, start, end).ok(),
                        "{file_name} {contig}:{start}-{end}"
                    );
                }
            }
            assert!(windowed.num_reads_outside_cached_windows.get() > 0);
            assert_eq!(whole.num_reads_outside_cached_windows.get(), 0);
        }
    }

    #[test]
    fn requests_outside_the_cached_windows_are_read_from_the_file_and_counted() {
        let fasta = SyntheticFasta::new();
        let mut reference = fasta.open("reference.fa.gz");
        reference
            .load_contig_into_cache("chrA", &[10..20, 190_000..200_003])
            .unwrap();
        let truth = &fasta.contigs[0].1;
        for (start, end, num_reads_outside) in [
            (10, 20, 0),
            (15, 15, 0),
            (25, 25, 0),
            (200_003, 200_003, 0),
            (199_000, 200_003, 0),
            (5, 15, 1),
            (15, 25, 2),
            (100_000, 100_100, 3),
            (189_999, 190_001, 4),
        ] {
            assert_eq!(
                reference.get_sequence("chrA", start, end).unwrap(),
                truth[start as usize..end as usize]
            );
            assert_eq!(
                reference.num_reads_outside_cached_windows.get(),
                num_reads_outside,
                "chrA:{start}-{end}"
            );
        }
        assert!(reference.get_sequence("chrA", 199_000, 200_004).is_err());
        assert_eq!(reference.num_reads_outside_cached_windows.get(), 4);
        // A contig that is not cached is not counted
        reference.get_sequence("chrC", 0, 10).unwrap();
        assert_eq!(reference.num_reads_outside_cached_windows.get(), 4);
        reference.clear_contig_cache();
        assert_eq!(reference.num_reads_outside_cached_windows.get(), 0);
    }

    // A list of one window is meant
    #[allow(clippy::single_range_in_vec_init)]
    #[test]
    fn loading_windows_fails_if_the_file_ends_before_the_contig() {
        let fasta = SyntheticFasta::new();
        // Index the whole file, then cut it inside chrC
        drop(fasta.open("reference.fa"));
        let text = std::fs::read(fasta.path("reference.fa")).unwrap();
        std::fs::write(fasta.path("reference.fa"), &text[..text.len() - 1_000]).unwrap();

        let mut reference = fasta.open("reference.fa");
        reference.load_contig_into_cache("chrA", &[0..100]).unwrap();
        assert_eq!(
            reference
                .load_contig_into_cache("chrC", &[0..100])
                .unwrap_err()
                .to_string(),
            format!(
                "Unable to load contig chrC from {}",
                fasta.path("reference.fa")
            )
        );
        assert!(reference
            .load_contig_into_cache("chrC", &[WHOLE_CONTIG])
            .is_err());
    }

    #[test]
    fn a_missing_fasta_is_an_error() {
        let error = FastaReference::new(
            "/nonexistent/reference.fa",
            ReferenceContigInfo::new(Vec::new()),
        );
        assert_eq!(
            error.err().unwrap().to_string(),
            "Failed to load FASTA index for /nonexistent/reference.fa"
        );
    }
}
