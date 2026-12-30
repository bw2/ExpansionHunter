//! Tests of the readers on real files: index search order, read decoding, region queries, mate recovery and read
//! failures on truncated BAM and CRAM files.

use std::ffi::CString;

use rust_htslib::bam::{self, header::HeaderRecord, record::Cigar, record::CigarString, Header};
use rust_htslib::htslib;

use crate::core::genomic_region::GenomicRegion;
use crate::core::read::{MateNumber, ReadId};
use crate::core::worker_threads::large_stack_thread;
use crate::hts::mate_extractor::{MateExtractor, MateRegionToRecover};
use crate::hts::read_source::ReadSource;
use crate::hts::seeker::HtsFileSeeker;
use crate::hts::streamer::HtsFileStreamer;
use crate::util::temp_dir::TempDir;
use crate::Error;

const FIXTURE_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/data/parallel_processing_fixtures"
);

fn fixture(name: &str) -> String {
    format!("{FIXTURE_DIR}/{name}")
}

fn reference() -> String {
    fixture("reference.fa")
}

/// Builds an index of `bam` at `index` (a CSI if min_shift > 0, else a BAI).
fn build_index(bam: &str, index: &str, min_shift: i32) {
    let (bam, index) = (CString::new(bam).unwrap(), CString::new(index).unwrap());
    // SAFETY: both strings are NUL-terminated.
    let result = unsafe { htslib::sam_index_build2(bam.as_ptr(), index.as_ptr(), min_shift) };
    assert_eq!(result, 0);
}

/// The format of the index that the search finds for `bam` (`HTS_FMT_*`).
fn found_index_format(bam: &str) -> Option<i32> {
    let mut source = ReadSource::open(bam, &reference()).unwrap();
    // An error leaves no index, so its format is None
    let _ = source.load_index("");
    source.index_format()
}

/// Every primary alignment of a whole-file stream, as "name/mate", and how the stream ended.
fn stream_whole_file(path: &str, reference: &str) -> (Vec<String>, Result<(), Error>) {
    let mut streamer = HtsFileStreamer::whole_file(path, reference).unwrap();
    let mut names = Vec::new();
    loop {
        match streamer.try_reading_next_primary_alignment() {
            Ok(true) => names.push(streamer.current().decode_read_id().unwrap().to_string()),
            Ok(false) => return (names, Ok(())),
            Err(error) => return (names, Err(error)),
        }
    }
}

/// Every primary alignment of a region-mode stream over each contig, and how the streams ended.
fn stream_contigs(path: &str, index: &str, reference: &str) -> (Vec<String>, Result<(), Error>) {
    let mut streamer = HtsFileStreamer::region_mode(path, reference, index).unwrap();
    let mut names = Vec::new();
    for contig_index in 0..streamer.contig_info().num_contigs() {
        let size = streamer.contig_info().contig_size(contig_index);
        if let Err(error) = streamer.set_regions(vec![GenomicRegion::new(contig_index, 0, size)]) {
            return (names, Err(error));
        }
        loop {
            match streamer.try_reading_next_primary_alignment() {
                Ok(true) => names.push(streamer.current().decode_read_id().unwrap().to_string()),
                Ok(false) => break,
                Err(error) => return (names, Err(error)),
            }
        }
    }
    (names, Ok(()))
}

/// Runs `test` on a thread with the stack that CRAM 3.1 decoding needs.
fn with_large_stack(test: impl FnOnce() + Send + 'static) {
    large_stack_thread().spawn(test).unwrap().join().unwrap();
}

// HtsHelpersTest.cpp

#[test]
fn finds_a_csi_index_under_either_name() {
    let directory = TempDir::new();
    let bam = directory.path("reads.bam");
    std::fs::copy(fixture("reads.bam"), &bam).unwrap();
    for index in [directory.path("reads.bam.csi"), directory.path("reads.csi")] {
        // A positive min_shift makes a CSI index
        build_index(&bam, &index, 14);
        assert_eq!(
            found_index_format(&bam),
            Some(htslib::HTS_FMT_CSI as i32),
            "{index}"
        );
        std::fs::remove_file(&index).unwrap();
    }
}

// HtsFileStreamerTest.cpp

/// "readId contig:position" of the current read
fn current_read_and_position(streamer: &HtsFileStreamer) -> String {
    format!(
        "{} {}:{}",
        streamer.decode_read().unwrap().r.read_id(),
        streamer.current().contig_id(),
        streamer.current().position()
    )
}

#[test]
fn setting_regions_streams_each_read_that_overlaps_any_region_once_in_file_order() {
    with_large_stack(|| {
        for reads in [fixture("reads.bam"), fixture("reads_cram31.cram")] {
            // Some reads overlap both of the first two regions. All contigs share one CRAM slice.
            let regions = vec![
                GenomicRegion::new(1, 1180, 1190),
                GenomicRegion::new(1, 1195, 1196),
                GenomicRegion::new(3, 1400, 1401),
                GenomicRegion::new(4, 1000, 1001),
                GenomicRegion::new(4, 1800, 1801),
            ];

            let mut expected_reads = Vec::new();
            let mut reads_in_first_two_regions = 0;
            let mut whole_file = HtsFileStreamer::whole_file(&reads, &reference()).unwrap();
            while whole_file.try_reading_next_primary_alignment().unwrap()
                && whole_file.is_streaming_aligned_reads()
            {
                // The fixture's reads align without indels or clipping, so they end one sequence length past their
                // start
                let start = whole_file.current().position();
                let read_region = GenomicRegion::new(
                    whole_file.current().contig_id(),
                    start,
                    start + whole_file.decode_read().unwrap().r.sequence().len() as i64,
                );
                let overlap_count = regions
                    .iter()
                    .filter(|region| {
                        region.contig_index == read_region.contig_index
                            && region.start < read_region.end
                            && read_region.start < region.end
                    })
                    .count();
                if overlap_count > 0 {
                    expected_reads.push(current_read_and_position(&whole_file));
                }
                reads_in_first_two_regions += usize::from(overlap_count == 2);
            }
            assert!(expected_reads.len() > 10, "{reads}");
            assert!(reads_in_first_two_regions > 0, "{reads}");

            let mut streamer = HtsFileStreamer::region_mode(&reads, &reference(), "").unwrap();
            assert!(!streamer.try_reading_next_primary_alignment().unwrap());
            // Setting the regions again starts over
            for _ in 0..2 {
                streamer.set_regions(regions.clone()).unwrap();
                let mut streamed_reads = Vec::new();
                while streamer.try_reading_next_primary_alignment().unwrap() {
                    streamed_reads.push(current_read_and_position(&streamer));
                }
                assert_eq!(streamed_reads, expected_reads, "{reads}");
            }

            streamer.set_regions(Vec::new()).unwrap();
            assert!(!streamer.try_reading_next_primary_alignment().unwrap());
        }
    });
}

// Rust-only tests

#[test]
fn the_index_search_tries_the_appended_then_the_replaced_extension_then_htslib() {
    let directory = TempDir::new();
    let bam = directory.path("reads.bam");
    std::fs::copy(fixture("reads.bam"), &bam).unwrap();
    let (csi, bai) = (htslib::HTS_FMT_CSI as i32, htslib::HTS_FMT_BAI as i32);

    // A CSI named reads.bam.bai is found before the BAI named reads.bai
    build_index(&bam, &directory.path("reads.bam.bai"), 14);
    build_index(&bam, &directory.path("reads.bai"), 0);
    assert_eq!(found_index_format(&bam), Some(csi));

    // Then reads.bai, before the CSI that htslib's own search would find
    std::fs::remove_file(directory.path("reads.bam.bai")).unwrap();
    build_index(&bam, &directory.path("reads.bam.csi"), 14);
    assert_eq!(found_index_format(&bam), Some(bai));

    // Then htslib's search
    std::fs::remove_file(directory.path("reads.bai")).unwrap();
    assert_eq!(found_index_format(&bam), Some(csi));

    std::fs::remove_file(directory.path("reads.bam.csi")).unwrap();
    assert_eq!(found_index_format(&bam), None);
    assert_eq!(
        HtsFileSeeker::new(&bam, "", &reference())
            .err()
            .unwrap()
            .to_string(),
        format!("Failed to read index of {bam}")
    );

    // An explicit index path is used as given, with no fallback
    let custom = directory.path("custom_name.idx");
    build_index(&bam, &custom, 0);
    let mut source = ReadSource::open(&bam, &reference()).unwrap();
    source.load_index(&custom).unwrap();
    assert_eq!(source.index_format(), Some(bai));
    build_index(&bam, &directory.path("reads.bam.bai"), 0);
    let missing = directory.path("missing.bai");
    assert!(source.load_index(&missing).is_err());
}

#[test]
fn opening_errors_have_the_cpp_messages() {
    let error = |result: Result<HtsFileStreamer, Error>| result.err().unwrap().to_string();
    assert_eq!(
        error(HtsFileStreamer::whole_file(
            "/nonexistent/reads.bam",
            &reference()
        )),
        "Failed to read BAM file /nonexistent/reads.bam"
    );
    let mut whole_file = HtsFileStreamer::whole_file(&fixture("reads.bam"), &reference()).unwrap();
    assert_eq!(
        whole_file
            .set_regions(vec![GenomicRegion::new(0, 0, 100)])
            .unwrap_err()
            .to_string(),
        "setRegions called on a whole-file HtsFileStreamer"
    );
    let mut region_mode =
        HtsFileStreamer::region_mode(&fixture("reads.bam"), &reference(), "/nonexistent.bai")
            .unwrap();
    assert_eq!(
        region_mode
            .set_regions(vec![GenomicRegion::new(0, 0, 100)])
            .unwrap_err()
            .to_string(),
        format!("Failed to read index of {}", fixture("reads.bam"))
    );
    let mut seeker = HtsFileSeeker::new(&fixture("reads.bam"), "", &reference()).unwrap();
    assert_eq!(
        seeker
            .set_region(&GenomicRegion::new(0, 100, 50))
            .unwrap_err()
            .to_string(),
        "Failed to extract reads from chr1:100-50"
    );
    assert_eq!(
        seeker
            .set_region(&GenomicRegion::new(-10, 100, 200))
            .unwrap_err()
            .to_string(),
        "Invalid contig index -10"
    );
    // A contig index past the index's contigs reads nothing
    seeker.set_region(&GenomicRegion::new(9, 100, 200)).unwrap();
    assert!(!seeker.try_seeking_to_next_primary_alignment().unwrap());
    // No region set: nothing to read
    let mut seeker = HtsFileSeeker::new(&fixture("reads.bam"), "", &reference()).unwrap();
    assert!(!seeker.try_seeking_to_next_primary_alignment().unwrap());
}

/// Writes a BAM with contigs chr1 and chr2 and the given records, and indexes it.
fn write_bam(path: &str, records: &[bam::Record]) {
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"HD")
            .push_tag(b"VN", "1.6")
            .push_tag(b"SO", "coordinate"),
    );
    for (name, length) in [("chr1", 10_000), ("chr2", 20_000)] {
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", name)
                .push_tag(b"LN", length),
        );
    }
    let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    for record in records {
        writer.write(record).unwrap();
    }
    drop(writer);
    build_index(path, &format!("{path}.bai"), 0);
}

#[allow(clippy::too_many_arguments)]
fn record(
    name: &str,
    flags: u16,
    tid: i32,
    pos: i64,
    mtid: i32,
    mpos: i64,
    cigar: &[Cigar],
    bases: &str,
    quals: &[u8],
) -> bam::Record {
    let mut record = bam::Record::new();
    record.set(
        name.as_bytes(),
        Some(&CigarString(cigar.to_vec())),
        bases.as_bytes(),
        quals,
    );
    record.set_flags(flags);
    record.set_tid(tid);
    record.set_pos(pos);
    record.set_mtid(mtid);
    record.set_mpos(mpos);
    record.set_mapq(37);
    record
}

#[test]
fn reads_are_decoded_with_every_field_and_low_quality_bases_in_lower_case() {
    let directory = TempDir::new();
    let bam = directory.path("reads.bam");
    let paired_read1_reversed = 0x1 | 0x40 | 0x10;
    let records = [
        // Quality 20 and below is lowercased, 21 and the missing-quality 255 are not
        record(
            "frag1",
            paired_read1_reversed | 0x8,
            0,
            100,
            0,
            100,
            &[Cigar::SoftClip(2), Cigar::Match(4)],
            "ACGTNA",
            &[20, 21, 0, 255, 2, 40],
        ),
        // Secondary and supplementary alignments are skipped
        record(
            "frag1",
            0x1 | 0x40 | 0x100,
            0,
            150,
            1,
            500,
            &[Cigar::Match(3)],
            "AAA",
            &[30; 3],
        ),
        record(
            "frag1",
            0x1 | 0x40 | 0x800,
            0,
            160,
            1,
            500,
            &[Cigar::Match(3)],
            "AAA",
            &[30; 3],
        ),
        // A placed unmapped read keeps its placement but not its CIGAR; dup and QC-fail reads are kept
        record(
            "frag2",
            0x1 | 0x80 | 0x4 | 0x400 | 0x200,
            0,
            200,
            1,
            700,
            &[Cigar::Match(3)],
            "MRW",
            &[30; 3],
        ),
        // An unpaired read
        record(
            "frag3",
            0x0,
            1,
            300,
            -1,
            -1,
            &[Cigar::Match(2)],
            "GG",
            &[10, 30],
        ),
        // An unplaced read
        record(
            "frag4",
            0x1 | 0x4 | 0x8 | 0x80,
            -1,
            -1,
            -1,
            -1,
            &[],
            "TT",
            &[30, 30],
        ),
    ];
    write_bam(&bam, &records);

    let mut streamer = HtsFileStreamer::whole_file(&bam, &reference()).unwrap();
    let mut lines = Vec::new();
    while streamer.try_reading_next_primary_alignment().unwrap() {
        let current = streamer.current();
        let read = streamer.decode_read().unwrap();
        lines.push(format!(
            "{} {} {} {} {} {} {:?} | {}:{} {}:{} q{} p{} m{} mm{} s{} x{} d{} f{} {:?} | {}",
            read.r,
            u8::from(read.r.is_reversed()),
            current.contig_id(),
            current.position(),
            u8::from(current.is_paired()),
            u8::from(streamer.is_streaming_aligned_reads()),
            current.decode_read_id().unwrap().mate_number(),
            read.s.chrom_id,
            read.s.pos,
            read.s.mate_chrom_id,
            read.s.mate_pos,
            read.s.mapq,
            u8::from(read.s.is_paired),
            u8::from(read.s.is_mapped),
            u8::from(read.s.is_mate_mapped),
            u8::from(read.s.is_secondary_alignment),
            u8::from(read.s.is_supplementary_alignment),
            u8::from(read.s.is_flagged_as_duplicate),
            u8::from(read.s.is_flagged_as_failing_quality_checks),
            read.s.cigar,
            current.flag(),
        ));
    }
    assert!(!streamer.is_streaming_aligned_reads());
    assert_eq!(
        lines,
        [
            "frag1/1 aCgTnA 1 0 100 1 1 FirstMate | 0:100 0:100 q37 p1 m1 mm0 s0 x0 d0 f0 [36, 64] | 89",
            "frag2/2 MRW 0 0 200 1 1 SecondMate | 0:200 1:700 q37 p1 m0 mm1 s0 x0 d1 f1 [] | 1669",
            "frag3/2 gG 0 1 300 0 1 SecondMate | 1:300 -1:-1 q37 p0 m1 mm1 s0 x0 d0 f0 [32] | 0",
            "frag4/2 TT 0 -1 -1 1 0 SecondMate | -1:-1 -1:-1 q37 p1 m0 mm0 s0 x0 d0 f0 [] | 141",
        ]
    );
}

#[test]
fn seeker_and_region_streamer_read_the_primary_alignments_overlapping_a_region() {
    let reads = fixture("reads.bam");
    let region = GenomicRegion::new(0, 1500, 1600);

    let mut seeker = HtsFileSeeker::new(&reads, "", &reference()).unwrap();
    seeker.set_region(&region).unwrap();
    let mut seeker_reads = Vec::new();
    while seeker.try_seeking_to_next_primary_alignment().unwrap() {
        seeker_reads.push(seeker.decode_read().unwrap().r.to_string());
    }
    assert!(!seeker.try_seeking_to_next_primary_alignment().unwrap());

    let mut streamer = HtsFileStreamer::region_mode(&reads, &reference(), "").unwrap();
    assert!(!streamer.try_reading_next_primary_alignment().unwrap());
    streamer.set_regions(vec![region]).unwrap();
    let mut streamer_reads = Vec::new();
    while streamer.try_reading_next_primary_alignment().unwrap() {
        streamer_reads.push(streamer.decode_read().unwrap().r.to_string());
    }

    // The same reads as a whole-file stream filtered by overlap
    let mut whole_file = HtsFileStreamer::whole_file(&reads, &reference()).unwrap();
    let mut expected = Vec::new();
    while whole_file.try_reading_next_primary_alignment().unwrap() {
        let read = whole_file.decode_read().unwrap();
        let end = i64::from(read.s.pos) + 100;
        if read.s.chrom_id == 0 && i64::from(read.s.pos) < region.end && end > region.start {
            expected.push(read.r.to_string());
        }
    }
    assert!(!expected.is_empty());
    assert_eq!(seeker_reads, expected);
    assert_eq!(streamer_reads, expected);
}

#[test]
fn mates_are_recovered_from_the_file_or_the_cache() {
    let reads = fixture("reads.bam");
    // chr1_farpair_000/1 is at chr1:1, its mate at chr1:1491
    let mate_id = ReadId::new("chr1_farpair_000".to_string(), MateNumber::SecondMate).unwrap();
    let window = GenomicRegion::new(0, 1490 - 500, 1490 + 501);
    for cache_mates in [false, true] {
        let mut extractor =
            MateExtractor::new(&reads, "", &reference(), cache_mates, None).unwrap();
        let mate = extractor.extract_mate(&mate_id, &window).unwrap().unwrap();
        assert_eq!(mate.r.read_id(), &mate_id);
        assert_eq!((mate.s.chrom_id, mate.s.pos, mate.s.mate_pos), (0, 1490, 0));
        assert_eq!(extractor.local_cache().is_empty(), !cache_mates);
        // A read that isn't there
        let missing = ReadId::new("no_such_read".to_string(), MateNumber::FirstMate).unwrap();
        assert!(extractor.extract_mate(&missing, &window).unwrap().is_none());

        let mates = extractor
            .extract_mates(&MateRegionToRecover {
                genomic_region: window,
                mate_read_ids: [mate_id.clone(), missing].into_iter().collect(),
            })
            .unwrap();
        assert_eq!(mates.len(), 1);
        assert_eq!(mates[0].r.read_id(), &mate_id);
    }
}

#[test]
fn a_truncated_bam_is_a_read_failure() {
    let directory = TempDir::new();
    let original = std::fs::read(fixture("reads.bam")).unwrap();
    let (all_names, ending) = stream_whole_file(&fixture("reads.bam"), &reference());
    assert!(ending.is_ok());

    // Cut inside a BGZF block: the whole-file and region-mode streams fail after fewer reads
    let truncated = directory.path("reads.bam");
    std::fs::write(&truncated, &original[..original.len() / 2]).unwrap();
    let expected_error = format!("Failed to extract a record from {truncated}");
    let (names, ending) = stream_whole_file(&truncated, &reference());
    assert!(names.len() < all_names.len());
    assert_eq!(ending, Err(Error::ReadFailure(expected_error.clone())));
    let (names, ending) = stream_contigs(&truncated, &fixture("reads.bam.bai"), &reference());
    assert!(names.len() < all_names.len());
    assert_eq!(ending, Err(Error::ReadFailure(expected_error)));

    // Without only its 28-byte EOF block, a BAM ends normally, as in C++
    std::fs::write(&truncated, &original[..original.len() - 28]).unwrap();
    let (names, ending) = stream_whole_file(&truncated, &reference());
    assert_eq!((names, ending), (all_names, Ok(())));
}

#[test]
fn a_cram_without_its_eof_container_fails_a_whole_file_read() {
    with_large_stack(|| {
        let directory = TempDir::new();
        let cram = fixture("reads_cram31.cram");
        let original = std::fs::read(&cram).unwrap();
        let (all_names, ending) = stream_whole_file(&cram, &reference());
        assert_eq!(ending, Ok(()));
        let (bam_names, _) = stream_whole_file(&fixture("reads.bam"), &reference());
        assert_eq!(all_names, bam_names);
        let (region_names, ending) = stream_contigs(&cram, "", &reference());
        assert_eq!(ending, Ok(()));
        assert_eq!(region_names, all_names);

        // Without its 38-byte EOF container, every read decodes but the whole-file read fails
        let truncated = directory.path("reads.cram");
        std::fs::write(&truncated, &original[..original.len() - 38]).unwrap();
        let expected_error = Err(Error::ReadFailure(format!(
            "Failed to extract a record from {truncated}"
        )));
        let (names, ending) = stream_whole_file(&truncated, &reference());
        assert_eq!((names, ending), (all_names.clone(), expected_error.clone()));

        // Cut inside a container: fewer reads, and a failure
        std::fs::write(&truncated, &original[..original.len() / 2]).unwrap();
        let (names, ending) = stream_whole_file(&truncated, &reference());
        assert!(names.len() < all_names.len());
        assert_eq!(ending, expected_error);
    });
}
