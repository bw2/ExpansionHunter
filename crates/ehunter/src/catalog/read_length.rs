//! The typical read length of the sample and the catalog filter that uses it (port of `probeTypicalReadLength`,
//! `sample/HtsLowMemStreamingSampleAnalysis.cpp:492-510`, and `filterLociByReadLength`, `app/ExpansionHunter.cpp:92-162`).

use crate::catalog::blueprint::{decode_features_from_regex, GraphBlueprintFeatureType};
use crate::catalog::loading::SkippedLoci;
use crate::catalog::locus_description::LocusDescription;
use crate::core::params::InputPaths;
use crate::hts::streamer::HtsFileStreamer;
use crate::util::strings::add_commas_at_thousands;
use crate::Result;

/// The sample's typical read length: the longest sequence among the first 1,000 reads (aligned or not, without
/// secondary and supplementary alignments), or 150 if there are none. Computed once at startup, so it does not depend on
/// the number of threads or the read order of later passes. Port of `probeTypicalReadLength`
/// (`sample/HtsLowMemStreamingSampleAnalysis.cpp:496-510`), which stops at the first read without a contig.
///
/// As in C++, a probed read with an empty name or sequence is an error, and so is a read failure.
pub fn probe_typical_read_length(input_paths: &InputPaths) -> Result<i32> {
    const PROBE_READ_COUNT: usize = 1000;
    const FALLBACK_READ_LENGTH: i32 = 150;

    let mut probe_streamer =
        HtsFileStreamer::whole_file(&input_paths.hts_file, &input_paths.reference)?;
    let mut max_read_length = 0;
    let mut read_count = 0;
    while read_count < PROBE_READ_COUNT && probe_streamer.try_reading_next_primary_alignment()? {
        let read = probe_streamer.current().decode_read()?;
        max_read_length = max_read_length.max(read.sequence().len() as i32);
        read_count += 1;
    }
    Ok(if max_read_length > 0 {
        max_read_length
    } else {
        FALLBACK_READ_LENGTH
    })
}

/// The `LocusSkippedReason` of a locus that can't be genotyped reliably from reads of the typical length: its
/// reference region (core) is wider than `max_width_in_read_lengths` times the read length (0: no limit), or its
/// longest repeat motif is longer than half of it. Logs why a locus is dropped. A LocusStructure that does not parse is
/// left for spec decoding to report (`app/ExpansionHunter.cpp:103-143`).
fn reason_too_large_for_read_length(
    locus: &LocusDescription,
    typical_read_length: i32,
    max_width_in_read_lengths: f64,
) -> Option<&'static str> {
    let reference_region_width =
        locus.locus_without_flanks_end() - locus.locus_without_flanks_start();
    if max_width_in_read_lengths > 0.0
        && reference_region_width as f64
            > max_width_in_read_lengths * f64::from(typical_read_length)
    {
        log::warn!(
            "Skipping locus {}: reference region width ({} bp) is more than {}x the read length ({} bp)",
            locus.locus_id(),
            add_commas_at_thousands(reference_region_width),
            max_width_in_read_lengths,
            typical_read_length
        );
        return Some("reference_region_is_too_wide");
    }

    let blueprint = decode_features_from_regex(locus.locus_structure()).ok()?;
    let largest_motif_length = blueprint
        .iter()
        .filter(|feature| {
            matches!(
                feature.feature_type,
                GraphBlueprintFeatureType::SkippableRepeat
                    | GraphBlueprintFeatureType::UnskippableRepeat
            )
        })
        .map(|feature| feature.sequences[0].len())
        .max()
        .unwrap_or(0);
    if 2 * largest_motif_length as i64 > i64::from(typical_read_length) {
        log::warn!(
            "Skipping locus {}: repeat motif length ({} bp) is more than half the read length ({} bp)",
            locus.locus_id(),
            add_commas_at_thousands(largest_motif_length),
            typical_read_length
        );
        return Some("motif_is_too_long");
    }
    None
}

/// Drops the loci whose reference region (core) is wider than `max_width_in_read_lengths` times the read length
/// (`--max-locus-width-in-read-lengths`; 0: no limit) or whose longest repeat motif is longer than half of it, logging
/// each, and returns them; does nothing for a non-positive read length. Port of `filterLociByReadLength`
/// (`app/ExpansionHunter.cpp:96-162`), where the maximum width is always 2 read lengths.
pub fn filter_loci_by_read_length(
    catalog: &mut Vec<LocusDescription>,
    typical_read_length: i32,
    max_width_in_read_lengths: f64,
) -> SkippedLoci {
    let mut skipped_loci = SkippedLoci::new();
    if typical_read_length <= 0 {
        return skipped_loci;
    }
    let original_size = catalog.len();
    catalog.retain(|locus| {
        let reason =
            reason_too_large_for_read_length(locus, typical_read_length, max_width_in_read_lengths);
        if let Some(reason) = reason {
            skipped_loci.insert(locus.locus_id().to_string(), reason);
        }
        reason.is_none()
    });
    // A small subset of a genome-wide catalog would otherwise hold the full catalog's allocation for the whole run
    if catalog.capacity() > 2 * catalog.len() {
        catalog.shrink_to_fit();
    }
    if !skipped_loci.is_empty() {
        log::info!(
            "Skipped {} of {} loci whose motif or reference region is too large for the {} bp read length",
            add_commas_at_thousands(skipped_loci.len()),
            add_commas_at_thousands(original_size),
            typical_read_length
        );
    }
    skipped_loci
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::locus_description::{LocusDescriptionFields, VariantTypeFromUser};
    use crate::core::common::ChromType;
    use crate::core::genomic_region::GenomicRegion;
    use crate::util::temp_dir::TempDir;
    use rust_htslib::bam;
    use rust_htslib::bam::header::{Header, HeaderRecord};
    use rust_htslib::bam::record::{Cigar, CigarString};

    const FIXTURE_DIR: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/data/parallel_processing_fixtures"
    );

    fn input_paths(reads: &str) -> InputPaths {
        InputPaths {
            hts_file: reads.to_string(),
            reference: format!("{FIXTURE_DIR}/reference.fa"),
            catalog: String::new(),
            hts_index_file: String::new(),
        }
    }

    /// Writes a BAM with one contig and the given (flags, tid, read length) records.
    fn write_bam(path: &str, records: &[(u16, i32, usize)]) {
        let mut header = Header::new();
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 10000),
        );
        let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
        for (index, &(flags, tid, length)) in records.iter().enumerate() {
            let mut record = bam::Record::new();
            let cigar = CigarString(vec![Cigar::Match(length as u32)]);
            record.set(
                format!("read{index}").as_bytes(),
                Some(&cigar),
                &vec![b'A'; length],
                &vec![30; length],
            );
            record.set_tid(tid);
            record.set_pos(if tid == -1 { -1 } else { 100 + index as i64 });
            record.set_flags(flags);
            writer.write(&record).unwrap();
        }
    }

    #[test]
    fn the_probe_finds_the_longest_of_the_fixture_reads() {
        // The fixture has 100 and 150 bp reads
        let length =
            probe_typical_read_length(&input_paths(&format!("{FIXTURE_DIR}/reads.bam"))).unwrap();
        assert_eq!(length, 150);
    }

    #[test]
    fn the_probe_skips_secondary_and_supplementary_alignments_but_not_unaligned_reads() {
        let dir = TempDir::new();
        let path = dir.path("reads.bam");
        let (paired_read1, secondary, supplementary) = (0x1 | 0x40, 0x100, 0x800);
        write_bam(
            &path,
            &[
                (paired_read1, 0, 120),
                (secondary, 0, 200),
                (supplementary, 0, 210),
                (paired_read1 | 0x400 | 0x200, 0, 130),
                (0x4, -1, 140),
            ],
        );
        let length = probe_typical_read_length(&input_paths(&path)).unwrap();
        assert_eq!(length, 140);
    }

    #[test]
    fn the_probe_falls_back_to_150_without_reads() {
        let dir = TempDir::new();
        let path = dir.path("reads.bam");
        write_bam(&path, &[]);
        let length = probe_typical_read_length(&input_paths(&path)).unwrap();
        assert_eq!(length, 150);
    }

    #[test]
    fn the_probe_reports_an_unreadable_file() {
        let error = probe_typical_read_length(&input_paths("/nonexistent/reads.bam")).unwrap_err();
        assert_eq!(
            error.to_string(),
            "Failed to read BAM file /nonexistent/reads.bam"
        );
    }

    fn locus(locus_id: &str, structure: &str, core_width: i64) -> LocusDescription {
        LocusDescription::new(LocusDescriptionFields {
            locus_id: locus_id.to_string(),
            chrom_type: ChromType::Autosome,
            locus_structure: structure.to_string(),
            locus_contig_index: 0,
            locus_and_flanks_start: 0,
            locus_and_flanks_end: 2000 + core_width,
            locus_without_flanks_start: 1000,
            locus_without_flanks_end: 1000 + core_width,
            use_rfc1_motif_analysis: false,
            variant_ids: vec![locus_id.to_string()],
            reference_regions: vec![GenomicRegion::new(0, 1000, 1000 + core_width)],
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

    #[test]
    fn loci_too_large_for_the_read_length_are_dropped() {
        let a_run = |length| "A".repeat(length);
        let mut catalog = vec![
            locus("WIDE", "(CAG)*", 301),
            locus("AT_WIDTH_LIMIT", "(CAG)*", 300),
            locus("LONG_MOTIF", &format!("(CAG)*({})+", a_run(76)), 30),
            locus("AT_MOTIF_LIMIT", &format!("({})*", a_run(75)), 30),
            locus(
                "LONG_INTERRUPTION_IS_FINE",
                &format!("(CAG)*{}(CCG)*", a_run(80)),
                30,
            ),
            locus("UNPARSABLE_IS_KEPT", "(cag)*", 30),
        ];
        let all_loci = catalog.clone();
        let skipped = filter_loci_by_read_length(&mut catalog, 150, 2.0);
        let kept: Vec<_> = catalog.iter().map(LocusDescription::locus_id).collect();
        assert_eq!(
            kept,
            [
                "AT_WIDTH_LIMIT",
                "AT_MOTIF_LIMIT",
                "LONG_INTERRUPTION_IS_FINE",
                "UNPARSABLE_IS_KEPT"
            ]
        );

        let too_wide = |locus_id: &str| (locus_id.to_string(), "reference_region_is_too_wide");
        let long_motif = ("LONG_MOTIF".to_string(), "motif_is_too_long");
        assert_eq!(
            skipped,
            SkippedLoci::from([too_wide("WIDE"), long_motif.clone()])
        );

        // Only the limit on the width can be changed or turned off
        for (max_width_in_read_lengths, expected) in [
            (
                1.99,
                vec![
                    too_wide("WIDE"),
                    too_wide("AT_WIDTH_LIMIT"),
                    long_motif.clone(),
                ],
            ),
            (2.01, vec![long_motif.clone()]),
            (0.0, vec![long_motif]),
        ] {
            assert_eq!(
                filter_loci_by_read_length(&mut all_loci.clone(), 150, max_width_in_read_lengths),
                SkippedLoci::from_iter(expected),
                "{max_width_in_read_lengths}"
            );
        }

        let mut unchanged = vec![locus("WIDE", "(CAG)*", 301)];
        assert!(filter_loci_by_read_length(&mut unchanged, 0, 2.0).is_empty());
        assert_eq!(unchanged.len(), 1);
    }
}
