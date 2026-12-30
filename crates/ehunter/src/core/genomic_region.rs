//! Genomic intervals (port of `core/GenomicRegion.{hh,cpp}`).

use std::fmt;

use graphtools::graphcore::graph_reference_mapping::{parse_coordinate, ReferenceInterval};

use crate::core::contig_info::ReferenceContigInfo;
use crate::{Error, Result};

/// A 0-based half-open interval on a contig, identified by its index in the reads header. Ordered by contig index,
/// then start, then end (`core/GenomicRegion.cpp:49-62`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct GenomicRegion {
    pub contig_index: i32,
    pub start: i64,
    pub end: i64,
}

impl GenomicRegion {
    /// `core/GenomicRegion.cpp:42-47`
    pub fn new(contig_index: i32, start: i64, end: i64) -> Self {
        Self {
            contig_index,
            start,
            end,
        }
    }

    /// Number of bases (`core/GenomicRegion.hh:53`).
    pub fn length(&self) -> i64 {
        self.end - self.start
    }

    /// Whether the regions share a contig and their closed extents touch or overlap (`core/GenomicRegion.cpp:64-75`).
    pub fn overlaps(&self, other: &GenomicRegion) -> bool {
        self.contig_index == other.contig_index
            && self.start.max(other.start) <= self.end.min(other.end)
    }

    /// Gap between the regions: 0 if they overlap or touch, `i64::MAX` on different contigs
    /// (`core/GenomicRegion.cpp:77-95`).
    pub fn distance(&self, other: &GenomicRegion) -> i64 {
        if self.contig_index != other.contig_index {
            i64::MAX
        } else if self.end < other.start {
            other.start - self.end
        } else if other.end < self.start {
            self.start - other.end
        } else {
            0
        }
    }

    /// The region extended by `length` bases on both sides; the start is clamped at 0, while the end may run past the
    /// end of the contig (`core/GenomicRegion.cpp:134-139`).
    pub fn extend(&self, length: i32) -> GenomicRegion {
        let length = i64::from(length);
        let start = if self.start >= length {
            self.start - length
        } else {
            0
        };
        GenomicRegion::new(self.contig_index, start, self.end + length)
    }
}

impl fmt::Display for GenomicRegion {
    /// "(contigIndex):start-end" (`core/GenomicRegion.cpp:141-145`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "({}):{}-{}", self.contig_index, self.start, self.end)
    }
}

/// Sorts the regions and merges those within `max_merge_dist` of each other (C++ default 500). Port of `merge`
/// (`core/GenomicRegion.cpp:97-131`).
pub fn merge(mut regions: Vec<GenomicRegion>, max_merge_dist: i64) -> Vec<GenomicRegion> {
    if regions.is_empty() {
        return regions;
    }
    regions.sort();

    let mut merged_region = regions[0];
    let mut merged_regions = Vec::new();
    for current_region in &regions {
        if current_region.distance(&merged_region) <= max_merge_dist {
            merged_region.end = merged_region.end.max(current_region.end);
        } else {
            merged_regions.push(merged_region);
            merged_region = *current_region;
        }
    }
    if merged_regions.last() != Some(&merged_region) {
        merged_regions.push(merged_region);
    }
    merged_regions
}

/// Encodes a region as "contig:start-end" (`core/GenomicRegion.cpp:147-151`).
pub fn encode(contig_info: &ReferenceContigInfo, region: &GenomicRegion) -> String {
    format!(
        "{}:{}-{}",
        contig_info.contig_name(region.contig_index),
        region.start,
        region.end
    )
}

/// Decodes "contig:start-end". Port of `decode` (`core/GenomicRegion.cpp:153-170`): the encoding is split at every ':'
/// and '-', so a contig name containing either is an error; the contig is looked up before the coordinates are parsed
/// (an unknown contig gives [`Error::MissingContig`]). C++ accepts invalid coordinates: it reads chr1:1,000-2,000 as
/// chr1:1-2, and doesn't check that the start is at most the end.
pub fn decode(contig_info: &ReferenceContigInfo, encoding: &str) -> Result<GenomicRegion> {
    let components: Vec<&str> = encoding.split([':', '-']).collect();
    let [contig_name, start, end] = components[..] else {
        return Err(Error::msg(format!("Unexpected range format: {encoding}")));
    };
    let contig_index = contig_info.contig_id(contig_name)?;
    match (parse_coordinate(start), parse_coordinate(end)) {
        (Some(start), Some(end)) if start <= end => Ok(GenomicRegion::new(
            contig_index,
            i64::from(start),
            i64::from(end),
        )),
        _ => Err(Error::msg(format!(
            "Invalid coordinates in {encoding}: the start and end must be whole numbers without commas or spaces, \
             with start <= end <= {}",
            i32::MAX
        ))),
    }
}

/// Parses a "contig:start-end" region string with graph-tools `ReferenceInterval::parseRegion`: exactly one ':', commas
/// in the coordinates are ignored, exactly one '-', coordinates of only digits, and start <= end. Used by `--region`.
pub(crate) fn parse_region_string(region: &str) -> Result<(String, i64, i64)> {
    let interval = ReferenceInterval::parse_region(region)?;
    Ok((
        interval.contig().to_string(),
        i64::from(interval.start()),
        i64::from(interval.end()),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    // GenomicRegionTest.cpp

    #[test]
    fn overlapping_regions_have_zero_distance() {
        let region_a = GenomicRegion::new(1, 1, 10);
        let region_b = GenomicRegion::new(1, 5, 15);
        assert_eq!(0, region_a.distance(&region_b));
    }

    #[test]
    fn distance_between_disjoint_regions_calculated() {
        let region_a = GenomicRegion::new(1, 50, 70);
        let region_b = GenomicRegion::new(1, 0, 20);
        assert_eq!(30, region_a.distance(&region_b));
        assert_eq!(30, region_b.distance(&region_a));
    }

    #[test]
    fn regions_on_different_chromosomes_have_maximal_distance() {
        let region_a = GenomicRegion::new(1, 50, 70);
        let region_b = GenomicRegion::new(2, 0, 20);
        assert_eq!(i64::MAX, region_a.distance(&region_b));
    }

    #[test]
    fn overlapping_sorted_regions_merged() {
        let regions = vec![
            GenomicRegion::new(1, 10, 20),
            GenomicRegion::new(1, 15, 25),
            GenomicRegion::new(1, 20, 35),
        ];
        assert_eq!(merge(regions, 500), vec![GenomicRegion::new(1, 10, 35)]);
    }

    #[test]
    fn overlapping_unsorted_regions_merged() {
        let regions = vec![
            GenomicRegion::new(1, 15, 25),
            GenomicRegion::new(1, 10, 20),
            GenomicRegion::new(1, 20, 35),
        ];
        assert_eq!(merge(regions, 500), vec![GenomicRegion::new(1, 10, 35)]);
    }

    #[test]
    fn disjoint_regions_merged() {
        let regions = vec![
            GenomicRegion::new(1, 15, 25),
            GenomicRegion::new(2, 10, 20),
            GenomicRegion::new(1, 20, 35),
        ];
        assert_eq!(
            merge(regions, 500),
            vec![GenomicRegion::new(1, 15, 35), GenomicRegion::new(2, 10, 20)]
        );
    }

    #[test]
    fn proximal_regions_merged() {
        let regions = vec![
            GenomicRegion::new(1, 200, 250),
            GenomicRegion::new(1, 500, 550),
            GenomicRegion::new(1, 0, 10),
            GenomicRegion::new(1, 1100, 1200),
            GenomicRegion::new(2, 1100, 1200),
        ];
        let expected = vec![
            GenomicRegion::new(1, 0, 550),
            GenomicRegion::new(1, 1100, 1200),
            GenomicRegion::new(2, 1100, 1200),
        ];
        assert_eq!(merge(regions, 500), expected);
    }

    #[test]
    fn included_regions_merged() {
        let regions = vec![
            GenomicRegion::new(1, 100, 200),
            GenomicRegion::new(1, 90, 300),
        ];
        assert_eq!(merge(regions, 500), vec![GenomicRegion::new(1, 90, 300)]);
    }

    // Rust-only tests

    fn contig_info() -> ReferenceContigInfo {
        ReferenceContigInfo::new(vec![("chr1".to_string(), 5000), ("chr2".to_string(), 5000)])
    }

    #[test]
    fn extending_clamps_the_start_at_zero() {
        assert_eq!(
            GenomicRegion::new(0, 100, 200).extend(150),
            GenomicRegion::new(0, 0, 350)
        );
        assert_eq!(
            GenomicRegion::new(0, 100, 200).extend(50),
            GenomicRegion::new(0, 50, 250)
        );
    }

    #[test]
    fn regions_are_encoded_and_decoded() {
        let info = contig_info();
        assert_eq!(
            decode(&info, "chr2:10-20"),
            Ok(GenomicRegion::new(1, 10, 20))
        );
        assert_eq!(decode(&info, "1:10-20"), Ok(GenomicRegion::new(0, 10, 20)));
        assert_eq!(encode(&info, &GenomicRegion::new(1, 10, 20)), "chr2:10-20");
        assert_eq!(GenomicRegion::new(1, 10, 20).to_string(), "(1):10-20");
    }

    #[test]
    fn invalid_coordinates_are_errors() {
        let info = contig_info();
        for invalid in [
            "chr1:abc-20",
            "chr1:10-",
            "chr1:10x-20",
            "chr1:10-20,999",
            "chr1:1,000-2,000",
            "chr1: 10-20",
            "chr1:10-20 ",
            "chr1:10-+20",
            "chr1:20-10",
            "chr1:10-3000000000",
        ] {
            assert_eq!(
                decode(&info, invalid),
                Err(Error::msg(format!(
                    "Invalid coordinates in {invalid}: the start and end must be whole numbers without commas or \
                     spaces, with start <= end <= 2147483647"
                )))
            );
        }
        // The region of an insertion is empty
        assert_eq!(
            decode(&info, "chr1:10-10"),
            Ok(GenomicRegion::new(0, 10, 10))
        );
    }

    #[test]
    fn dashes_and_colons_in_contig_names_are_errors() {
        let info = contig_info();
        let message = |encoding| decode(&info, encoding).unwrap_err().to_string();
        assert_eq!(
            message("HLA-A:10-20"),
            "Unexpected range format: HLA-A:10-20"
        );
        assert_eq!(message("chr1:-5-20"), "Unexpected range format: chr1:-5-20");
        // The two separators are not told apart, so this decodes like chr1:10-20
        assert_eq!(
            decode(&info, "chr1:10:20"),
            Ok(GenomicRegion::new(0, 10, 20))
        );
    }

    #[test]
    fn the_contig_is_looked_up_before_the_coordinates_are_parsed() {
        assert_eq!(
            decode(&contig_info(), "chr9:x-y"),
            Err(Error::MissingContig("chr9".to_string()))
        );
    }

    #[test]
    fn region_strings_are_parsed_like_graph_tools_parse_region() {
        assert_eq!(
            parse_region_string("chr1:1,000-2,000"),
            Ok(("chr1".to_string(), 1000, 2000))
        );
        assert_eq!(
            parse_region_string("chr1:5-5"),
            Ok(("chr1".to_string(), 5, 5))
        );
        for invalid in [
            "chr1",
            "chr1:5",
            "chr1:5-6-7",
            "a:b:1-2",
            "chr1:x-5",
            "chr1:1x-5",
            "chr1:6-5",
            "chr1:0-3000000000",
        ] {
            assert!(parse_region_string(invalid).is_err(), "{invalid}");
        }
    }
}
