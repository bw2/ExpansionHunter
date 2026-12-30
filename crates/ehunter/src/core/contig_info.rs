//! Contig names, sizes and chromosome types (port of `core/ReferenceContigInfo.{hh,cpp}` and `io/SampleStats.cpp`).

use rust_htslib::bam::{self, Read as _};

use crate::core::common::{is_url, ChromType};
use crate::util::LookupMap;
use crate::{Error, Result};

/// Translates between contig names and indexes. The contigs come from the reads file header, in its order.
#[derive(Debug, Clone)]
pub struct ReferenceContigInfo {
    names_and_sizes: Vec<(String, i64)>,
    chrom_types: Vec<ChromType>,
    name_to_index: LookupMap<String, i32>,
}

/// Sex chromosomes are recognized only by these exact names (`core/ReferenceContigInfo.cpp:39-52`).
fn determine_chromosome_type(name: &str) -> ChromType {
    match name {
        "chrY" | "Y" => ChromType::Y,
        "chrX" | "X" => ChromType::X,
        _ => ChromType::Autosome,
    }
}

/// The name with its "chr" prefix removed, or with "chr" added if it has none (a name that is just "chr" gets
/// another). Port of `generateAlternativeContigName` (`core/ReferenceContigInfo.cpp:55-66`).
fn alternative_contig_name(name: &str) -> String {
    match name.strip_prefix("chr") {
        Some(rest) if !rest.is_empty() => rest.to_string(),
        _ => format!("chr{name}"),
    }
}

impl ReferenceContigInfo {
    /// `core/ReferenceContigInfo.cpp:68-77`. If a name occurs twice, lookups find its first index.
    pub fn new(names_and_sizes: Vec<(String, i64)>) -> Self {
        let mut name_to_index = LookupMap::new();
        let mut chrom_types = Vec::with_capacity(names_and_sizes.len());
        for (index, (name, _)) in names_and_sizes.iter().enumerate() {
            if !name_to_index.contains_key(name.as_str()) {
                name_to_index.insert(name.clone(), index as i32);
            }
            chrom_types.push(determine_chromosome_type(name));
        }
        Self {
            names_and_sizes,
            chrom_types,
            name_to_index,
        }
    }

    /// Reads the contig list from the header of a BAM/CRAM file or URL. Port of `extractReferenceContigInfo`
    /// (`io/SampleStats.cpp:43-60`) and `htshelpers::decodeContigInfo` (`core/HtsHelpers.cpp:277-291`).
    pub fn from_reads_header(reads_path: &str) -> Result<Self> {
        let reader = open_reads(reads_path)
            .ok_or_else(|| Error::msg(format!("Failed to read {reads_path}")))?;
        let header = reader.header();
        let names_and_sizes = (0..header.target_count())
            .map(|tid| {
                let name = String::from_utf8_lossy(header.tid2name(tid)).into_owned();
                (name, header.target_len(tid).unwrap_or(0) as i64)
            })
            .collect();
        Ok(Self::new(names_and_sizes))
    }

    /// Number of contigs.
    pub fn num_contigs(&self) -> i32 {
        self.names_and_sizes.len() as i32
    }

    /// The name of a contig (`core/ReferenceContigInfo.cpp:79-83`).
    ///
    /// # Panics
    /// If the index is not that of a contig; indexes come from the reads file or from [`Self::contig_id`], so this is a
    /// programming error (C++ throws `std::logic_error`).
    pub fn contig_name(&self, contig_index: i32) -> &str {
        &self.names_and_sizes[self.valid_index(contig_index)].0
    }

    /// The length of a contig (`core/ReferenceContigInfo.cpp:85-90`). Panics like [`Self::contig_name`].
    pub fn contig_size(&self, contig_index: i32) -> i64 {
        self.names_and_sizes[self.valid_index(contig_index)].1
    }

    /// The chromosome type of a contig (`core/ReferenceContigInfo.cpp:92-96`). Panics like [`Self::contig_name`].
    pub fn chrom_type(&self, contig_index: i32) -> ChromType {
        self.chrom_types[self.valid_index(contig_index)]
    }

    /// The index of a contig, also trying the name with "chr" added or removed. Port of `getContigId`
    /// (`core/ReferenceContigInfo.cpp:98-112`); fails with [`Error::MissingContig`] holding the name as given.
    pub fn contig_id(&self, contig_name: &str) -> Result<i32> {
        self.name_to_index
            .get(contig_name)
            .or_else(|| {
                self.name_to_index
                    .get(alternative_contig_name(contig_name).as_str())
            })
            .copied()
            .ok_or_else(|| Error::MissingContig(contig_name.to_string()))
    }

    /// `assertValidIndex` (`core/ReferenceContigInfo.cpp:114-120`)
    fn valid_index(&self, contig_index: i32) -> usize {
        match usize::try_from(contig_index) {
            Ok(index) if index < self.names_and_sizes.len() => index,
            _ => panic!("Invalid contig index {contig_index}"),
        }
    }
}

/// Opens a BAM/CRAM file or URL for reading and reads its header; `None` if either fails.
pub(crate) fn open_reads(reads_path: &str) -> Option<bam::Reader> {
    if is_url(reads_path) {
        bam::Reader::from_url(&url::Url::parse(reads_path).ok()?).ok()
    } else {
        bam::Reader::from_path(reads_path).ok()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn contig_info() -> ReferenceContigInfo {
        ReferenceContigInfo::new(vec![
            ("chr1".to_string(), 1000),
            ("2".to_string(), 2000),
            ("chrX".to_string(), 3000),
            ("Y".to_string(), 4000),
            ("chrXY".to_string(), 5000),
        ])
    }

    #[test]
    fn contigs_are_found_by_name_with_or_without_chr() {
        let info = contig_info();
        assert_eq!(info.contig_id("chr1"), Ok(0));
        assert_eq!(info.contig_id("1"), Ok(0));
        assert_eq!(info.contig_id("chr2"), Ok(1));
        assert_eq!(info.contig_id("X"), Ok(2));
        assert_eq!(
            info.contig_id("chr3"),
            Err(Error::MissingContig("chr3".to_string()))
        );
        assert_eq!(
            info.contig_id("chr3").unwrap_err().to_string(),
            "Invalid contig name chr3"
        );
        assert_eq!(info.contig_name(1), "2");
        assert_eq!(info.contig_size(3), 4000);
        assert_eq!(info.num_contigs(), 5);
    }

    #[test]
    fn only_exact_sex_chromosome_names_are_recognized() {
        let info = contig_info();
        assert_eq!(info.chrom_type(0), ChromType::Autosome);
        assert_eq!(info.chrom_type(2), ChromType::X);
        assert_eq!(info.chrom_type(3), ChromType::Y);
        assert_eq!(info.chrom_type(4), ChromType::Autosome);
    }

    #[test]
    #[should_panic(expected = "Invalid contig index 5")]
    fn an_index_past_the_last_contig_panics() {
        contig_info().contig_name(5);
    }

    #[test]
    fn the_contig_list_comes_from_the_reads_header() {
        let reads = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/data/parallel_processing_fixtures/reads.bam"
        );
        let info = ReferenceContigInfo::from_reads_header(reads).unwrap();
        assert_eq!(info.num_contigs(), 5);
        assert_eq!((info.contig_name(0), info.contig_size(0)), ("chr1", 5545));
        assert_eq!((info.contig_name(4), info.contig_size(4)), ("chr5", 5000));
        assert_eq!(
            ReferenceContigInfo::from_reads_header("/nonexistent/reads.bam")
                .unwrap_err()
                .to_string(),
            "Failed to read /nonexistent/reads.bam"
        );
    }
}
