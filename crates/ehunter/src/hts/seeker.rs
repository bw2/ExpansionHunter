//! Reads the primary alignments overlapping a region, through the index (port of `sample/HtsFileSeeker.{hh,cpp}`).

use crate::core::contig_info::ReferenceContigInfo;
use crate::core::genomic_region::GenomicRegion;
use crate::core::read::FullRead;
use crate::hts::read_source::ReadSource;
use crate::{Error, Result};

/// Index-based reader of the reads in one region at a time (`HtsFileSeeker`, `sample/HtsFileSeeker.hh:44-84`).
pub struct HtsFileSeeker {
    source: ReadSource,
    is_streaming_reads: bool,
}

impl HtsFileSeeker {
    /// Opens the file, its header and its index (`index_path`, or found by the search order of
    /// [`ReadSource::load_index`] if empty). Port of `sample/HtsFileSeeker.cpp:37-47, 100-108`.
    pub fn new(hts_file_path: &str, index_path: &str, reference_path: &str) -> Result<Self> {
        Ok(Self {
            source: ReadSource::open_with_index(hts_file_path, index_path, reference_path)?,
            is_streaming_reads: false,
        })
    }

    /// The contigs of the file's header.
    pub fn contig_info(&self) -> &ReferenceContigInfo {
        self.source.contig_info()
    }

    /// Starts reading the reads that overlap the region. Port of `setRegion` (`sample/HtsFileSeeker.cpp:119-131`).
    pub fn set_region(&mut self, region: &GenomicRegion) -> Result<()> {
        if !self.source.query_region(region) {
            return Err(Error::msg(format!(
                "Failed to extract reads from {}",
                encode_region(self.source.contig_info(), region)?
            )));
        }
        self.is_streaming_reads = true;
        Ok(())
    }

    /// Moves to the next primary alignment of the region; false at the end of the region (and before any region is
    /// set). A read failure is an [`Error::ReadFailure`]. Port of `trySeekingToNextPrimaryAlignment`
    /// (`sample/HtsFileSeeker.cpp:133-156`).
    pub fn try_seeking_to_next_primary_alignment(&mut self) -> Result<bool> {
        if !self.is_streaming_reads {
            return Ok(false);
        }
        let return_code = self.source.read_next_primary_in_region();
        if return_code >= 0 {
            return Ok(true);
        }
        self.is_streaming_reads = false;
        if self.source.is_read_failure(return_code) {
            return Err(Error::ReadFailure(format!(
                "Failed to extract a record from {}",
                self.source.path()
            )));
        }
        Ok(false)
    }

    /// The current read with its alignment (`decodeRead`, `sample/HtsFileSeeker.cpp:158-162`).
    pub fn decode_read(&self) -> Result<FullRead> {
        self.source.current().decode_full_read()
    }
}

/// "contig:start-end" for an error message, or C++ `getContigName`'s error for a region on no contig of the file
/// (`core/GenomicRegion.cpp:147-151`, `core/ReferenceContigInfo.cpp:114-120`).
pub(crate) fn encode_region(
    contig_info: &ReferenceContigInfo,
    region: &GenomicRegion,
) -> Result<String> {
    if region.contig_index < 0 || region.contig_index >= contig_info.num_contigs() {
        return Err(Error::msg(format!(
            "Invalid contig index {}",
            region.contig_index
        )));
    }
    Ok(format!(
        "{}:{}-{}",
        contig_info.contig_name(region.contig_index),
        region.start,
        region.end
    ))
}
