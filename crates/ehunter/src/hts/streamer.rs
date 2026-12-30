//! Reads the primary alignments of a whole file, or of a list of regions, in file order (port of
//! `sample/HtsFileStreamer.{hh,cpp}`).

use crate::core::contig_info::ReferenceContigInfo;
use crate::core::genomic_region::GenomicRegion;
use crate::core::read::FullRead;
use crate::hts::helpers::RecordView;
use crate::hts::read_source::ReadSource;
use crate::{Error, Result};

/// Sequential reader (`HtsFileStreamer`, `sample/HtsFileStreamer.hh:43-157`). In whole-file mode it reads the file
/// from start to end; in region mode it reads the regions given to [`Self::set_regions`] through the index.
pub struct HtsFileStreamer {
    source: ReadSource,
    index_path: String,
    region_mode: bool,
    is_streaming_reads: bool,
    /// Region mode: the regions to read, and the index of the one after the region being read
    regions: Vec<GenomicRegion>,
    next_region_index: usize,
}

impl HtsFileStreamer {
    /// A reader of the whole file. Port of the whole-file constructor (`sample/HtsFileStreamer.hh:50-61`), whose
    /// decompression thread pool is not ported (see [`ReadSource::open`]).
    pub fn whole_file(hts_file_path: &str, reference_path: &str) -> Result<Self> {
        Ok(Self {
            source: ReadSource::open(hts_file_path, reference_path)?,
            index_path: String::new(),
            region_mode: false,
            is_streaming_reads: true,
            regions: Vec::new(),
            next_region_index: 0,
        })
    }

    /// A reader of the regions given to [`Self::set_regions`]; it reads nothing until then. The index (`index_path`,
    /// or found by the search order of [`ReadSource::load_index`] if empty) is loaded by the first `set_regions`. Port
    /// of the region-mode constructor (`sample/HtsFileStreamer.hh:68-83`).
    pub fn region_mode(
        hts_file_path: &str,
        reference_path: &str,
        index_path: &str,
    ) -> Result<Self> {
        Ok(Self {
            source: ReadSource::open(hts_file_path, reference_path)?,
            index_path: index_path.to_string(),
            region_mode: true,
            is_streaming_reads: false,
            regions: Vec::new(),
            next_region_index: 0,
        })
    }

    /// The contigs of the file's header.
    pub fn contig_info(&self) -> &ReferenceContigInfo {
        self.source.contig_info()
    }

    /// Points a region-mode reader at new regions, which must be sorted by position and not overlap. A read that
    /// overlaps several of them is read once. Port of `setRegions` (`sample/HtsFileStreamer.cpp:79-100`).
    pub fn set_regions(&mut self, regions: Vec<GenomicRegion>) -> Result<()> {
        if !self.region_mode {
            return Err(Error::msg(
                "setRegions called on a whole-file HtsFileStreamer",
            ));
        }
        self.is_streaming_reads = false;
        if !self.source.has_index() {
            self.source.load_index(&self.index_path)?;
        }
        self.regions = regions;
        self.next_region_index = 0;
        self.is_streaming_reads = self.start_next_region()?;
        Ok(())
    }

    /// Starts reading the next of the regions, or returns false if there are none left (`startNextRegion`,
    /// `sample/HtsFileStreamer.cpp:102-117`).
    fn start_next_region(&mut self) -> Result<bool> {
        self.source.close_region();
        let Some(&region) = self.regions.get(self.next_region_index) else {
            return Ok(false);
        };
        self.next_region_index += 1;
        if !self.source.query_region(&region) {
            return Err(Error::msg(format!(
                "Unable to jump to a region in {}",
                self.source.path()
            )));
        }
        Ok(true)
    }

    /// Whether the current read also overlaps the region before the one being read, and so was already read from it
    /// (`currentReadWasStreamedFromPreviousRegion`, `sample/HtsFileStreamer.cpp:119-127`).
    fn current_read_was_streamed_from_previous_region(&self) -> bool {
        if self.next_region_index < 2 {
            return false;
        }
        let previous_region = &self.regions[self.next_region_index - 2];
        let current = self.source.current();
        previous_region.contig_index == current.contig_id()
            && current.position() < previous_region.end
    }

    /// Moves to the next primary alignment; false at the end of the file or of the last region. In region mode a read
    /// already read from the previous region is skipped. A read failure is an [`Error::ReadFailure`]; whole-file reads
    /// of a CRAM also check that it ends with its EOF container. Port of `tryReadingNextPrimaryAlignment`
    /// (`sample/HtsFileStreamer.cpp:129-174`).
    pub fn try_reading_next_primary_alignment(&mut self) -> Result<bool> {
        if !self.is_streaming_reads {
            return Ok(false);
        }
        loop {
            let return_code = loop {
                let return_code = if self.region_mode {
                    self.source.read_next_in_region()
                } else {
                    self.source.read_next_in_file()
                };
                if return_code < 0 {
                    break return_code;
                }
                // Whole-file mode has no previous region
                if self.source.current().is_primary_alignment()
                    && !self.current_read_was_streamed_from_previous_region()
                {
                    return Ok(true);
                }
            };
            let is_failure = if self.region_mode {
                self.source.is_read_failure(return_code)
            } else {
                self.is_streaming_reads = false;
                self.source.is_whole_file_read_failure(return_code)
            };
            if is_failure {
                return Err(Error::ReadFailure(format!(
                    "Failed to extract a record from {}",
                    self.source.path()
                )));
            }
            // The region is exhausted: go on to the next one (whole-file mode has none)
            if !self.start_next_region()? {
                self.is_streaming_reads = false;
                return Ok(false);
            }
        }
    }

    /// Whether the reader is still reading reads placed on a contig: it has not finished and the current read has a
    /// contig. Port of `isStreamingAlignedReads` (`sample/HtsFileStreamer.cpp:176-179`).
    pub fn is_streaming_aligned_reads(&self) -> bool {
        self.is_streaming_reads && self.source.current().contig_id() != -1
    }

    /// The current alignment (`currentRead*`/`currentMate*`/`currentIsPaired`, `sample/HtsFileStreamer.hh:92-97`).
    pub fn current(&self) -> RecordView<'_> {
        self.source.current()
    }

    /// The current read with its alignment (`decodeRead`, `sample/HtsFileStreamer.cpp:190`).
    pub fn decode_read(&self) -> Result<FullRead> {
        self.source.current().decode_full_read()
    }
}
