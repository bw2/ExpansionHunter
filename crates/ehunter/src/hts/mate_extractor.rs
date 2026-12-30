//! Recovers the mates of reads from where they align, through the index (port of `MateExtractor`,
//! `sample/MateExtractor.{hh,cpp}`).

use std::collections::BTreeSet;
use std::sync::Arc;

use crate::core::genomic_region::GenomicRegion;
use crate::core::read::{FullRead, ReadId};
use crate::hts::analyzer_finder::are_mates_nearby;
use crate::hts::mate_cache::MateCache;
use crate::hts::read_source::ReadSource;
use crate::hts::seeker::encode_region;
use crate::{Error, Result};

/// The mates to recover from one region (`MateRegionToRecover`, `sample/MateExtractor.hh:48-54`). The ids are kept
/// sorted (C++: an `unordered_set`), so the mates found in the cache and the warning about missing ones come in id
/// order.
#[derive(Debug, Clone)]
pub struct MateRegionToRecover {
    pub genomic_region: GenomicRegion,
    pub mate_read_ids: BTreeSet<ReadId>,
}

/// Reads mates from the file, optionally caching the reads it passes (`MateExtractor`,
/// `sample/MateExtractor.hh:136-180`). One per thread.
pub struct MateExtractor {
    source: ReadSource,
    local_cache: MateCache,
    shared_cache: Option<Arc<MateCache>>,
    cache_mates: bool,
}

impl MateExtractor {
    /// Opens the file, its header and its index. With `cache_mates` (`--cache-mates`), reads the extractor passes are
    /// cached for later lookups: [`Self::extract_mates`] caches only those whose mate is far away,
    /// [`Self::extract_mate`] every primary alignment. A `shared_cache` (the optimized-streaming prepass cache) is
    /// looked in first. Port of the constructors (`sample/MateExtractor.cpp:380-407, 424-462`).
    pub fn new(
        hts_file_path: &str,
        index_path: &str,
        reference_path: &str,
        cache_mates: bool,
        shared_cache: Option<Arc<MateCache>>,
    ) -> Result<Self> {
        Ok(Self {
            source: ReadSource::open_with_index(hts_file_path, index_path, reference_path)?,
            local_cache: MateCache::new(),
            shared_cache,
            cache_mates,
        })
    }

    /// The cache this extractor fills with `--cache-mates` and looks mates up in (`localCache`,
    /// `sample/MateExtractor.hh:151`).
    pub fn local_cache(&mut self) -> &mut MateCache {
        &mut self.local_cache
    }

    /// Starts reading the reads overlapping a region, failing like `extractMate`/`extractMates` when htslib can't
    /// (`sample/MateExtractor.cpp:488-497, 573-583`).
    fn query(&mut self, region: &GenomicRegion) -> Result<()> {
        if !self.source.query_region(region) {
            return Err(Error::msg(format!(
                "Unable to jump to {} to recover a mate",
                encode_region(self.source.contig_info(), region)?
            )));
        }
        Ok(())
    }

    /// Fails if `sam_itr_next`'s last return code means that a read failed rather than that the region ended: leaving
    /// out the mates not found yet would be silent. Port of `throwIfReadingRecordFailed`
    /// (`sample/MateExtractor.cpp:464-472`).
    fn check_read_failure(&self, return_code: i32) -> Result<()> {
        if self.source.is_read_failure(return_code) {
            return Err(Error::ReadFailure(format!(
                "Failed to extract a record from {} while recovering mates",
                self.source.path()
            )));
        }
        Ok(())
    }

    /// The read with id `mate_read_id`: from the shared cache, then (with `--cache-mates`) the local cache, then the
    /// primary alignments overlapping `region`. With `--cache-mates`, every primary alignment read up to the mate is
    /// cached. Logs a warning if the mate isn't found. Port of `extractMate` (`sample/MateExtractor.cpp:475-548`).
    pub fn extract_mate(
        &mut self,
        mate_read_id: &ReadId,
        region: &GenomicRegion,
    ) -> Result<Option<FullRead>> {
        if let Some(found) = self
            .shared_cache
            .as_ref()
            .and_then(|cache| cache.try_get(mate_read_id))
        {
            return Ok(Some(found));
        }
        if self.cache_mates {
            if let Some(found) = self.local_cache.try_get(mate_read_id) {
                return Ok(Some(found));
            }
        }

        self.query(region)?;
        let mut mate = None;
        let return_code = loop {
            let return_code = self.source.read_next_primary_in_region();
            if return_code < 0 {
                break return_code;
            }
            let current = self.source.current();
            let found_requested_mate = current.decode_read_id()? == *mate_read_id;
            if found_requested_mate || self.cache_mates {
                let putative_mate = current.decode_full_read()?;
                if self.cache_mates {
                    self.local_cache.emplace(&putative_mate)?;
                }
                if found_requested_mate {
                    mate = Some(putative_mate);
                    break return_code;
                }
            }
        };
        self.source.close_region();
        self.check_read_failure(return_code)?;

        if mate.is_none() {
            log::warn!("Failed to recover mate: {}", mate_read_id.fragment_id());
        }
        Ok(mate)
    }

    /// The reads with the requested ids: with `--cache-mates` from the local cache, otherwise (or for the ids not
    /// cached) from the primary alignments overlapping the region. With `--cache-mates` every primary alignment in the
    /// region whose mate is far away is cached, and the whole region is read. The mates found in the cache come first,
    /// in id order, then those read from the file, in file order. Logs a warning listing the ids not found. Port of
    /// `extractMates` (`sample/MateExtractor.cpp:551-644`).
    pub fn extract_mates(
        &mut self,
        mate_region_to_recover: &MateRegionToRecover,
    ) -> Result<Vec<FullRead>> {
        let mut mate_read_ids_not_found_yet = mate_region_to_recover.mate_read_ids.clone();
        let mut extracted_mates = Vec::new();

        if self.cache_mates {
            for mate_read_id in &mate_region_to_recover.mate_read_ids {
                if let Some(found) = self.local_cache.try_get(mate_read_id) {
                    extracted_mates.push(found);
                    mate_read_ids_not_found_yet.remove(mate_read_id);
                }
            }
            if mate_read_ids_not_found_yet.is_empty() {
                return Ok(extracted_mates);
            }
        }

        self.query(&mate_region_to_recover.genomic_region)?;
        let return_code = loop {
            let return_code = self.source.read_next_primary_in_region();
            if return_code < 0 {
                break return_code;
            }
            let current = self.source.current();
            let putative_mate_read_id = current.decode_read_id()?;
            let found_requested_mate = mate_read_ids_not_found_yet.contains(&putative_mate_read_id);
            if !found_requested_mate && !self.cache_mates {
                continue;
            }
            let mate_stats = current.decode_alignment_stats();
            // A mate far from its own mate may signal a large expansion at this locus, so --cache-mates keeps it
            // (the distance in 64 bits, where C++'s int subtraction could overflow)
            let should_cache_this_mate = self.cache_mates
                && !are_mates_nearby(
                    mate_stats.chrom_id,
                    i64::from(mate_stats.pos),
                    mate_stats.mate_chrom_id,
                    i64::from(mate_stats.mate_pos),
                );
            if !found_requested_mate && !should_cache_this_mate {
                continue;
            }
            let putative_full_mate = FullRead {
                r: current.decode_read()?,
                s: mate_stats,
            };
            if should_cache_this_mate {
                self.local_cache.emplace(&putative_full_mate)?;
            }
            if found_requested_mate {
                mate_read_ids_not_found_yet.remove(putative_full_mate.r.read_id());
                extracted_mates.push(putative_full_mate);
                if mate_read_ids_not_found_yet.is_empty() && !self.cache_mates {
                    break return_code;
                }
            }
        };
        self.source.close_region();
        self.check_read_failure(return_code)?;

        if !mate_read_ids_not_found_yet.is_empty() {
            let mut message = format!(
                "Failed to recover {} mate(s): ",
                mate_read_ids_not_found_yet.len()
            );
            for read_id in &mate_read_ids_not_found_yet {
                message.push_str(read_id.fragment_id());
                message.push_str("  ");
            }
            log::warn!("{message}");
        }
        Ok(extracted_mates)
    }
}
