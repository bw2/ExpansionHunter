//! Optimized-streaming mode: two passes over the reads in coordinate order. The prepass caches the reads whose far-away
//! mate lies near a locus; the main pass reads only the regions around the loci, using the index to skip long
//! stretches without loci, collects each locus's read pairs as the stream goes by (see [`slice_analysis`]) and
//! genotypes the locus as soon as they are complete. Worker threads claim one contig's loci at a time and write them
//! to per-contig temp files, which are merged in contig order at the end, so the output is the same for every thread
//! count (port of `htsLowMemStreamingSampleAnalysis` and `prepareCache`,
//! `sample/HtsLowMemStreamingSampleAnalysis.cpp:428-634, 1174-1563`).
//!
//! C++ also has a single-thread path that reads the regions around all the loci in one pass and writes the final
//! outputs directly; it is not ported, since the per-contig path gives the same decompressed output. At `--threads 1`
//! the prepass still streams the file from its start, as in C++, up to the first primary alignment without a contig (or
//! the end of the file): that checks the contig order of the file and needs no index seek per contig (with `--resume`,
//! C++ reads each contig through the index at `--threads 1` too, and so does the port). It checks that a CRAM file ends
//! with its EOF container only if it reaches the end of the file, so not in a file that ends with unplaced reads. Loci
//! are genotyped by the quick genotyper ([`fast_path`]) where it can call them, and by the full genotyper otherwise.

pub mod fast_path;
mod locus_cache;
mod slice_analysis;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use graphtools::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
use graphtools::PinnedDagAligner;

use crate::catalog::loading::SkippedLoci;
use crate::catalog::locus_description::LocusDescription;
use crate::core::common::is_url;
use crate::core::contig_info::ReferenceContigInfo;
use crate::core::genomic_region::{merge, GenomicRegion};
use crate::core::params::ProgramParameters;
use crate::core::reference::FastaReference;
use crate::core::worker_threads::run_work_queue;
use crate::hts::analyzer_finder::{are_mates_nearby, MAX_MATE_DISTANCE};
use crate::hts::genome_query::GenomeQueryCollection;
use crate::hts::helpers::has_cram_extension;
use crate::hts::mate_cache::MateCache;
use crate::hts::mate_extractor::MateExtractor;
use crate::hts::seeker::HtsFileSeeker;
use crate::hts::streamer::HtsFileStreamer;
use crate::output::bamlet_writer::{merge_bamlets, BamletWriter, LocusRecords};
use crate::output::iterative_writers::{IterativeJsonWriter, IterativeVcfWriter, OutputMode};
use crate::output::json_format::write_json_value;
use crate::output::json_writer::{build_run_info_record, build_run_stats_record, RunMetadata};
use crate::output::resume_checkpoint::{
    build_run_signature, contig_temp_json_path, contig_temp_vcf_path, describe_signature_mismatch,
    load_resume_checkpoint, processed_loci_path, read_checkpoint_run_signature,
    remove_completed_loci, resume_checkpoint_exists, CheckpointError, ResumeCheckpointWriter,
    ResumedContig,
};
use crate::output::streaming_output_merge::{merge_region_json_files, merge_region_vcf_files};
use crate::output::vcf_header::contigs_with_loci;
use crate::output::TempFileRemover;
use crate::util::strings::add_commas_at_thousands;
use crate::{Error, Result};

use slice_analysis::{analyze_catalog_slice, GenotypingCounts, SliceResources};

/// Caches the reads whose mate is far away (on another contig, or at least the far-away distance apart) and lies near
/// a locus window (its start or start + typical read length in the target mask, and the pair routed to a locus), so
/// the main pass finds them when it streams the mate. `read_streamer` reads one contig, or the file from its start (the
/// `--threads 1` prepass, which also checks that the file's contigs come in header order); reading stops at the first
/// primary alignment without a contig. A read with the id of a read already cached (a duplicate primary alignment) is
/// skipped with a warning, keeping the first (C++ throws). Returns the number of reads streamed. Port of
/// `prepareCache` (`sample/HtsLowMemStreamingSampleAnalysis.cpp:520-593`).
fn prepare_cache(
    contig_info: &ReferenceContigInfo,
    genome_query: &GenomeQueryCollection,
    mate_cache: &mut MateCache,
    typical_read_length: i32,
    read_streamer: &mut HtsFileStreamer,
) -> Result<usize> {
    let typical_read_length = i64::from(typical_read_length);
    let mut read_count = 0;
    let mut previous_read_contig_id = -1;
    while read_streamer.try_reading_next_primary_alignment()?
        && read_streamer.is_streaming_aligned_reads()
    {
        read_count += 1;
        let current = read_streamer.current();
        if !current.is_paired() {
            continue;
        }
        let read_contig_id = current.contig_id();
        let read_start = current.position();
        if previous_read_contig_id != read_contig_id {
            if previous_read_contig_id != -1 && previous_read_contig_id > read_contig_id {
                return Err(Error::msg(format!(
                    "The input read file contains reads from {} before {}, which is a different chromosome order \
                     than the reference input FASTA file.",
                    contig_info.contig_name(read_contig_id),
                    contig_info.contig_name(previous_read_contig_id)
                )));
            }
            previous_read_contig_id = read_contig_id;
        }

        // An unplaced mate is never streamed, so it never looks this read up
        let mate_contig_id = current.mate_contig_id();
        if mate_contig_id < 0 {
            continue;
        }
        let mate_start = current.mate_position();
        if are_mates_nearby(read_contig_id, read_start, mate_contig_id, mate_start) {
            continue;
        }
        // The main pass looks up only the far-away mates of reads with an end in the target mask
        let mate_end = mate_start + typical_read_length;
        let target_mask = &genome_query.target_region_mask;
        if !target_mask.query(mate_contig_id, mate_start)
            && !target_mask.query(mate_contig_id, mate_end)
        {
            continue;
        }
        let finder = &genome_query.analyzer_finder;
        if !finder.is_in_any_region(mate_contig_id, mate_start, mate_end)
            && !finder.is_in_any_region(
                read_contig_id,
                read_start,
                read_start + typical_read_length,
            )
        {
            continue;
        }

        let full_read = current.decode_full_read()?;
        if !mate_cache.emplace(&full_read)? {
            log::warn!(
                "Skipping a duplicate primary alignment of read {} in the reads file",
                full_read.r.read_id()
            );
        }
    }
    Ok(read_count)
}

/// The far-away-mate cache of the whole catalog, and the number of reads streamed: at `--threads 1` without `--resume`,
/// from one stream over the file's placed reads; otherwise each contig is read through the index by one of up to
/// `--threads` workers, which claim the contigs longest first, into a cache of its own, and the caches are merged in
/// contig order, so a read found twice keeps the same copy at every thread count
/// (`sample/HtsLowMemStreamingSampleAnalysis.cpp:1279-1296, 1319-1380`).
fn build_far_away_mate_cache(
    params: &ProgramParameters,
    contig_info: &ReferenceContigInfo,
    catalog: &[LocusDescription],
    typical_read_length: i32,
) -> Result<(MateCache, usize)> {
    let input_paths = &params.input_paths;
    let genome_query = GenomeQueryCollection::new(catalog, 0, catalog.len());
    log::info!("Caching read pairs with distant mates");
    if params.thread_count == 1 && !params.resume {
        let mut mate_cache = MateCache::new();
        let mut read_streamer =
            HtsFileStreamer::whole_file(&input_paths.hts_file, &input_paths.reference)?;
        let read_count = prepare_cache(
            contig_info,
            &genome_query,
            &mut mate_cache,
            typical_read_length,
            &mut read_streamer,
        )?;
        return Ok((mate_cache, read_count));
    }

    let num_contigs = contig_info.num_contigs();
    let mut contig_order: Vec<i32> = (0..num_contigs).collect();
    contig_order.sort_by(|&a, &b| {
        contig_info
            .contig_size(b)
            .cmp(&contig_info.contig_size(a))
            .then(a.cmp(&b))
    });
    let shards: Vec<OnceLock<MateCache>> = (0..num_contigs).map(|_| OnceLock::new()).collect();
    let read_count = AtomicUsize::new(0);
    let worker_count = params.thread_count.min(num_contigs.max(1) as usize);
    run_work_queue(worker_count, contig_order.len(), "Prepass", |_, queue| {
        let mut read_streamer = HtsFileStreamer::region_mode(
            &input_paths.hts_file,
            &input_paths.reference,
            &input_paths.hts_index_file,
        )?;
        while let Some(item) = queue.claim_next() {
            let contig_index = contig_order[item];
            read_streamer.set_regions(vec![GenomicRegion::new(
                contig_index,
                0,
                contig_info.contig_size(contig_index),
            )])?;
            let mut shard = MateCache::new();
            let contig_read_count = prepare_cache(
                contig_info,
                &genome_query,
                &mut shard,
                typical_read_length,
                &mut read_streamer,
            )?;
            read_count.fetch_add(contig_read_count, Ordering::Relaxed);
            // Each contig is claimed once, so its shard is set once
            let _ = shards[contig_index as usize].set(shard);
        }
        Ok(())
    })?;
    let mut shards: Vec<MateCache> = shards
        .into_iter()
        .map(|shard| shard.into_inner().unwrap_or_default())
        .collect();
    Ok((
        MateCache::merge_shards(&mut shards),
        read_count.into_inner(),
    ))
}

/// The loci of one contig: the range of the position-sorted catalog holding them, and the regions of reads that cover
/// their windows plus the activation halo (`ContigGenotypingSlice`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:442-448`).
#[derive(Debug, Clone, PartialEq)]
struct ContigGenotypingSlice {
    contig_index: i32,
    catalog_begin: usize,
    catalog_end: usize,
    regions: Vec<GenomicRegion>,
}

/// The region of reads for one locus: [min_start - halo, max_end + halo] clamped to the contig (`clampedContigRegion`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:428-436`). The halo must be the far-away distance, how far past a
/// locus window reads still activate it: a narrower one would drop nearby mates outside the locus and its flanks.
fn clamped_contig_region(
    contig_index: i32,
    min_start: i64,
    max_end: i64,
    contig_size: i64,
    halo: i64,
) -> GenomicRegion {
    GenomicRegion::new(
        contig_index,
        (min_start - halo).max(0),
        (max_end + halo).min(contig_size),
    )
}

/// One slice per contig with loci, in catalog (contig) order, whose regions are those of its loci merged across gaps of
/// at most `max_gap`; the catalog must be sorted by position (`perContigGenotypingSlices`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:450-470`).
fn per_contig_genotyping_slices(
    catalog: &[LocusDescription],
    contig_info: &ReferenceContigInfo,
    halo: i64,
    max_gap: i64,
) -> Vec<ContigGenotypingSlice> {
    let mut slices = Vec::new();
    let mut begin = 0;
    while begin < catalog.len() {
        let contig_index = catalog[begin].locus_contig_index();
        let end = begin
            + catalog[begin..]
                .iter()
                .take_while(|locus| locus.locus_contig_index() == contig_index)
                .count();
        let regions = catalog[begin..end]
            .iter()
            .map(|locus| {
                clamped_contig_region(
                    contig_index,
                    locus.locus_and_flanks_start(),
                    locus.locus_and_flanks_end(),
                    contig_info.contig_size(contig_index),
                    halo,
                )
            })
            .collect();
        slices.push(ContigGenotypingSlice {
            contig_index,
            catalog_begin: begin,
            catalog_end: end,
            regions: merge(regions, max_gap),
        });
        begin = end;
    }
    slices
}

/// The largest gap between two regions that is read through rather than skipped using the index: the average span of
/// a CRAM slice, given the number of aligned reads in the file. htslib decodes a CRAM one whole slice (10,000 reads by
/// default) at a time, and decodes a slice again for each region that reads from it, so with a much smaller gap, a
/// large catalog could take more decoding than the whole file. For a remote file, a skip also has to save more time
/// than it takes to send a new request (`maxGapBetweenRegions`, `sample/HtsLowMemStreamingSampleAnalysis.cpp:472-490`).
fn max_gap_between_regions(
    hts_file: &str,
    contig_info: &ReferenceContigInfo,
    read_count: usize,
) -> i64 {
    const READS_PER_CRAM_SLICE: i64 = 10_000;
    const MIN_REMOTE_GAP: i64 = 1_000_000;
    let genome_size: i64 = (0..contig_info.num_contigs())
        .map(|contig_index| contig_info.contig_size(contig_index))
        .sum();
    let slice_span = genome_size * READS_PER_CRAM_SLICE / (read_count as i64).max(1);
    let max_gap = if is_url(hts_file) {
        slice_span.max(MIN_REMOTE_GAP)
    } else {
        slice_span
    };
    max_gap.min(i64::from(i32::MAX))
}

/// The order in which the workers claim the slices: most loci first, then the longest contig, then the lowest contig
/// index (`sample/HtsLowMemStreamingSampleAnalysis.cpp:1455-1471`).
fn slice_claim_order(
    slices: &[ContigGenotypingSlice],
    contig_info: &ReferenceContigInfo,
) -> Vec<usize> {
    let mut order: Vec<usize> = (0..slices.len()).collect();
    order.sort_by(|&a, &b| {
        let loci = |slice: &ContigGenotypingSlice| slice.catalog_end - slice.catalog_begin;
        loci(&slices[b])
            .cmp(&loci(&slices[a]))
            .then_with(|| {
                contig_info
                    .contig_size(slices[b].contig_index)
                    .cmp(&contig_info.contig_size(slices[a].contig_index))
            })
            .then(slices[a].contig_index.cmp(&slices[b].contig_index))
    });
    order
}

/// The CPU time of the calling thread, which `--output-genotype-timing` reports: unlike wall time it does not depend
/// on the other worker threads.
fn thread_cpu_time() -> libc::timespec {
    let mut time = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    // SAFETY: time is a valid timespec for clock_gettime to fill.
    unsafe { libc::clock_gettime(libc::CLOCK_THREAD_CPUTIME_ID, &mut time) };
    time
}

/// Milliseconds of this thread's CPU time since `start` (`threadCpuMillisecondsSince`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:163-168`).
fn thread_cpu_milliseconds_since(start: &libc::timespec) -> f64 {
    let end = thread_cpu_time();
    (end.tv_sec - start.tv_sec) as f64 * 1e3 + (end.tv_nsec - start.tv_nsec) as f64 / 1e6
}

/// A value of a top-level field of the output document, as `formatAsTopLevelValue` writes it.
fn format_as_top_level_value(value: &serde_json::Value) -> String {
    let mut text = String::new();
    write_json_value(&mut text, value, 2);
    text
}

/// One line on how the loci were genotyped, and one on the loci without reads (`logGenotypingSummary`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:606-634`).
fn log_genotyping_summary(params: &ProgramParameters, counts: &GenotypingCounts) {
    let total = counts.fast + counts.full + counts.skipped + counts.zero_coverage;
    if total == 0 {
        return;
    }
    let percent = |count: usize| 100.0f32 * count as f32 / total as f32;
    if counts.skipped > 0 {
        log::info!(
            "Processed {} ({:.1}%) loci via fast genotyping, {} ({:.1}%) loci via full genotyping, and skipped {} \
             ({:.1}%) loci",
            add_commas_at_thousands(counts.fast),
            percent(counts.fast),
            add_commas_at_thousands(counts.full),
            percent(counts.full),
            add_commas_at_thousands(counts.skipped),
            percent(counts.skipped)
        );
    } else {
        log::info!(
            "Processed {} ({:.1}%) loci via fast genotyping, and {} ({:.1}%) loci via full genotyping",
            add_commas_at_thousands(counts.fast),
            percent(counts.fast),
            add_commas_at_thousands(counts.full),
            percent(counts.full)
        );
    }
    if counts.zero_coverage > 0 {
        if params.skip_missing_genotypes {
            log::info!(
                "Excluded {} ({:.1}%) loci with zero coverage from output (--skip-missing-genotypes)",
                add_commas_at_thousands(counts.zero_coverage),
                percent(counts.zero_coverage)
            );
        } else {
            log::info!(
                "Emitted {} ({:.1}%) no-call records for loci with zero coverage",
                add_commas_at_thousands(counts.zero_coverage),
                percent(counts.zero_coverage)
            );
        }
    }
}

/// Picks up the run that `--resume` continues: unless its checkpoint belongs to a different run, which stops the run,
/// the finished loci are dropped from the catalog and their contigs' temp files are cut back to the last finished
/// locus; a checkpoint that can't be parsed is ignored with a warning, and the run starts from the beginning. Returns
/// the contigs whose temp files the run continues, or None when it starts afresh
/// (`sample/HtsLowMemStreamingSampleAnalysis.cpp:1197-1244`).
fn load_checkpoint(
    params: &ProgramParameters,
    contig_info: &ReferenceContigInfo,
    run_signature: &str,
    catalog: &mut Vec<LocusDescription>,
) -> Result<Option<BTreeMap<i32, ResumedContig>>> {
    let output_prefix = &params.output_paths.output_prefix;
    let resumed = (|| {
        let mismatch = describe_signature_mismatch(
            run_signature,
            &read_checkpoint_run_signature(output_prefix)?,
        )?;
        if !mismatch.is_empty() {
            // Fatal rather than a silent restart, which would throw away an interrupted run's work over, say, a
            // mistyped catalog path
            return Err(CheckpointError::Fatal(Error::msg(format!(
                "--resume: the existing checkpoint was written by a different run ({mismatch}). Delete {} to start \
                 over, or use a different --output-prefix.",
                processed_loci_path(output_prefix)
            ))));
        }
        let catalog_size_before_resume = catalog.len();
        let loaded = load_resume_checkpoint(output_prefix, &params.sample, contig_info, catalog)?;
        remove_completed_loci(catalog, &loaded.done_locus_ids);
        log::info!(
            "Resuming: {} of {} loci were already genotyped, {} remaining",
            add_commas_at_thousands(catalog_size_before_resume - catalog.len()),
            add_commas_at_thousands(catalog_size_before_resume),
            add_commas_at_thousands(catalog.len())
        );
        Ok(loaded.resumed_contigs)
    })();
    match resumed {
        Ok(resumed_contigs) => Ok(Some(resumed_contigs)),
        // Nothing to preserve: the checkpoint writer truncates the list, and every temp file is rewritten
        Err(CheckpointError::Corrupt(message)) => {
            log::warn!(
                "Ignoring the existing checkpoint files and starting from the beginning: {message}"
            );
            Ok(None)
        }
        Err(CheckpointError::Fatal(error)) => Err(error),
    }
}

/// Genotypes every locus of the position-sorted catalog in optimized-streaming mode and writes the JSON and VCF
/// outputs: the far-away-mate prepass, then the contigs' loci on up to `--threads` workers (each contig's records in
/// catalog order in its own temp files), then the merge in contig order, with the run's RunInfo and RunStats. A locus
/// that fails is logged and gets a skipped JSON record with the reason ([`Error::locus_skipped_reason`]), and the merge
/// adds the records of the `skipped_loci`; a read failure or an output error stops the run.
///
/// With `--resume` the run continues an interrupted one (see [`crate::output::resume_checkpoint`]): the finished loci
/// are not genotyped again, every locus is listed in the checkpoint once its output is in the temp files, the temp files
/// are kept if the run fails, and the merge includes the contigs whose loci were all finished before. A resumed run
/// with nothing left to genotype skips the prepass. With `--enable-bamlet-output` each contig's bamlet records go to a
/// temp bamlet, and the temp bamlets are joined in contig order at the end. Port of
/// `htsLowMemStreamingSampleAnalysis` (`sample/HtsLowMemStreamingSampleAnalysis.cpp:1174-1563`).
pub fn hts_low_mem_streaming_sample_analysis(
    params: &ProgramParameters,
    contig_info: &ReferenceContigInfo,
    mut catalog: Vec<LocusDescription>,
    skipped_loci: &SkippedLoci,
    typical_read_length: i32,
    started_epoch: i64,
    command_line: &str,
) -> Result<()> {
    let run_info_json = format_as_top_level_value(&build_run_info_record(&RunMetadata {
        analysis_mode: params.analysis_mode,
        genotyping_approach: params.genotyping_approach,
        thread_count: params.thread_count,
        typical_read_length,
        motif_composition_enabled: catalog
            .iter()
            .any(LocusDescription::output_motif_composition),
        command_line,
        started_epoch,
        genotype_quality_model: params.genotype_quality_model.as_deref(),
    }));
    // Taken before --resume drops the finished loci, so every temp file and every resumed run declares the same ones
    let vcf_header_contigs: BTreeSet<i32> = contigs_with_loci(&catalog);
    let input_paths = &params.input_paths;
    let output_prefix = &params.output_paths.output_prefix;

    let run_signature = build_run_signature(
        params,
        params
            .genotype_quality_model
            .as_deref()
            .map(|model| model.version()),
    );
    let resumed_contigs = if params.resume && resume_checkpoint_exists(output_prefix) {
        load_checkpoint(params, contig_info, &run_signature, &mut catalog)?
    } else {
        None
    };
    let checkpoint = if params.resume {
        log::info!(
            "Resume is enabled: finished loci are listed in {}",
            processed_loci_path(output_prefix)
        );
        Some(ResumeCheckpointWriter::new(
            output_prefix,
            &run_signature,
            resumed_contigs.is_some(),
            params.abort_after_loci,
        )?)
    } else {
        None
    };
    let resumed_contigs = resumed_contigs.unwrap_or_default();

    // A remote BAM index is downloaded once here: htslib's download is not safe against threads saving it at once (a
    // remote CRAM index is not saved)
    if params.thread_count > 1
        && is_url(&input_paths.hts_file)
        && !has_cram_extension(&input_paths.hts_file)
    {
        HtsFileSeeker::new(
            &input_paths.hts_file,
            &input_paths.hts_index_file,
            &input_paths.reference,
        )?;
    }
    // With nothing left to genotype there are no loci to find mates for
    let (mate_cache, prepass_read_count) = if catalog.is_empty() {
        (MateCache::new(), 0)
    } else {
        build_far_away_mate_cache(params, contig_info, &catalog, typical_read_length)?
    };
    let mate_cache = Arc::new(mate_cache);
    log::info!(
        "Added {} reads to the mate cache",
        add_commas_at_thousands(mate_cache.len())
    );

    let slices = per_contig_genotyping_slices(
        &catalog,
        contig_info,
        MAX_MATE_DISTANCE,
        max_gap_between_regions(&input_paths.hts_file, contig_info, prepass_read_count),
    );
    // The contigs to merge: those with loci left to genotype and those whose temp files the checkpoint kept, in contig
    // (coordinate) order
    let merge_contig_indices: BTreeSet<i32> = slices
        .iter()
        .map(|slice| slice.contig_index)
        .chain(resumed_contigs.keys().copied())
        .collect();
    let json_paths: Vec<String> = merge_contig_indices
        .iter()
        .map(|&contig_index| contig_temp_json_path(output_prefix, contig_index))
        .collect();
    let vcf_paths: Vec<String> = merge_contig_indices
        .iter()
        .map(|&contig_index| contig_temp_vcf_path(output_prefix, contig_index))
        .collect();
    // Under --resume the temp files are the checkpoint, so they are kept if the run fails
    let mut temp_file_remover =
        TempFileRemover::new(json_paths.iter().chain(&vcf_paths).cloned().collect());
    temp_file_remover.enabled = !params.resume;
    let bamlet_paths: Vec<String> = if params.enable_bamlet_output {
        slices
            .iter()
            .map(|slice| format!("{output_prefix}.contig{}.bam", slice.contig_index))
            .collect()
    } else {
        Vec::new()
    };
    let _bamlet_remover = TempFileRemover::new(bamlet_paths.clone());
    let bamlet_parts: Vec<OnceLock<Result<Vec<LocusRecords>>>> =
        bamlet_paths.iter().map(|_| OnceLock::new()).collect();
    // A contig's temp JSON and VCF writers, which continue the temp files the checkpoint kept and start the others
    let open_contig_writers =
        |contig_index: i32| -> Result<(IterativeJsonWriter, IterativeVcfWriter)> {
            let (json_mode, vcf_mode) = match resumed_contigs.get(&contig_index) {
                Some(resumed) => (
                    OutputMode::AppendAfterHeader {
                        has_records: resumed.has_json_records,
                    },
                    OutputMode::AppendAfterHeader { has_records: false },
                ),
                None => (OutputMode::Truncate, OutputMode::Truncate),
            };
            let json_writer = IterativeJsonWriter::new(
                &params.sample,
                contig_info,
                &contig_temp_json_path(output_prefix, contig_index),
                params.copy_catalog_fields,
                params.enable_consensus_sequences,
                params.genotype_quality_model.as_deref(),
                started_epoch,
                json_mode,
            )?;
            let vcf_writer = IterativeVcfWriter::new(
                &params.sample.id,
                contig_info,
                &vcf_header_contigs,
                &contig_temp_vcf_path(output_prefix, contig_index),
                vcf_mode,
            )?;
            Ok((json_writer, vcf_writer))
        };

    let claim_order = slice_claim_order(&slices, contig_info);
    let counts = Mutex::new(GenotypingCounts::default());
    let worker_count = params.thread_count.min(slices.len());
    run_work_queue(worker_count, claim_order.len(), "Genotyping", |_, queue| {
        let mut reference = FastaReference::new(&input_paths.reference, contig_info.clone())?;
        let mut mate_extractor = MateExtractor::new(
            &input_paths.hts_file,
            &input_paths.hts_index_file,
            &input_paths.reference,
            true,
            Some(Arc::clone(&mate_cache)),
        )?;
        let mut read_streamer = HtsFileStreamer::region_mode(
            &input_paths.hts_file,
            &input_paths.reference,
            &input_paths.hts_index_file,
        )?;
        let mut dag_aligner = PinnedDagAligner::new(&LinearAlignmentParameters::default());
        while let Some(item) = queue.claim_next() {
            let slice_index = claim_order[item];
            let slice = &slices[slice_index];
            let genome_query =
                GenomeQueryCollection::new(&catalog, slice.catalog_begin, slice.catalog_end);
            let (mut json_writer, mut vcf_writer) = open_contig_writers(slice.contig_index)?;
            let mut bamlet_writer = match bamlet_paths.get(slice_index) {
                Some(path) => Some(BamletWriter::create(path, contig_info)?),
                None => None,
            };
            read_streamer.set_regions(slice.regions.clone())?;
            let slice_counts = analyze_catalog_slice(
                params,
                &catalog,
                slice.catalog_begin..slice.catalog_end,
                &genome_query,
                typical_read_length,
                SliceResources {
                    reference: &mut reference,
                    read_streamer: &mut read_streamer,
                    mate_extractor: &mut mate_extractor,
                    dag_aligner: &mut dag_aligner,
                    json_writer: &mut json_writer,
                    vcf_writer: &mut vcf_writer,
                    checkpoint: checkpoint.as_ref(),
                    bamlet_writer: bamlet_writer.as_mut(),
                },
            )?;
            json_writer.close()?;
            vcf_writer.close()?;
            if let Some(bamlet_writer) = bamlet_writer {
                // A bamlet error is reported once the JSON and VCF are written, as C++ reports it after the analysis.
                // Each slice is claimed once, so its part is set once.
                let _ = bamlet_parts[slice_index].set(bamlet_writer.finish());
            }
            counts
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner())
                .add(&slice_counts);
        }
        Ok(())
    })?;

    // A contig whose loci were all finished before the interruption has no slice, so no worker completed its temp
    // files with the RunStats footer: complete them here
    for &contig_index in resumed_contigs.keys() {
        if slices
            .iter()
            .any(|slice| slice.contig_index == contig_index)
        {
            continue;
        }
        let (json_writer, vcf_writer) = open_contig_writers(contig_index)?;
        json_writer.close()?;
        vcf_writer.close()?;
    }

    log::info!(
        "Merging {} per-contig output files into final JSON and VCF",
        json_paths.len()
    );
    // RunStats is built now that genotyping has finished, so that Completed is the end of the run
    merge_region_json_files(
        &params.output_paths.json,
        &json_paths,
        skipped_loci,
        &run_info_json,
        &format_as_top_level_value(&build_run_stats_record(started_epoch)),
        params.thread_count,
    )?;
    merge_region_vcf_files(&params.output_paths.vcf, &vcf_paths, params.thread_count)?;
    if params.resume {
        // The output is complete, so the checkpoint goes: the processed-loci list first, then the temp files. Interrupted
        // in between, this leaves only temp files, which the next run overwrites.
        let checkpoint_path = processed_loci_path(output_prefix);
        if let Err(error) = std::fs::remove_file(&checkpoint_path) {
            if error.kind() != std::io::ErrorKind::NotFound {
                log::warn!("Could not remove checkpoint file {checkpoint_path}");
            }
        }
        temp_file_remover.enabled = true;
    }
    log_genotyping_summary(
        params,
        &counts
            .into_inner()
            .unwrap_or_else(|poisoned| poisoned.into_inner()),
    );
    if params.enable_bamlet_output {
        let parts = bamlet_paths
            .into_iter()
            .zip(bamlet_parts)
            .map(|(path, part)| Ok((path, part.into_inner().unwrap_or(Ok(Vec::new()))?)))
            .collect::<Result<Vec<_>>>()?;
        merge_bamlets(&params.output_paths.bamlet, contig_info, &parts)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    // StreamingOutputMergeTest.cpp

    #[test]
    fn halo_clamped_to_contig_bounds() {
        assert_eq!(
            clamped_contig_region(2, 1500, 1800, 3000, 1000),
            GenomicRegion::new(2, 500, 2800)
        );
        assert_eq!(
            clamped_contig_region(0, 200, 400, 1000, 1000),
            GenomicRegion::new(0, 0, 1000)
        );
        assert_eq!(
            clamped_contig_region(0, 600, 900, 1000, 1000),
            GenomicRegion::new(0, 0, 1000)
        );
    }

    // Rust-only tests

    fn slice(contig_index: i32, num_loci: usize) -> ContigGenotypingSlice {
        ContigGenotypingSlice {
            contig_index,
            catalog_begin: 0,
            catalog_end: num_loci,
            regions: vec![GenomicRegion::new(contig_index, 0, 1)],
        }
    }

    #[test]
    fn slices_are_claimed_by_locus_count_then_contig_length_then_index() {
        let contig_info = ReferenceContigInfo::new(vec![
            ("chr1".to_string(), 1000),
            ("chr2".to_string(), 5000),
            ("chr3".to_string(), 5000),
            ("chr4".to_string(), 100),
            ("chr5".to_string(), 9000),
        ]);
        let slices = [
            slice(0, 3),
            slice(1, 2),
            slice(2, 2),
            slice(3, 7),
            slice(4, 2),
        ];
        // chr4 has the most loci; of the 2-locus contigs chr5 is the longest, and chr2 and chr3 tie on length
        assert_eq!(slice_claim_order(&slices, &contig_info), [3, 0, 4, 1, 2]);
    }

    /// The end-to-end tests' fixture (the crate's copy has no catalog)
    const FIXTURE_DIR: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/e2e/data/parallel_processing_fixtures"
    );

    /// Runs the analysis on the fixture and returns its JSON without RunInfo and RunStats, and its VCF
    fn analyze_fixture(reads: &str, thread_count: usize, max_depth: i32) -> (String, String) {
        use crate::catalog::loading::load_catalog_for_analysis;
        use crate::core::params::{AnalysisMode, GenotypingApproach, InputPaths, OutputPaths};
        use crate::util::temp_dir::TempDir;

        let dir = TempDir::new();
        let output_prefix = dir.path("out");
        let mut params = ProgramParameters {
            input_paths: InputPaths {
                hts_file: format!("{FIXTURE_DIR}/{reads}"),
                reference: format!("{FIXTURE_DIR}/reference.fa"),
                catalog: format!("{FIXTURE_DIR}/variant_catalog.json"),
                hts_index_file: String::new(),
            },
            output_paths: OutputPaths {
                vcf: format!("{output_prefix}.vcf"),
                json: format!("{output_prefix}.json"),
                bamlet: String::new(),
                output_prefix: output_prefix.clone(),
            },
            analysis_mode: AnalysisMode::OptimizedStreaming,
            genotyping_approach: GenotypingApproach::OnlyFull,
            thread_count,
            max_depth,
            enable_allele_quality_metrics: false,
            enable_consensus_sequences: false,
            enable_compressed_read_viz: false,
            disable_all_plots: true,
            ..ProgramParameters::default()
        };
        params.heuristics.is_optimized_streaming_mode = true;
        let contig_info =
            ReferenceContigInfo::from_reads_header(&params.input_paths.hts_file).unwrap();
        let (catalog, skipped_loci, typical_read_length) =
            load_catalog_for_analysis(&params, &contig_info).unwrap();
        hts_low_mem_streaming_sample_analysis(
            &params,
            &contig_info,
            catalog,
            &skipped_loci,
            typical_read_length,
            0,
            "",
        )
        .unwrap();
        let json = std::fs::read_to_string(&params.output_paths.json).unwrap();
        let vcf = std::fs::read_to_string(&params.output_paths.vcf).unwrap();
        // The temp files are gone
        for slice_contig in 0..contig_info.num_contigs() {
            assert!(
                !std::path::Path::new(&contig_temp_json_path(&output_prefix, slice_contig))
                    .exists()
            );
        }
        let records = json
            [json.find("\"LocusResults\"").unwrap()..json.find("\"RunStats\"").unwrap()]
            .to_string();
        (records, vcf)
    }

    /// (VariantId, Genotype) of every variant record of a JSON output
    fn genotypes(records: &str) -> Vec<(String, String)> {
        let value: serde_json::Value =
            serde_json::from_str(&format!("{{{}\"x\": 0}}", records)).unwrap();
        let mut genotypes = Vec::new();
        for locus in value["LocusResults"].as_object().unwrap().values() {
            for (variant_id, variant) in locus["Variants"].as_object().unwrap() {
                let genotype = variant
                    .get("Genotype")
                    .and_then(|genotype| genotype.as_str());
                genotypes.push((variant_id.clone(), genotype.unwrap_or(".").to_string()));
            }
        }
        genotypes
    }

    #[test]
    fn the_fixture_loci_are_genotyped_the_same_on_any_number_of_threads() {
        // The fixture's genotypes (its README.md); CHR3_GAA has no reads
        let expected = [
            ("CHR1_CAG", "15/15"),
            ("CHR2_CCG", "12/12"),
            ("CHR3_GAA", "."),
            ("CHR4_MULTI_chr4:1400-1401", "0/0"),
            ("CHR4_MULTI_chr4:1405-1475", "14/14"),
        ]
        .map(|(variant_id, genotype)| (variant_id.to_string(), genotype.to_string()));
        let single_threaded = analyze_fixture("reads.bam", 1, 150);
        assert_eq!(genotypes(&single_threaded.0), expected);
        assert!(!single_threaded.0.contains("ReservoirSampling"));
        assert_eq!(analyze_fixture("reads.bam", 3, 150), single_threaded);
        assert_eq!(
            analyze_fixture("reads_cram31.cram", 2, 150),
            single_threaded
        );
        assert_eq!(analyze_fixture("reads.bam", 2, 0), single_threaded);

        // A cap of 2x depth samples every locus with reads (whose 3 repeats are marked), the same way on any number of
        // threads
        let sampled = analyze_fixture("reads.bam", 1, 2);
        assert_eq!(sampled.0.matches("\"ReservoirSampling\": true").count(), 3);
        assert_eq!(analyze_fixture("reads.bam", 4, 2), sampled);
    }
}
