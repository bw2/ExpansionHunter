//! The in-repeat read pairs in a locus's off-target regions, in both analysis modes, for the locus's genotype with
//! off-target reads. The regions are those that the catalog lists for a RareRepeat (OfftargetRegions), or, with off-target
//! region discovery, those found from the locus's reads, which give the seeds and the flank read-start rate (port of
//! `findReadPairsInDiscoveredOfftargetRegions` and its helpers, `sample/HtsSeekingSampleAnalysis.cpp:229-284, 475-609`).
//! Building the regions from the seeds is [`crate::locus::offtarget_region_discovery`]. Either way the regions are read
//! through the index.
//!
//! Seeking mode gives every candidate pair it collected for the locus (before routing), optimized-streaming mode the
//! pairs cached for the locus. In optimized-streaming mode, discovery runs only on the full-genotyper path and never at
//! a reservoir-sampled locus, while a locus that lists off-target regions always goes there with all its reads.

use std::collections::{BTreeMap, BTreeSet};

use crate::core::genomic_region::{encode, GenomicRegion};
use crate::core::read::{FullRead, FullReadPair, Read};
use crate::core::read_pairs::FullReadPairs;
use crate::hts::analyzer_finder::{are_mates_nearby, is_contained_in_any_region};
use crate::locus::irr_pair_finder::IrrPairFinder;
use crate::locus::locus_specification::LocusSpecification;
use crate::locus::offtarget_region_discovery::{
    build_discovered_regions, max_reads_in_discovered_region, overlaps_any, MAX_DISCOVERED_REGIONS,
};
use crate::modes::seeking::{
    aligned_region, check_if_mates_were_mapped_nearby, recover_mates, SeekingModeReaders,
};
use crate::Result;

/// The seeds of off-target region discovery among a locus's read pairs: the alignments of the far-away mates of reads
/// in the locus's target regions, when those mates are mapped in-repeat reads. Pairs whose mates are nearby give no
/// seeds. Port of `findDiscoverySeeds` (`sample/HtsSeekingSampleAnalysis.cpp:242-265`).
pub fn find_discovery_seeds(
    locus_read_pairs: &[&FullReadPair],
    target_regions: &[GenomicRegion],
    irr_pair_finder: &IrrPairFinder,
) -> Vec<GenomicRegion> {
    let mut seeds = Vec::new();
    let mut add_seed_if_far_mate_is_inrepeat_read = |anchor: &FullRead, far_mate: &FullRead| {
        if overlaps_any(&aligned_region(anchor), target_regions)
            && far_mate.s.is_mapped
            && irr_pair_finder.is_inrepeat_read(far_mate.r.sequence())
        {
            seeds.push(aligned_region(far_mate));
        }
    };
    for read_pair in locus_read_pairs {
        if let (Some(read), Some(mate)) = (&read_pair.first_mate, &read_pair.second_mate) {
            if !check_if_mates_were_mapped_nearby(&read.s) {
                add_seed_if_far_mate_is_inrepeat_read(read, mate);
                add_seed_if_far_mate_is_inrepeat_read(mate, read);
            }
        }
    }
    seeds
}

/// The rate of mapped read starts per base in the `flank_length` bases on each side of `variants_region` (the locus's
/// variants; the left flank is cut at the contig start), from the locus's reads. Port of
/// `computeFlankReadStartsPerBase` (`sample/HtsSeekingSampleAnalysis.cpp:267-284`).
pub fn compute_flank_read_starts_per_base(
    locus_read_pairs: &[&FullReadPair],
    variants_region: &GenomicRegion,
    flank_length: i64,
) -> f64 {
    let left_flank_start = (variants_region.start - flank_length).max(0);
    let starts_in_flank = |read: &Option<FullRead>| {
        read.as_ref().is_some_and(|read| {
            let pos = i64::from(read.s.pos);
            read.s.is_mapped
                && read.s.chrom_id == variants_region.contig_index
                && ((left_flank_start <= pos && pos < variants_region.start)
                    || (variants_region.end <= pos && pos < variants_region.end + flank_length))
        })
    };
    let num_reads_starting_in_flanks: i32 = locus_read_pairs
        .iter()
        .map(|read_pair| {
            i32::from(starts_in_flank(&read_pair.first_mate))
                + i32::from(starts_in_flank(&read_pair.second_mate))
        })
        .sum();
    f64::from(num_reads_starting_in_flanks)
        / (variants_region.start - left_flank_start + flank_length) as f64
}

/// Read pairs, each with its read 1 first
type ReadPairs = Vec<(Read, Read)>;

/// What was found in one off-target region
#[derive(Debug, Clone, Copy, Default)]
struct RegionFindings {
    /// The primary reads read there: at most one more than the most reads the region may hold
    num_reads: i64,
    /// It holds more reads than it may, so its reads are not used
    is_too_deep: bool,
    /// The in-repeat read pairs counted there; a pair counts at the region where it was found first
    num_inrepeat_read_pairs: i32,
}

/// The in-repeat read pairs in off-target regions, each given with the most reads it may hold (a region holding more is
/// skipped as too deep):
/// - the paired reads read there, other than the locus's own fragments, are kept, and the far-away mates of those that
///   are in-repeat reads are recovered as in seeking mode;
/// - a complete pair counts when both reads lie inside regions that were read (one is enough for mates far apart) and
///   both are in-repeat reads.
///
/// Returns the pairs, read 1 first, in fragment-id order, and what was found in each region. The regions are read with
/// the readers' seeker and mate extractor. Fails if a region or a mate cannot be read (a read failure stops the run).
fn find_inrepeat_read_pairs_in_regions(
    regions: &[(GenomicRegion, i64)],
    irr_pair_finder: &IrrPairFinder,
    locus_read_pairs: &[&FullReadPair],
    readers: &mut SeekingModeReaders,
) -> Result<(ReadPairs, Vec<RegionFindings>)> {
    // Pairs already among the locus's reads are left out, so no pair is counted twice
    let locus_fragment_ids: BTreeSet<&str> = locus_read_pairs
        .iter()
        .filter_map(|read_pair| {
            read_pair
                .first_mate
                .as_ref()
                .or(read_pair.second_mate.as_ref())
        })
        .map(|read| read.r.fragment_id())
        .collect();

    let mut findings = vec![RegionFindings::default(); regions.len()];
    let mut region_read_pairs = FullReadPairs::default();
    let mut region_index_by_fragment_id: BTreeMap<String, usize> = BTreeMap::new();
    for (region_index, (region, max_reads)) in regions.iter().enumerate() {
        let region_findings = &mut findings[region_index];
        let mut region_reads = Vec::new();
        let seeker = &mut readers.hts_file_seeker;
        seeker.set_region(region)?;
        while region_findings.num_reads <= *max_reads
            && seeker.try_seeking_to_next_primary_alignment()?
        {
            region_findings.num_reads += 1;
            let read = seeker.decode_read()?;
            if read.s.is_paired && !locus_fragment_ids.contains(read.r.fragment_id()) {
                region_reads.push(read);
            }
        }
        region_findings.is_too_deep = region_findings.num_reads > *max_reads;
        if !region_findings.is_too_deep {
            for read in region_reads {
                region_index_by_fragment_id
                    .entry(read.r.fragment_id().to_owned())
                    .or_insert(region_index);
                region_read_pairs.add(read);
            }
        }
    }
    // An off-target pair counts only when both reads are in-repeat reads, so the far-away mates of the other reads are not
    // looked up, which skips most lookups into satellite pileups
    recover_mates(
        &mut readers.mate_extractor,
        &mut region_read_pairs,
        |read| irr_pair_finder.is_inrepeat_read(read.r.sequence()),
    )?;

    // Both reads of a counted pair lie inside the regions, or, if the mates are far apart, one does
    let regions_that_were_read: Vec<GenomicRegion> = regions
        .iter()
        .zip(&findings)
        .filter(|(_, region_findings)| !region_findings.is_too_deep)
        .map(|((region, _), _)| *region)
        .collect();
    let is_inside_a_region_that_was_read = |read: &FullRead| {
        is_contained_in_any_region(&regions_that_were_read, &aligned_region(read))
    };
    let mut inrepeat_read_pairs = Vec::new();
    for read_pair in region_read_pairs.into_pairs() {
        let (Some(read), Some(mate)) = (read_pair.first_mate, read_pair.second_mate) else {
            continue;
        };
        let read_is_inside = is_inside_a_region_that_was_read(&read);
        let mate_is_inside = is_inside_a_region_that_was_read(&mate);
        let is_counted_as_offtarget_pair = if are_mates_nearby(
            read.s.chrom_id,
            i64::from(read.s.pos),
            mate.s.chrom_id,
            i64::from(mate.s.pos),
        ) {
            read_is_inside && mate_is_inside
        } else {
            read_is_inside || mate_is_inside
        };
        if is_counted_as_offtarget_pair
            && irr_pair_finder.check(read.r.sequence(), mate.r.sequence())
        {
            findings[region_index_by_fragment_id[read.r.fragment_id()]].num_inrepeat_read_pairs +=
                1;
            inrepeat_read_pairs.push((read.r, mate.r));
        }
    }
    Ok((inrepeat_read_pairs, findings))
}

/// The in-repeat read pairs in the regions that discovery finds for a locus, from its read pairs: the seeds
/// ([`find_discovery_seeds`]) become regions ([`build_discovered_regions`]), and up to [`MAX_DISCOVERED_REGIONS`] of
/// those with the most seeds are read ([`find_inrepeat_read_pairs_in_regions`]), each up to the number of reads that the
/// locus's flank read-start rate allows ([`max_reads_in_discovered_region`]).
///
/// Logs a summary and the decision about each region at debug level (C++ logs the summary at info level), naming the
/// regions with the contigs of the readers' reference. Port of `findReadPairsInDiscoveredOfftargetRegions`
/// (`sample/HtsSeekingSampleAnalysis.cpp:475-609`).
fn find_read_pairs_in_discovered_offtarget_regions(
    locus_spec: &LocusSpecification,
    irr_pair_finder: &IrrPairFinder,
    locus_read_pairs: &[&FullReadPair],
    flank_length: i64,
    read_length: i32,
    readers: &mut SeekingModeReaders,
) -> Result<ReadPairs> {
    let locus_id = locus_spec.locus_id();
    let target_regions = locus_spec.target_read_extraction_regions();
    let seeds = find_discovery_seeds(locus_read_pairs, target_regions, irr_pair_finder);
    let num_seeds = seeds.len();
    let regions = build_discovered_regions(seeds, target_regions);
    if regions.is_empty() {
        log::debug!(
            "Locus {locus_id}: off-target region discovery found {num_seeds} seeds and no regions"
        );
        return Ok(Vec::new());
    }

    // The flanks are on each side of the locus's variants, from the start of the first to the end of the last
    let variant_specs = locus_spec.variant_specs();
    let first_variant_region = variant_specs[0].reference_locus();
    let flank_read_starts_per_base = compute_flank_read_starts_per_base(
        locus_read_pairs,
        &GenomicRegion::new(
            first_variant_region.contig_index,
            first_variant_region.start,
            variant_specs[variant_specs.len() - 1].reference_locus().end,
        ),
        flank_length,
    );
    let regions_to_read: Vec<(GenomicRegion, i64)> = regions
        .iter()
        .take(MAX_DISCOVERED_REGIONS)
        .map(|discovered_region| {
            let region = discovered_region.region;
            let max_reads =
                max_reads_in_discovered_region(flank_read_starts_per_base, &region, read_length);
            (region, max_reads)
        })
        .collect();
    let (inrepeat_read_pairs, findings) = find_inrepeat_read_pairs_in_regions(
        &regions_to_read,
        irr_pair_finder,
        locus_read_pairs,
        readers,
    )?;

    let num_too_deep = findings
        .iter()
        .filter(|region_findings| region_findings.is_too_deep)
        .count();
    log::debug!(
        "Locus {locus_id}: off-target region discovery found {num_seeds} seeds and {} regions, read {} ({num_too_deep} \
         skipped as too deep) and counted {} in-repeat read pairs",
        regions.len(),
        findings.len() - num_too_deep,
        inrepeat_read_pairs.len()
    );
    let contig_info = readers.reference.contig_info();
    for (region_index, discovered_region) in regions.iter().enumerate() {
        let region = encode(contig_info, &discovered_region.region);
        let num_seeds = discovered_region.num_seeds;
        match findings.get(region_index) {
            None => log::debug!(
                "Locus {locus_id}: discovered region {region} with {num_seeds} seeds: dropped by the cap of \
                 {MAX_DISCOVERED_REGIONS} regions"
            ),
            Some(region_findings) if region_findings.is_too_deep => log::debug!(
                "Locus {locus_id}: discovered region {region} with {num_seeds} seeds: skipped as too deep, with over {} \
                 reads",
                region_findings.num_reads - 1
            ),
            Some(region_findings) => log::debug!(
                "Locus {locus_id}: discovered region {region} with {num_seeds} seeds: kept, with {} reads and {} \
                 in-repeat read pairs",
                region_findings.num_reads,
                region_findings.num_inrepeat_read_pairs
            ),
        }
    }
    Ok(inrepeat_read_pairs)
}

/// The in-repeat read pairs, of the repeat that `irr_pair_finder` tests for, in the locus's off-target regions: those
/// that discovery finds from the locus's read pairs, where it runs at the locus, and otherwise all the regions that the
/// catalog lists, however many and however deep they are. No regions give no pairs. `flank_length` and `read_length` are
/// `--region-extension-length` and the run's typical read length. Returns the pairs, read 1 first, in fragment-id order.
/// Fails if a region or a mate cannot be read (a read failure stops the run).
pub fn find_offtarget_read_pairs(
    locus_spec: &LocusSpecification,
    irr_pair_finder: &IrrPairFinder,
    locus_read_pairs: &[&FullReadPair],
    flank_length: i64,
    read_length: i32,
    readers: &mut SeekingModeReaders,
) -> Result<ReadPairs> {
    if locus_spec.discover_offtarget_regions() {
        return find_read_pairs_in_discovered_offtarget_regions(
            locus_spec,
            irr_pair_finder,
            locus_read_pairs,
            flank_length,
            read_length,
            readers,
        );
    }
    let regions: Vec<(GenomicRegion, i64)> = locus_spec
        .offtarget_read_extraction_regions()
        .iter()
        .map(|&region| (region, i64::MAX))
        .collect();
    let (inrepeat_read_pairs, findings) =
        find_inrepeat_read_pairs_in_regions(&regions, irr_pair_finder, locus_read_pairs, readers)?;
    log::debug!(
        "Locus {}: read {} reads in {} listed off-target regions and counted {} in-repeat read pairs",
        locus_spec.locus_id(),
        findings
            .iter()
            .map(|region_findings| region_findings.num_reads)
            .sum::<i64>(),
        regions.len(),
        inrepeat_read_pairs.len()
    );
    Ok(inrepeat_read_pairs)
}
