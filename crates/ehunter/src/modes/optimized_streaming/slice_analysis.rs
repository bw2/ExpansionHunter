//! The analysis of one contig's loci in optimized-streaming mode: one pass over the reads near the loci, in coordinate
//! order, collecting each locus's read pairs while its window is active and genotyping the loci in catalog order as
//! soon as their reads are complete (port of `doTheAnalysis`, `sample/HtsLowMemStreamingSampleAnalysis.cpp:639-1170`,
//! with `genotypeLocusFull` and its helpers, `:91-348`, and `writeZeroCoverageRecord`,
//! `sample/HtsLowMemStreamingHelpers.cpp:1564-1632`).
//!
//! A locus that lists off-target regions always gets its genotype with off-target reads: it goes to the full genotyper
//! with all its reads, whatever `--genotyping-approach` and `--max-depth` say. C++ genotypes such a locus as in seeking
//! mode instead (`genotypeLocusWithOfftargetRegions`, `:350-419`).

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};
use std::ops::Range;
use std::sync::Arc;

use graphtools::PinnedDagAligner;

use crate::catalog::locus_description::LocusDescription;
use crate::catalog::spec_decoding::decode_locus_specification;
use crate::core::common::determine_expected_allele_count;
use crate::core::genomic_region::GenomicRegion;
use crate::core::locus_stats::LocusStats;
use crate::core::params::{GenotypingApproach, ProgramParameters};
use crate::core::read::{FragmentId, FullRead, FullReadPair, MateNumber, ReadId};
use crate::core::reference::FastaReference;
use crate::hts::analyzer_finder::{
    are_mates_nearby, is_contained_in_any_region, MAX_MATE_DISTANCE,
};
use crate::hts::genome_query::GenomeQueryCollection;
use crate::hts::mate_extractor::MateExtractor;
use crate::hts::streamer::HtsFileStreamer;
use crate::locus::locus_analyzer::{LocusAnalyzer, LocusFragment, LocusReadSet};
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::LocusSpecification;
use crate::locus::variant_findings::{RepeatFindings, SmallVariantFindings, VariantFindings};
use crate::locus::variant_specification::VariantType;
use crate::modes::motif_composition;
use crate::modes::offtarget_read_pairs::find_offtarget_read_pairs;
use crate::modes::optimized_streaming::fast_path::{process_locus_fast, FastPathOutcome};
use crate::modes::optimized_streaming::locus_cache::{
    is_flagged_as_duplicate_or_failing_quality_checks, LocusCache,
};
use crate::modes::optimized_streaming::{thread_cpu_milliseconds_since, thread_cpu_time};
use crate::modes::seeking::{aligned_region, SeekingModeReaders};
use crate::modes::{genotyping_settings, plot_policy, should_filter_locus};
use crate::output::bamlet_writer::BamletWriter;
use crate::output::iterative_writers::{IterativeJsonWriter, IterativeVcfWriter};
use crate::output::resume_checkpoint::ResumeCheckpointWriter;
use crate::util::LookupMap;
use crate::{Error, Result};

/// A far-away mate missing from the prepass cache is read from mate start ± this many bases, which often holds the
/// far-away mates of other reads too (`mateExtractorWindowSize`, `sample/HtsLowMemStreamingSampleAnalysis.cpp:1070`).
const MATE_EXTRACTOR_WINDOW_SIZE: i64 = 500;

/// Bases cached on each side of a reference region beyond `--region-extension-length` (see [`reference_windows`]). A
/// locus reads at most 1 base beyond the extension (spec decoding reads each flank with the base next to it) and 30
/// bases beyond a repeat (motif composition).
const REFERENCE_WINDOW_MARGIN: i64 = 1_000;

/// The parts of a contig that a slice caches from the reference while it streams the contig: each reference region of
/// the slice's loci on the contig, extended by `--region-extension-length` plus [`REFERENCE_WINDOW_MARGIN`] on each
/// side. These hold every reference read of a locus: spec decoding with or without flanks, the quick path's check for a
/// read-length repeat stretch (`--region-extension-length` around the repeat), motif composition (the repeat and 30
/// bases on each side) and the VCF records (the base before a variant). Anything else is read from the file, so the
/// output does not depend on the windows. C++ caches the whole contig
/// (`sample/HtsLowMemStreamingSampleAnalysis.cpp:948-950`), which for a sparse catalog is mostly bases no locus reads.
fn reference_windows(
    loci: &[LocusDescription],
    contig_index: i32,
    extension_length: i64,
) -> Vec<Range<i64>> {
    let margin = extension_length + REFERENCE_WINDOW_MARGIN;
    loci.iter()
        .flat_map(LocusDescription::reference_regions)
        .filter(|region| region.contig_index == contig_index)
        .map(|region| region.start - margin..region.end + margin)
        .collect()
}

/// How the loci of a run were genotyped, summed over the slices (`GenotypingCounts`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:599-604`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct GenotypingCounts {
    pub fast: usize,
    pub full: usize,
    pub skipped: usize,
    pub zero_coverage: usize,
}

impl GenotypingCounts {
    pub fn add(&mut self, other: &GenotypingCounts) {
        self.fast += other.fast;
        self.full += other.full;
        self.skipped += other.skipped;
        self.zero_coverage += other.zero_coverage;
    }
}

/// Whether position A is left of position B: on an earlier contig, or on the same contig at a smaller position (or
/// the same one, with `allow_equals`). Port of `isAToTheLeftOfB` (`sample/HtsLowMemStreamingHelpers.cpp:114-126`).
pub fn is_a_to_the_left_of_b(
    contig_id_a: i32,
    pos_a: i64,
    contig_id_b: i32,
    pos_b: i64,
    allow_equals: bool,
) -> bool {
    contig_id_a < contig_id_b
        || (contig_id_a == contig_id_b && (pos_a < pos_b || (allow_equals && pos_a == pos_b)))
}

/// Whether region A contains region B (`doesAcontainB`, `sample/HtsLowMemStreamingHelpers.cpp:128-136`).
pub fn does_a_contain_b(
    contig_id_a: i32,
    start_a: i64,
    end_a: i64,
    contig_id_b: i32,
    start_b: i64,
    end_b: i64,
) -> bool {
    contig_id_a == contig_id_b && start_a <= start_b && end_a >= end_b
}

/// Whether a locus window (reference regions with flanks) contains the alignment [start, end) on a contig.
fn locus_window_contains(locus: &LocusDescription, contig_id: i32, start: i64, end: i64) -> bool {
    does_a_contain_b(
        locus.locus_contig_index(),
        locus.locus_and_flanks_start(),
        locus.locus_and_flanks_end(),
        contig_id,
        start,
        end,
    )
}

/// The end of a read's alignment as the streaming loop measures it: its start plus its sequence length, soft clips
/// included.
fn read_end(full_read: &FullRead) -> i64 {
    i64::from(full_read.s.pos) + full_read.r.sequence().len() as i64
}

/// The motif composition of a locus that gets a record, from the read pairs cached for it (`addMotifComposition`,
/// `sample/HtsLowMemStreamingHelpers.cpp:1451-1562`; see [`motif_composition::add_motif_composition`]). Fails only if the
/// reference cannot be read.
fn add_motif_composition(
    params: &ProgramParameters,
    reference: &FastaReference,
    locus_spec: &LocusSpecification,
    locus_findings: &mut LocusFindings,
    read_pairs: &[Arc<FullReadPair>],
    typical_read_length: i32,
) -> Result<()> {
    let read_pairs: Vec<&FullReadPair> = read_pairs.iter().map(Arc::as_ref).collect();
    motif_composition::add_motif_composition(
        params,
        reference,
        locus_spec,
        locus_findings,
        &read_pairs,
        typical_read_length,
    )
}

/// Marks each repeat's findings as reservoir-sampled and with its genotyping time, where given
/// (`annotateRepeatFindings`, `sample/HtsLowMemStreamingSampleAnalysis.cpp:173-185`).
fn annotate_repeat_findings(
    locus_findings: &mut LocusFindings,
    reservoir_sampled: bool,
    genotyping_time_millis: Option<f64>,
) {
    for findings in locus_findings.findings_for_each_variant.values_mut() {
        if let Some(repeat_findings) = findings.as_repeat_mut() {
            if reservoir_sampled {
                repeat_findings.reservoir_sampling = true;
            }
            if genotyping_time_millis.is_some() {
                repeat_findings.genotyping_time_millis = genotyping_time_millis;
            }
        }
    }
}

/// The result of genotyping a locus with the full genotyper (`LocusOutput`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:114-123`).
enum LocusOutcome {
    Genotyped(Box<(LocusSpecification, LocusFindings)>),
    /// Genotyped, but `--skip-hom-ref` / `--skip-missing-genotypes` leave it out
    FilteredOut,
    /// The locus failed
    Error(Error),
}

/// Finishes a locus that was genotyped: the timing and sampling annotations, then the output filters
/// (`sample/HtsLowMemStreamingSampleAnalysis.cpp:321-331, 400-408`).
fn genotyped_outcome(
    params: &ProgramParameters,
    locus_spec: LocusSpecification,
    mut locus_findings: LocusFindings,
    reservoir_sampled: bool,
    genotyping_start: Option<libc::timespec>,
) -> Result<LocusOutcome> {
    annotate_repeat_findings(
        &mut locus_findings,
        reservoir_sampled,
        genotyping_start.map(|start| thread_cpu_milliseconds_since(&start)),
    );
    Ok(
        if should_filter_locus(
            &locus_spec,
            &locus_findings,
            params.skip_hom_ref,
            params.skip_missing_genotypes,
        )? {
            LocusOutcome::FilteredOut
        } else {
            LocusOutcome::Genotyped(Box::new((locus_spec, locus_findings)))
        },
    )
}

/// A locus's error is its outcome, except a read failure, which stops the run: leaving the locus out would let the run
/// succeed with fewer reads (`sample/HtsLowMemStreamingSampleAnalysis.cpp:338-345, 409-417`).
fn outcome_or_locus_error(result: Result<LocusOutcome>) -> Result<LocusOutcome> {
    match result {
        Err(error @ Error::ReadFailure(_)) => Err(error),
        Err(error) => Ok(LocusOutcome::Error(error)),
        outcome => outcome,
    }
}

/// The fragments the full genotyper aligns from a locus's cached pairs, routed as seeking mode's `AnalyzerFinder`
/// would route them: a lone read only if it lies in a target region; of nearby mates of which only one lies in a target
/// region, only that one; every other pair as a pair. Port of `sample/HtsLowMemStreamingSampleAnalysis.cpp:247-304`.
fn route_read_pairs(
    locus_spec: &LocusSpecification,
    read_pairs: &[Arc<FullReadPair>],
) -> LocusReadSet {
    let is_in_target_region = |read: &FullRead| {
        is_contained_in_any_region(
            locus_spec.target_read_extraction_regions(),
            &aligned_region(read),
        )
    };
    let fragment = |read: &FullRead, mate: Option<&FullRead>| LocusFragment {
        read: read.r.clone(),
        mate: mate.map(|mate| mate.r.clone()),
    };
    let mut fragments = Vec::with_capacity(read_pairs.len());
    for read_pair in read_pairs {
        let read = read_pair
            .first_mate
            .as_ref()
            .expect("every cached pair has its first mate");
        let read_is_in_target_region = is_in_target_region(read);
        let Some(mate) = &read_pair.second_mate else {
            if read_is_in_target_region {
                fragments.push(fragment(read, None));
            }
            continue;
        };
        let mates_are_nearby = are_mates_nearby(
            read.s.chrom_id,
            i64::from(read.s.pos),
            mate.s.chrom_id,
            i64::from(mate.s.pos),
        );
        fragments.push(
            match (read_is_in_target_region, is_in_target_region(mate)) {
                (true, false) if mates_are_nearby => fragment(read, None),
                (false, true) if mates_are_nearby => fragment(mate, None),
                _ => fragment(read, Some(mate)),
            },
        );
    }
    LocusReadSet::new(fragments)
}

/// Genotypes a locus from its cached pairs with the full genotyper: the specification is decoded with flanks and
/// `is_optimized_streaming` as the command line sets it, the pairs are routed by [`route_read_pairs`], and the
/// motif composition is added to a locus that gets a record. Every error but a read failure is the locus's outcome.
/// `offtarget_readers` are the index readers that the off-target regions are read with, given only where a repeat of the
/// locus gets a genotype with off-target reads; without them, no repeat gets one. With bamlet output, the aligned pairs
/// are written to `bamlet_writer`, also when the locus then fails. Port of `genotypeLocusFull`
/// (`sample/HtsLowMemStreamingSampleAnalysis.cpp:211-348`).
#[allow(clippy::too_many_arguments)]
fn genotype_locus_full(
    params: &ProgramParameters,
    reference: &FastaReference,
    locus: &LocusDescription,
    read_pairs: &[Arc<FullReadPair>],
    reservoir_sampled: bool,
    typical_read_length: i32,
    offtarget_readers: Option<&mut SeekingModeReaders>,
    dag_aligner: &mut PinnedDagAligner,
    bamlet_writer: Option<&mut BamletWriter>,
) -> Result<LocusOutcome> {
    outcome_or_locus_error((|| {
        let genotyping_start = params.output_genotype_timing.then(thread_cpu_time);
        let mut locus_spec =
            decode_locus_specification(locus, reference, &params.heuristics, true)?;
        locus_spec.set_plot_policy(plot_policy(params));
        if offtarget_readers.is_none() {
            locus_spec.set_offtarget_variant_index(None);
        }
        let read_set = route_read_pairs(&locus_spec, read_pairs);
        let mut analyzer =
            LocusAnalyzer::new(&locus_spec, genotyping_settings(params, &locus_spec))?;
        let processed = analyzer.process_read_set(read_set, None, dag_aligner);
        if let Some(bamlet_writer) = bamlet_writer {
            bamlet_writer.write_alignments(&locus_spec, &analyzer.take_bamlet_alignments())?;
        }
        processed?;
        // From the cached pairs (with the far-away mates the prepass cached for them), after the reads, as C++ does for
        // off-target region discovery (`sample/HtsLowMemStreamingSampleAnalysis.cpp:306-316`)
        if let Some(readers) = offtarget_readers {
            if let Some(irr_pair_finder) = analyzer.offtarget_irr_pair_finder() {
                let offtarget_read_pairs = find_offtarget_read_pairs(
                    &locus_spec,
                    irr_pair_finder,
                    &read_pairs.iter().map(Arc::as_ref).collect::<Vec<_>>(),
                    i64::from(params.heuristics.region_extension_length),
                    typical_read_length,
                    readers,
                )?;
                analyzer.set_offtarget_read_pairs(offtarget_read_pairs);
            }
        }
        let locus_findings = analyzer.analyze()?;
        let outcome = genotyped_outcome(
            params,
            locus_spec,
            locus_findings,
            reservoir_sampled,
            genotyping_start,
        )?;
        Ok(match outcome {
            LocusOutcome::Genotyped(mut genotyped) => {
                let (locus_spec, locus_findings) = &mut *genotyped;
                add_motif_composition(
                    params,
                    reference,
                    locus_spec,
                    locus_findings,
                    read_pairs,
                    typical_read_length,
                )?;
                LocusOutcome::Genotyped(genotyped)
            }
            other => other,
        })
    })())
}

/// Writes the no-call record of a locus without reads, as the analyzers would genotype it at low depth: no read
/// counts, no genotype and the LowDepth filter, and, for the repeat that gets a genotype with off-target reads, a count
/// of 0 off-target read pairs, as in seeking mode (C++ leaves this count out). A single-region locus is decoded without
/// flanks, so that no flanking sequence is read from the reference; a multi-region locus is decoded with flanks, as
/// seeking mode does. Nothing is written under `--skip-missing-genotypes`. A locus that fails, e.g. because its contig
/// is missing from the reference, is logged as an error and gets a skipped record with the error's reason; its JSON
/// record, if already written, stays.
/// Port of `writeZeroCoverageRecord` (`sample/HtsLowMemStreamingHelpers.cpp:1564-1632`), without its separate warning for a
/// missing contig, which is never reached, since decoding the locus turns that error into another one.
fn write_zero_coverage_record(
    params: &ProgramParameters,
    reference: &FastaReference,
    locus: &LocusDescription,
    typical_read_length: i32,
    json_writer: &mut IterativeJsonWriter,
    vcf_writer: &mut IterativeVcfWriter,
) -> Result<()> {
    if params.skip_missing_genotypes {
        return Ok(());
    }
    let result = (|| {
        let extend_flanks = locus.num_reference_regions() != 1;
        let locus_spec =
            decode_locus_specification(locus, reference, &params.heuristics, extend_flanks)?;
        let allele_count = determine_expected_allele_count(locus.chrom_type(), params.sample.sex);
        let mut locus_findings = LocusFindings::new(LocusStats::new(allele_count, 0, 0, 0.0));
        for (variant_index, variant_spec) in locus_spec.variant_specs().iter().enumerate() {
            let findings = match variant_spec.classification().variant_type {
                VariantType::Repeat => {
                    let mut repeat_findings = RepeatFindings::low_depth(allele_count);
                    repeat_findings.count_of_offtarget_read_pairs =
                        (locus_spec.offtarget_variant_index() == Some(variant_index)).then_some(0);
                    VariantFindings::Repeat(Box::new(repeat_findings))
                }
                VariantType::SmallVariant => {
                    VariantFindings::Small(SmallVariantFindings::low_depth(allele_count))
                }
            };
            // C++ emplace keeps the first findings of a repeated VariantId
            locus_findings
                .findings_for_each_variant
                .entry(variant_spec.id().to_string())
                .or_insert(findings);
        }
        add_motif_composition(
            params,
            reference,
            &locus_spec,
            &mut locus_findings,
            &[],
            typical_read_length,
        )?;
        json_writer.add_record(&locus_spec, &locus_findings)?;
        vcf_writer.add_records(reference, &locus_spec, &locus_findings)
    })();
    match result {
        Ok(()) => Ok(()),
        Err(error) => {
            log::error!(
                "Error emitting zero-coverage record for {}: {error}",
                locus.locus_id()
            );
            json_writer.add_skipped_record(locus.locus_id(), error.locus_skipped_reason())
        }
    }
}

/// The pair a fragment is stored as at its loci: read 1 first when both reads are there (oracle patch P4;
/// C++ puts the read being streamed first), the read alone otherwise.
fn make_read_pair(full_read: &FullRead, full_mate: Option<&FullRead>) -> FullReadPair {
    match full_mate {
        Some(mate) if !full_read.r.is_first_mate() && mate.r.is_first_mate() => FullReadPair {
            first_mate: Some(mate.clone()),
            second_mate: Some(full_read.clone()),
        },
        _ => FullReadPair {
            first_mate: Some(full_read.clone()),
            second_mate: full_mate.cloned(),
        },
    }
}

fn fragment_id_of(read_pair: &FullReadPair) -> &str {
    read_pair
        .first_mate
        .as_ref()
        .map_or("", |read| read.r.fragment_id())
}

/// The reads waiting for a nearby mate, by fragment id, and the same reads by their mate's (contig, start), then
/// fragment id, smallest first, so the reads whose mate the stream has passed are quick to find; entries of reads that
/// were paired since are skipped (`UnpairedReadsCache` and `UnpairedReadsByMatePosition`,
/// `sample/HtsLowMemStreamingSampleAnalysis.cpp:100-107`).
#[derive(Default)]
struct ParkedReads {
    by_fragment_id: LookupMap<FragmentId, FullRead>,
    by_mate_position: BinaryHeap<Reverse<(i32, i64, FragmentId)>>,
}

impl ParkedReads {
    /// Parks a read until its mate, which starts at (mate_contig_id, mate_start), is streamed.
    fn park(&mut self, mate_contig_id: i32, mate_start: i64, read: FullRead) {
        let fragment_id = read.r.fragment_id().to_string();
        self.by_mate_position
            .push(Reverse((mate_contig_id, mate_start, fragment_id.clone())));
        self.by_fragment_id.insert(fragment_id, read);
    }

    /// The read waiting for its mate with this fragment id, which stops waiting.
    fn take(&mut self, fragment_id: &str) -> Option<FullRead> {
        self.by_fragment_id.remove(fragment_id)
    }

    /// The next parked read whose mate starts before (contig_id, position), in mate-position order, which stops
    /// waiting.
    fn pop_read_whose_mate_was_not_streamed(
        &mut self,
        contig_id: i32,
        position: i64,
    ) -> Option<FullRead> {
        while let Some(Reverse((mate_contig_id, mate_start, _))) = self.by_mate_position.peek() {
            if !is_a_to_the_left_of_b(*mate_contig_id, *mate_start, contig_id, position, false) {
                return None;
            }
            let Reverse((_, _, fragment_id)) = self.by_mate_position.pop()?;
            if let Some(read) = self.by_fragment_id.remove(&fragment_id) {
                return Some(read);
            }
        }
        None
    }
}

/// The readers and outputs one slice analysis uses; the reference's contig cache holds the slice's reference windows.
/// With `--resume`, `checkpoint` lists each locus once its output is written; with `--enable-bamlet-output`,
/// `bamlet_writer` takes the slice's bamlet records.
pub(super) struct SliceResources<'a, 'w> {
    pub reference: &'a mut FastaReference,
    pub read_streamer: &'a mut HtsFileStreamer,
    pub mate_extractor: &'a mut MateExtractor,
    pub dag_aligner: &'a mut PinnedDagAligner,
    pub json_writer: &'a mut IterativeJsonWriter<'w>,
    pub vcf_writer: &'a mut IterativeVcfWriter,
    pub checkpoint: Option<&'a ResumeCheckpointWriter>,
    pub bamlet_writer: Option<&'a mut BamletWriter>,
}

/// The state of one slice analysis (the locals of `doTheAnalysis`).
struct SliceAnalysis<'a, 'w> {
    params: &'a ProgramParameters,
    catalog: &'a [LocusDescription],
    catalog_begin: usize,
    catalog_end: usize,
    typical_read_length: i32,
    reference: &'a mut FastaReference,
    json_writer: &'a mut IterativeJsonWriter<'w>,
    vcf_writer: &'a mut IterativeVcfWriter,
    dag_aligner: &'a mut PinnedDagAligner,
    checkpoint: Option<&'a ResumeCheckpointWriter>,
    bamlet_writer: Option<&'a mut BamletWriter>,
    /// The index readers of the off-target regions, listed or discovered, opened when the first locus that needs them is
    /// reached
    offtarget_readers: Option<SeekingModeReaders>,
    counts: GenotypingCounts,
    /// The first locus whose window is entirely right of the current read
    next_locus_description_index: usize,
    /// The loci still collecting reads, in increasing order
    loci_collecting_reads: Vec<usize>,
    /// Every locus below the first one still collecting reads (or below `next_locus_description_index`) is ready
    next_locus_index_to_analyze: usize,
    locus_caches: BTreeMap<usize, LocusCache>,
    parked_reads: ParkedReads,
}

/// The cache of a locus's read pairs, before any is offered: capped at `--max-depth`, except at a locus that lists
/// off-target regions
fn new_locus_cache(
    params: &ProgramParameters,
    locus: &LocusDescription,
    typical_read_length: i32,
) -> LocusCache {
    LocusCache::new(
        &GenomicRegion::new(
            locus.locus_contig_index(),
            locus.locus_and_flanks_start(),
            locus.locus_and_flanks_end(),
        ),
        locus.locus_id(),
        if locus.lists_offtarget_regions() {
            0
        } else {
            params.max_depth
        },
        typical_read_length,
    )
}

impl SliceAnalysis<'_, '_> {
    /// Adds the fragment (a pair, or a lone read when `full_mate` is None) to every locus still collecting reads whose
    /// window `is_in_locus_window` accepts and that admits it; the loci share one pair (`offerFragment`,
    /// `sample/HtsLowMemStreamingSampleAnalysis.cpp:842-877`).
    fn offer_fragment(
        &mut self,
        full_read: &FullRead,
        full_mate: Option<&FullRead>,
        is_in_locus_window: impl Fn(&LocusDescription) -> bool,
    ) {
        let is_flagged_pair = is_flagged_as_duplicate_or_failing_quality_checks(&full_read.s)
            || full_mate
                .is_some_and(|mate| is_flagged_as_duplicate_or_failing_quality_checks(&mate.s));
        let mut read_pair: Option<Arc<FullReadPair>> = None;
        for &locus_index in &self.loci_collecting_reads {
            let locus = &self.catalog[locus_index];
            if !is_in_locus_window(locus) {
                continue;
            }
            let locus_cache = self
                .locus_caches
                .entry(locus_index)
                .or_insert_with(|| new_locus_cache(self.params, locus, self.typical_read_length));
            // A far-away pair whose two ends both lie in the window is streamed, and offered, twice
            if !locus_cache.admit_fragment(full_read.r.fragment_id(), is_flagged_pair) {
                continue;
            }
            let read_pair = read_pair
                .get_or_insert_with(|| Arc::new(make_read_pair(full_read, full_mate)))
                .clone();
            locus_cache.offer_read_pair(read_pair, is_flagged_pair);
        }
    }

    /// Adds a read that will not be paired, on its own, to every collecting locus whose window contains it, as seeking
    /// mode analyzes a read whose mate it can't find (`offerSingleEndedRead`,
    /// `sample/HtsLowMemStreamingSampleAnalysis.cpp:881-888`).
    fn offer_single_ended_read(&mut self, full_read: &FullRead) {
        let (start, end) = (i64::from(full_read.s.pos), read_end(full_read));
        self.offer_fragment(full_read, None, |locus| {
            locus_window_contains(locus, full_read.s.chrom_id, start, end)
        });
    }

    /// Offers on its own, and stops waiting for its mate, every parked read whose mate would have been streamed before
    /// (contig_id, position): the mate can no longer arrive (`offerReadsWhoseMateWasNotStreamed`,
    /// `sample/HtsLowMemStreamingSampleAnalysis.cpp:893-904`).
    fn offer_reads_whose_mate_was_not_streamed(&mut self, contig_id: i32, position: i64) {
        while let Some(read) = self
            .parked_reads
            .pop_read_whose_mate_was_not_streamed(contig_id, position)
        {
            self.offer_single_ended_read(&read);
        }
    }

    /// With `--resume`, flushes the locus's output to the temp files and lists the locus with their sizes; a locus that
    /// wrote nothing is listed too, so that it is not genotyped again (`checkpointLocus`,
    /// `sample/HtsLowMemStreamingSampleAnalysis.cpp:721-725`).
    fn checkpoint_locus(&mut self, locus_id: &str) -> Result<()> {
        if let Some(checkpoint) = self.checkpoint {
            checkpoint.record_locus(
                locus_id,
                self.json_writer.flush_and_get_file_size()?,
                self.vcf_writer.flush_and_get_file_size()?,
            )?;
        }
        Ok(())
    }

    /// Logs why a locus failed, and writes its skipped record unless `--skip-missing-genotypes` leaves it out.
    fn write_error(&mut self, locus_id: &str, error: &Error) -> Result<()> {
        log::error!("Error while processing {locus_id}: {error}");
        if self.params.skip_missing_genotypes {
            return Ok(());
        }
        self.json_writer
            .add_skipped_record(locus_id, error.locus_skipped_reason())
    }

    /// Writes a fully genotyped locus's outcome, then checkpoints it; it counts as full-genotyped whether it gets a
    /// record or not. A locus that failed gets a skipped record ([`Self::write_error`]), where C++ writes nothing
    /// (`writeOutput`, `sample/HtsLowMemStreamingSampleAnalysis.cpp:731-751`).
    fn write_output(&mut self, locus_id: &str, outcome: LocusOutcome) -> Result<()> {
        self.counts.full += 1;
        match outcome {
            LocusOutcome::Genotyped(genotyped) => {
                let (locus_spec, locus_findings) = &*genotyped;
                self.json_writer.add_record(locus_spec, locus_findings)?;
                self.vcf_writer
                    .add_records(self.reference, locus_spec, locus_findings)?;
            }
            LocusOutcome::FilteredOut => {}
            LocusOutcome::Error(error) => self.write_error(locus_id, &error)?,
        }
        self.checkpoint_locus(locus_id)
    }

    /// Genotypes and writes, in catalog order, every locus below the first one still collecting reads (all of them at
    /// the end of the stream), so the records come out in catalog order. Port of `processReadyLoci`
    /// (`sample/HtsLowMemStreamingSampleAnalysis.cpp:757-837`), with the read pairs sorted by fragment id first (oracle
    /// patch P1).
    fn process_ready_loci(&mut self) -> Result<()> {
        let (params, catalog, typical_read_length) =
            (self.params, self.catalog, self.typical_read_length);
        let min_in_flight_index = self
            .loci_collecting_reads
            .first()
            .copied()
            .unwrap_or(self.next_locus_description_index);
        while self.next_locus_index_to_analyze < min_in_flight_index {
            let locus_index = self.next_locus_index_to_analyze;
            self.next_locus_index_to_analyze += 1;
            let locus = &catalog[locus_index];
            if let Some(bamlet_writer) = &mut self.bamlet_writer {
                bamlet_writer.start_locus(locus_index);
            }

            // A locus that lists off-target regions goes to the full genotyper under every --genotyping-approach, and
            // whether or not reads were streamed for it
            let lists_offtarget_regions = locus.lists_offtarget_regions();
            let locus_cache = self.locus_caches.remove(&locus_index).or_else(|| {
                lists_offtarget_regions.then(|| new_locus_cache(params, locus, typical_read_length))
            });
            let Some(mut locus_cache) = locus_cache else {
                self.counts.zero_coverage += 1;
                write_zero_coverage_record(
                    params,
                    self.reference,
                    locus,
                    typical_read_length,
                    self.json_writer,
                    self.vcf_writer,
                )?;
                self.checkpoint_locus(locus.locus_id())?;
                continue;
            };
            // The locus has all its reads; the sort is stable, so a pair offered twice past the cap keeps its place
            locus_cache
                .read_pairs
                .sort_by(|left, right| fragment_id_of(left).cmp(fragment_id_of(right)));
            let reservoir_sampled = locus_cache.reservoir_sampled();
            if reservoir_sampled {
                log::info!(
                    "Locus {} exceeded --max-depth {} and was reservoir-sampled down to {} read pairs ({:.1}% of the \
                     {} total available)",
                    locus.locus_id(),
                    params.max_depth,
                    locus_cache.max_read_pairs(),
                    100.0 * locus_cache.max_read_pairs() as f64 / locus_cache.offered_count() as f64,
                    locus_cache.offered_count()
                );
            }

            if params.genotyping_approach != GenotypingApproach::OnlyFull
                && !lists_offtarget_regions
            {
                let outcome = process_locus_fast(
                    params,
                    self.reference,
                    locus,
                    &locus_cache.read_pairs,
                    reservoir_sampled,
                    typical_read_length,
                )?;
                if !matches!(outcome, FastPathOutcome::Declined) {
                    self.counts.fast += 1;
                    match outcome {
                        FastPathOutcome::Record {
                            locus_spec,
                            mut locus_findings,
                        } => {
                            // C++ does not catch an error here, which stops the run
                            add_motif_composition(
                                params,
                                self.reference,
                                &locus_spec,
                                &mut locus_findings,
                                &locus_cache.read_pairs,
                                typical_read_length,
                            )?;
                            self.json_writer.add_record(&locus_spec, &locus_findings)?;
                            self.vcf_writer.add_records(
                                self.reference,
                                &locus_spec,
                                &locus_findings,
                            )?;
                        }
                        // Only under only-quick, which runs no full genotyper to report the error
                        FastPathOutcome::DecodeFailed(error) => {
                            self.write_error(locus.locus_id(), &error)?;
                        }
                        FastPathOutcome::NoRecord | FastPathOutcome::Declined => {}
                    }
                    // Every locus the quick genotyper handled, with or without a record
                    self.checkpoint_locus(locus.locus_id())?;
                    continue;
                }
            }

            if params.genotyping_approach == GenotypingApproach::OnlyQuick
                && !lists_offtarget_regions
            {
                self.counts.skipped += 1;
                self.json_writer
                    .add_skipped_record(locus.locus_id(), "only_quick")?;
                self.checkpoint_locus(locus.locus_id())?;
                continue;
            }
            // Discovery is skipped when the reads were reservoir-sampled, since its seeds and flank coverage would come
            // from a sample of them. The readers are opened here, outside the locus's error handling, so that a reads
            // file or index that can't be opened stops the run.
            let offtarget_readers =
                if locus.offtarget_variant_index().is_some() && !reservoir_sampled {
                    Some(match &mut self.offtarget_readers {
                        Some(readers) => readers,
                        readers @ None => readers.insert(SeekingModeReaders::open(params)?),
                    })
                } else {
                    None
                };
            let outcome = genotype_locus_full(
                params,
                self.reference,
                locus,
                &locus_cache.read_pairs,
                reservoir_sampled,
                typical_read_length,
                offtarget_readers,
                self.dag_aligner,
                self.bamlet_writer.as_deref_mut(),
            )?;
            self.write_output(locus.locus_id(), outcome)?;
        }
        Ok(())
    }

    /// The main loop over the slice's reads (`sample/HtsLowMemStreamingSampleAnalysis.cpp:909-1135`), then the end of
    /// the stream (`:1111-1122`).
    fn run(
        mut self,
        read_streamer: &mut HtsFileStreamer,
        genome_query: &GenomeQueryCollection,
        mate_extractor: &mut MateExtractor,
    ) -> Result<GenotypingCounts> {
        let (catalog, typical_read_length) = (self.catalog, i64::from(self.typical_read_length));
        let mut previous_read_contig_id = -1;
        while read_streamer.try_reading_next_primary_alignment()?
            && read_streamer.is_streaming_aligned_reads()
        {
            let current = read_streamer.current();
            if !current.is_paired() {
                continue;
            }
            let read_contig_id = current.contig_id();
            let read_start = current.position();
            let mut read_end = read_start + typical_read_length;
            // A mate without a contig is treated as nearby, at the read's own position
            let is_mate_mapped = current.mate_contig_id() >= 0;
            let mate_contig_id = if is_mate_mapped {
                current.mate_contig_id()
            } else {
                read_contig_id
            };
            let mate_start = if is_mate_mapped {
                current.mate_position()
            } else {
                read_start
            };
            let mut mate_end = mate_start + typical_read_length;
            let is_mate_far_away =
                !are_mates_nearby(read_contig_id, read_start, mate_contig_id, mate_start);

            // A slice holds one contig, so its contig order needs no check here (the --threads 1 prepass checks it)
            if previous_read_contig_id != read_contig_id {
                previous_read_contig_id = read_contig_id;
                let contig_name = self
                    .reference
                    .contig_info()
                    .contig_name(read_contig_id)
                    .to_string();
                self.reference.clear_contig_cache();
                let windows = reference_windows(
                    &catalog[self.catalog_begin..self.catalog_end],
                    read_contig_id,
                    i64::from(self.params.heuristics.region_extension_length),
                );
                match self
                    .reference
                    .load_contig_into_cache(&contig_name, &windows)
                {
                    Ok(()) => {}
                    // The slice's contig is in the reads header but not in the FASTA, so no reference is cached and each
                    // of its loci fails, and is reported, when its specification is decoded. As in C++, only the
                    // current read is skipped, although the message says that all are.
                    Err(Error::MissingContig(_)) => {
                        log::warn!("Skipping reads on {contig_name}: contig not present in the reference FASTA");
                        continue;
                    }
                    Err(error) => return Err(error),
                }
            }

            let is_read_near_target_region = genome_query
                .target_region_mask
                .query(read_contig_id, read_start);
            let is_mate_near_target_region = genome_query
                .target_region_mask
                .query(mate_contig_id, mate_start);
            if !is_read_near_target_region && !is_mate_near_target_region {
                continue;
            }
            let finder = &genome_query.analyzer_finder;
            if !finder.is_in_any_region(read_contig_id, read_start, read_end)
                && !finder.is_in_any_region(mate_contig_id, mate_start, mate_end)
            {
                continue;
            }

            // Before the loci holding such reads stop collecting just below: a parked read's mate starts less than the
            // far-away distance past the read
            self.offer_reads_whose_mate_was_not_streamed(read_contig_id, read_start);

            // Loci whose window plus the far-away distance is left of the read have all their reads
            self.loci_collecting_reads.retain(|&locus_index| {
                let locus = &catalog[locus_index];
                !is_a_to_the_left_of_b(
                    locus.locus_contig_index(),
                    locus.locus_and_flanks_end() + MAX_MATE_DISTANCE,
                    read_contig_id,
                    read_start,
                    false,
                )
            });

            // Loci whose window starts at or before the read end start collecting, unless the window already ended
            // before the read (such a locus gets no reads)
            while self.next_locus_description_index < self.catalog_end {
                let next_locus = &catalog[self.next_locus_description_index];
                if !is_a_to_the_left_of_b(
                    next_locus.locus_contig_index(),
                    next_locus.locus_and_flanks_start(),
                    read_contig_id,
                    read_end,
                    true,
                ) {
                    break;
                }
                if !is_a_to_the_left_of_b(
                    next_locus.locus_contig_index(),
                    next_locus.locus_and_flanks_end(),
                    read_contig_id,
                    read_start,
                    false,
                ) {
                    self.loci_collecting_reads
                        .push(self.next_locus_description_index);
                }
                self.next_locus_description_index += 1;
            }

            // A far-away pair whose read has neither end in the target mask needs no mate lookup: a read inside a locus
            // window always has an end in the mask, so the pair's in-locus mate collects it
            if is_mate_far_away
                && !is_read_near_target_region
                && !genome_query
                    .target_region_mask
                    .query(read_contig_id, read_end)
            {
                continue;
            }

            let full_read = read_streamer.decode_read()?;
            if !is_mate_mapped {
                self.offer_single_ended_read(&full_read);
                continue;
            }

            let fragment_id = full_read.r.fragment_id();
            let full_mate = match self.parked_reads.take(fragment_id) {
                Some(parked_mate) => parked_mate,
                // A far-away mate comes from the prepass cache or the index, so the pair is complete right away
                None if is_mate_far_away => {
                    let mate_number = if full_read.r.is_first_mate() {
                        MateNumber::SecondMate
                    } else {
                        MateNumber::FirstMate
                    };
                    let mate_read_id = ReadId::new(fragment_id.to_string(), mate_number)?;
                    let mate_region = GenomicRegion::new(
                        mate_contig_id,
                        mate_start - MATE_EXTRACTOR_WINDOW_SIZE,
                        mate_start + MATE_EXTRACTOR_WINDOW_SIZE + 1,
                    );
                    match mate_extractor.extract_mate(&mate_read_id, &mate_region)? {
                        Some(extracted_mate) => extracted_mate,
                        // The mate isn't in the file (extract_mate warns): the read is analyzed on its own
                        None => {
                            self.offer_single_ended_read(&full_read);
                            continue;
                        }
                    }
                }
                // The mate is nearby: wait for the stream to reach it, or to pass it without finding it
                None => {
                    self.parked_reads
                        .park(mate_contig_id, mate_start, full_read);
                    continue;
                }
            };

            // With both reads at hand, their actual lengths replace the typical read length
            read_end = read_start + full_read.r.sequence().len() as i64;
            mate_end = mate_start + full_mate.r.sequence().len() as i64;
            self.offer_fragment(&full_read, Some(&full_mate), |locus| {
                locus_window_contains(locus, read_contig_id, read_start, read_end)
                    || locus_window_contains(locus, mate_contig_id, mate_start, mate_end)
            });

            self.process_ready_loci()?;
            if self.next_locus_index_to_analyze >= self.catalog_end {
                break;
            }
        }

        // No parked read's mate can arrive now; then every locus left is ready, including those the stream never reached
        self.offer_reads_whose_mate_was_not_streamed(i32::MAX, 0);
        self.loci_collecting_reads.clear();
        self.next_locus_description_index = self.catalog_end;
        self.process_ready_loci()?;
        self.reference.clear_contig_cache();
        Ok(self.counts)
    }
}

/// Genotypes the loci `catalog_range` of the catalog (the loci of one contig) from the reads the streamer gives, and
/// writes their records in catalog order. Returns how the loci were genotyped. Port of `doTheAnalysis`
/// (`sample/HtsLowMemStreamingSampleAnalysis.cpp:639-1170`) as the per-contig workers run it; the writers are closed by
/// the caller.
pub(super) fn analyze_catalog_slice(
    params: &ProgramParameters,
    catalog: &[LocusDescription],
    catalog_range: Range<usize>,
    genome_query: &GenomeQueryCollection,
    typical_read_length: i32,
    resources: SliceResources,
) -> Result<GenotypingCounts> {
    if catalog_range.is_empty() {
        return Ok(GenotypingCounts::default());
    }
    let analysis = SliceAnalysis {
        params,
        catalog,
        catalog_begin: catalog_range.start,
        catalog_end: catalog_range.end,
        typical_read_length,
        reference: resources.reference,
        json_writer: resources.json_writer,
        vcf_writer: resources.vcf_writer,
        dag_aligner: resources.dag_aligner,
        checkpoint: resources.checkpoint,
        bamlet_writer: resources.bamlet_writer,
        offtarget_readers: None,
        counts: GenotypingCounts::default(),
        next_locus_description_index: catalog_range.start,
        loci_collecting_reads: Vec::new(),
        next_locus_index_to_analyze: catalog_range.start,
        locus_caches: BTreeMap::new(),
        parked_reads: ParkedReads::default(),
    };
    analysis.run(
        resources.read_streamer,
        genome_query,
        resources.mate_extractor,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positions_compare_by_contig_then_position() {
        assert!(is_a_to_the_left_of_b(0, 500, 1, 10, false));
        assert!(is_a_to_the_left_of_b(1, 9, 1, 10, false));
        assert!(!is_a_to_the_left_of_b(1, 10, 1, 10, false));
        assert!(is_a_to_the_left_of_b(1, 10, 1, 10, true));
        assert!(!is_a_to_the_left_of_b(2, 0, 1, 10, true));
        assert!(does_a_contain_b(1, 100, 200, 1, 100, 200));
        assert!(!does_a_contain_b(1, 100, 200, 1, 99, 150));
        assert!(!does_a_contain_b(1, 100, 200, 0, 120, 150));
    }

    fn full_read(fragment_id: &str, mate_number: MateNumber) -> FullRead {
        FullRead {
            r: crate::core::read::Read::new(
                ReadId::new(fragment_id.to_string(), mate_number).unwrap(),
                "ACGT".to_string(),
                false,
            )
            .unwrap(),
            s: crate::core::read::LinearAlignmentStats::default(),
        }
    }

    /// Parked reads are released in order of their mate's contig, then position, then fragment id, whatever the order
    /// they were parked in; a read that was paired since is skipped
    #[test]
    fn parked_reads_are_released_in_mate_position_order() {
        let mut parked = ParkedReads::default();
        for (contig, position, id) in [
            (1, 500, "c"),
            (0, 900, "z"),
            (1, 500, "a"),
            (1, 20, "q"),
            (0, 900, "b"),
            (0, 10, "paired"),
        ] {
            parked.park(contig, position, full_read(id, MateNumber::FirstMate));
        }
        assert!(parked.take("paired").is_some());
        assert!(parked.take("paired").is_none());
        let mut released = Vec::new();
        while let Some(read) = parked.pop_read_whose_mate_was_not_streamed(1, 500) {
            released.push(read.r.fragment_id().to_string());
        }
        assert_eq!(released, ["b", "z", "q"]);
        while let Some(read) = parked.pop_read_whose_mate_was_not_streamed(i32::MAX, 0) {
            released.push(read.r.fragment_id().to_string());
        }
        assert_eq!(released, ["b", "z", "q", "a", "c"]);
        assert!(parked
            .pop_read_whose_mate_was_not_streamed(i32::MAX, 0)
            .is_none());
    }

    #[test]
    fn complete_pairs_store_read_1_first() {
        let read1 = full_read("f", MateNumber::FirstMate);
        let read2 = full_read("f", MateNumber::SecondMate);
        let pair = make_read_pair(&read2, Some(&read1));
        assert!(pair.first_mate.unwrap().r.is_first_mate());
        assert!(pair.second_mate.unwrap().r.is_second_mate());
        let pair = make_read_pair(&read1, Some(&read2));
        assert!(pair.first_mate.unwrap().r.is_first_mate());
        // A lone read 2 stays in the first slot
        let pair = make_read_pair(&read2, None);
        assert!(pair.first_mate.unwrap().r.is_second_mate());
        assert!(pair.second_mate.is_none());
    }

    // A list of one window is meant
    #[allow(clippy::single_range_in_vec_init)]
    #[test]
    fn reference_windows_extend_the_reference_regions_on_the_contig() {
        use crate::catalog::loading::load_catalog_for_analysis;
        use crate::core::contig_info::ReferenceContigInfo;
        use crate::core::params::InputPaths;

        let fixture_dir = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/e2e/data/parallel_processing_fixtures"
        );
        let params = ProgramParameters {
            input_paths: InputPaths {
                hts_file: format!("{fixture_dir}/reads.bam"),
                reference: format!("{fixture_dir}/reference.fa"),
                catalog: format!("{fixture_dir}/variant_catalog.json"),
                hts_index_file: String::new(),
            },
            ..ProgramParameters::default()
        };
        let contig_info =
            ReferenceContigInfo::from_reads_header(&params.input_paths.hts_file).unwrap();
        let (catalog, _, _) = load_catalog_for_analysis(&params, &contig_info).unwrap();
        let margin = 100 + REFERENCE_WINDOW_MARGIN;

        // CHR4_MULTI: chr4:1400-1401 and chr4:1405-1475
        let chr4 = contig_info.contig_id("chr4").unwrap();
        assert_eq!(
            reference_windows(&catalog, chr4, 100),
            [1400 - margin..1401 + margin, 1405 - margin..1475 + margin]
        );
        // CHR1_CAG: chr1:1500-1545
        let chr1 = contig_info.contig_id("chr1").unwrap();
        assert_eq!(
            reference_windows(&catalog, chr1, 100),
            [1500 - margin..1545 + margin]
        );
        assert!(reference_windows(&catalog[..1], chr4, 100).is_empty());
    }
}
