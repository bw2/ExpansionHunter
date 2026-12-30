//! Seeking mode: each locus is genotyped from the reads that the index finds in its target regions, plus the far-away
//! mates of those reads, with the loci spread over worker threads that claim them one at a time (port of
//! `sample/HtsSeekingSampleAnalysis.{hh,cpp}`; the in-repeat read pairs of the off-target regions, `:229-283, 474-604`,
//! are collected by [`crate::modes::offtarget_read_pairs`]).

use std::sync::OnceLock;

use graphtools::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
use graphtools::PinnedDagAligner;

use crate::core::common::is_url;
use crate::core::contig_info::ReferenceContigInfo;
use crate::core::genomic_region::GenomicRegion;
use crate::core::params::ProgramParameters;
use crate::core::read::{FullRead, FullReadPair, LinearAlignmentStats, MateNumber, ReadId};
use crate::core::read_pairs::FullReadPairs;
use crate::core::reference::FastaReference;
use crate::core::worker_threads::run_work_queue;
use crate::hts::analyzer_finder::{
    are_mates_nearby, AnalyzerBundle, AnalyzerFinder, AnalyzerInputType,
};
use crate::hts::mate_extractor::{MateExtractor, MateRegionToRecover};
use crate::hts::seeker::HtsFileSeeker;
use crate::locus::locus_analyzer::{LocusAnalyzer, LocusFragment, LocusReadSet};
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::{LocusSpecification, RegionCatalog};
use crate::modes::genotyping_settings;
use crate::modes::motif_composition::add_motif_composition;
use crate::modes::offtarget_read_pairs::find_offtarget_read_pairs;
use crate::output::bamlet_writer::{merge_bamlets, BamletWriter, LocusRecords};
use crate::output::TempFileRemover;
use crate::{Error, Result};

/// Mates whose expected positions are closer than this are read with one index query (`maxDistance`,
/// `sample/HtsSeekingSampleAnalysis.cpp:91`)
const MATE_REGION_MERGE_DISTANCE: i64 = 2000;

/// The readers a worker thread uses for its loci: the index-based read and mate readers, the graph aligner and a
/// reference reader for motif composition (`sample/HtsSeekingSampleAnalysis.cpp:410-415`).
pub struct SeekingModeReaders {
    pub hts_file_seeker: HtsFileSeeker,
    pub mate_extractor: MateExtractor,
    pub dag_aligner: PinnedDagAligner,
    pub reference: FastaReference,
}

impl SeekingModeReaders {
    /// Opens the reads file twice (reads and mates, with `--cache-mates` caching the mates' neighbors) and the
    /// reference, and sets up the aligner.
    pub fn open(params: &ProgramParameters) -> Result<Self> {
        let input_paths = &params.input_paths;
        let hts_file_seeker = HtsFileSeeker::new(
            &input_paths.hts_file,
            &input_paths.hts_index_file,
            &input_paths.reference,
        )?;
        Ok(Self {
            reference: FastaReference::new(
                &input_paths.reference,
                hts_file_seeker.contig_info().clone(),
            )?,
            hts_file_seeker,
            mate_extractor: MateExtractor::new(
                &input_paths.hts_file,
                &input_paths.hts_index_file,
                &input_paths.reference,
                params.cache_mates,
                None,
            )?,
            dag_aligner: PinnedDagAligner::new(&LinearAlignmentParameters::default()),
        })
    }
}

/// The region [pos, pos + read length) of a read's alignment (`alignedRegion`, `sample/HtsSeekingSampleAnalysis.cpp:229-232`)
pub(crate) fn aligned_region(read: &FullRead) -> GenomicRegion {
    let start = i64::from(read.s.pos);
    GenomicRegion::new(
        read.s.chrom_id,
        start,
        start + read.r.sequence().len() as i64,
    )
}

/// Whether a read's mate aligns on its contig, fewer than 1,000 bases away (`checkIfMatesWereMappedNearby`,
/// `sample/HtsSeekingSampleAnalysis.cpp:77-86`, the same test as `areMatesNearby`)
pub(crate) fn check_if_mates_were_mapped_nearby(stats: &LinearAlignmentStats) -> bool {
    are_mates_nearby(
        stats.chrom_id,
        i64::from(stats.pos),
        stats.mate_chrom_id,
        i64::from(stats.mate_pos),
    )
}

/// The regions to read the far-away mates from, for each read collected without its mate that `should_recover`
/// accepts and whose mate is not nearby. A mate's expected region (at the read's mate position, or the read's own
/// position if its mate is unmapped) joins the first region so far within 2 kb of it, which grows to cover it, and
/// otherwise starts a new region. The reads are visited in fragment-id order. Port of the first half of `recoverMates`
/// and of `addMateToRegionIfNearby` (`sample/HtsSeekingSampleAnalysis.cpp:88-107, 132-178`).
fn group_mates_to_recover(
    read_pairs: &FullReadPairs,
    should_recover: impl Fn(&FullRead) -> bool,
) -> Result<Vec<MateRegionToRecover>> {
    let mut mate_regions_to_recover: Vec<MateRegionToRecover> = Vec::new();
    for read_pair in read_pairs.pairs() {
        let read = match (&read_pair.first_mate, &read_pair.second_mate) {
            (Some(read), None) | (None, Some(read)) => read,
            _ => continue,
        };
        if check_if_mates_were_mapped_nearby(&read.s) || !should_recover(read) {
            continue;
        }

        let (mate_contig_index, mate_pos) = if read.s.is_mate_mapped {
            (read.s.mate_chrom_id, read.s.mate_pos)
        } else {
            (read.s.chrom_id, read.s.pos)
        };
        let mate_region = GenomicRegion::new(
            mate_contig_index,
            i64::from(mate_pos),
            i64::from(mate_pos) + read.r.sequence().len() as i64,
        );
        let mate_read_id = ReadId::new(
            read.r.fragment_id().to_owned(),
            match read.r.mate_number() {
                MateNumber::FirstMate => MateNumber::SecondMate,
                MateNumber::SecondMate => MateNumber::FirstMate,
            },
        )?;

        let nearby_region = mate_regions_to_recover.iter_mut().find(|region| {
            region.genomic_region.distance(&mate_region) < MATE_REGION_MERGE_DISTANCE
        });
        match nearby_region {
            Some(region) => {
                let merged = &mut region.genomic_region;
                merged.start = merged.start.min(mate_region.start);
                merged.end = merged.end.max(mate_region.end);
                region.mate_read_ids.insert(mate_read_id);
            }
            None => mate_regions_to_recover.push(MateRegionToRecover {
                genomic_region: mate_region,
                mate_read_ids: [mate_read_id].into(),
            }),
        }
    }
    Ok(mate_regions_to_recover)
}

/// Recovers the far-away mate of each read collected without it that `should_recover` accepts, reading the mates
/// region by region (see [`group_mates_to_recover`]). Port of `recoverMates` (`sample/HtsSeekingSampleAnalysis.cpp:
/// 132-186`).
pub fn recover_mates(
    mate_extractor: &mut MateExtractor,
    read_pairs: &mut FullReadPairs,
    should_recover: impl Fn(&FullRead) -> bool,
) -> Result<()> {
    for mate_region_to_recover in &group_mates_to_recover(read_pairs, should_recover)? {
        for mate in mate_extractor.extract_mates(mate_region_to_recover)? {
            read_pairs.add_mate_to_existing_read(mate)?;
        }
    }
    Ok(())
}

/// Every primary paired read in the locus's target regions (a read without the paired flag is skipped with a warning),
/// then the far-away mates of those that lie within one of the regions. Port of `collectCandidateReads`
/// (`sample/HtsSeekingSampleAnalysis.cpp:189-227`).
pub fn collect_candidate_reads(
    locus_spec: &LocusSpecification,
    readers: &mut SeekingModeReaders,
    analyzer_finder: &AnalyzerFinder,
) -> Result<FullReadPairs> {
    let mut read_pairs = FullReadPairs::default();
    for region in locus_spec.target_read_extraction_regions() {
        let num_reads_before_collection = read_pairs.num_reads();
        let seeker = &mut readers.hts_file_seeker;
        seeker.set_region(region)?;
        while seeker.try_seeking_to_next_primary_alignment()? {
            let read = seeker.decode_read()?;
            if read.s.is_paired {
                read_pairs.add(read);
            } else {
                log::warn!("Skipping {} because it is unpaired", read.r.read_id());
            }
        }
        log::debug!(
            "Collected {} reads from {} start:{} end:{}",
            read_pairs.num_reads() - num_reads_before_collection,
            region.contig_index,
            region.start,
            region.end
        );
    }

    let num_reads_before_recovery = read_pairs.num_reads();
    recover_mates(&mut readers.mate_extractor, &mut read_pairs, |read| {
        let region = aligned_region(read);
        analyzer_finder.is_in_any_region(region.contig_index, region.start, region.end)
    })?;
    log::debug!(
        "Recovered {} reads",
        read_pairs.num_reads() - num_reads_before_recovery
    );
    Ok(read_pairs)
}

/// The fragments the locus's analyzer is given, in fragment-id order: a complete pair, or for nearby mates of which only
/// one lies in a target region, only that read; a lone read that lies in a target region; reads in no region are
/// dropped. Port of `processReads`, `analyzeReadPair` and `analyzeRead` (`sample/HtsSeekingSampleAnalysis.cpp:286-324,
/// 352-371`) and `processAnalyzerBundleReadPair` (`sample/AnalyzerFinder.cpp:166-183`), which hand the fragments to the
/// analyzer.
fn route_read_pairs(analyzer_finder: &AnalyzerFinder, read_pairs: FullReadPairs) -> LocusReadSet {
    let mut fragments = Vec::new();
    for read_pair in read_pairs.into_pairs() {
        let Some(bundle) = first_bundle(analyzer_finder, &read_pair) else {
            continue;
        };
        let (read, mate) = match (read_pair.first_mate, read_pair.second_mate) {
            (Some(read), Some(mate)) => match bundle.input_type {
                AnalyzerInputType::BothReads => (read.r, Some(mate.r)),
                AnalyzerInputType::ReadOnly => (read.r, None),
                AnalyzerInputType::MateOnly => (mate.r, None),
            },
            (Some(read), None) | (None, Some(read)) => (read.r, None),
            (None, None) => continue,
        };
        fragments.push(LocusFragment { read, mate });
    }
    LocusReadSet::new(fragments)
}

/// The locus region to which [`route_read_pairs`] gives a read pair, or a lone read: the first one that the finder
/// returns for it; None when it gives it to no analyzer (`findRegionTypeGivenToAnalyzer`,
/// `sample/HtsSeekingSampleAnalysis.cpp:326-350`).
fn first_bundle(
    analyzer_finder: &AnalyzerFinder,
    read_pair: &FullReadPair,
) -> Option<AnalyzerBundle> {
    let bundles = match (&read_pair.first_mate, &read_pair.second_mate) {
        (Some(read), Some(mate)) => {
            let read_region = aligned_region(read);
            let mate_region = aligned_region(mate);
            analyzer_finder.query_pair(
                read_region.contig_index,
                read_region.start,
                read_region.end,
                mate_region.contig_index,
                mate_region.start,
                mate_region.end,
            )
        }
        (Some(read), None) | (None, Some(read)) => {
            let region = aligned_region(read);
            analyzer_finder.query(region.contig_index, region.start, region.end)
        }
        (None, None) => Vec::new(),
    };
    bundles.first().copied()
}

/// Genotypes one locus from the reads seeking mode collects for it: every primary paired read in its target regions,
/// then the far-away mates (see [`recover_mates`]), and, for a repeat that also gets a genotype with off-target reads,
/// the in-repeat read pairs of its off-target regions. At a locus that gets a motif composition, the findings also carry
/// it, computed from the reads as decoded (graph alignment reverse-complements the analyzer's copies), with the readers'
/// reference and `typical_read_length`. With bamlet output, the aligned pairs are written to `bamlet_writer`, also when
/// the locus then fails. Every error is returned: a read failure, a failed index query or mate lookup, a failed
/// analysis, a failed reference read, or an aligned read that the bamlet cannot place. Port of
/// `genotypeLocusWithSeekingModeReads` (`sample/HtsSeekingSampleAnalysis.cpp:611-667`).
fn genotype_locus_with_seeking_mode_reads(
    params: &ProgramParameters,
    locus_spec: &LocusSpecification,
    readers: &mut SeekingModeReaders,
    typical_read_length: i32,
    bamlet_writer: Option<&mut BamletWriter>,
) -> Result<LocusFindings> {
    let mut analyzer = LocusAnalyzer::new(locus_spec, genotyping_settings(params, locus_spec))?;
    let analyzer_finder = AnalyzerFinder::from_locus_specs([locus_spec]);
    let read_pairs = collect_candidate_reads(locus_spec, readers, &analyzer_finder)?;

    // Copies of the pairs (or lone reads) the analyzer is given
    // (`sample/HtsSeekingSampleAnalysis.cpp:624-646`)
    let read_pairs_for_motif_composition: Vec<FullReadPair> =
        if locus_spec.output_motif_composition() {
            read_pairs
                .pairs()
                .filter(|read_pair| first_bundle(&analyzer_finder, read_pair).is_some())
                .cloned()
                .collect()
        } else {
            Vec::new()
        };

    // From every candidate pair (`sample/HtsSeekingSampleAnalysis.cpp:648-659`)
    let offtarget_read_pairs = match analyzer.offtarget_irr_pair_finder() {
        Some(irr_pair_finder) => Some(find_offtarget_read_pairs(
            locus_spec,
            irr_pair_finder,
            &read_pairs.pairs().collect::<Vec<_>>(),
            i64::from(params.heuristics.region_extension_length),
            typical_read_length,
            readers,
        )?),
        None => None,
    };

    let read_set = route_read_pairs(&analyzer_finder, read_pairs);
    let processed =
        analyzer.process_read_set(read_set, offtarget_read_pairs, &mut readers.dag_aligner);
    if let Some(bamlet_writer) = bamlet_writer {
        bamlet_writer.write_alignments(locus_spec, &analyzer.take_bamlet_alignments())?;
    }
    processed?;
    let mut locus_findings = analyzer.analyze()?;
    add_motif_composition(
        params,
        &readers.reference,
        locus_spec,
        &mut locus_findings,
        &read_pairs_for_motif_composition.iter().collect::<Vec<_>>(),
        typical_read_length,
    )?;
    Ok(locus_findings)
}

/// Genotypes every locus of the catalog in seeking mode on `--threads` worker threads, which claim the loci in catalog
/// order; returns the findings of each locus, by catalog index. A locus whose genotyping fails is logged
/// (`Error while processing <LocusId>: <message>`) and gets its `LocusSkippedReason` instead (C++ stops the run); a
/// read failure stops the run. With several threads, a remote reads file's index is downloaded once beforehand, since
/// htslib's download is not safe against several threads saving it at once. `typical_read_length` is the probed read
/// length, which motif composition uses. With `--enable-bamlet-output`, each worker writes the bamlet records of its
/// loci to a temp file of its own (the bamlet itself at `--threads 1`), and the files are merged by locus index at the
/// end; the bamlet header lists the contigs of `contig_info`. Port of `htsSeekingSampleAnalysis` and
/// `processLocus` (`sample/HtsSeekingSampleAnalysis.cpp:397-472, 669-708`).
pub fn hts_seeking_sample_analysis(
    params: &ProgramParameters,
    region_catalog: &RegionCatalog,
    contig_info: &ReferenceContigInfo,
    typical_read_length: i32,
) -> Result<Vec<std::result::Result<LocusFindings, &'static str>>> {
    let input_paths = &params.input_paths;
    if params.thread_count > 1 && is_url(&input_paths.hts_file) {
        HtsFileSeeker::new(
            &input_paths.hts_file,
            &input_paths.hts_index_file,
            &input_paths.reference,
        )?;
    }

    let bamlet_path = &params.output_paths.bamlet;
    let bamlet_part_paths: Vec<String> = match (params.enable_bamlet_output, params.thread_count) {
        (false, _) => Vec::new(),
        (true, 1) => vec![bamlet_path.clone()],
        (true, thread_count) => (0..thread_count)
            .map(|thread_index| {
                format!(
                    "{}.worker{thread_index}.bam",
                    params.output_paths.output_prefix
                )
            })
            .collect(),
    };
    let _temp_file_remover = TempFileRemover::new(if params.thread_count > 1 {
        bamlet_part_paths.clone()
    } else {
        Vec::new()
    });
    let bamlet_parts: Vec<OnceLock<Vec<LocusRecords>>> =
        bamlet_part_paths.iter().map(|_| OnceLock::new()).collect();

    let sample_findings: Vec<OnceLock<std::result::Result<LocusFindings, &'static str>>> =
        region_catalog.iter().map(|_| OnceLock::new()).collect();
    run_work_queue(
        params.thread_count,
        region_catalog.len(),
        "Seeking",
        |thread_index, queue| {
            let mut bamlet_writer = match bamlet_part_paths.get(thread_index) {
                Some(path) => Some(BamletWriter::create(path, contig_info)?),
                None => None,
            };
            let mut locus_id = "Unknown";
            let result = (|| {
                let mut readers = SeekingModeReaders::open(params)?;
                while let Some(locus_index) = queue.claim_next() {
                    let locus_spec = &region_catalog[locus_index];
                    locus_id = locus_spec.locus_id();
                    log::info!("Analyzing locus {}: {}", locus_index + 1, locus_id);
                    if let Some(bamlet_writer) = &mut bamlet_writer {
                        bamlet_writer.start_locus(locus_index);
                    }
                    let findings = match genotype_locus_with_seeking_mode_reads(
                        params,
                        locus_spec,
                        &mut readers,
                        typical_read_length,
                        bamlet_writer.as_mut(),
                    ) {
                        Ok(findings) => Ok(findings),
                        Err(error @ Error::ReadFailure(_)) => return Err(error),
                        Err(error) => {
                            log::error!("Error while processing {locus_id}: {error}");
                            Err(error.locus_skipped_reason())
                        }
                    };
                    // Each locus is claimed by one thread only, so its findings are set once
                    let _ = sample_findings[locus_index].set(findings);
                }
                Ok(())
            })();
            if let Err(error) = &result {
                log::error!(
                    "Exception caught in thread {thread_index} while processing locus: {locus_id} : {error}"
                );
            }
            result?;
            if let Some(bamlet_writer) = bamlet_writer {
                // Each worker index is used by one thread only, so its part is set once
                let _ = bamlet_parts[thread_index].set(bamlet_writer.finish()?);
            }
            Ok(())
        },
    )?;
    if params.enable_bamlet_output && params.thread_count > 1 {
        let parts: Vec<(String, Vec<LocusRecords>)> = bamlet_part_paths
            .into_iter()
            .zip(bamlet_parts)
            .map(|(path, part)| (path, part.into_inner().unwrap_or_default()))
            .collect();
        merge_bamlets(bamlet_path, contig_info, &parts)?;
    }
    Ok(sample_findings
        .into_iter()
        .map(|findings| findings.into_inner().expect("every locus was claimed"))
        .collect())
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use crate::catalog::loading::load_catalog_for_analysis;
    use crate::catalog::spec_decoding::convert_locus_descriptions_to_locus_specs;
    use crate::core::params::{InputPaths, OutputPaths};
    use crate::core::read::Read;
    use crate::core::reference::FastaReference;
    use crate::locus::locus_specification::PlotPolicy;
    use crate::locus::variant_findings::VariantFindings;
    use crate::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};
    use crate::util::temp_dir::TempDir;

    /// The end-to-end tests' fixture (the crate's copy has no catalog)
    const FIXTURE_DIR: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/e2e/data/parallel_processing_fixtures"
    );

    fn params(reads: &str, thread_count: usize, cache_mates: bool) -> ProgramParameters {
        ProgramParameters {
            input_paths: InputPaths {
                hts_file: format!("{FIXTURE_DIR}/{reads}"),
                reference: format!("{FIXTURE_DIR}/reference.fa"),
                catalog: format!("{FIXTURE_DIR}/variant_catalog.json"),
                hts_index_file: String::new(),
            },
            output_paths: OutputPaths::default(),
            thread_count,
            cache_mates,
            ..ProgramParameters::default()
        }
    }

    fn contig_info(params: &ProgramParameters) -> ReferenceContigInfo {
        ReferenceContigInfo::from_reads_header(&params.input_paths.hts_file).unwrap()
    }

    fn region_catalog(params: &ProgramParameters) -> RegionCatalog {
        let contig_info =
            ReferenceContigInfo::from_reads_header(&params.input_paths.hts_file).unwrap();
        let reference = FastaReference::new(&params.input_paths.reference, contig_info).unwrap();
        let (locus_descriptions, _, _) =
            load_catalog_for_analysis(params, reference.contig_info()).unwrap();
        convert_locus_descriptions_to_locus_specs(
            &locus_descriptions,
            &params.heuristics,
            &reference,
            PlotPolicy::None,
        )
        .0
    }

    /// (VariantId, Genotype as in the JSON output) of every genotyped variant, in locus and VariantId order
    fn genotypes(
        sample_findings: &[std::result::Result<LocusFindings, &'static str>],
    ) -> Vec<(String, String)> {
        sample_findings
            .iter()
            .flatten()
            .flat_map(|findings| &findings.findings_for_each_variant)
            .filter_map(|(variant_id, findings)| {
                let genotype = match findings {
                    VariantFindings::Repeat(findings) => {
                        findings.genotype.as_ref().map(|genotype| {
                            format!(
                                "{}/{}",
                                genotype.short_allele_size_in_units(),
                                genotype.long_allele_size_in_units()
                            )
                        })
                    }
                    VariantFindings::Small(findings) => {
                        findings.genotype.map(|genotype| genotype.to_string())
                    }
                }?;
                Some((variant_id.clone(), genotype))
            })
            .collect()
    }

    #[test]
    fn the_fixture_loci_are_genotyped_the_same_on_any_number_of_threads() {
        // The fixture's genotypes (its README.md); CHR3_GAA has no reads and no genotype
        let expected = [
            ("CHR1_CAG", "15/15"),
            ("CHR2_CCG", "12/12"),
            ("CHR4_MULTI_chr4:1400-1401", "0/0"),
            ("CHR4_MULTI_chr4:1405-1475", "14/14"),
        ]
        .map(|(variant_id, genotype)| (variant_id.to_string(), genotype.to_string()));
        let single_threaded = {
            let params = params("reads.bam", 1, false);
            hts_seeking_sample_analysis(
                &params,
                &region_catalog(&params),
                &contig_info(&params),
                150,
            )
            .unwrap()
        };
        assert_eq!(single_threaded.len(), 4);
        assert_eq!(genotypes(&single_threaded), expected);
        for (reads, threads, cache_mates) in
            [("reads.bam", 3, true), ("reads_cram31.cram", 2, false)]
        {
            let params = params(reads, threads, cache_mates);
            assert_eq!(
                hts_seeking_sample_analysis(
                    &params,
                    &region_catalog(&params),
                    &contig_info(&params),
                    150
                )
                .unwrap(),
                single_threaded,
                "{reads}"
            );
        }
    }

    /// The bamlet's records (name, flag, position, graph alignment) in file order
    fn bamlet_records(path: &str) -> Vec<(Vec<u8>, u16, i64, String)> {
        use rust_htslib::bam::{self, Read as _};
        let mut reader = bam::Reader::from_path(path).unwrap();
        reader
            .records()
            .map(|record| {
                let record = record.unwrap();
                let Ok(bam::record::Aux::String(tag)) = record.aux(b"XG") else {
                    panic!("no XG tag");
                };
                (
                    record.qname().to_vec(),
                    record.flags(),
                    record.pos(),
                    tag.to_string(),
                )
            })
            .collect()
    }

    /// On any number of threads, the bamlet holds the loci's records in locus order, and each locus's in
    /// fragment-id order, read 1 first; the workers' temp bamlets are removed
    #[test]
    fn the_bamlet_is_the_same_on_any_number_of_threads() {
        let dir = TempDir::new();
        let mut records_by_thread_count = Vec::new();
        for thread_count in [1, 3] {
            let mut params = params("reads.bam", thread_count, false);
            let output_prefix = dir.path(&format!("t{thread_count}"));
            params.output_paths.bamlet = format!("{output_prefix}_realigned.bam");
            params.output_paths.output_prefix = output_prefix;
            params.enable_bamlet_output = true;
            hts_seeking_sample_analysis(
                &params,
                &region_catalog(&params),
                &contig_info(&params),
                150,
            )
            .unwrap();
            records_by_thread_count.push(bamlet_records(&params.output_paths.bamlet));
        }
        let leftover_files: Vec<_> = std::fs::read_dir(dir.path(""))
            .unwrap()
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .filter(|name| name.contains(".worker"))
            .collect();
        assert!(leftover_files.is_empty(), "{leftover_files:?}");

        let records = &records_by_thread_count[0];
        assert_eq!(&records_by_thread_count[1], records);
        assert!(!records.is_empty());
        // Loci in catalog order (the graph id is the LocusId), then fragment ids, read 1 (flag 64) before read 2
        let catalog = region_catalog(&params("reads.bam", 1, false));
        let locus_index = |tag: &str| {
            let locus_id = tag.split(',').next().unwrap();
            catalog
                .iter()
                .position(|spec| spec.locus_id() == locus_id)
                .unwrap()
        };
        let keys: Vec<(usize, &[u8], bool)> = records
            .iter()
            .map(|(name, flag, _, tag)| (locus_index(tag), name.as_slice(), flag & 64 == 0))
            .collect();
        assert!(keys.windows(2).all(|pair| pair[0] < pair[1]));
    }

    #[test]
    fn a_locus_that_fails_gets_the_reason_and_the_others_are_genotyped() {
        let params = params("reads.bam", 2, false);
        let mut catalog = region_catalog(&params);
        let mut broken = (*catalog[0]).clone();
        for variant_id in ["rare1", "rare2"] {
            broken
                .add_variant_specification(
                    variant_id.to_string(),
                    VariantClassification::new(VariantType::Repeat, VariantSubtype::RareRepeat),
                    *catalog[0].variant_specs()[0].reference_locus(),
                    vec![1],
                    Some(1),
                    1.0,
                )
                .unwrap();
        }
        catalog[0] = Arc::new(broken);
        let sample_findings =
            hts_seeking_sample_analysis(&params, &catalog, &contig_info(&params), 150).unwrap();
        assert_eq!(sample_findings.len(), catalog.len());
        assert_eq!(
            sample_findings[0],
            Err("locus_definition_invalid_variant_type")
        );
        assert!(sample_findings[1..].iter().all(|findings| findings.is_ok()));
    }

    fn lone_read(
        fragment_id: &str,
        mate_chrom_id: i32,
        mate_pos: i32,
        is_mate_mapped: bool,
    ) -> FullRead {
        FullRead {
            r: Read::new(
                ReadId::new(fragment_id.to_string(), MateNumber::SecondMate).unwrap(),
                "ACGT".repeat(25),
                false,
            )
            .unwrap(),
            s: LinearAlignmentStats {
                chrom_id: 0,
                pos: 10_000,
                mate_chrom_id,
                mate_pos,
                is_paired: true,
                is_mapped: true,
                is_mate_mapped,
                ..LinearAlignmentStats::default()
            },
        }
    }

    #[test]
    fn mates_within_2kb_of_a_region_are_read_with_it() {
        let mut read_pairs = FullReadPairs::default();
        // Expected mate regions at 100, 1,999 and 5,000 on contig 1: the first two share a region (1,999 is 1,799
        // past the end of the first); "d" is not recovered; "e"'s mate is nearby; "f"'s mate is unmapped, so it is
        // expected at the read's own position
        for read in [
            lone_read("a", 1, 100, true),
            lone_read("b", 1, 1999, true),
            lone_read("c", 1, 5000, true),
            lone_read("d", 1, 120, true),
            lone_read("e", 0, 10_500, true),
            lone_read("f", 1, 100, false),
        ] {
            read_pairs.add(read);
        }
        let regions =
            group_mates_to_recover(&read_pairs, |read| read.r.fragment_id() != "d").unwrap();
        let summary: Vec<(GenomicRegion, Vec<String>)> = regions
            .iter()
            .map(|region| {
                (
                    region.genomic_region,
                    region
                        .mate_read_ids
                        .iter()
                        .map(ToString::to_string)
                        .collect(),
                )
            })
            .collect();
        assert_eq!(
            summary,
            [
                (
                    GenomicRegion::new(1, 100, 2099),
                    vec!["a/1".to_string(), "b/1".to_string()]
                ),
                (GenomicRegion::new(1, 5000, 5100), vec!["c/1".to_string()]),
                (
                    GenomicRegion::new(0, 10_000, 10_100),
                    vec!["f/1".to_string()]
                ),
            ]
        );
    }
}
