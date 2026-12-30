//! Differential check of the HTS read layer against the C++ implementation: prints the decoded reads of whole-file and
//! per-contig streams, region queries at catalog loci, mate recoveries, and locus routing of read pairs, one line per
//! item. `tests/compare_with_cpp/parity/hts/hts_harness.cpp`, linked against the C++ library, prints the same lines.
//!
//! Usage: hts_parity <command> ...
//!   stream <reads> <reference>                           whole-file stream
//!   regions <reads> <reference>                          region-mode stream over each contig
//!   seek <reads> <reference> <catalog>                   region queries at every locus window and region
//!   mates <reads> <reference> <every>                    mate recovery for every <every>-th read with a far mate
//!   route <reads> <reference> <catalog>                  locus routing of the read pairs at every locus
//!   route-random <reads> <reference> <catalog> <seed> <n> [specs]
//!                                                        routing of random alignments near catalog loci

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io::{BufWriter, Write as _};
use std::sync::Arc;

use ehunter::catalog::loading::load_locus_descriptions;
use ehunter::catalog::locus_description::LocusDescription;
use ehunter::catalog::spec_decoding::decode_locus_specification;
use ehunter::core::contig_info::ReferenceContigInfo;
use ehunter::core::genomic_region::GenomicRegion;
use ehunter::core::params::{InputPaths, ProgramParameters};
use ehunter::core::read::{FullRead, MateNumber, ReadId};
use ehunter::core::reference::FastaReference;
use ehunter::core::worker_threads::large_stack_thread;
use ehunter::hts::analyzer_finder::{AnalyzerBundle, AnalyzerFinder, AnalyzerInputType};
use ehunter::hts::genome_query::GenomeQueryCollection;
use ehunter::hts::mate_cache::MateCache;
use ehunter::hts::mate_extractor::{MateExtractor, MateRegionToRecover};
use ehunter::hts::seeker::HtsFileSeeker;
use ehunter::hts::streamer::HtsFileStreamer;
use ehunter::locus::locus_specification::LocusSpecification;
use ehunter::Result;
use graphtools::test_support::Rng;

type Out = BufWriter<std::io::StdoutLock<'static>>;

/// The decoded read and every field of its alignment.
fn full_read_text(read: &FullRead) -> String {
    let s = &read.s;
    let mut line = format!(
        "{}\t{}\t{}\t{},{},{},{},{},{}{}{}{}{}{}{}\t",
        read.r.read_id(),
        u8::from(read.r.is_reversed()),
        read.r.sequence(),
        s.chrom_id,
        s.pos,
        s.mapq,
        s.mate_chrom_id,
        s.mate_pos,
        u8::from(s.is_paired),
        u8::from(s.is_mapped),
        u8::from(s.is_mate_mapped),
        u8::from(s.is_supplementary_alignment),
        u8::from(s.is_secondary_alignment),
        u8::from(s.is_flagged_as_duplicate),
        u8::from(s.is_flagged_as_failing_quality_checks),
    );
    for (index, operation) in s.cigar.iter().enumerate() {
        if index > 0 {
            line.push(',');
        }
        write!(line, "{operation}").unwrap();
    }
    line
}

fn decoded_text(decoded: Result<FullRead>) -> String {
    match decoded {
        Ok(read) => full_read_text(&read),
        Err(error) => format!("ERR\t{error}"),
    }
}

fn end_text(result: Result<bool>) -> String {
    match result {
        Ok(_) => "END\tOK".to_string(),
        Err(error) => format!("END\tERR\t{error}"),
    }
}

fn region_text(region: &GenomicRegion) -> String {
    format!("{}:{}-{}", region.contig_index, region.start, region.end)
}

fn program_parameters(reads: &str, reference: &str, catalog: &str) -> ProgramParameters {
    ProgramParameters {
        input_paths: InputPaths {
            hts_file: reads.to_string(),
            reference: reference.to_string(),
            catalog: catalog.to_string(),
            ..InputPaths::default()
        },
        ..ProgramParameters::default()
    }
}

/// The catalog's locus descriptions (contigs from the reads header, no read-length filter) and, if asked, their
/// specifications decoded with flanks (None where decoding fails).
fn load_catalog(
    reads: &str,
    reference_path: &str,
    catalog: &str,
    decode_specs: bool,
    out: &mut Out,
) -> (Vec<LocusDescription>, Vec<Option<LocusSpecification>>) {
    let contig_info = ReferenceContigInfo::from_reads_header(reads).unwrap();
    let params = program_parameters(reads, reference_path, catalog);
    let (descriptions, _) = load_locus_descriptions(&params, &contig_info).unwrap();
    let mut specs = Vec::new();
    if decode_specs {
        let reference = FastaReference::new(reference_path, contig_info).unwrap();
        for locus in &descriptions {
            match decode_locus_specification(locus, &reference, &params.heuristics, true) {
                Ok(spec) => specs.push(Some(spec)),
                Err(error) => {
                    writeln!(out, "SPECERR\t{}\t{error}", locus.locus_id()).unwrap();
                    specs.push(None);
                }
            }
        }
    }
    writeln!(out, "CATALOG\t{}", descriptions.len()).unwrap();
    (descriptions, specs)
}

fn stream(reads: &str, reference: &str, out: &mut Out) {
    let mut streamer = match HtsFileStreamer::whole_file(reads, reference) {
        Ok(streamer) => streamer,
        Err(error) => return writeln!(out, "OPENERR\t{error}").unwrap(),
    };
    let result = loop {
        match streamer.try_reading_next_primary_alignment() {
            Ok(true) => {
                let current = streamer.current();
                writeln!(
                    out,
                    "R\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    current.contig_id(),
                    current.position(),
                    current.mate_contig_id(),
                    current.mate_position(),
                    u8::from(current.is_paired()),
                    u8::from(streamer.is_streaming_aligned_reads()),
                    decoded_text(streamer.decode_read())
                )
                .unwrap();
            }
            other => break other,
        }
    };
    writeln!(
        out,
        "AFTER\t{}",
        u8::from(streamer.is_streaming_aligned_reads())
    )
    .unwrap();
    writeln!(out, "{}", end_text(result)).unwrap();
}

fn regions(reads: &str, reference: &str, out: &mut Out) {
    let mut streamer = match HtsFileStreamer::region_mode(reads, reference, "") {
        Ok(streamer) => streamer,
        Err(error) => return writeln!(out, "OPENERR\t{error}").unwrap(),
    };
    for contig_index in 0..streamer.contig_info().num_contigs() {
        let region = GenomicRegion::new(
            contig_index,
            0,
            streamer.contig_info().contig_size(contig_index),
        );
        writeln!(out, "REGION\t{}", region_text(&region)).unwrap();
        if let Err(error) = streamer.set_regions(vec![region]) {
            writeln!(out, "SETERR\t{error}").unwrap();
            return;
        }
        let result = loop {
            match streamer.try_reading_next_primary_alignment() {
                Ok(true) => {
                    let current = streamer.current();
                    writeln!(
                        out,
                        "R\t{}\t{}\t{}\t{}\t{}\t{}",
                        current.contig_id(),
                        current.position(),
                        current.mate_contig_id(),
                        current.mate_position(),
                        u8::from(current.is_paired()),
                        decoded_text(streamer.decode_read())
                    )
                    .unwrap();
                }
                other => break other,
            }
        };
        let is_ok = result.is_ok();
        writeln!(out, "{}", end_text(result)).unwrap();
        if !is_ok {
            return;
        }
    }
}

/// Every primary alignment the seeker finds in the region; false if reading failed.
fn seek_region(seeker: &mut HtsFileSeeker, region: &GenomicRegion, out: &mut Out) -> bool {
    writeln!(out, "QUERY\t{}", region_text(region)).unwrap();
    if let Err(error) = seeker.set_region(region) {
        writeln!(out, "SETERR\t{error}").unwrap();
        return true;
    }
    let result = loop {
        match seeker.try_seeking_to_next_primary_alignment() {
            Ok(true) => writeln!(out, "S\t{}", decoded_text(seeker.decode_read())).unwrap(),
            other => break other,
        }
    };
    let is_ok = result.is_ok();
    writeln!(out, "{}", end_text(result)).unwrap();
    is_ok
}

fn seek(reads: &str, reference: &str, catalog: &str, out: &mut Out) {
    let (descriptions, specs) = load_catalog(reads, reference, catalog, true, out);
    let mut seeker = match HtsFileSeeker::new(reads, "", reference) {
        Ok(seeker) => seeker,
        Err(error) => return writeln!(out, "OPENERR\t{error}").unwrap(),
    };
    for (locus, spec) in descriptions.iter().zip(&specs) {
        writeln!(out, "LOCUS\t{}", locus.locus_id()).unwrap();
        let mut regions = vec![GenomicRegion::new(
            locus.locus_contig_index(),
            locus.locus_and_flanks_start(),
            locus.locus_and_flanks_end(),
        )];
        if let Some(spec) = spec {
            regions.extend(spec.target_read_extraction_regions());
            regions.extend(spec.offtarget_read_extraction_regions());
        }
        for region in &regions {
            if !seek_region(&mut seeker, region, out) {
                return;
            }
        }
    }
}

fn mate_id_of(read_id: &ReadId) -> ReadId {
    let mate = match read_id.mate_number() {
        MateNumber::FirstMate => MateNumber::SecondMate,
        MateNumber::SecondMate => MateNumber::FirstMate,
    };
    ReadId::new(read_id.fragment_id().to_string(), mate).unwrap()
}

fn optional_read_text(result: Result<Option<FullRead>>) -> String {
    match result {
        Ok(Some(read)) => full_read_text(&read),
        Ok(None) => "NONE".to_string(),
        Err(error) => format!("ERR\t{error}"),
    }
}

fn mates(reads: &str, reference: &str, every: usize, out: &mut Out) {
    // The reads with a placed, far-away mate, every `every`-th of them
    let mut sampled = Vec::new();
    {
        let mut streamer = HtsFileStreamer::whole_file(reads, reference).unwrap();
        let mut num_far = 0;
        while let Ok(true) = streamer.try_reading_next_primary_alignment() {
            let current = streamer.current();
            let is_far = current.contig_id() != current.mate_contig_id()
                || (current.position() - current.mate_position()).abs() >= 1000;
            if current.contig_id() < 0 || current.mate_contig_id() < 0 || !is_far {
                continue;
            }
            if num_far % every == 0 {
                if let Ok(read) = streamer.decode_read() {
                    sampled.push(read);
                }
            }
            num_far += 1;
        }
    }
    writeln!(out, "SAMPLED\t{}", sampled.len()).unwrap();

    let mut plain = MateExtractor::new(reads, "", reference, false, None).unwrap();
    let mut caching = MateExtractor::new(reads, "", reference, true, None).unwrap();
    for read in &sampled {
        let mate_id = mate_id_of(read.r.read_id());
        let mate_start = i64::from(read.s.mate_pos);
        let window = GenomicRegion::new(read.s.mate_chrom_id, mate_start - 500, mate_start + 501);
        for (mode, extractor) in [("plain", &mut plain), ("caching", &mut caching)] {
            writeln!(
                out,
                "MATE\t{mode}\t{}\t{}\t{}",
                mate_id,
                region_text(&window),
                optional_read_text(extractor.extract_mate(&mate_id, &window))
            )
            .unwrap();
        }
    }

    // Seeking mode's batched recovery: mates within 2 kb of each other are fetched together
    let mut groups: Vec<MateRegionToRecover> = Vec::new();
    for read in &sampled {
        let mate_start = i64::from(read.s.mate_pos);
        let mate_region = GenomicRegion::new(
            read.s.mate_chrom_id,
            mate_start,
            mate_start + read.r.sequence().len() as i64,
        );
        let mate_id = mate_id_of(read.r.read_id());
        match groups
            .iter_mut()
            .find(|group| group.genomic_region.distance(&mate_region) < 2000)
        {
            Some(group) => {
                group.genomic_region = GenomicRegion::new(
                    group.genomic_region.contig_index,
                    group.genomic_region.start.min(mate_region.start),
                    group.genomic_region.end.max(mate_region.end),
                );
                group.mate_read_ids.insert(mate_id);
            }
            None => groups.push(MateRegionToRecover {
                genomic_region: mate_region,
                mate_read_ids: BTreeSet::from([mate_id]),
            }),
        }
    }
    let mut plain = MateExtractor::new(reads, "", reference, false, None).unwrap();
    let mut caching = MateExtractor::new(reads, "", reference, true, None).unwrap();
    for group in &groups {
        let region = region_text(&group.genomic_region);
        for (mode, extractor) in [("plain", &mut plain), ("caching", &mut caching)] {
            match extractor.extract_mates(group) {
                Ok(mut found) => {
                    // The cache hits come in id order here and in unordered_set order in C++
                    if mode == "caching" {
                        found.sort_by(|a, b| a.r.read_id().cmp(b.r.read_id()));
                    }
                    writeln!(out, "MATES\t{mode}\t{region}\t{}", found.len()).unwrap();
                    for read in &found {
                        writeln!(out, "M\t{}", full_read_text(read)).unwrap();
                    }
                }
                Err(error) => writeln!(out, "MATES\t{mode}\t{region}\tERR\t{error}").unwrap(),
            }
        }
    }

    // The prepass cache: the sampled reads in two shards by contig parity, merged, looked up by read id
    let mut shards = [MateCache::new(), MateCache::new()];
    for read in &sampled {
        let shard = &mut shards[(read.s.chrom_id % 2) as usize];
        if !shard.emplace(read).unwrap() {
            writeln!(out, "DUP\t{}", read.r.read_id()).unwrap();
        }
    }
    let frozen = Arc::new(MateCache::merge_shards(&mut shards));
    writeln!(out, "MERGED\t{}", frozen.len()).unwrap();
    let mut shared = MateExtractor::new(reads, "", reference, true, Some(frozen)).unwrap();
    for read in &sampled {
        let start = i64::from(read.s.pos);
        let window = GenomicRegion::new(read.s.chrom_id, start - 500, start + 501);
        writeln!(
            out,
            "SHARED\t{}",
            optional_read_text(shared.extract_mate(read.r.read_id(), &window))
        )
        .unwrap();
    }
}

fn bundles_text(bundles: &[AnalyzerBundle]) -> String {
    let mut text = String::new();
    for (index, bundle) in bundles.iter().enumerate() {
        if index > 0 {
            text.push(',');
        }
        let input_type = match bundle.input_type {
            AnalyzerInputType::ReadOnly => 'R',
            AnalyzerInputType::MateOnly => 'M',
            AnalyzerInputType::BothReads => 'B',
        };
        write!(text, "{}{input_type}", bundle.locus_index).unwrap();
    }
    if text.is_empty() {
        text.push('-');
    }
    text
}

/// An alignment as AnalyzerFinder sees it: contig, start, end
type Span = (i32, i64, i64);

fn span(read: &FullRead) -> Span {
    let start = i64::from(read.s.pos);
    (
        read.s.chrom_id,
        start,
        start + read.r.sequence().len() as i64,
    )
}

struct Finders {
    all_specs: Option<AnalyzerFinder>,
    descriptions: GenomeQueryCollection,
    subset: AnalyzerFinder,
}

impl Finders {
    fn new(catalog: &[LocusDescription], specs: Option<&[Option<LocusSpecification>]>) -> Self {
        let num_loci = catalog.len();
        Self {
            all_specs: specs.map(|specs| AnalyzerFinder::from_locus_specs(specs.iter().flatten())),
            descriptions: GenomeQueryCollection::new(catalog, 0, num_loci),
            subset: AnalyzerFinder::from_locus_descriptions(
                catalog,
                num_loci / 3,
                2 * num_loci / 3,
            ),
        }
    }

    /// The single-read and pair queries of every finder, and the mask lookups
    fn text(&self, read: Span, mate: Option<Span>) -> String {
        let mask = &self.descriptions.target_region_mask;
        let mut text = format!(
            "{}{}",
            u8::from(mask.query(read.0, read.1)),
            u8::from(mask.query(read.0, read.2))
        );
        let finders: Vec<&AnalyzerFinder> = self
            .all_specs
            .iter()
            .chain([&self.descriptions.analyzer_finder, &self.subset])
            .collect();
        for finder in finders {
            text.push('\t');
            text.push_str(&bundles_text(&finder.query(read.0, read.1, read.2)));
            if let Some(mate) = mate {
                text.push('|');
                text.push_str(&bundles_text(
                    &finder.query_pair(read.0, read.1, read.2, mate.0, mate.1, mate.2),
                ));
            }
        }
        text
    }
}

fn route(reads: &str, reference: &str, catalog_path: &str, out: &mut Out) {
    let (catalog, specs) = load_catalog(reads, reference, catalog_path, true, out);
    let finders = Finders::new(&catalog, Some(&specs));
    let mut seeker = HtsFileSeeker::new(reads, "", reference).unwrap();
    let mut extractor = MateExtractor::new(reads, "", reference, false, None).unwrap();

    // Loci numbered by position among the decoded ones, as in the all-loci finder
    for (spec_index, spec) in specs.iter().flatten().enumerate() {
        writeln!(out, "LOCUS\t{}", spec.locus_id()).unwrap();
        let seeking_finder = AnalyzerFinder::from_locus_specs([spec]);
        let mut pairs: BTreeMap<String, [Option<FullRead>; 2]> = BTreeMap::new();
        for region in spec.target_read_extraction_regions() {
            if seeker.set_region(region).is_err() {
                continue;
            }
            while let Ok(true) = seeker.try_seeking_to_next_primary_alignment() {
                let Ok(read) = seeker.decode_read() else {
                    continue;
                };
                if !read.s.is_paired {
                    continue;
                }
                let slot = usize::from(read.r.is_second_mate());
                let pair = pairs.entry(read.r.fragment_id().to_string()).or_default();
                if pair[slot].is_none() {
                    pair[slot] = Some(read);
                }
            }
        }
        for pair in pairs.values_mut() {
            let ((Some(read), None) | (None, Some(read))) = (&pair[0], &pair[1]) else {
                continue;
            };
            if read.s.mate_chrom_id < 0 {
                continue;
            }
            let mate_id = mate_id_of(read.r.read_id());
            let mate_start = i64::from(read.s.mate_pos);
            let window =
                GenomicRegion::new(read.s.mate_chrom_id, mate_start - 500, mate_start + 501);
            if let Ok(Some(mate)) = extractor.extract_mate(&mate_id, &window) {
                let slot = usize::from(mate.r.is_second_mate());
                pair[slot] = Some(mate);
            }
        }
        for (fragment_id, pair) in &pairs {
            let line =
                match pair {
                    [Some(first), Some(second)] => {
                        let (first, second) = (span(first), span(second));
                        format!(
                            "{}|{}\t{}\t{}",
                            bundles_text(&seeking_finder.query(first.0, first.1, first.2)),
                            bundles_text(&seeking_finder.query_pair(
                                first.0, first.1, first.2, second.0, second.1, second.2
                            )),
                            finders.text(first, Some(second)),
                            finders.text(second, Some(first))
                        )
                    }
                    [Some(read), None] | [None, Some(read)] => {
                        let read = span(read);
                        format!(
                            "{}\t{}",
                            bundles_text(&seeking_finder.query(read.0, read.1, read.2)),
                            finders.text(read, None)
                        )
                    }
                    [None, None] => unreachable!(),
                };
            writeln!(out, "P\t{spec_index}\t{fragment_id}\t{line}").unwrap();
        }
    }
}

fn route_random(
    reads: &str,
    reference: &str,
    catalog_path: &str,
    seed: u64,
    count: usize,
    with_specs: bool,
    out: &mut Out,
) {
    let (catalog, specs) = load_catalog(reads, reference, catalog_path, with_specs, out);
    let finders = Finders::new(&catalog, with_specs.then_some(specs.as_slice()));
    let num_contigs = ReferenceContigInfo::from_reads_header(reads)
        .unwrap()
        .num_contigs() as i64;
    let mut rng = Rng(seed);
    let num_loci = catalog.len() as i64;
    let random_span = |rng: &mut Rng| -> Span {
        let locus = &catalog[rng.integer(0, num_loci - 1) as usize];
        let length = rng.integer(30, 300);
        let window = locus.locus_and_flanks_end() - locus.locus_and_flanks_start();
        let start = locus.locus_and_flanks_start() + rng.integer(-300, window + 300);
        let contig = if rng.integer(0, 9) == 0 {
            rng.integer(-1, num_contigs) as i32
        } else {
            locus.locus_contig_index()
        };
        (contig, start, start + length)
    };
    for index in 0..count {
        let read = random_span(&mut rng);
        let mate = match rng.integer(0, 9) {
            0..=4 => {
                let start = read.1 + rng.integer(-1200, 1200);
                (read.0, start, start + rng.integer(30, 300))
            }
            5..=7 => random_span(&mut rng),
            _ => {
                let start = rng.integer(-10, 250_000_000);
                (
                    rng.integer(-1, num_contigs) as i32,
                    start,
                    start + rng.integer(0, 300),
                )
            }
        };
        writeln!(
            out,
            "Q\t{index}\t{}:{}-{}\t{}:{}-{}\t{}",
            read.0,
            read.1,
            read.2,
            mate.0,
            mate.1,
            mate.2,
            finders.text(read, Some(mate))
        )
        .unwrap();
    }
}

fn run(args: Vec<String>) {
    let mut out = BufWriter::new(std::io::stdout().lock());
    match args[0].as_str() {
        "stream" => stream(&args[1], &args[2], &mut out),
        "regions" => regions(&args[1], &args[2], &mut out),
        "seek" => seek(&args[1], &args[2], &args[3], &mut out),
        "mates" => mates(&args[1], &args[2], args[3].parse().unwrap(), &mut out),
        "route" => route(&args[1], &args[2], &args[3], &mut out),
        "route-random" => route_random(
            &args[1],
            &args[2],
            &args[3],
            args[4].parse().unwrap(),
            args[5].parse().unwrap(),
            args.get(6).is_some_and(|flag| flag == "specs"),
            &mut out,
        ),
        command => panic!("unknown command {command}"),
    }
    out.flush().unwrap();
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    // CRAM 3.1 decoding needs a large stack
    large_stack_thread()
        .spawn(move || run(args))
        .unwrap()
        .join()
        .unwrap();
}
