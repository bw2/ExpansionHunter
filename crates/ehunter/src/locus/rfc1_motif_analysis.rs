//! The RFC1 motif analysis: a CANVAS carrier/affected call for the RFC1 repeat from the motifs of the reads aligned to
//! its repeat node (port of `locus/{RFC1MotifAnalysis,RFC1MotifAnalysisUtil}.{hh,cpp}` and `locus/RFC1Status.hh`,
//! with C++ commit 44b3607's quality-window fix for reads shorter than the window).

use std::collections::{BTreeMap, BTreeSet};

use graphtools::GraphAlignment;

use crate::locus::alignment_buffer::AlignmentBuffer;
use crate::locus::locus_findings::LocusFindings;
use crate::locus::motif_composition::compute_canonical_rotation;
use crate::locus::variant_findings::RepeatFindings;
use crate::{Error, Result};

/// The RFC1 call (`RFC1CallType`, `locus/RFC1Status.hh:29-35`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rfc1CallType {
    Normal,
    PotentialCarrier,
    Carrier,
    Affected,
}

impl Rfc1CallType {
    /// The JSON label of the call (`label`, `locus/RFC1Status.hh:37-52`)
    pub fn label(self) -> &'static str {
        match self {
            Rfc1CallType::Normal => "normal",
            Rfc1CallType::PotentialCarrier => "potential carrier",
            Rfc1CallType::Carrier => "carrier",
            Rfc1CallType::Affected => "affected",
        }
    }
}

/// The RFC1 call with a description of what led to it (`RFC1Status`, `locus/RFC1Status.hh:54-58`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Rfc1Status {
    pub call: Rfc1CallType,
    pub description: String,
}

impl Rfc1Status {
    fn new(call: Rfc1CallType, description: &str) -> Self {
        Self {
            call,
            description: description.to_string(),
        }
    }
}

/// A read of the alignment buffer as the analysis uses it (`RFC1ReadAlignment`, `RFC1MotifAnalysisUtil.hh:46-51`).
#[derive(Debug, Clone)]
pub struct Rfc1ReadAlignment<'a> {
    pub read: &'a str,
    pub is_reversed: bool,
    pub read_alignment: &'a GraphAlignment,
}

/// Whether the alignment overlaps node 1, the repeat node (`testRepeatMotifOverlap`, `RFC1MotifAnalysisUtil.cpp:34-44`)
fn test_repeat_motif_overlap(read_align: &GraphAlignment) -> bool {
    (0..read_align.path().num_nodes()).any(|index| read_align.get_node_id_by_index(index) == 1)
}

/// The read (not the mate) of each buffered fragment, in fragment-id order, whose alignment overlaps the repeat node
/// (`extractRFC1ReadAlignments`, `RFC1MotifAnalysisUtil.cpp:46-69`).
pub fn extract_rfc1_read_alignments(
    alignment_buffer: &AlignmentBuffer,
) -> Vec<Rfc1ReadAlignment<'_>> {
    alignment_buffer
        .fragments()
        .values()
        .filter(|fragment| test_repeat_motif_overlap(&fragment.read_alignment))
        .map(|fragment| Rfc1ReadAlignment {
            read: &fragment.read_bases,
            is_reversed: !fragment.read_is_forward_strand,
            read_alignment: &fragment.read_alignment,
        })
        .collect()
}

/// The mean of the values, summed in order from 0.0 (`mean`, `RFC1MotifAnalysisUtil.hh:80-83`)
pub fn mean<T: Copy + Into<f64>>(values: &[T]) -> f64 {
    values.iter().fold(0.0, |sum, &value| sum + value.into()) / values.len() as f64
}

/// 1 for an upper-case (high-quality) base, 0 otherwise (`getBinaryQuals`, `RFC1MotifAnalysisUtil.cpp:126-134`)
pub fn get_binary_quals(read: &str) -> Vec<u8> {
    read.bytes()
        .map(|base| u8::from(base.is_ascii_uppercase()))
        .collect()
}

/// The lexicographically smallest rotation (`getMinRotation`, `RFC1MotifAnalysisUtil.cpp:136-149`)
pub fn get_min_rotation(motif: &str) -> String {
    String::from_utf8_lossy(&compute_canonical_rotation(motif.as_bytes())).into_owned()
}

/// The usable part of the read in alignment coordinates, as a closed interval: the run of high-quality bases from the
/// first sequencing cycle (the start of a forward read, the end of a reversed one), or None if that run is shorter
/// than 10 bases (`findUsableReadBaseRange` and `findLastUsableReadCycle`, `RFC1MotifAnalysisUtil.cpp:84-174`, with
/// 44b3607's length check). For binary qualities this equals C++'s scan for the first 10-base window that is not all
/// high quality.
pub fn find_usable_read_base_range(binary_quals: &[u8], is_reversed: bool) -> Option<(u32, u32)> {
    const QUAL_WIN_SIZE: u32 = 10;
    let is_high_quality = |qual: &&u8| **qual == 1;
    let usable_length = if is_reversed {
        binary_quals
            .iter()
            .rev()
            .take_while(is_high_quality)
            .count()
    } else {
        binary_quals.iter().take_while(is_high_quality).count()
    } as u32;
    if usable_length < QUAL_WIN_SIZE {
        return None;
    }
    if is_reversed {
        let read_size = binary_quals.len() as u32;
        Some((read_size - usable_length, read_size - 1))
    } else {
        Some((0, usable_length - 1))
    }
}

/// The number of node-1 (repeat unit) entries in the alignment's path (`getRepeatMotifSpan`,
/// `RFC1MotifAnalysis.cpp:47-58`)
fn get_repeat_motif_span(read_align: &GraphAlignment) -> u32 {
    (0..read_align.path().num_nodes())
        .filter(|&index| read_align.get_node_id_by_index(index) == 1)
        .count() as u32
}

/// The query bases aligned to each graph node, 0 for a node the read does not reach
/// (`getGraphNodeAlignmentLengths`, `RFC1MotifAnalysis.cpp:64-78`)
fn get_graph_node_alignment_lengths(read_align: &GraphAlignment) -> Vec<u32> {
    let mut node_lengths: Vec<u32> = Vec::new();
    for (index, alignment) in read_align.alignments().iter().enumerate() {
        let node = read_align.get_node_id_by_index(index) as usize;
        if node + 1 > node_lengths.len() {
            node_lengths.resize(node + 1, 0);
        }
        node_lengths[node] = node_lengths[node].wrapping_add(alignment.query_length());
    }
    node_lengths
}

/// The genotype's allele sizes in repeat units, shorter first (`getAlleleRepeatMotifCounts`,
/// `RFC1MotifAnalysis.cpp:82-94`); the caller makes sure there is a genotype.
fn get_allele_repeat_motif_counts(repeat_findings: &RepeatFindings) -> Vec<u32> {
    let genotype = repeat_findings
        .genotype
        .as_ref()
        .expect("the RFC1 motif analysis runs only for a repeat with a genotype");
    let mut counts = vec![genotype.short_allele_size_in_units() as u32];
    if genotype.num_alleles() == 2 {
        counts.push(genotype.long_allele_size_in_units() as u32);
    }
    counts
}

/// Every repeat motif of one read, as its minimal rotation, with the fraction of its bases that are high quality, in
/// the read's alignment orientation. `usable_base_range` is the closed usable part of the read, or None for all of it
/// (`getAllMotifsWithQualWeight`, `RFC1MotifAnalysis.cpp:112-181`).
fn get_all_motifs_with_qual_weight(
    alignment_data: &Rfc1ReadAlignment,
    binary_quals: &[u8],
    usable_base_range: Option<(u32, u32)>,
    expected_motif_size: u32,
) -> Vec<(String, f64)> {
    // A motif must be found at least this far from the edge of a read for it to be counted
    const MIN_DIST_FROM_READ_EDGE: u32 = 1;
    let read_length = binary_quals.len() as u32;
    // The first and last positions from which a repeat motif can be extracted (zero-indexed, closed); the unsigned
    // subtraction wraps for reads no longer than a motif, as in C++
    let repeat_extraction_range = (
        MIN_DIST_FROM_READ_EDGE,
        read_length.wrapping_sub(expected_motif_size + MIN_DIST_FROM_READ_EDGE),
    );
    let is_valid_motif_candidate = |read_pos: u32| {
        // Exclude motifs in low-quality regions of the read
        if let Some((first, last)) = usable_base_range {
            if read_pos < first || read_pos.wrapping_add(expected_motif_size).wrapping_sub(1) > last
            {
                return false;
            }
        }
        // Skip repeats occurring at the start or end of the read
        !(read_pos < repeat_extraction_range.0 || read_pos > repeat_extraction_range.1)
    };

    let read = alignment_data.read.to_ascii_uppercase();
    // The first and last usable positions of the repeat tract (zero-indexed, closed), in signed arithmetic: a read
    // that aligns almost entirely to the right flank gives an empty or negative range. The first and last repeat units
    // of the tract are not used.
    let mut repeat_tract_range = (0i32, read_length as i32 - 1);
    let node_alignment_lengths = get_graph_node_alignment_lengths(alignment_data.read_alignment);
    if !node_alignment_lengths.is_empty() && node_alignment_lengths[0] != 0 {
        repeat_tract_range.0 += node_alignment_lengths[0].wrapping_add(expected_motif_size) as i32;
    }
    if node_alignment_lengths.len() > 2 && node_alignment_lengths[2] != 0 {
        repeat_tract_range.1 -= node_alignment_lengths[2].wrapping_add(expected_motif_size) as i32;
    }

    let mut motif_data = Vec::new();
    let mut read_pos = repeat_tract_range.0;
    while read_pos <= repeat_tract_range.1 {
        if is_valid_motif_candidate(read_pos as u32) {
            let start = read_pos as usize;
            let end = start + expected_motif_size as usize;
            if let (Some(motif), Some(quals)) = (read.get(start..end), binary_quals.get(start..end))
            {
                motif_data.push((get_min_rotation(motif), mean(quals)));
            }
        }
        read_pos += expected_motif_size as i32;
    }
    motif_data
}

/// The number of times each fully high-quality motif is observed in the usable parts of the reads that span at least
/// `min_repeat_motif_span` repeat units (`getHighQMotifMap`, `RFC1MotifAnalysis.cpp:195-231`).
fn get_high_q_motif_map(
    read_alignments: &[Rfc1ReadAlignment],
    expected_motif_size: u32,
    min_repeat_motif_span: u32,
) -> BTreeMap<String, u32> {
    const MIN_MOTIF_QUAL_WEIGHT: f64 = 1.0;
    let mut high_q_motif_map: BTreeMap<String, u32> = BTreeMap::new();
    for alignment_data in read_alignments {
        if get_repeat_motif_span(alignment_data.read_alignment) < min_repeat_motif_span {
            continue;
        }
        let binary_quals = get_binary_quals(alignment_data.read);
        let Some(usable_base_range) =
            find_usable_read_base_range(&binary_quals, alignment_data.is_reversed)
        else {
            continue;
        };
        let motif_data = get_all_motifs_with_qual_weight(
            alignment_data,
            &binary_quals,
            Some(usable_base_range),
            expected_motif_size,
        );
        for (motif, weight) in motif_data {
            if weight >= MIN_MOTIF_QUAL_WEIGHT {
                *high_q_motif_map.entry(motif).or_default() += 1;
            }
        }
    }
    high_q_motif_map
}

/// The motifs with at least 2 high-quality observations (`gethighQMotifs`, `RFC1MotifAnalysis.cpp:271-291`)
fn get_high_q_motifs(
    read_alignments: &[Rfc1ReadAlignment],
    expected_motif_size: u32,
    min_repeat_motif_span: u32,
) -> BTreeSet<String> {
    const MIN_HIGH_Q_MOTIF_OBSERVATIONS: u32 = 2;
    get_high_q_motif_map(read_alignments, expected_motif_size, min_repeat_motif_span)
        .into_iter()
        .filter(|&(_, count)| count >= MIN_HIGH_Q_MOTIF_OBSERVATIONS)
        .map(|(motif, _)| motif)
        .collect()
}

/// The observations of one motif, of any base quality (`MotifObservations`, `RFC1MotifAnalysis.cpp:235-245`)
#[derive(Debug, Clone, Copy, Default)]
struct MotifObservations {
    count: u32,
    /// Quality-weighted count
    weighted_count: f64,
    /// Fraction of the quality-weighted count of all motifs
    weighted_frac: f64,
}

/// What the reads show about the qualifying motifs, those of [`get_high_q_motifs`] (`MotifAndPurityData`,
/// `RFC1MotifAnalysis.cpp:252-260`)
#[derive(Debug, Clone, Default)]
struct MotifAndPurityData {
    /// Every observation of each qualifying motif, whatever the quality of its bases
    motif_map: BTreeMap<String, MotifObservations>,
    /// The fraction of a read's observations of qualifying motifs that are of pathogenic ones, for each read with at
    /// least 5 observations of qualifying motifs and at least one of a pathogenic one
    pathogenic_motif_fraction_per_read: Vec<f64>,
}

/// Finds the qualifying motifs from the high-quality observations in the usable parts of the reads, then counts every
/// observation of those motifs in all parts of the reads, high-quality or not (`getMotifAndPurityData`,
/// `RFC1MotifAnalysis.cpp:323-381`). Both steps use only the reads that span at least `min_repeat_motif_span` repeat
/// units.
fn get_motif_and_purity_data(
    read_alignments: &[Rfc1ReadAlignment],
    expected_motif_size: u32,
    min_repeat_motif_span: u32,
    pathogenic_motifs: &[&str],
) -> MotifAndPurityData {
    // A read is counted in the purity list only with at least this many observations of qualifying motifs
    const MIN_PURITY_MOTIF_COUNTS_PER_READ: u32 = 5;
    let high_q_motifs =
        get_high_q_motifs(read_alignments, expected_motif_size, min_repeat_motif_span);

    let mut mp_data = MotifAndPurityData::default();
    for alignment_data in read_alignments {
        if get_repeat_motif_span(alignment_data.read_alignment) < min_repeat_motif_span {
            continue;
        }
        let binary_quals = get_binary_quals(alignment_data.read);
        let motif_data = get_all_motifs_with_qual_weight(
            alignment_data,
            &binary_quals,
            None,
            expected_motif_size,
        );

        // The read's observations of qualifying motifs, and those of them that are of pathogenic motifs
        // (`readMotifCount` and `getPathogenicMotifTotal`, `RFC1MotifAnalysis.cpp:299-312`)
        let mut read_motif_total = 0u32;
        let mut pathogenic_motif_total = 0u32;
        for (motif, motif_qual_weight) in motif_data {
            if high_q_motifs.contains(&motif) {
                read_motif_total += 1;
                if pathogenic_motifs.contains(&motif.as_str()) {
                    pathogenic_motif_total += 1;
                }
                let observations = mp_data.motif_map.entry(motif).or_default();
                observations.count += 1;
                observations.weighted_count += motif_qual_weight;
            }
        }

        // The C++ safeFrac's zero-denominator case cannot occur past this guard
        if read_motif_total >= MIN_PURITY_MOTIF_COUNTS_PER_READ && pathogenic_motif_total > 0 {
            mp_data
                .pathogenic_motif_fraction_per_read
                .push(f64::from(pathogenic_motif_total) / f64::from(read_motif_total));
        }
    }

    let total_weighted_count = mp_data.motif_map.values().fold(0.0, |total, observations| {
        total + observations.weighted_count
    });
    for observations in mp_data.motif_map.values_mut() {
        observations.weighted_frac = observations.weighted_count / total_weighted_count;
    }
    mp_data
}

/// The reads that align to both flanks and the repeat with at least 10 bases on each flank, at least 70% of them high
/// quality over the 20 flank bases next to the repeat (`countSpanningReads`, `RFC1MotifAnalysis.cpp:390-452`).
fn count_spanning_reads(read_alignments: &[Rfc1ReadAlignment]) -> u32 {
    const MIN_FLANK_LENGTH: i32 = 10;
    const MIN_FLANK_HIGH_Q_BASE_FRACTION: f64 = 0.7;
    let mut num_spanning_reads = 0u32;
    for alignment_data in read_alignments {
        let node_alignment_lengths =
            get_graph_node_alignment_lengths(alignment_data.read_alignment);
        // Require that the read aligns to both flanks and the repeat
        if node_alignment_lengths.len() < 3 || node_alignment_lengths.contains(&0) {
            continue;
        }
        let binary_quals = get_binary_quals(alignment_data.read);
        let is_bad_flank = |cstart: i32, cstop: i32| {
            let span = cstop - cstart;
            if span < MIN_FLANK_LENGTH {
                return true;
            }
            mean(&binary_quals[cstart as usize..(cstart + span) as usize])
                < MIN_FLANK_HIGH_Q_BASE_FRACTION
        };
        // Left flank quality
        let cstop = node_alignment_lengths[0] as i32;
        let cstart = 0.max(cstop - MIN_FLANK_LENGTH * 2);
        if is_bad_flank(cstart, cstop) {
            continue;
        }
        // Right flank quality
        let cstart = node_alignment_lengths[0].wrapping_add(node_alignment_lengths[1]) as i32;
        let read_length = binary_quals.len() as i32;
        let cstop = read_length.min(cstart + MIN_FLANK_LENGTH * 2);
        if is_bad_flank(cstart, cstop) {
            continue;
        }
        num_spanning_reads += 1;
    }
    num_spanning_reads
}

/// The motif data of the reads that span at least the shorter allele (up to 13) plus 2 repeat units, which tries to
/// leave out the spanning reads (`getMotifAndPurityDataNoSpan`, `RFC1MotifAnalysis.cpp:462-482`)
fn get_motif_and_purity_data_no_span(
    read_alignments: &[Rfc1ReadAlignment],
    allele_repeat_motif_counts: &[u32],
    expected_motif_size: u32,
    pathogenic_motifs: &[&str],
) -> MotifAndPurityData {
    const PREDEFINED_SHORT_REPEAT_MOTIF_COUNT: u32 = 13;
    let min_allele_repeat_motif_count = *allele_repeat_motif_counts
        .iter()
        .min()
        .expect("a genotype has at least one allele");
    let min_repeat_motif_span =
        min_allele_repeat_motif_count.min(PREDEFINED_SHORT_REPEAT_MOTIF_COUNT) + 2;
    get_motif_and_purity_data(
        read_alignments,
        expected_motif_size,
        min_repeat_motif_span,
        pathogenic_motifs,
    )
}

/// The allele size from which an allele counts as expanded: the read length in repeat units
/// (`getMinExpansionRepeatMotifCount`, `RFC1MotifAnalysis.cpp:486-489`, an unsigned division)
fn get_min_expansion_repeat_motif_count(read_length: i32, expected_motif_size: u32) -> u32 {
    (read_length as u32) / expected_motif_size
}

/// `getTotalMotifCount` (`RFC1MotifAnalysis.cpp:493-501`)
fn get_total_motif_count(motif_map: &BTreeMap<String, MotifObservations>) -> u32 {
    motif_map.values().fold(0u32, |total, observations| {
        total.wrapping_add(observations.count)
    })
}

/// The summed weighted fraction of the pathogenic motifs (`getPathogenicMotifFraction`, `RFC1MotifAnalysis.cpp:508-520`)
fn get_pathogenic_motif_fraction(
    motif_map: &BTreeMap<String, MotifObservations>,
    pathogenic_motifs: &[&str],
) -> f64 {
    pathogenic_motifs
        .iter()
        .filter_map(|motif| motif_map.get(*motif))
        .fold(0.0, |total, observations| {
            total + observations.weighted_frac
        })
}

/// For a sample with two expansions, whether it is likely a carrier (one pathogenic and one benign expansion): more
/// than one read with a pathogenic fraction of at least 0.7, among at least a fifth of the depth's worth of reads
/// (`isExpandedCarrier`, `RFC1MotifAnalysis.cpp:532-562`)
fn is_expanded_carrier(
    motif_map: &BTreeMap<String, MotifObservations>,
    pathogenic_motif_fraction_per_read: &[f64],
    average_depth: f64,
) -> bool {
    if motif_map.len() < 2 {
        return false;
    }
    // C++ converts the double to unsigned, which on arm64 saturates as `as` does
    let min_read_count = (average_depth * 0.2).round() as u32;
    if (pathogenic_motif_fraction_per_read.len() as u64) < u64::from(min_read_count) {
        return false;
    }
    let num_pathogenic_reads = pathogenic_motif_fraction_per_read
        .iter()
        .filter(|&&fraction| fraction >= 0.7)
        .count();
    num_pathogenic_reads > 1
}

/// The call (`getRFC1Status`, `RFC1MotifAnalysis.cpp:580-675`). The C++ `std::logic_error` for an impossible expansion
/// count is an error here.
#[allow(clippy::too_many_arguments)]
fn get_rfc1_status(
    allele_repeat_motif_counts: &[u32],
    mp_data: &MotifAndPurityData,
    mp_data_no_span: &MotifAndPurityData,
    num_spanning_reads: u32,
    expected_motif_size: u32,
    pathogenic_motifs: &[&str],
    read_length: i32,
    average_depth: f64,
) -> Result<Rfc1Status> {
    // The highest count of spanning reads that can still be interpreted as a sample with two expanded alleles
    const MAX_SPANNING_READS_FOR_EXPANSION2: u32 = 1;
    debug_assert!(average_depth >= 0.0);
    // C++ `static_cast<unsigned>(averageDepth)`, which on arm64 saturates as `as` does
    let min_no_span_total_motif_count = average_depth as u32;

    // Any allele that extends at least to the read length is counted as expanded
    let min_expansion_count =
        get_min_expansion_repeat_motif_count(read_length, expected_motif_size);
    let mut expansion_count = allele_repeat_motif_counts
        .iter()
        .filter(|&&count| count >= min_expansion_count)
        .count() as u32;

    // With GC bias or low coverage, the reads can rescue an expansion that the genotype missed
    if expansion_count == 0
        && get_total_motif_count(&mp_data_no_span.motif_map) >= min_no_span_total_motif_count
    {
        expansion_count += 1;
    }
    if expansion_count == 1 && num_spanning_reads <= MAX_SPANNING_READS_FOR_EXPANSION2 {
        expansion_count += 1;
    }

    use Rfc1CallType::{Affected, Carrier, Normal, PotentialCarrier};
    let status = match expansion_count {
        0 => Rfc1Status::new(Normal, "no expanded allele"),
        1 => {
            if mp_data_no_span.motif_map.is_empty() {
                return Ok(Rfc1Status::new(
                    Normal,
                    "expanded allele may exist but not observed",
                ));
            }
            if get_pathogenic_motif_fraction(&mp_data_no_span.motif_map, pathogenic_motifs) >= 0.8 {
                Rfc1Status::new(
                    Carrier,
                    "1 expanded pathogenic allele, 1 short reference allele",
                )
            } else {
                Rfc1Status::new(Normal, "1 expanded benign allele, 1 short reference allele")
            }
        }
        2 => {
            if mp_data.motif_map.is_empty() {
                return Ok(Rfc1Status::new(
                    Normal,
                    "2 expanded alleles may exist but not observed",
                ));
            }
            let pathogenic_motif_fraction =
                get_pathogenic_motif_fraction(&mp_data.motif_map, pathogenic_motifs);
            if pathogenic_motif_fraction >= 0.8 {
                Rfc1Status::new(Affected, "2 expanded pathogenic alleles")
            } else if is_expanded_carrier(
                &mp_data.motif_map,
                &mp_data.pathogenic_motif_fraction_per_read,
                average_depth,
            ) {
                Rfc1Status::new(
                    Carrier,
                    "1 expanded pathogenic allele, 1 expanded benign allele",
                )
            } else if pathogenic_motif_fraction >= 0.3 {
                Rfc1Status::new(
                    PotentialCarrier,
                    "2 expanded alleles with >30% pathogenic kmers",
                )
            } else {
                Rfc1Status::new(Normal, "2 expanded alleles (possibly reference)")
            }
        }
        _ => {
            return Err(Error::msg(format!(
                "Illegal expansion count: {expansion_count}"
            )))
        }
    };
    Ok(status)
}

/// Sets the RFC1 status of the locus's repeat from the reads of the alignment buffer, its genotype, and the locus's
/// depth and read length (`runRFC1MotifAnalysis`, `RFC1MotifAnalysis.cpp:679-722`). The locus has one variant, a
/// repeat with a genotype (the caller checks the genotype).
pub fn run_rfc1_motif_analysis(
    alignment_buffer: &AlignmentBuffer,
    locus_findings: &mut LocusFindings,
) -> Result<()> {
    const EXPECTED_MOTIF_SIZE: u32 = 5;
    const PATHOGENIC_MOTIFS: [&str; 2] = ["AAGGG", "ACAGG"];
    debug_assert_eq!(locus_findings.findings_for_each_variant.len(), 1);

    let average_depth = locus_findings.stats.depth();
    let read_length = locus_findings.stats.mean_read_length();
    let repeat_findings = locus_findings
        .findings_for_each_variant
        .values_mut()
        .next()
        .and_then(|findings| findings.as_repeat_mut())
        .ok_or_else(|| Error::msg("The RFC1 motif analysis needs a repeat variant"))?;

    let read_alignments = extract_rfc1_read_alignments(alignment_buffer);
    // The motif data of every read (including spanning reads)
    const STANDARD_MIN_REPEAT_MOTIF_SPAN: u32 = 0;
    let mp_data = get_motif_and_purity_data(
        &read_alignments,
        EXPECTED_MOTIF_SIZE,
        STANDARD_MIN_REPEAT_MOTIF_SPAN,
        &PATHOGENIC_MOTIFS,
    );
    // The motif data without the spanning reads, as far as they can be left out
    let allele_repeat_motif_counts = get_allele_repeat_motif_counts(repeat_findings);
    let mp_data_no_span = get_motif_and_purity_data_no_span(
        &read_alignments,
        &allele_repeat_motif_counts,
        EXPECTED_MOTIF_SIZE,
        &PATHOGENIC_MOTIFS,
    );
    let num_spanning_reads = count_spanning_reads(&read_alignments);
    let rfc1_status = get_rfc1_status(
        &allele_repeat_motif_counts,
        &mp_data,
        &mp_data_no_span,
        num_spanning_reads,
        EXPECTED_MOTIF_SIZE,
        &PATHOGENIC_MOTIFS,
        read_length,
        average_depth,
    )?;
    repeat_findings.rfc1_status = Some(rfc1_status);
    Ok(())
}

#[cfg(test)]
mod tests {
    //! `tests/RFC1MotifAnalysisUtilTest.cpp`

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::locus::alignment_buffer::AlignedFragment;
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
    use graphtools::Graph;

    #[test]
    fn mean_test() {
        let x = [10.0, 3.0, 4.0, 5.0, 10.0];
        assert_eq!(4.0, mean(&x[1..x.len() - 1]));
    }

    #[test]
    fn min_rotation_test() {
        assert_eq!("AAGGC", get_min_rotation("GGCAA"));
        assert_eq!("GGGGT", get_min_rotation("GGGGT"));
    }

    // Regression: glibc's isupper returns 256 for true, which truncated to 0 and made every base low quality on Linux
    #[test]
    fn get_binary_quals_uppercase_is_one_lowercase_is_zero() {
        assert_eq!(vec![1, 0, 1, 0, 1, 1, 0, 0], get_binary_quals("AaCcGTgt"));
        assert!(get_binary_quals("").is_empty());
    }

    #[test]
    fn find_usable_base_range_test() {
        // Forward orientation
        let mut binary_quals = vec![1u8; 15];
        assert_eq!(
            Some((0, 14)),
            find_usable_read_base_range(&binary_quals, false)
        );
        binary_quals[13] = 0;
        assert_eq!(
            Some((0, 12)),
            find_usable_read_base_range(&binary_quals, false)
        );
        binary_quals[1] = 0;
        assert_eq!(None, find_usable_read_base_range(&binary_quals, false));

        // Reverse orientation
        let mut binary_quals = vec![1u8; 15];
        assert_eq!(
            Some((0, 14)),
            find_usable_read_base_range(&binary_quals, true)
        );
        binary_quals[1] = 0;
        assert_eq!(
            Some((2, 14)),
            find_usable_read_base_range(&binary_quals, true)
        );
        binary_quals[14] = 0;
        assert_eq!(None, find_usable_read_base_range(&binary_quals, true));
        // The input is not altered
        assert_eq!(0, binary_quals[1]);
    }

    // 44b3607
    #[test]
    fn find_usable_base_range_read_shorter_than_quality_window_returns_none() {
        // A read shorter than the 10-base quality window has no high-quality window in either orientation
        for read_size in [0, 1, 9] {
            let binary_quals = vec![1u8; read_size];
            assert_eq!(
                None,
                find_usable_read_base_range(&binary_quals, false),
                "{read_size}"
            );
            assert_eq!(
                None,
                find_usable_read_base_range(&binary_quals, true),
                "{read_size}"
            );
        }
        // A read exactly one window long is usable end to end
        let binary_quals = vec![1u8; 10];
        assert_eq!(
            Some((0, 9)),
            find_usable_read_base_range(&binary_quals, false)
        );
        assert_eq!(
            Some((0, 9)),
            find_usable_read_base_range(&binary_quals, true)
        );
    }

    // The extractRFC1ReadAlignments tests use a graph with regex "TAAT(CCG)*CCTT": node 0 is the left flank "TAAT",
    // node 1 the repeat unit "CCG" and node 2 the right flank "CCTT"

    fn make_graph() -> Graph {
        region_graph("TAAT(CCG)*CCTT")
    }

    #[allow(clippy::too_many_arguments)]
    fn fragment(
        graph: &Graph,
        fragment_id: &str,
        read_bases: &str,
        read_cigar: &str,
        read_is_forward_strand: bool,
        mate_bases: &str,
        mate_cigar: &str,
        mate_is_forward_strand: bool,
    ) -> AlignedFragment {
        AlignedFragment {
            fragment_id: fragment_id.to_string(),
            read_bases: read_bases.to_string(),
            read_alignment: decode_graph_alignment(0, read_cigar, graph).unwrap(),
            read_is_forward_strand,
            mate_bases: mate_bases.to_string(),
            mate_alignment: decode_graph_alignment(0, mate_cigar, graph).unwrap(),
            mate_is_forward_strand,
            is_offtarget_irr_pair: false,
        }
    }

    #[test]
    fn extract_rfc1_read_alignments_empty_buffer_returns_empty() {
        let buffer = AlignmentBuffer::default();
        assert!(extract_rfc1_read_alignments(&buffer).is_empty());
    }

    #[test]
    fn extract_rfc1_read_alignments_single_fragment_overlapping_node1_returns_one_alignment() {
        let graph = make_graph();
        let mut buffer = AlignmentBuffer::default();
        buffer.insert_fragment(fragment(
            &graph,
            "frag1",
            "TAATCCGCCG",
            "0[4M]1[3M]1[3M]",
            true,
            "CCGCCTT",
            "1[3M]2[4M]",
            false,
        ));
        let result = extract_rfc1_read_alignments(&buffer);
        assert_eq!(1, result.len());
        assert_eq!("TAATCCGCCG", result[0].read);
        // is_reversed = !read_is_forward_strand
        assert!(!result[0].is_reversed);
    }

    #[test]
    fn extract_rfc1_read_alignments_neither_read_nor_mate_overlaps_node1_returns_empty() {
        let graph = make_graph();
        let mut buffer = AlignmentBuffer::default();
        buffer.insert_fragment(fragment(
            &graph, "frag1", "TAAT", "0[4M]", true, "CCTT", "2[4M]", false,
        ));
        assert!(extract_rfc1_read_alignments(&buffer).is_empty());
    }

    #[test]
    fn extract_rfc1_read_alignments_only_mate_overlaps_node1_returns_empty() {
        let graph = make_graph();
        let mut buffer = AlignmentBuffer::default();
        buffer.insert_fragment(fragment(
            &graph,
            "frag1",
            "TAAT",
            "0[4M]",
            true,
            "CCGCCTT",
            "1[3M]2[4M]",
            false,
        ));
        // Only the read is extracted, not the mate
        assert!(extract_rfc1_read_alignments(&buffer).is_empty());
    }

    #[test]
    fn extract_rfc1_read_alignments_multiple_fragments_only_overlapping_returned() {
        let graph = make_graph();
        let mut buffer = AlignmentBuffer::default();
        buffer.insert_fragment(fragment(
            &graph,
            "frag1",
            "TAATCCG",
            "0[4M]1[3M]",
            true,
            "CCTT",
            "2[4M]",
            false,
        ));
        buffer.insert_fragment(fragment(
            &graph,
            "frag2",
            "TAAT",
            "0[4M]",
            false,
            "CCGCCTT",
            "1[3M]2[4M]",
            true,
        ));
        buffer.insert_fragment(fragment(
            &graph,
            "frag3",
            "CCGCCGCCTT",
            "1[3M]1[3M]2[4M]",
            false,
            "TAAT",
            "0[4M]",
            true,
        ));
        let result = extract_rfc1_read_alignments(&buffer);
        assert_eq!(2, result.len());
        // Ordered by fragment id
        assert_eq!("TAATCCG", result[0].read);
        assert_eq!("CCGCCGCCTT", result[1].read);
    }

    #[test]
    fn extract_rfc1_read_alignments_is_reversed_set_correctly() {
        let graph = make_graph();
        let mut buffer = AlignmentBuffer::default();
        buffer.insert_fragment(fragment(
            &graph,
            "fragA",
            "TAATCCG",
            "0[4M]1[3M]",
            true,
            "CCTT",
            "2[4M]",
            false,
        ));
        buffer.insert_fragment(fragment(
            &graph,
            "fragB",
            "CCGCCTT",
            "1[3M]2[4M]",
            false,
            "TAAT",
            "0[4M]",
            true,
        ));
        let result = extract_rfc1_read_alignments(&buffer);
        assert_eq!(2, result.len());
        assert_eq!("TAATCCG", result[0].read);
        assert!(!result[0].is_reversed);
        assert_eq!("CCGCCTT", result[1].read);
        assert!(result[1].is_reversed);
    }

    // Rust-only tests

    #[test]
    fn calls_follow_the_expansion_count_and_the_pathogenic_fraction() {
        let mut motif_map = BTreeMap::new();
        motif_map.insert(
            "AAGGG".to_string(),
            MotifObservations {
                count: 40,
                weighted_count: 40.0,
                weighted_frac: 0.9,
            },
        );
        let pathogenic = MotifAndPurityData {
            motif_map,
            pathogenic_motif_fraction_per_read: Vec::new(),
        };
        let empty = MotifAndPurityData::default();
        let status = |alleles: &[u32], mp_data: &MotifAndPurityData, spanning: u32| {
            get_rfc1_status(
                alleles,
                mp_data,
                mp_data,
                spanning,
                5,
                &["AAGGG", "ACAGG"],
                150,
                30.0,
            )
            .unwrap()
        };
        // 150 bp reads: an allele of 30 units or more is expanded
        assert_eq!(status(&[11, 11], &empty, 5).call, Rfc1CallType::Normal);
        assert_eq!(
            status(&[11, 11], &empty, 5).description,
            "no expanded allele"
        );
        assert_eq!(
            status(&[11, 200], &pathogenic, 5).call,
            Rfc1CallType::Carrier
        );
        // One expansion and at most one spanning read count as two expansions
        assert_eq!(
            status(&[11, 200], &pathogenic, 1).call,
            Rfc1CallType::Affected
        );
        assert_eq!(
            status(&[100, 200], &pathogenic, 5).call,
            Rfc1CallType::Affected
        );
        assert_eq!(
            status(&[100, 200], &empty, 5).description,
            "2 expanded alleles may exist but not observed"
        );
        assert_eq!(Rfc1CallType::PotentialCarrier.label(), "potential carrier");
    }
}
