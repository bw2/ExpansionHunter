//! Consensus sequences of repeat alleles, built from the reads REViewer places on one haplotype alone (port of
//! `reviewer/ConsensusSequence.{hh,cpp}`). The per-position votes and the per-allele consensus are also used by the
//! optimized-streaming quick genotyper.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::ops::Range;

use graphtools::graphutils::sequence_operations::expand_reference_symbol;
use graphtools::{Graph, NodeId, OperationType, Path};

use crate::locus::longest_pure_segments::InterruptingIndel;
use crate::reviewer::aligns::{
    aligns_to_single_path, Frag, FragAssignment, FragById, FragPathAlign, FragPathAlignsById,
    ReadPathAlign, ReadWithAlign,
};
use crate::Result;

/// Index of a base in the vote arrays: A 0, C 1, G 2, T 3 (either case), or `None`
/// (`reviewer/ConsensusSequence.cpp:24-45`).
fn base_to_index(base: u8) -> Option<usize> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// `reviewer/ConsensusSequence.cpp:47-64`
const INDEX_TO_BASE: [u8; 4] = [b'A', b'C', b'G', b'T'];

/// The vote weight of every read base in the repeat: the accuracy of a Q20 base, since reads keep no base qualities,
/// only each base's case
const DEFAULT_QUALITY_WEIGHT: f64 = 0.99;

/// Quality-weighted base counts at a single position (`reviewer/ConsensusSequence.hh:36-57`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PositionVotes {
    /// A 0, C 1, G 2, T 3
    pub weights: [f64; 4],
    /// Raw counts per base: A 0, C 1, G 2, T 3
    pub counts: [i32; 4],
    /// Number of reads covering this position
    pub coverage: i32,
}

impl PositionVotes {
    /// Adds a vote for a base with the given quality weight; any base other than A, C, G or T (either case) is
    /// ignored (`reviewer/ConsensusSequence.cpp:193-202`).
    pub fn add_vote(&mut self, base: u8, quality_weight: f64) {
        if let Some(index) = base_to_index(base) {
            self.weights[index] += quality_weight;
            self.counts[index] += 1;
            self.coverage += 1;
        }
    }

    /// The base with the largest weight; ties go to the first of A, C, G, T
    /// (`reviewer/ConsensusSequence.cpp:204-224, 226-247`).
    fn consensus_index(&self) -> usize {
        let mut best_index = 0;
        let mut best_weight = self.weights[0];
        for index in 1..4 {
            if self.weights[index] > best_weight {
                best_weight = self.weights[index];
                best_index = index;
            }
        }
        best_index
    }

    /// The most-voted base (A, C, G or T), or N without votes (`reviewer/ConsensusSequence.cpp:204-224`).
    pub fn consensus_base(&self) -> u8 {
        if self.coverage == 0 {
            b'N'
        } else {
            INDEX_TO_BASE[self.consensus_index()]
        }
    }

    /// The number of reads supporting the consensus base (`reviewer/ConsensusSequence.cpp:226-247`).
    pub fn consensus_base_count(&self) -> i32 {
        if self.coverage == 0 {
            0
        } else {
            self.counts[self.consensus_index()]
        }
    }

    /// The sum of all quality weights (`reviewer/ConsensusSequence.cpp:249`).
    pub fn total_weight(&self) -> f64 {
        self.weights[0] + self.weights[1] + self.weights[2] + self.weights[3]
    }

    /// Whether any vote has been recorded (`reviewer/ConsensusSequence.hh:56`).
    pub fn has_votes(&self) -> bool {
        self.coverage > 0
    }
}

/// The first and last repeat positions at which a read (or mate) has a base, with the interrupting indels it carries
/// (see [`RepeatAlignedBases::interrupting_indels`]) (`reviewer/ConsensusSequence.hh:66-74`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ReadExtent {
    /// -1 for a read that reaches into the left flank, and `last_pos` is the repeat length for one that reaches into
    /// the right flank (not in C++)
    pub first_pos: i32,
    pub last_pos: i32,
    pub interrupting_indels: Vec<InterruptingIndel>,
}

/// Consensus sequence for one allele (`reviewer/ConsensusSequence.hh:59-93`). Its `Display` form is the consensus
/// sequence (`toString`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct AlleleConsensus {
    /// Length in base pairs
    pub repeat_length: i32,
    pub positions: Vec<Option<PositionVotes>>,
    /// In REViewer's consensus, the number of anchor fragments (not reads) with at least one mate that has bases in the
    /// repeat; in the optimized-streaming quick genotyper's, the number of spanning tracts it was built from
    pub anchor_read_count: i32,
    pub read_extents: Vec<ReadExtent>,
}

impl AlleleConsensus {
    /// The votes at each position that has any
    fn voted_positions(&self) -> impl Iterator<Item = Option<&PositionVotes>> {
        self.positions
            .iter()
            .map(|position| position.as_ref().filter(|votes| votes.has_votes()))
    }

    /// Returns, in sorted order, the interrupting indels supported by at least `min_reads` reads and by more than half
    /// of the reads informative about the indel: those carrying it, and those without it that have bases at both
    /// leftmost_pos - 1 and rightmost_pos or beyond (a read with a different indel there still spans the interval).
    /// Intervals with the same deleted length that share a placement (a start position in
    /// [leftmost_pos, rightmost_start()]) count as one indel spanning their union
    /// (`reviewer/ConsensusSequence.cpp:293-361`).
    pub fn find_interrupting_indels(&self, min_reads: i32) -> Vec<InterruptingIndel> {
        let mut candidates: Vec<InterruptingIndel> = self
            .read_extents
            .iter()
            .flat_map(|read| read.interrupting_indels.iter().copied())
            .collect();
        candidates.sort_unstable_by_key(|indel| {
            (
                indel.deleted_length,
                indel.leftmost_pos,
                indel.rightmost_pos,
            )
        });
        let mut merged_indels: Vec<InterruptingIndel> = Vec::new();
        for indel in candidates {
            match merged_indels.last_mut() {
                Some(previous)
                    if previous.deleted_length == indel.deleted_length
                        && indel.leftmost_pos <= previous.rightmost_start() =>
                {
                    previous.rightmost_pos = previous.rightmost_pos.max(indel.rightmost_pos);
                }
                _ => merged_indels.push(indel),
            }
        }

        let mut result: Vec<InterruptingIndel> = merged_indels
            .into_iter()
            .filter(|merged| {
                let mut reads_with_indel = 0;
                let mut reads_without_indel = 0;
                for read in &self.read_extents {
                    let has_indel = read.interrupting_indels.iter().any(|indel| {
                        indel.deleted_length == merged.deleted_length
                            && indel.leftmost_pos >= merged.leftmost_pos
                            && indel.rightmost_pos <= merged.rightmost_pos
                    });
                    // A read without the indel tells that the allele lacks it only if it reaches both sides of every
                    // place the indel can sit, from leftmost_pos - 1 to rightmost_pos
                    if has_indel {
                        reads_with_indel += 1;
                    } else if read.first_pos < merged.leftmost_pos
                        && read.last_pos >= merged.rightmost_pos
                    {
                        reads_without_indel += 1;
                    }
                }
                reads_with_indel >= min_reads && reads_with_indel > reads_without_indel
            })
            .collect();
        result.sort_unstable();
        result
    }

    /// A digit per position giving the number of reads that agree with the consensus base there (not the total
    /// coverage), capped at 9; '0' for a position without votes (`reviewer/ConsensusSequence.cpp:271-291`).
    pub fn to_read_support_string(&self) -> String {
        self.voted_positions()
            .map(|votes| match votes {
                Some(votes) => char::from(b'0' + votes.consensus_base_count().min(9) as u8),
                None => '0',
            })
            .collect()
    }

    /// The number of positions with votes (`reviewer/ConsensusSequence.cpp:363-374`).
    pub fn known_positions(&self) -> i32 {
        self.voted_positions().filter(Option::is_some).count() as i32
    }
}

impl fmt::Display for AlleleConsensus {
    /// The consensus sequence, with 'N' at positions without votes (`reviewer/ConsensusSequence.cpp:251-269`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let sequence: String = self
            .voted_positions()
            .map(|votes| char::from(votes.map_or(b'N', PositionVotes::consensus_base)))
            .collect();
        f.write_str(&sequence)
    }
}

/// The consensus of each allele of the top diplotype (`reviewer/ConsensusSequence.hh:102-108`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ConsensusResult {
    /// One per allele
    pub allele_consensuses: Vec<AlleleConsensus>,
    pub total_anchors: i32,
    pub total_fragments: i32,
}

/// The bases of a read that align to the repeat region of a haplotype path (`reviewer/ConsensusSequence.hh:110-121`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RepeatAlignedBases {
    /// The read's bases that align to the repeat; empty when none does
    pub sequence: Vec<u8>,
    /// The repeat position of each base (so that deletions keep the positions after them in place)
    pub repeat_positions: Vec<i32>,
    /// The equivalence intervals of the insertions strictly inside the repeat and of the deletions, except those that
    /// can reach both edges of the repeat, whose length is not a whole number of repeat units
    pub interrupting_indels: Vec<InterruptingIndel>,
    /// The read's bases from its first to its last base that aligns to the repeat, with the inserted ones
    pub tract: Vec<u8>,
    pub reaches_into_left_flank: bool,
    pub reaches_into_right_flank: bool,
}

/// Whether a node is a repeat node (it has a self-loop)
fn is_repeat_node(graph: &Graph, node_id: NodeId) -> bool {
    graph.has_edge(node_id, node_id)
}

/// The nodes of the repeat region: from the first repeat node of the graph to the last one, with the nodes between them
/// (e.g. the CAACAG between HTT's two repeats). Empty without repeat nodes.
fn repeat_region_nodes(graph: &Graph) -> Range<NodeId> {
    let mut nodes = 0..graph.num_nodes() as NodeId;
    let Some(first) = nodes.find(|&node_id| is_repeat_node(graph, node_id)) else {
        return 0..0;
    };
    let last = nodes.rfind(|&node_id| is_repeat_node(graph, node_id));
    first..last.unwrap_or(first) + 1
}

/// The length in bases of the repeat region of a haplotype path: from its first repeat to its last one, with the bases
/// between them; 0 without repeats (`computeRepeatRegionLength`, `reviewer/ConsensusSequence.cpp:376-392`, which counts
/// only the repeats).
pub fn compute_repeat_region_length(graph: &Graph, haplotype_path: &Path) -> i32 {
    let region_nodes = repeat_region_nodes(graph);
    haplotype_path
        .node_ids()
        .iter()
        .filter(|node_id| region_nodes.contains(node_id))
        .map(|&node_id| graph.node_seq(node_id).len() as i32)
        .sum()
}

/// The allele a fragment is an anchor of: the haplotype path that all its alignments lie on, the criterion of the
/// visualization's opacity. `None` for a fragment that is ambiguous or has no alignment (`classifyAsAnchor`,
/// `reviewer/ConsensusSequence.cpp:427-451`).
pub fn classify_as_anchor(frag_path_aligns: &[FragPathAlign]) -> Option<usize> {
    aligns_to_single_path(frag_path_aligns).then(|| frag_path_aligns[0].read_align.path_index)
}

/// An insertion or deletion inside the repeat whose length is not a whole number of repeat units, as the aligner
/// placed it (`PlacedIndel`, `reviewer/ConsensusSequence.cpp:499-505`)
struct PlacedIndel {
    /// Repeat position of the first deleted base, or of the base the inserted bases sit before
    start: i32,
    length: i32,
    is_deletion: bool,
    query_pos_of_inserted_bases: i32,
}

/// Consecutive deletions in repeat nodes, coalesced across adjacent nodes before their length is checked against the
/// motif length; a start below 0 means none (`reviewer/ConsensusSequence.cpp:508-529`)
struct PendingDeletion {
    start: i32,
    length: i32,
    motif_length: i32,
}

impl PendingDeletion {
    const NONE: Self = Self {
        start: -1,
        length: 0,
        motif_length: 0,
    };

    /// Records the pending deletion if its length is not a whole number of repeat units and it lies in the repeat
    fn flush(&mut self, repeat_length: i32, placed_indels: &mut Vec<PlacedIndel>) {
        if self.start < 0 {
            return;
        }
        let deletion = std::mem::replace(self, Self::NONE);
        if deletion.motif_length > 0
            && deletion.length % deletion.motif_length != 0
            && deletion.start >= 0
            && deletion.start + deletion.length <= repeat_length
        {
            placed_indels.push(PlacedIndel {
                start: deletion.start,
                length: deletion.length,
                is_deletion: true,
                query_pos_of_inserted_bases: -1,
            });
        }
    }
}

/// Whether two symbols can stand for the same base: equal, or sharing a base once expanded as IUPAC reference symbols.
/// Fails, as C++ `expandReferenceSymbol` throws, when the first symbol (or, if they differ, the second) is not a
/// reference symbol (`reviewer/ConsensusSequence.cpp:678-685`).
fn can_be_the_same_base(first: u8, second: u8) -> Result<bool> {
    let first_bases = expand_reference_symbol(first)?;
    if first == second {
        return Ok(true);
    }
    for base in first_bases.bytes() {
        if expand_reference_symbol(second)?.as_bytes().contains(&base) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The bases of a read that align to the repeat region of the haplotype path (from its first repeat to its last one,
/// with the bases between them), with their positions in the region (a deletion skips positions, an insertion adds no
/// base) and the read's interrupting indels: each insertion or deletion in a repeat whose length is not a whole number
/// of repeat units, slid across every placement the allele's bases allow (the read's own bases, and the haplotype's
/// symbols where the read has none) and recorded once per read by its equivalence interval, unless it is an insertion
/// that can reach an edge of the region or a deletion that can reach both (`extractRepeatAlignedBases`,
/// `reviewer/ConsensusSequence.cpp:453-742`, which leaves out every indel that can reach an edge). A deletion that
/// reaches one edge is how reads show an allele that ends in a partial unit, since the allele is called at the next
/// whole unit.
///
/// `path_align` is the read's alignment projected onto `haplotype_path`. Fails when sliding an indel meets a symbol that
/// is not an IUPAC reference symbol, as C++ throws.
pub fn extract_repeat_aligned_bases(
    graph: &Graph,
    read_with_align: &ReadWithAlign,
    path_align: &ReadPathAlign,
    haplotype_path: &Path,
) -> Result<RepeatAlignedBases> {
    let mut result = RepeatAlignedBases::default();

    // The start, end and sequence of the repeat region on the linearized haplotype
    let mut repeat_region_start = -1;
    let mut repeat_region_end = -1;
    let mut current_pos = 0;
    let mut repeat_seq: Vec<u8> = Vec::new();
    let region_nodes = repeat_region_nodes(graph);
    for &node_id in haplotype_path.node_ids() {
        let node_seq = graph.node_seq(node_id).as_bytes();
        let node_len = node_seq.len() as i32;
        if region_nodes.contains(&node_id) {
            if repeat_region_start < 0 {
                repeat_region_start = current_pos;
            }
            repeat_region_end = current_pos + node_len;
            repeat_seq.extend_from_slice(node_seq);
        }
        current_pos += node_len;
    }
    if repeat_region_start < 0 || repeat_region_end < 0 {
        return Ok(result);
    }
    let repeat_length = repeat_region_end - repeat_region_start;

    let mut placed_indels: Vec<PlacedIndel> = Vec::new();
    let mut pending_deletion = PendingDeletion::NONE;

    if path_align.end <= repeat_region_start || path_align.begin >= repeat_region_end {
        return Ok(result);
    }

    let projected_align = &path_align.align;
    let read_sequence = read_with_align.bases().as_bytes();
    let read_length = read_sequence.len() as i32;
    let align_node_ids = projected_align.path().node_ids();
    let alignments = projected_align.alignments();

    // The read's position on the linearized haplotype (ReadPathAlign::begin already includes the path prefix) and in
    // its sequence
    let mut hap_path_pos = path_align.begin;
    let mut query_pos = 0i32;
    // The query positions of the first and last bases in the repeat
    let mut tract_ends: Option<(i32, i32)> = None;
    for (node_index, &node_id) in align_node_ids.iter().enumerate() {
        let node_is_repeat = is_repeat_node(graph, node_id);
        for operation in alignments[node_index].operations() {
            let op_len = operation.length() as i32;
            let op_type = operation.op_type();
            if op_type != OperationType::DeletionFromRef || !node_is_repeat {
                pending_deletion.flush(repeat_length, &mut placed_indels);
            }
            match op_type {
                OperationType::Match | OperationType::Mismatch => {
                    for _ in 0..op_len {
                        result.reaches_into_left_flank |= hap_path_pos < repeat_region_start;
                        result.reaches_into_right_flank |= hap_path_pos >= repeat_region_end;
                        if hap_path_pos >= repeat_region_start
                            && hap_path_pos < repeat_region_end
                            && query_pos < read_length
                        {
                            result.sequence.push(read_sequence[query_pos as usize]);
                            tract_ends.get_or_insert((query_pos, query_pos)).1 = query_pos;
                            result
                                .repeat_positions
                                .push(hap_path_pos - repeat_region_start);
                        }
                        query_pos += 1;
                        hap_path_pos += 1;
                    }
                }
                OperationType::InsertionToRef => {
                    // Inserted bases have no repeat position; an insertion inside the repeat whose length is not a
                    // whole number of repeat units is recorded, to be slid across its placements below
                    let repeat_coord = hap_path_pos - repeat_region_start;
                    let motif_len = graph.node_seq(node_id).len() as i32;
                    if node_is_repeat
                        && motif_len > 0
                        && op_len % motif_len != 0
                        && 0 < repeat_coord
                        && repeat_coord < repeat_length
                        && query_pos + op_len <= read_length
                    {
                        placed_indels.push(PlacedIndel {
                            start: repeat_coord,
                            length: op_len,
                            is_deletion: false,
                            query_pos_of_inserted_bases: query_pos,
                        });
                    }
                    query_pos += op_len;
                }
                OperationType::DeletionFromRef => {
                    if node_is_repeat {
                        let repeat_coord = hap_path_pos - repeat_region_start;
                        let motif_len = graph.node_seq(node_id).len() as i32;
                        if pending_deletion.start >= 0
                            && pending_deletion.start + pending_deletion.length == repeat_coord
                            && pending_deletion.motif_length == motif_len
                        {
                            pending_deletion.length += op_len;
                        } else {
                            pending_deletion.flush(repeat_length, &mut placed_indels);
                            pending_deletion = PendingDeletion {
                                start: repeat_coord,
                                length: op_len,
                                motif_length: motif_len,
                            };
                        }
                    }
                    hap_path_pos += op_len;
                }
                OperationType::Softclip => query_pos += op_len,
                OperationType::MissingBases => {
                    query_pos += op_len;
                    hap_path_pos += op_len;
                }
            }
        }
    }
    pending_deletion.flush(repeat_length, &mut placed_indels);
    if let Some((first, last)) = tract_ends {
        result.tract = read_sequence[first as usize..=last as usize].to_vec();
    }

    // The allele's bases as this read shows them: its own base where it has one, the haplotype's symbol elsewhere
    let mut allele_bases = repeat_seq.to_ascii_uppercase();
    for (&base, &position) in result.sequence.iter().zip(&result.repeat_positions) {
        allele_bases[position as usize] = base.to_ascii_uppercase();
    }
    let allele_base = |position: i32| allele_bases[position as usize];
    let read_base = |position: i32| read_sequence[position as usize].to_ascii_uppercase();

    for indel in &placed_indels {
        let mut leftmost = indel.start;
        let mut rightmost = indel.start;
        if indel.is_deletion {
            while leftmost > 0
                && can_be_the_same_base(
                    allele_base(leftmost - 1),
                    allele_base(leftmost - 1 + indel.length),
                )?
            {
                leftmost -= 1;
            }
            while rightmost + indel.length < repeat_length
                && can_be_the_same_base(
                    allele_base(rightmost),
                    allele_base(rightmost + indel.length),
                )?
            {
                rightmost += 1;
            }
            rightmost += indel.length;
        } else {
            let mut back_index = indel.length - 1;
            while leftmost > 0
                && can_be_the_same_base(
                    allele_base(leftmost - 1),
                    read_base(indel.query_pos_of_inserted_bases + back_index),
                )?
            {
                leftmost -= 1;
                back_index = if back_index == 0 {
                    indel.length - 1
                } else {
                    back_index - 1
                };
            }
            let mut front_index = 0;
            while rightmost < repeat_length
                && can_be_the_same_base(
                    allele_base(rightmost),
                    read_base(indel.query_pos_of_inserted_bases + front_index),
                )?
            {
                rightmost += 1;
                front_index = if front_index + 1 == indel.length {
                    0
                } else {
                    front_index + 1
                };
            }
        }
        let interval = InterruptingIndel {
            leftmost_pos: leftmost,
            rightmost_pos: rightmost,
            deleted_length: if indel.is_deletion { indel.length } else { 0 },
        };
        let reaches_the_left_edge = leftmost == 0;
        let reaches_the_right_edge = rightmost == repeat_length;
        let is_interrupting = if indel.is_deletion {
            !(reaches_the_left_edge && reaches_the_right_edge)
        } else {
            !(reaches_the_left_edge || reaches_the_right_edge)
        };
        if is_interrupting && !result.interrupting_indels.contains(&interval) {
            result.interrupting_indels.push(interval);
        }
    }

    Ok(result)
}

/// A read's (or mate's) bases in the repeat, and whether the read is reversed
type BasesAndStrand = (RepeatAlignedBases, bool);

/// The bases in the haplotype path's repeat of the read and mate of each anchor, given with the alignment the
/// visualization draws
fn extract_anchor_bases<'a>(
    graph: &Graph,
    haplotype_path: &Path,
    anchors: impl Iterator<Item = (&'a Frag, &'a FragPathAlign)>,
) -> Result<Vec<[BasesAndStrand; 2]>> {
    let extract = |read: &ReadWithAlign, align: &ReadPathAlign| {
        extract_repeat_aligned_bases(graph, read, align, haplotype_path)
            .map(|bases| (bases, read.read.is_reversed()))
    };
    anchors
        .map(|(frag, frag_align)| {
            Ok([
                extract(&frag.read, &frag_align.read_align)?,
                extract(&frag.mate, &frag_align.mate_align)?,
            ])
        })
        .collect()
}

/// The consensus of a repeat of the given length from the read and mate bases of the anchors. Each read (or mate) with
/// bases in the repeat also records its extent and interrupting indels (`buildConsensusCore`,
/// `reviewer/ConsensusSequence.cpp:88-189`).
fn build_consensus_core(repeat_length: i32, anchors: &[[BasesAndStrand; 2]]) -> AlleleConsensus {
    let mut result = AlleleConsensus::without_votes(repeat_length);
    for reads in anchors {
        for (bases, _) in reads {
            result.add_votes(bases);
        }
        if reads.iter().any(|(bases, _)| !bases.sequence.is_empty()) {
            result.anchor_read_count += 1;
        }
    }
    result
}

/// Splits the reads of a call whose alleles have the same size into two sequence haplotypes, and builds the consensus
/// of each (ordered by sequence; not in C++). The reads that span the repeat with the most common tract length are
/// clustered as the quick genotyper clusters its reads ([`split_tracts_by_haplotype`]). Every other read votes in the
/// consensus of the haplotype it matches with fewer high-quality mismatches, or in both when it matches them equally
/// well, but not with low-quality bases where the haplotypes differ, which don't show whose they are. Returns None when
/// the reads don't show two haplotypes.
fn split_into_haplotype_consensuses(
    repeat_length: i32,
    anchors: &[[BasesAndStrand; 2]],
) -> Option<[AlleleConsensus; 2]> {
    let (anchor_of_read, reads): (Vec<usize>, Vec<&BasesAndStrand>) = anchors
        .iter()
        .enumerate()
        .flat_map(|(anchor, reads)| reads.iter().map(move |read| (anchor, read)))
        .filter(|(_, (bases, _))| !bases.sequence.is_empty())
        .unzip();
    let spans_the_repeat = |bases: &RepeatAlignedBases| {
        bases.reaches_into_left_flank && bases.reaches_into_right_flank
    };
    let mut spanning_reads_by_tract_length: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (index, (bases, _)) in reads.iter().enumerate() {
        if spans_the_repeat(bases) {
            spanning_reads_by_tract_length
                .entry(bases.tract.len())
                .or_default()
                .push(index);
        }
    }
    // The most common length, ties to the shortest
    let (tract_length, spanning_reads) = spanning_reads_by_tract_length
        .into_iter()
        .rev()
        .max_by_key(|(_, indices)| indices.len())?;
    let tracts: Vec<(&[u8], bool)> = spanning_reads
        .iter()
        .map(|&index| (reads[index].0.tract.as_slice(), reads[index].1))
        .collect();
    let clusters = split_tracts_by_haplotype(&tracts, tract_length)?.map(|cluster| {
        cluster
            .into_iter()
            .map(|index| spanning_reads[index])
            .collect::<Vec<_>>()
    });

    let mut consensuses = clusters.each_ref().map(|cluster| {
        let mut consensus = AlleleConsensus::without_votes(repeat_length);
        for &index in cluster {
            consensus.add_votes(&reads[index].0);
        }
        consensus
    });
    let mut anchors_of_consensuses = clusters.each_ref().map(|cluster| {
        cluster
            .iter()
            .map(|&index| anchor_of_read[index])
            .collect::<BTreeSet<_>>()
    });
    let haplotypes = consensuses
        .each_ref()
        .map(|consensus| consensus.to_string().into_bytes());
    // Tracts that differ only in inserted bases have the same consensus
    if haplotypes[0] == haplotypes[1] {
        return None;
    }
    for (index, (bases, _)) in reads.iter().enumerate() {
        if clusters.iter().any(|cluster| cluster.contains(&index)) {
            continue;
        }
        let mismatches = haplotypes.each_ref().map(|haplotype| {
            bases
                .sequence
                .iter()
                .zip(&bases.repeat_positions)
                .filter(|&(&base, &position)| {
                    let expected_base = haplotype[position as usize];
                    is_high_quality_base(base) && expected_base != b'N' && expected_base != base
                })
                .count()
        });
        let mut bases = bases.clone();
        for (base, &position) in bases.sequence.iter_mut().zip(&bases.repeat_positions) {
            let [first, second] = haplotypes.each_ref().map(|bases| bases[position as usize]);
            if first != second && !is_high_quality_base(*base) {
                *base = b'N';
            }
        }
        for ((consensus, anchors_of_consensus), is_the_best_match) in consensuses
            .iter_mut()
            .zip(&mut anchors_of_consensuses)
            .zip([
                mismatches[0] <= mismatches[1],
                mismatches[1] <= mismatches[0],
            ])
        {
            if is_the_best_match {
                consensus.add_votes(&bases);
                anchors_of_consensus.insert(anchor_of_read[index]);
            }
        }
    }
    for (consensus, anchors_of_consensus) in consensuses.iter_mut().zip(&anchors_of_consensuses) {
        consensus.anchor_read_count = anchors_of_consensus.len() as i32;
    }
    if haplotypes[1] < haplotypes[0] {
        consensuses.swap(0, 1);
    }
    Some(consensuses)
}

/// Whether a base is A, C, G or T with a high base quality (upper case)
fn is_high_quality_base(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// The number of high-quality bases that reads show at a position, and how many of them are the second most common base
pub fn count_high_quality_bases(bases: impl Iterator<Item = u8>) -> (i32, i32) {
    let mut counts = [0; 4];
    for index in bases
        .filter(|&base| is_high_quality_base(base))
        .filter_map(base_to_index)
    {
        counts[index] += 1;
    }
    counts.sort_unstable();
    (counts.iter().sum(), counts[2])
}

/// Splits repeat tracts of the same length, each given with whether its read is reversed, into two sequence haplotypes,
/// using only high-quality bases (uppercase A, C, G, T): columns where a second base has at least 3 reads and a 25%
/// share are heterozygous; tracts are clustered by their bases there (a tract with any other base there joins no
/// cluster); the two largest clusters (ties to the smaller signature) must hold at least 3 and 25% of their tracts in
/// the smaller and 80% of the clustered tracts, and each must have reads on both strands. Needs at least 6 tracts.
/// Returns the indices of the tracts in each cluster, the larger one first, or None (the clustering of
/// `trySplitHomozygousFastPathTracts`, `HtsLowMemStreamingHelpers.cpp:544-696`, where the 80% are of all tracts, so
/// that a few low-quality bases at the heterozygous columns prevent the split).
///
/// # Panics
///
/// If a tract is shorter than `tract_length`.
pub fn split_tracts_by_haplotype(
    tracts: &[(&[u8], bool)],
    tract_length: usize,
) -> Option<[Vec<usize>; 2]> {
    if tracts.len() < 6 {
        return None;
    }
    let het_positions: Vec<usize> = (0..tract_length)
        .filter(|&position| {
            let (high_quality_bases, second_most_common) =
                count_high_quality_bases(tracts.iter().map(|(bases, _)| bases[position]));
            high_quality_bases >= 6
                && second_most_common >= 3
                && second_most_common * 4 >= high_quality_bases
        })
        .collect();
    if het_positions.is_empty() {
        return None;
    }

    let mut clusters_by_signature: BTreeMap<Vec<u8>, Vec<usize>> = BTreeMap::new();
    for (index, (bases, _)) in tracts.iter().enumerate() {
        let signature: Vec<u8> = het_positions
            .iter()
            .map(|&position| bases[position])
            .collect();
        if signature.iter().all(|&base| is_high_quality_base(base)) {
            clusters_by_signature
                .entry(signature)
                .or_default()
                .push(index);
        }
    }
    let clustered_tracts: usize = clusters_by_signature.values().map(Vec::len).sum();
    // A stable sort, so that ties go to the smaller signature
    let mut clusters: Vec<Vec<usize>> = clusters_by_signature.into_values().collect();
    clusters.sort_by_key(|cluster| std::cmp::Reverse(cluster.len()));
    clusters.truncate(2);
    let [larger, smaller]: [Vec<usize>; 2] = clusters.try_into().ok()?;
    let tracts_in_both = larger.len() + smaller.len();
    if smaller.len() < 3
        || smaller.len() * 4 < tracts_in_both
        || tracts_in_both * 5 < clustered_tracts * 4
    {
        return None;
    }
    let is_on_both_strands = |cluster: &Vec<usize>| {
        [true, false]
            .iter()
            .all(|strand| cluster.iter().any(|&index| tracts[index].1 == *strand))
    };
    (is_on_both_strands(&larger) && is_on_both_strands(&smaller)).then_some([larger, smaller])
}

impl AlleleConsensus {
    /// A consensus of the given length that no read has voted in yet
    fn without_votes(repeat_length: i32) -> Self {
        Self {
            repeat_length,
            positions: vec![None; repeat_length as usize],
            ..Self::default()
        }
    }

    /// Adds the votes of a read's (or mate's) repeat bases at their repeat positions and records the positions it
    /// covers with its interrupting indels (`addVotes`, `reviewer/ConsensusSequence.cpp:154-175`)
    fn add_votes(&mut self, bases: &RepeatAlignedBases) {
        let (Some(&first_pos), Some(&last_pos)) = (
            bases.repeat_positions.first(),
            bases.repeat_positions.last(),
        ) else {
            return;
        };
        for (index, &base) in bases.sequence.iter().enumerate() {
            let position = bases.repeat_positions[index];
            if position >= 0 && position < self.repeat_length {
                self.positions[position as usize]
                    .get_or_insert_with(PositionVotes::default)
                    .add_vote(base, DEFAULT_QUALITY_WEIGHT);
            }
        }
        self.read_extents.push(ReadExtent {
            first_pos: if bases.reaches_into_left_flank {
                -1
            } else {
                first_pos
            },
            last_pos: if bases.reaches_into_right_flank {
                self.repeat_length
            } else {
                last_pos
            },
            interrupting_indels: bases.interrupting_indels.clone(),
        });
    }
}

/// The consensus sequence of each allele of the diplotype, built from its anchor fragments with the alignments the
/// visualization draws (`frag_assignment`). When the two haplotype paths are identical, every fragment with a selected
/// alignment is an anchor, and both alleles get a copy of the one consensus built from all of them, unless the reads
/// show two sequence haplotypes ([`split_into_haplotype_consensuses`]; not in C++), which then get a consensus each;
/// otherwise a fragment is an anchor of the allele whose path holds all its alignments ([`classify_as_anchor`])
/// (`buildConsensusFromAnchors`, `reviewer/ConsensusSequence.cpp:769-883`). At a locus with several repeats, the
/// consensus of a haplotype runs from the start of the first repeat to the end of the last one (C++ builds none there).
///
/// Fails when a fragment of `frag_path_aligns_by_id` is missing from `frag_by_id` (C++ `at()` throws) or a read's
/// indel meets a symbol that is not an IUPAC reference symbol ([`extract_repeat_aligned_bases`]).
pub fn build_consensus_from_anchors(
    graph: &Graph,
    diplotype: &[Path],
    frag_by_id: &FragById,
    frag_path_aligns_by_id: &FragPathAlignsById,
    frag_assignment: &FragAssignment,
) -> Result<ConsensusResult> {
    let mut result = ConsensusResult {
        total_fragments: frag_path_aligns_by_id.len() as i32,
        ..ConsensusResult::default()
    };

    // The alignment the visualization draws for each fragment; a repeated fragment id keeps its last index
    let mut align_index_by_frag_id: BTreeMap<&str, usize> = BTreeMap::new();
    for (frag_id, &align_index) in frag_assignment
        .frag_ids
        .iter()
        .zip(&frag_assignment.align_index_by_frag)
    {
        align_index_by_frag_id.insert(frag_id, align_index);
    }

    // Identical paths (same nodes and positions, not just the same repeat length): one consensus from every anchor
    let is_homozygous = diplotype.len() == 2 && diplotype[0] == diplotype[1];

    // The anchors in fragment id order: the allele each one is assigned to, the fragment and its drawn alignment
    let mut anchors: Vec<(usize, &Frag, &FragPathAlign)> = Vec::new();
    for (frag_id, frag_path_aligns) in frag_path_aligns_by_id {
        let frag = frag_by_id.get(frag_id).ok_or_else(|| {
            crate::Error::msg(format!("No fragment {frag_id} among the fragments"))
        })?;
        let allele = if is_homozygous {
            Some(0)
        } else {
            classify_as_anchor(frag_path_aligns)
        };
        let drawn_align = align_index_by_frag_id
            .get(frag_id.as_str())
            .and_then(|&align_index| frag_path_aligns.get(align_index));
        if let (Some(allele), Some(drawn_align)) = (allele, drawn_align) {
            anchors.push((allele, frag, drawn_align));
        }
    }
    result.total_anchors = anchors.len() as i32;
    let anchors_of_allele = |allele_index| {
        anchors
            .iter()
            .filter(move |&&(allele, ..)| allele == allele_index)
            .map(|&(_, frag, drawn_align)| (frag, drawn_align))
    };

    if is_homozygous {
        let anchor_bases = extract_anchor_bases(graph, &diplotype[0], anchors_of_allele(0))?;
        let repeat_length = compute_repeat_region_length(graph, &diplotype[0]);
        result.allele_consensuses =
            match split_into_haplotype_consensuses(repeat_length, &anchor_bases) {
                Some(consensuses) => consensuses.into(),
                None => vec![build_consensus_core(repeat_length, &anchor_bases); 2],
            };
    } else {
        for (allele_index, haplotype_path) in diplotype.iter().enumerate() {
            result.allele_consensuses.push(build_consensus_core(
                compute_repeat_region_length(graph, haplotype_path),
                &extract_anchor_bases(graph, haplotype_path, anchors_of_allele(allele_index))?,
            ));
        }
    }
    Ok(result)
}

#[cfg(test)]
#[path = "consensus_tests.rs"]
mod anchor_tests;

#[cfg(test)]
mod tests {
    //! The PositionVotesTest and AlleleConsensusTest cases of `tests/ConsensusSequenceTest.cpp`.

    use super::*;

    fn votes_from(votes: &[(u8, f64)]) -> PositionVotes {
        let mut position = PositionVotes::default();
        for &(base, weight) in votes {
            position.add_vote(base, weight);
        }
        position
    }

    fn consensus_of_length(repeat_length: i32) -> AlleleConsensus {
        AlleleConsensus {
            repeat_length,
            positions: vec![None; repeat_length as usize],
            ..Default::default()
        }
    }

    #[test]
    fn initially_empty() {
        let votes = PositionVotes::default();
        assert!(!votes.has_votes());
        assert_eq!(0, votes.coverage);
        assert_eq!(0.0, votes.total_weight());
    }

    #[test]
    fn add_vote_accumulates_weights() {
        let mut votes = PositionVotes::default();
        votes.add_vote(b'A', 1.0);
        votes.add_vote(b'A', 0.5);
        assert_eq!(1.5, votes.weights[0]);
        votes.add_vote(b'C', 2.0);
        assert_eq!(2.0, votes.weights[1]);
        assert_eq!(3, votes.coverage);
        assert!(votes.has_votes());
    }

    #[test]
    fn consensus_base_returns_highest_voted() {
        let votes = votes_from(&[(b'A', 1.0), (b'C', 3.0), (b'G', 2.0), (b'T', 0.5)]);
        assert_eq!(b'C', votes.consensus_base());
    }

    #[test]
    fn consensus_base_handles_ties() {
        // C++ accepts either tied base; ties resolve to the first of A, C, G, T
        let votes = votes_from(&[(b'A', 2.0), (b'G', 2.0)]);
        assert_eq!(b'A', votes.consensus_base());
    }

    #[test]
    fn total_weight_sums_all_bases() {
        let votes = votes_from(&[(b'A', 1.0), (b'C', 2.0), (b'G', 3.0), (b'T', 4.0)]);
        assert_eq!(10.0, votes.total_weight());
    }

    #[test]
    fn handles_lowercase_bases() {
        let votes = votes_from(&[(b'a', 1.0), (b'c', 2.0)]);
        assert_eq!(1.0, votes.weights[0]);
        assert_eq!(2.0, votes.weights[1]);
        assert_eq!(2, votes.coverage);
    }

    #[test]
    fn ignores_invalid_bases() {
        let votes = votes_from(&[(b'N', 1.0), (b'X', 1.0)]);
        assert_eq!(0, votes.coverage);
        assert_eq!(0.0, votes.total_weight());
    }

    #[test]
    fn consensus_base_count_only_counts_matching_reads() {
        let mut votes = PositionVotes::default();
        for _ in 0..5 {
            votes.add_vote(b'C', 1.0);
        }
        votes.add_vote(b'A', 1.0);
        votes.add_vote(b'A', 1.0);
        votes.add_vote(b'T', 1.0);
        assert_eq!(8, votes.coverage);
        assert_eq!(b'C', votes.consensus_base());
        assert_eq!(5, votes.consensus_base_count());
        assert_eq!([2, 5, 0, 1], votes.counts);
    }

    #[test]
    fn read_support_string_only_counts_matching_reads() {
        let mut consensus = consensus_of_length(3);
        consensus.positions[0] = Some(votes_from(&[
            (b'C', 1.0),
            (b'C', 1.0),
            (b'C', 1.0),
            (b'C', 1.0),
            (b'C', 1.0),
            (b'A', 1.0),
            (b'A', 1.0),
        ]));
        consensus.positions[1] = Some(votes_from(&[
            (b'A', 1.0),
            (b'A', 1.0),
            (b'A', 1.0),
            (b'G', 1.0),
            (b'G', 1.0),
        ]));
        consensus.positions[2] = Some(votes_from(&[
            (b'G', 1.0),
            (b'G', 1.0),
            (b'G', 1.0),
            (b'G', 1.0),
            (b'T', 1.0),
        ]));
        assert_eq!("CAG", consensus.to_string());
        assert_eq!("534", consensus.to_read_support_string());
        let coverages: Vec<i32> = consensus
            .positions
            .iter()
            .map(|position| position.as_ref().unwrap().coverage)
            .collect();
        assert_eq!(vec![7, 5, 5], coverages);
    }

    #[test]
    fn empty_consensus_returns_all_ns() {
        let consensus = consensus_of_length(5);
        assert_eq!("NNNNN", consensus.to_string());
    }

    #[test]
    fn fully_covered_consensus_returns_bases() {
        let mut consensus = consensus_of_length(4);
        for (position, base) in b"CAGT".iter().enumerate() {
            consensus.positions[position] = Some(votes_from(&[(*base, 1.0)]));
        }
        assert_eq!("CAGT", consensus.to_string());
    }

    #[test]
    fn partial_coverage_returns_mixed_bases_and_ns() {
        let mut consensus = consensus_of_length(5);
        consensus.positions[0] = Some(votes_from(&[(b'A', 1.0)]));
        consensus.positions[2] = Some(votes_from(&[(b'G', 1.0)]));
        assert_eq!("ANGNN", consensus.to_string());
    }

    #[test]
    fn known_positions_counts_non_n_positions() {
        let mut consensus = consensus_of_length(5);
        consensus.positions[0] = Some(votes_from(&[(b'A', 1.0)]));
        consensus.positions[2] = Some(votes_from(&[(b'G', 1.0)]));
        consensus.positions[3] = Some(votes_from(&[(b'T', 1.0)]));
        assert_eq!(3, consensus.known_positions());
    }

    #[test]
    fn known_positions_returns_zero_for_empty() {
        assert_eq!(0, consensus_of_length(5).known_positions());
    }

    fn consensus_with_read_indels(
        last_pos: i32,
        indels: [InterruptingIndel; 4],
    ) -> AlleleConsensus {
        AlleleConsensus {
            read_extents: indels
                .into_iter()
                .map(|indel| ReadExtent {
                    first_pos: 0,
                    last_pos,
                    interrupting_indels: vec![indel],
                })
                .collect(),
            ..Default::default()
        }
    }

    fn indel(leftmost_pos: i32, rightmost_pos: i32, deleted_length: i32) -> InterruptingIndel {
        InterruptingIndel {
            leftmost_pos,
            rightmost_pos,
            deleted_length,
        }
    }

    /// 2 reads slide a 1 bp deletion across [10, 14) and 2 others across [13, 15): judged together, all 4 reads carry
    /// one deletion spanning the union [10, 15)
    #[test]
    fn overlapping_placements_of_one_deletion_are_judged_together() {
        let (left, right) = (indel(10, 14, 1), indel(13, 15, 1));
        let consensus = consensus_with_read_indels(24, [left, left, right, right]);
        assert_eq!(
            vec![indel(10, 15, 1)],
            consensus.find_interrupting_indels(2)
        );
    }

    /// 2 reads delete repeat positions [10, 12) and 2 others [11, 13), with no room to slide either 2 bp deletion
    #[test]
    fn overlapping_deletions_without_a_shared_placement_are_judged_apart() {
        let (first, second) = (indel(10, 12, 2), indel(11, 13, 2));
        let consensus = consensus_with_read_indels(24, [first, first, second, second]);
        assert!(consensus.find_interrupting_indels(2).is_empty());
    }

    /// An insertion can sit at either end of its interval, so placements across [1, 3] and [3, 5] can be the same
    /// insertion at position 3
    #[test]
    fn insertion_placements_sharing_an_end_are_judged_together() {
        let (left, right) = (indel(1, 3, 0), indel(3, 5, 0));
        let consensus = consensus_with_read_indels(8, [left, left, right, right]);
        assert_eq!(vec![indel(1, 5, 0)], consensus.find_interrupting_indels(2));
    }
}
