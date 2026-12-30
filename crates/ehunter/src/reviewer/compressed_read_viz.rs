//! The CompressedReadViz v1 encoding of REViewer's read visualization (port of the encoder in
//! `reviewer/CompressedReadViz.{hh,cpp}`). `utils/compressed_read_viz.js` decodes it; the C++ decoder is ported only as a
//! test helper.

use std::collections::BTreeMap;

use graphtools::{Graph, NodeId, OperationType, Path};

use crate::core::genomic_region::GenomicRegion;
use crate::reviewer::aligns::{FragAssignment, FragById, FragPathAlignsById};
use crate::reviewer::lane_plot::{
    extract_clipped_reads, read_operations, segment_start, ClippedRead,
};
use crate::Result;

/// Format version, in the high nibble of the header byte (`reviewer/CompressedReadViz.hh:38`)
pub const COMPRESSED_READ_VIZ_VERSION: u8 = 1;

/// Header flags, in the low nibble of the header byte (`reviewer/CompressedReadViz.hh:41-44`)
pub const FLAG_DEFLATED: u8 = 0x01;
pub const FLAG_COLLAPSED_IDENTICAL_PATHS: u8 = 0x02;
pub const FLAG_HAS_STRAND: u8 = 0x04;
pub const FLAG_HAS_CONSENSUS_EDITS: u8 = 0x08;

/// Per-read edit operation types, in bits 7..5 of an operation's tag byte (`reviewer/CompressedReadViz.hh:47-51`)
pub const OP_MISMATCH: u8 = 0;
pub const OP_DELETION: u8 = 1;
pub const OP_INSERTION: u8 = 2;
pub const OP_SOFTCLIP: u8 = 3;
pub const OP_REVERT: u8 = 4;

const FLANK_BASES_TO_KEEP: i32 = 50;
const NODE_FLAG_IS_LOOP: u8 = 0x01;
const NODE_FLAG_IS_ASCII: u8 = 0x02;

const READ_FLAG_IS_REVERSED: u8 = 0x01;
const READ_FLAG_IS_AMBIGUOUS: u8 = 0x02;
const READ_FLAG_END_AT_HAP_LEN: u8 = 0x04;
const READ_FLAG_IS_OFFTARGET: u8 = 0x08;

const MAX_INLINE_OP_LEN: i32 = 30;
const INLINE_LEN_ESCAPE: u8 = 31;

/// `reviewer/CompressedReadViz.cpp:61-64`
fn is_standard_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// The 2-bit code of an upper-case A, C, G or T (`encodeAcgt2Bit`, `reviewer/CompressedReadViz.cpp:66-76`)
fn encode_acgt_2bit(base: u8) -> Option<u8> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// `decodeAcgt2Bit`, `reviewer/CompressedReadViz.cpp:78-82`
fn decode_acgt_2bit(code: u8) -> u8 {
    b"ACGT"[usize::from(code & 0x03)]
}

/// `zigzagEncode`, `reviewer/CompressedReadViz.cpp:100-103`
fn zigzag_encode(value: i32) -> u32 {
    ((value as u32) << 1) ^ ((value >> 31) as u32)
}

/// The bytes of the payload (`ByteWriter`, `reviewer/CompressedReadViz.cpp:110-178`)
#[derive(Default)]
struct ByteWriter {
    buf: Vec<u8>,
}

impl ByteWriter {
    fn write_u8(&mut self, value: u8) {
        self.buf.push(value);
    }

    /// LEB128
    fn write_varint(&mut self, mut value: u32) {
        while value >= 0x80 {
            self.buf.push(((value & 0x7f) | 0x80) as u8);
            value >>= 7;
        }
        self.buf.push(value as u8);
    }

    fn write_svarint(&mut self, value: i32) {
        self.write_varint(zigzag_encode(value));
    }

    /// Four bases per byte, A0 C1 G2 T3, the first base in the low bits; other bytes are written as 0
    fn write_packed_2bit(&mut self, bases: &[u8]) {
        let start_offset = self.buf.len();
        self.buf.resize(start_offset + bases.len().div_ceil(4), 0);
        for (index, &base) in bases.iter().enumerate() {
            if let Some(code) = encode_acgt_2bit(base) {
                self.buf[start_offset + (index >> 2)] |= code << ((index & 3) * 2);
            }
        }
    }

    /// Nothing for no bases; otherwise the count, delta-coded positions and bytes of the bases that are not upper-case
    /// A, C, G or T, then all the bases 2-bit packed
    fn write_base_stream(&mut self, bases: &[u8]) {
        if bases.is_empty() {
            return;
        }
        let non_acgt: Vec<(u32, u8)> = bases
            .iter()
            .enumerate()
            .filter(|(_, &base)| encode_acgt_2bit(base).is_none())
            .map(|(index, &base)| (index as u32, base))
            .collect();
        self.write_varint(non_acgt.len() as u32);
        let mut prev_index = 0u32;
        for (position, &(index, base)) in non_acgt.iter().enumerate() {
            let delta = if position == 0 {
                index
            } else {
                index.wrapping_sub(prev_index).wrapping_sub(1)
            };
            self.write_varint(delta);
            self.write_u8(base);
            prev_index = index;
        }
        self.write_packed_2bit(bases);
    }
}

/// What a read shows at each position it covers (`BaseStateKind`, `reviewer/CompressedReadViz.cpp:308-314`)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BaseStateKind {
    Match,
    Mismatch,
    Deletion,
    Softclip,
}

/// A read cut to its panel's haplotype, base by base (`TrimmedReadState`, `reviewer/CompressedReadViz.cpp:316-326`)
#[derive(Debug, Clone)]
struct TrimmedReadState {
    start: i32,
    end: i32,
    is_reversed: bool,
    is_ambiguous: bool,
    is_offtarget: bool,
    states: Vec<BaseStateKind>,
    query_bases: Vec<u8>,
    /// Offsets in `[0, end - start]` of the insertions, in order
    insertions: Vec<i32>,
}

/// A run of one node on a haplotype path (`VizPathRun`, `reviewer/CompressedReadViz.hh:59-63`)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct VizPathRun {
    pub node_id: u32,
    pub count: u32,
}

/// A node of the visualization's graph (`VizNode`, `reviewer/CompressedReadViz.hh:53-57`)
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct VizNode {
    pub is_loop: bool,
    pub seq: Vec<u8>,
}

/// A position where most reads have the same mismatched base (`VizConsensusMismatch`,
/// `reviewer/CompressedReadViz.hh:65-69`)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct VizConsensusMismatch {
    pub pos: i32,
    pub base: u8,
}

/// A read's difference from its panel's haplotype with the consensus mismatches applied (`VizReadOp`,
/// `reviewer/CompressedReadViz.hh:71-77`)
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct VizReadOp {
    pub op_type: u8,
    pub rel_pos: i32,
    pub length: i32,
    pub bases: Vec<u8>,
}

/// A read of a panel (`VizRead`, `reviewer/CompressedReadViz.hh:79-89`)
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct VizRead {
    pub start: i32,
    pub end: i32,
    pub is_reversed: bool,
    pub is_ambiguous: bool,
    pub is_offtarget: bool,
    pub ops: Vec<VizReadOp>,
    /// Query bases at matched positions whose haplotype base is not A, T, C or G (an IUPAC code or N)
    pub iupac_match_bases: Vec<u8>,
}

/// The path's node ids, run-length encoded (`encodePathRuns`, `reviewer/CompressedReadViz.cpp:333-349`)
fn encode_path_runs(path: &Path) -> Vec<VizPathRun> {
    let mut runs: Vec<VizPathRun> = Vec::new();
    for &node_id in path.node_ids() {
        match runs.last_mut() {
            Some(run) if run.node_id == node_id => run.count += 1,
            _ => runs.push(VizPathRun { node_id, count: 1 }),
        }
    }
    runs
}

/// The haplotype sequence of a panel's runs (`expandPanelHaplotypeSeq`, `reviewer/CompressedReadViz.cpp:351-369`)
pub(crate) fn expand_panel_haplotype_seq(nodes: &[VizNode], runs: &[VizPathRun]) -> Vec<u8> {
    let mut hap_seq = Vec::new();
    for run in runs {
        let seq = &nodes[run.node_id as usize].seq;
        for _ in 0..run.count {
            hap_seq.extend_from_slice(seq);
        }
    }
    hap_seq
}

/// The read's alignment operations as one state per position, cut to `[0, hap_len)`; an insertion is kept only strictly
/// inside it. As in C++, and unlike in the lane plots, an operation that starts before 0 is also cut at `hap_len`. `None`
/// for a read without operations or with nothing left (`extractTrimmedReadState`,
/// `reviewer/CompressedReadViz.cpp:371-538`).
fn extract_trimmed_read_state(
    graph: &Graph,
    read_info: &ClippedRead<'_>,
    hap_len: i32,
) -> Option<TrimmedReadState> {
    read_info.align.alignments().first()?.operations().first()?;
    let mut pos = segment_start(read_info);
    let start = pos.max(0);
    let mut states = Vec::new();
    let mut query_bases = Vec::new();
    let mut insertions = Vec::new();
    for (_, operation, _, query) in read_operations(graph, read_info) {
        let state = match operation.op_type() {
            OperationType::Match => BaseStateKind::Match,
            OperationType::Mismatch => BaseStateKind::Mismatch,
            OperationType::DeletionFromRef => BaseStateKind::Deletion,
            OperationType::Softclip => BaseStateKind::Softclip,
            OperationType::InsertionToRef => {
                if 0 < pos && pos < hap_len {
                    insertions.push(pos - start);
                }
                continue;
            }
            OperationType::MissingBases => continue,
        };
        for index in 0..operation.length() as usize {
            if (0..hap_len).contains(&pos) {
                states.push(state);
                query_bases.push(if state == BaseStateKind::Deletion {
                    0
                } else {
                    query.as_bytes()[index].to_ascii_uppercase()
                });
            }
            pos += 1;
        }
    }
    if states.is_empty() {
        return None;
    }
    Some(TrimmedReadState {
        start,
        end: start + states.len() as i32,
        is_reversed: read_info.is_reversed,
        is_ambiguous: read_info.consistent_with_multiple_haplotypes,
        is_offtarget: read_info.is_offtarget,
        states,
        query_bases,
        insertions,
    })
}

/// The positions with a standard reference base where the most frequent mismatched base (A, C, G, T order, first
/// wins) is seen in at least two more reads than the reference base, when the panel has at least two reads
/// (`computeConsensusMismatches`, `reviewer/CompressedReadViz.cpp:540-603`).
fn compute_consensus_mismatches(
    hap_seq: &[u8],
    reads: &[TrimmedReadState],
) -> Vec<VizConsensusMismatch> {
    let hap_len = hap_seq.len();
    if reads.len() < 2 || hap_len == 0 {
        return Vec::new();
    }

    let mut match_counts = vec![0i32; hap_len];
    let mut mismatch_counts = vec![[0i32; 4]; hap_len];
    for read in reads {
        for (rel, &state) in read.states.iter().enumerate() {
            let pos = read.start as usize + rel;
            if !is_standard_acgt(hap_seq[pos]) {
                continue;
            }
            match state {
                BaseStateKind::Match => match_counts[pos] += 1,
                BaseStateKind::Mismatch => {
                    if let Some(code) = encode_acgt_2bit(read.query_bases[rel]) {
                        mismatch_counts[pos][usize::from(code)] += 1;
                    }
                }
                BaseStateKind::Deletion | BaseStateKind::Softclip => {}
            }
        }
    }

    let mut consensus = Vec::new();
    for pos in 0..hap_len {
        if !is_standard_acgt(hap_seq[pos]) {
            continue;
        }
        let mut best_code = None;
        let mut best_count = 0;
        for (code, &count) in mismatch_counts[pos].iter().enumerate() {
            if count > best_count {
                best_count = count;
                best_code = Some(code as u8);
            }
        }
        // Require a strict net reduction of at least 2 per-read ops so the consensus table always pays for itself
        if let Some(code) = best_code {
            if best_count >= match_counts[pos] + 2 {
                consensus.push(VizConsensusMismatch {
                    pos: pos as i32,
                    base: decode_acgt_2bit(code),
                });
            }
        }
    }
    consensus
}

/// The read's differences from its haplotype with the consensus mismatches applied: mismatches that differ from the
/// consensus base, matches where there is a consensus base (reverts), deletions, soft clips and insertions, adjacent
/// positions of one type merged (`buildResidualRead`, `reviewer/CompressedReadViz.cpp:605-693`).
fn build_residual_read(
    hap_seq: &[u8],
    consensus_by_pos: &[u8],
    state: &TrimmedReadState,
) -> VizRead {
    let mut out_read = VizRead {
        start: state.start,
        end: state.end,
        is_reversed: state.is_reversed,
        is_ambiguous: state.is_ambiguous,
        is_offtarget: state.is_offtarget,
        ops: Vec::new(),
        iupac_match_bases: Vec::new(),
    };

    let span = state.end - state.start;
    let mut ins_index = 0;
    let emit_insertions_at = |rel: i32, ops: &mut Vec<VizReadOp>, ins_index: &mut usize| {
        while *ins_index < state.insertions.len() && state.insertions[*ins_index] == rel {
            ops.push(VizReadOp {
                op_type: OP_INSERTION,
                rel_pos: rel,
                length: 0,
                bases: Vec::new(),
            });
            *ins_index += 1;
        }
    };
    let push_or_merge_op = |ops: &mut Vec<VizReadOp>, op_type: u8, rel: i32, base: u8| {
        let keeps_bases = op_type == OP_MISMATCH || op_type == OP_SOFTCLIP;
        if let Some(prev) = ops.last_mut() {
            if prev.op_type == op_type && prev.rel_pos + prev.length == rel {
                prev.length += 1;
                if keeps_bases {
                    prev.bases.push(base);
                }
                return;
            }
        }
        ops.push(VizReadOp {
            op_type,
            rel_pos: rel,
            length: 1,
            bases: if keeps_bases { vec![base] } else { Vec::new() },
        });
    };

    for rel in 0..span {
        emit_insertions_at(rel, &mut out_read.ops, &mut ins_index);

        let hap_pos = (state.start + rel) as usize;
        let cons_base = consensus_by_pos[hap_pos];
        let query_base = state.query_bases[rel as usize];
        match state.states[rel as usize] {
            BaseStateKind::Match => {
                if cons_base != 0 {
                    push_or_merge_op(&mut out_read.ops, OP_REVERT, rel, 0);
                }
                if !is_standard_acgt(hap_seq[hap_pos]) {
                    out_read.iupac_match_bases.push(query_base);
                }
            }
            BaseStateKind::Mismatch => {
                if query_base != cons_base {
                    push_or_merge_op(&mut out_read.ops, OP_MISMATCH, rel, query_base);
                }
            }
            BaseStateKind::Deletion => push_or_merge_op(&mut out_read.ops, OP_DELETION, rel, 0),
            BaseStateKind::Softclip => {
                push_or_merge_op(&mut out_read.ops, OP_SOFTCLIP, rel, query_base)
            }
        }
    }
    emit_insertions_at(span, &mut out_read.ops, &mut ins_index);
    out_read
}

/// The most frequent span of the reads that end before the haplotype's end; ties go to the smaller span
/// (`computeModeSpan`, `reviewer/CompressedReadViz.cpp:695-715`)
fn compute_mode_span(reads: &[VizRead], hap_len: i32) -> i32 {
    let mut counts: BTreeMap<i32, i32> = BTreeMap::new();
    let mut best_span = 0;
    let mut best_count = 0;
    for read in reads {
        if read.end == hap_len {
            continue;
        }
        let span = read.end - read.start;
        let count = counts.entry(span).or_default();
        *count += 1;
        if *count > best_count || (*count == best_count && span < best_span) {
            best_count = *count;
            best_span = span;
        }
    }
    best_span
}

/// URL-safe Base64 without padding (`base64UrlEncode`, `reviewer/CompressedReadViz.cpp:726-761`)
pub fn base64_url_encode(bytes: &[u8]) -> String {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";
    let symbol = |value: u32| char::from(ALPHABET[(value & 0x3f) as usize]);
    let mut out = String::with_capacity((bytes.len() * 4).div_ceil(3));
    let mut chunks = bytes.chunks_exact(3);
    for chunk in &mut chunks {
        let triple = (u32::from(chunk[0]) << 16) | (u32::from(chunk[1]) << 8) | u32::from(chunk[2]);
        out.extend([
            symbol(triple >> 18),
            symbol(triple >> 12),
            symbol(triple >> 6),
            symbol(triple),
        ]);
    }
    match *chunks.remainder() {
        [first] => {
            let value = u32::from(first) << 16;
            out.extend([symbol(value >> 18), symbol(value >> 12)]);
        }
        [first, second] => {
            let value = (u32::from(first) << 16) | (u32::from(second) << 8);
            out.extend([symbol(value >> 18), symbol(value >> 12), symbol(value >> 6)]);
        }
        _ => {}
    }
    out
}

/// A panel under construction (`PanelBuild`, `reviewer/CompressedReadViz.cpp:895-901`)
struct PanelBuild {
    runs: Vec<VizPathRun>,
    hap_seq: Vec<u8>,
    consensus: Vec<VizConsensusMismatch>,
    reads: Vec<VizRead>,
}

/// Encodes the reads REViewer would draw (the assigned placements, without reads lying in a flank, clipped to 50 bases
/// of each flank) as a compact, lossless URL-safe Base64 string (v1 format). `None` when no read is left
/// (`encodeCompressedReadViz`, `reviewer/CompressedReadViz.cpp:844-1141`).
pub fn encode_compressed_read_viz(
    graph: &Graph,
    mut paths: Vec<Path>,
    frag_by_id: &FragById,
    frag_assignment: &FragAssignment,
    frag_path_aligns_by_id: &FragPathAlignsById,
) -> Result<Option<String>> {
    if paths.is_empty() {
        return Ok(None);
    }

    let mut info_by_read = extract_clipped_reads(
        graph,
        &mut paths,
        frag_by_id,
        frag_assignment,
        frag_path_aligns_by_id,
        FLANK_BASES_TO_KEEP,
    )?;
    if info_by_read.is_empty() {
        return Ok(None);
    }

    // Collapse diploid loci whose two visual paths are identical (homozygous) into a single combined panel instead of
    // REViewer's random coin-flip split (`pathsAreIdentical`, `reviewer/CompressedReadViz.cpp:328-331`: the same nodes
    // and positions)
    let mut collapsed_identical_paths = false;
    if paths.len() == 2 && paths[0] == paths[1] {
        collapsed_identical_paths = true;
        paths.pop();
        for read_info in &mut info_by_read {
            read_info.origin = GenomicRegion::new(0, read_info.origin.start, read_info.origin.end);
            read_info.consistent_with_multiple_haplotypes = false;
        }
    }

    let num_nodes = graph.num_nodes();
    let first_path = &paths[0];
    let nodes: Vec<VizNode> = (0..num_nodes as NodeId)
        .map(|node_id| {
            let seq = if node_id == 0 && first_path.first_node_id() == 0 {
                first_path.get_node_seq(graph, 0)
            } else if node_id as usize + 1 == num_nodes && first_path.last_node_id() == node_id {
                first_path.get_node_seq(graph, first_path.num_nodes() - 1)
            } else {
                graph.node_seq(node_id)
            };
            VizNode {
                is_loop: graph.has_edge(node_id, node_id),
                seq: seq.as_bytes().to_vec(),
            }
        })
        .collect();

    let mut panel_builds = Vec::with_capacity(paths.len());
    let mut total_trimmed_reads = 0;
    let mut any_consensus = false;
    for (panel_index, path) in paths.iter().enumerate() {
        let runs = encode_path_runs(path);
        let hap_seq = expand_panel_haplotype_seq(&nodes, &runs);
        let hap_len = hap_seq.len() as i32;

        let mut raw_reads: Vec<TrimmedReadState> = info_by_read
            .iter()
            .filter(|read_info| read_info.origin.contig_index == panel_index as i32)
            .filter_map(|read_info| extract_trimmed_read_state(graph, read_info, hap_len))
            .collect();

        // Stable sort by (start, end): keeps delta-coded starts minimal and preserves relative order for identical
        // (start, end) intervals so stable sorting by (end, start) during decoding reproduces exact REViewer lanes
        raw_reads.sort_by_key(|read| (read.start, read.end));
        total_trimmed_reads += raw_reads.len();

        let consensus = compute_consensus_mismatches(&hap_seq, &raw_reads);
        any_consensus |= !consensus.is_empty();
        let mut consensus_by_pos = vec![0u8; hap_seq.len()];
        for mismatch in &consensus {
            consensus_by_pos[mismatch.pos as usize] = mismatch.base;
        }
        let reads = raw_reads
            .iter()
            .map(|raw_read| build_residual_read(&hap_seq, &consensus_by_pos, raw_read))
            .collect();
        panel_builds.push(PanelBuild {
            runs,
            hap_seq,
            consensus,
            reads,
        });
    }

    if total_trimmed_reads == 0 {
        return Ok(None);
    }

    let mut flags = FLAG_HAS_STRAND;
    if collapsed_identical_paths {
        flags |= FLAG_COLLAPSED_IDENTICAL_PATHS;
    }
    if any_consensus {
        flags |= FLAG_HAS_CONSENSUS_EDITS;
    }

    let mut writer = ByteWriter::default();
    writer.write_u8((COMPRESSED_READ_VIZ_VERSION << 4) | (flags & 0x0f));

    // Section 1: Graph nodes
    writer.write_varint(nodes.len() as u32);
    for node in &nodes {
        let ascii = !node.seq.iter().all(|&base| is_standard_acgt(base));
        let mut node_flags = 0;
        if node.is_loop {
            node_flags |= NODE_FLAG_IS_LOOP;
        }
        if ascii {
            node_flags |= NODE_FLAG_IS_ASCII;
        }
        writer.write_u8(node_flags);
        writer.write_varint(node.seq.len() as u32);
        if ascii {
            writer.buf.extend_from_slice(&node.seq);
        } else {
            writer.write_packed_2bit(&node.seq);
        }
    }

    // Section 2: Panels
    writer.write_varint(panel_builds.len() as u32);
    for panel in &panel_builds {
        let hap_len = panel.hap_seq.len() as i32;

        // 2a. Run-length encoded haplotype path
        writer.write_varint(panel.runs.len() as u32);
        for run in &panel.runs {
            writer.write_varint(run.node_id);
            writer.write_varint(run.count);
        }

        // 2b. Majority-consensus mismatch positions (bases go at the head of this panel's base stream)
        let mut panel_bases = Vec::new();
        if any_consensus {
            writer.write_varint(panel.consensus.len() as u32);
            let mut prev_pos = 0;
            for (index, mismatch) in panel.consensus.iter().enumerate() {
                let delta = if index == 0 {
                    mismatch.pos
                } else {
                    mismatch.pos - prev_pos - 1
                };
                writer.write_varint(delta as u32);
                panel_bases.push(mismatch.base);
                prev_pos = mismatch.pos;
            }
        }

        // 2c. Reads
        writer.write_varint(panel.reads.len() as u32);

        // 2d. Per-read 4-bit flags (2 reads per byte)
        let mut num_open_spans = 0;
        for pair in panel.reads.chunks(2) {
            let mut packed = 0u8;
            for (half, read) in pair.iter().enumerate() {
                let mut nibble = 0u8;
                if read.is_reversed {
                    nibble |= READ_FLAG_IS_REVERSED;
                }
                if read.is_ambiguous {
                    nibble |= READ_FLAG_IS_AMBIGUOUS;
                }
                if read.end == hap_len {
                    nibble |= READ_FLAG_END_AT_HAP_LEN;
                } else {
                    num_open_spans += 1;
                }
                if read.is_offtarget {
                    nibble |= READ_FLAG_IS_OFFTARGET;
                }
                packed |= nibble << (half * 4);
            }
            writer.write_u8(packed);
        }

        // 2e. Delta-coded read start positions
        let mut prev_start = 0;
        for (index, read) in panel.reads.iter().enumerate() {
            let delta = if index == 0 {
                read.start
            } else {
                read.start - prev_start
            };
            writer.write_varint(delta as u32);
            prev_start = read.start;
        }

        // 2f. Open spans (for reads with end < hapLen)
        if num_open_spans > 0 {
            let mode_span = compute_mode_span(&panel.reads, hap_len);
            writer.write_varint(mode_span as u32);
            for read in &panel.reads {
                if read.end < hap_len {
                    writer.write_svarint((read.end - read.start) - mode_span);
                }
            }
        }

        // 2g. Residual edit ops (every read; 0 ops for a read without edits)
        for read in &panel.reads {
            writer.write_varint(read.ops.len() as u32);
            let mut cursor = 0;
            for op in &read.ops {
                let mut inline_len = 0u8;
                if op.op_type != OP_INSERTION {
                    inline_len = if op.length <= MAX_INLINE_OP_LEN {
                        op.length as u8
                    } else {
                        INLINE_LEN_ESCAPE
                    };
                }
                writer.write_u8((op.op_type << 5) | inline_len);
                writer.write_varint((op.rel_pos - cursor) as u32);
                if op.op_type != OP_INSERTION && inline_len == INLINE_LEN_ESCAPE {
                    writer.write_varint((op.length - i32::from(INLINE_LEN_ESCAPE)) as u32);
                }
                cursor = op.rel_pos + op.length;
            }
        }

        // 2h. Panel base stream: consensus bases + per-read (X/S bases, then matched non-ATCG IUPAC query bases)
        for read in &panel.reads {
            for op in &read.ops {
                if op.op_type == OP_MISMATCH || op.op_type == OP_SOFTCLIP {
                    panel_bases.extend_from_slice(&op.bases);
                }
            }
            panel_bases.extend_from_slice(&read.iupac_match_bases);
        }
        writer.write_base_stream(&panel_bases);
    }

    Ok(Some(base64_url_encode(&writer.buf)))
}

#[cfg(test)]
#[path = "compressed_read_viz_tests.rs"]
pub(crate) mod tests;
