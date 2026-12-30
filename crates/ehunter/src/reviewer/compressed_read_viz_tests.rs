//! The C++ CompressedReadViz decoder, as a test helper, and the port of `ehunter/tests/CompressedReadVizTest.cpp`.

use std::sync::Arc;

use graphtools::test_support::{make_graph, make_str_graph};
use graphtools::{Graph, Path};

use super::*;
use crate::core::read::MateNumber;
use crate::reviewer::aligns::test_support::{align, read};
use crate::reviewer::aligns::{Frag, FragPathAlign, GraphAlignPtr, ReadPathAlign, ReadWithAlign};
use crate::reviewer::lane_plot::{
    generate_blueprint, get_read_and_path_colors_of_node, segment_lanes, Feature, FeatureType,
    Lane, LanePlot, Segment, OFFTARGET_READ_COLOR,
};
use crate::{Error, Result};

// ---------------------------------------------------------------------------------------------------------------------
// The decoder (`reviewer/CompressedReadViz.cpp:180-290, 763-842, 1143-1707`)
// ---------------------------------------------------------------------------------------------------------------------

#[derive(Debug, Default)]
pub(crate) struct VizPanel {
    pub(crate) runs: Vec<VizPathRun>,
    consensus_mismatches: Vec<VizConsensusMismatch>,
    pub(crate) reads: Vec<VizRead>,
}

#[derive(Debug, Default)]
pub(crate) struct DecodedReadViz {
    version: u8,
    flags: u8,
    nodes: Vec<VizNode>,
    pub(crate) panels: Vec<VizPanel>,
}

impl DecodedReadViz {
    fn is_collapsed_identical_paths(&self) -> bool {
        self.flags & FLAG_COLLAPSED_IDENTICAL_PATHS != 0
    }

    fn has_strand(&self) -> bool {
        self.flags & FLAG_HAS_STRAND != 0
    }

    fn has_consensus_edits(&self) -> bool {
        self.flags & FLAG_HAS_CONSENSUS_EDITS != 0
    }
}

fn error(message: &str) -> Error {
    Error::msg(format!("CompressedReadViz: {message}"))
}

fn zigzag_decode(value: u32) -> i32 {
    ((value >> 1) ^ (value & 1).wrapping_neg()) as i32
}

struct ByteReader<'a> {
    buf: &'a [u8],
    pos: usize,
}

impl ByteReader<'_> {
    fn eof(&self) -> bool {
        self.pos >= self.buf.len()
    }

    fn remaining(&self) -> usize {
        self.buf.len() - self.pos
    }

    fn read_u8(&mut self) -> Result<u8> {
        let byte = *self
            .buf
            .get(self.pos)
            .ok_or_else(|| error("unexpected end of buffer"))?;
        self.pos += 1;
        Ok(byte)
    }

    fn read_varint(&mut self) -> Result<u32> {
        let mut result = 0u32;
        let mut shift = 0;
        loop {
            let byte = self.read_u8()?;
            if shift == 28 && byte & 0xf0 != 0 {
                return Err(error("varint exceeds uint32 range"));
            }
            result |= u32::from(byte & 0x7f) << shift;
            if byte & 0x80 == 0 {
                return Ok(result);
            }
            shift += 7;
        }
    }

    fn read_svarint(&mut self) -> Result<i32> {
        Ok(zigzag_decode(self.read_varint()?))
    }

    fn read_ascii(&mut self, len: usize) -> Result<Vec<u8>> {
        if len > self.remaining() {
            return Err(error("truncated ASCII string"));
        }
        let bytes = self.buf[self.pos..self.pos + len].to_vec();
        self.pos += len;
        Ok(bytes)
    }

    fn read_packed_2bit(&mut self, num_bases: usize) -> Result<Vec<u8>> {
        let num_bytes = num_bases.div_ceil(4);
        if num_bytes > self.remaining() {
            return Err(error("truncated 2-bit base stream"));
        }
        let bases = (0..num_bases)
            .map(|index| decode_acgt_2bit(self.buf[self.pos + (index >> 2)] >> ((index & 3) * 2)))
            .collect();
        self.pos += num_bytes;
        Ok(bases)
    }

    fn read_base_stream(&mut self, total_bases: usize) -> Result<Vec<u8>> {
        if total_bases == 0 {
            return Ok(Vec::new());
        }
        let num_non_acgt = self.read_varint()? as usize;
        if num_non_acgt > total_bases || num_non_acgt > self.remaining() / 2 {
            return Err(error("invalid non-ACGT base count"));
        }
        let mut non_acgt = Vec::with_capacity(num_non_acgt);
        let mut index = 0usize;
        for position in 0..num_non_acgt {
            let delta = self.read_varint()? as usize;
            let base = self.read_u8()?;
            index = if position == 0 {
                delta
            } else {
                index + 1 + delta
            };
            if index >= total_bases {
                return Err(error("non-ACGT index out of bounds"));
            }
            non_acgt.push((index, base));
        }
        let mut bases = self.read_packed_2bit(total_bases)?;
        for (index, base) in non_acgt {
            bases[index] = base;
        }
        Ok(bases)
    }
}

fn base64_url_decode(encoded: &str) -> Result<Vec<u8>> {
    let decode = |symbol: u8| -> Result<u32> {
        match symbol {
            b'A'..=b'Z' => Ok(u32::from(symbol - b'A')),
            b'a'..=b'z' => Ok(u32::from(symbol - b'a') + 26),
            b'0'..=b'9' => Ok(u32::from(symbol - b'0') + 52),
            b'-' | b'+' => Ok(62),
            b'_' | b'/' => Ok(63),
            _ => Err(error("invalid Base64 character")),
        }
    };
    let symbols = encoded.trim_end_matches('=').as_bytes();
    if symbols.len() % 4 == 1 {
        return Err(error("invalid Base64 length"));
    }
    let mut out = Vec::new();
    let mut chunks = symbols.chunks_exact(4);
    for chunk in &mut chunks {
        let triple = (decode(chunk[0])? << 18)
            | (decode(chunk[1])? << 12)
            | (decode(chunk[2])? << 6)
            | decode(chunk[3])?;
        out.extend([(triple >> 16) as u8, (triple >> 8) as u8, triple as u8]);
    }
    match *chunks.remainder() {
        [v0, v1] => out.push(((decode(v0)? << 2) | (decode(v1)? >> 4)) as u8),
        [v0, v1, v2] => {
            let (v0, v1, v2) = (decode(v0)?, decode(v1)?, decode(v2)?);
            out.push(((v0 << 2) | (v1 >> 4)) as u8);
            out.push((((v1 & 0x0f) << 4) | (v2 >> 2)) as u8);
        }
        _ => {}
    }
    Ok(out)
}

pub(crate) fn decode_compressed_read_viz(encoded: &str) -> Result<DecodedReadViz> {
    let raw = base64_url_decode(encoded)?;
    let mut reader = ByteReader { buf: &raw, pos: 0 };

    let header = reader.read_u8()?;
    let version = header >> 4;
    let flags = header & 0x0f;
    if version != COMPRESSED_READ_VIZ_VERSION {
        return Err(error(&format!("unsupported format version {version}")));
    }
    if flags & FLAG_DEFLATED != 0 {
        return Err(error("deflated flag is not supported in v1 decoder"));
    }
    let mut decoded = DecodedReadViz {
        version,
        flags,
        ..DecodedReadViz::default()
    };

    // Section 1: Graph nodes
    let num_nodes = reader.read_varint()?;
    if num_nodes == 0 || num_nodes as usize > reader.remaining() / 2 {
        return Err(error("invalid node count"));
    }
    for _ in 0..num_nodes {
        let node_flags = reader.read_u8()?;
        let seq_len = reader.read_varint()? as usize;
        let seq = if node_flags & NODE_FLAG_IS_ASCII != 0 {
            reader.read_ascii(seq_len)?
        } else {
            reader.read_packed_2bit(seq_len)?
        };
        decoded.nodes.push(VizNode {
            is_loop: node_flags & NODE_FLAG_IS_LOOP != 0,
            seq,
        });
    }

    // Section 2: Panels
    let num_panels = reader.read_varint()?;
    if num_panels == 0 || num_panels > 2 {
        return Err(error("invalid panel count"));
    }
    let has_consensus_section = flags & FLAG_HAS_CONSENSUS_EDITS != 0;
    for _ in 0..num_panels {
        let mut panel = VizPanel::default();

        let num_runs = reader.read_varint()?;
        if num_runs == 0 || num_runs as usize > reader.remaining() / 2 {
            return Err(error("invalid path run count"));
        }
        let mut checked_hap_len = 0u64;
        for _ in 0..num_runs {
            let node_id = reader.read_varint()?;
            let count = reader.read_varint()?;
            if node_id >= num_nodes || count == 0 {
                return Err(error("invalid path run"));
            }
            let node_len = decoded.nodes[node_id as usize].seq.len() as u64;
            if node_len > 0 && u64::from(count) > (10_000_000 - checked_hap_len) / node_len {
                return Err(error("haplotype length exceeds limit"));
            }
            checked_hap_len += node_len * u64::from(count);
            panel.runs.push(VizPathRun { node_id, count });
        }
        if checked_hap_len == 0 {
            return Err(error("empty haplotype sequence"));
        }

        let hap_seq = expand_panel_haplotype_seq(&decoded.nodes, &panel.runs);
        let hap_len = hap_seq.len() as i32;

        if has_consensus_section {
            let num_consensus = reader.read_varint()? as usize;
            if num_consensus > reader.remaining() {
                return Err(error("invalid consensus mismatch count"));
            }
            let mut pos = 0i32;
            for index in 0..num_consensus {
                let delta = reader.read_varint()? as i32;
                pos = if index == 0 { delta } else { pos + 1 + delta };
                if pos < 0 || pos >= hap_len || !is_standard_acgt(hap_seq[pos as usize]) {
                    return Err(error("consensus mismatch position out of range"));
                }
                panel
                    .consensus_mismatches
                    .push(VizConsensusMismatch { pos, base: b'N' });
            }
        }

        let num_reads = reader.read_varint()? as usize;
        if num_reads > reader.remaining() {
            return Err(error("read count exceeds payload size"));
        }

        panel.reads = vec![VizRead::default(); num_reads];
        let mut read_flags = vec![0u8; num_reads];
        let mut num_open_spans = 0;
        for byte_index in 0..num_reads.div_ceil(2) {
            let packed = reader.read_u8()?;
            for half in 0..2 {
                let index = byte_index * 2 + half;
                if index >= num_reads {
                    break;
                }
                let nibble = (packed >> (half * 4)) & 0x0f;
                read_flags[index] = nibble;
                let read = &mut panel.reads[index];
                read.is_reversed = nibble & READ_FLAG_IS_REVERSED != 0;
                read.is_ambiguous = nibble & READ_FLAG_IS_AMBIGUOUS != 0;
                read.is_offtarget = nibble & READ_FLAG_IS_OFFTARGET != 0;
                if nibble & READ_FLAG_END_AT_HAP_LEN == 0 {
                    num_open_spans += 1;
                }
            }
        }

        let mut start = 0i32;
        for (index, read) in panel.reads.iter_mut().enumerate() {
            let delta = reader.read_varint()? as i32;
            start = if index == 0 { delta } else { start + delta };
            if start < 0 || start >= hap_len {
                return Err(error("read start out of range"));
            }
            read.start = start;
        }

        let mode_span = if num_open_spans > 0 {
            reader.read_varint()? as i32
        } else {
            0
        };
        for (read, &flags) in panel.reads.iter_mut().zip(&read_flags) {
            if flags & READ_FLAG_END_AT_HAP_LEN != 0 {
                read.end = hap_len;
            } else {
                let span = mode_span + reader.read_svarint()?;
                if span <= 0 || read.start + span > hap_len {
                    return Err(error("read span out of range"));
                }
                read.end = read.start + span;
            }
        }

        let mut total_bases = panel.consensus_mismatches.len();
        let mut iupac_counts = vec![0usize; num_reads];
        for (read, iupac_count) in panel.reads.iter_mut().zip(&mut iupac_counts) {
            let span = read.end - read.start;
            let num_ops = reader.read_varint()? as usize;
            if num_ops > reader.remaining() / 2 {
                return Err(error("invalid edit op count"));
            }
            let mut cursor = 0i32;
            for _ in 0..num_ops {
                let tag = reader.read_u8()?;
                let op_type = tag >> 5;
                let inline_len = tag & 0x1f;
                if op_type > OP_REVERT {
                    return Err(error("unknown edit op type"));
                }
                let rel_pos = cursor + reader.read_varint()? as i32;
                let mut op_len = 0;
                if op_type != OP_INSERTION {
                    if inline_len == 0 {
                        return Err(error("non-insertion op has zero length"));
                    }
                    op_len = if inline_len == INLINE_LEN_ESCAPE {
                        i32::from(INLINE_LEN_ESCAPE) + reader.read_varint()? as i32
                    } else {
                        i32::from(inline_len)
                    };
                }
                if rel_pos < 0 || rel_pos + op_len > span {
                    return Err(error("edit op out of read bounds"));
                }
                read.ops.push(VizReadOp {
                    op_type,
                    rel_pos,
                    length: op_len,
                    bases: Vec::new(),
                });
                cursor = rel_pos + op_len;
                if op_type == OP_MISMATCH || op_type == OP_SOFTCLIP {
                    total_bases += op_len as usize;
                }
            }

            // Count matched non-ACGT reference positions in [read.start, read.end)
            let mut op_cursor = 0;
            for rel in 0..span {
                while op_cursor < read.ops.len()
                    && (read.ops[op_cursor].op_type == OP_INSERTION
                        || read.ops[op_cursor].rel_pos + read.ops[op_cursor].length <= rel)
                {
                    op_cursor += 1;
                }
                let covered_by_non_match = op_cursor < read.ops.len()
                    && read.ops[op_cursor].rel_pos <= rel
                    && matches!(
                        read.ops[op_cursor].op_type,
                        OP_MISMATCH | OP_DELETION | OP_SOFTCLIP
                    );
                if !covered_by_non_match && !is_standard_acgt(hap_seq[(read.start + rel) as usize])
                {
                    *iupac_count += 1;
                }
            }
            total_bases += *iupac_count;
        }

        let bases = reader.read_base_stream(total_bases)?;
        let mut base_offset = 0;
        for mismatch in &mut panel.consensus_mismatches {
            mismatch.base = bases[base_offset];
            base_offset += 1;
        }
        for (read, &iupac_count) in panel.reads.iter_mut().zip(&iupac_counts) {
            for op in &mut read.ops {
                if op.op_type == OP_MISMATCH || op.op_type == OP_SOFTCLIP {
                    op.bases = bases[base_offset..base_offset + op.length as usize].to_vec();
                    base_offset += op.length as usize;
                }
            }
            if iupac_count > 0 {
                read.iupac_match_bases = bases[base_offset..base_offset + iupac_count].to_vec();
                base_offset += iupac_count;
            }
        }
        decoded.panels.push(panel);
    }

    if !reader.eof() {
        return Err(error("trailing unread bytes in payload"));
    }
    Ok(decoded)
}

fn decode_compressed_read_viz_to_lane_plots(encoded: &str) -> Result<Vec<LanePlot>> {
    let viz = decode_compressed_read_viz(encoded)?;

    let mut loop_index = 0;
    let colors: Vec<(&'static str, &'static str)> = viz
        .nodes
        .iter()
        .map(|node| {
            let colors = get_read_and_path_colors_of_node(node.is_loop, loop_index);
            loop_index += i32::from(node.is_loop);
            colors
        })
        .collect();

    let mut lane_plots = Vec::new();
    for panel in &viz.panels {
        let hap_seq = expand_panel_haplotype_seq(&viz.nodes, &panel.runs);
        let hap_len = hap_seq.len();

        let mut node_at_pos: Vec<u32> = Vec::with_capacity(hap_len);
        let mut loop_total_units = vec![0i32; viz.nodes.len()];
        let mut loop_first_pos = vec![-1i32; viz.nodes.len()];
        let mut total_node_occurrences = 0usize;
        for run in &panel.runs {
            let node = &viz.nodes[run.node_id as usize];
            total_node_occurrences += run.count as usize;
            if node.is_loop {
                if loop_first_pos[run.node_id as usize] < 0 {
                    loop_first_pos[run.node_id as usize] = node_at_pos.len() as i32;
                }
                loop_total_units[run.node_id as usize] += run.count as i32;
            }
            for _ in 0..run.count {
                node_at_pos.extend(std::iter::repeat_n(run.node_id, node.seq.len()));
            }
        }

        let mut lane_plot = LanePlot::new();

        // Lane 0: repeat unit arrows
        let mut label_segments = Vec::new();
        for (node_id, node) in viz.nodes.iter().enumerate() {
            if node.is_loop && loop_total_units[node_id] > 0 {
                let mut feature = Feature::new(
                    FeatureType::Arrows,
                    node.seq.len() as i32 * loop_total_units[node_id],
                    "black",
                    "black",
                );
                feature.label = Some(format!("{} units", loop_total_units[node_id]).into_bytes());
                label_segments.push(Segment::new(loop_first_pos[node_id], vec![feature], 1.0));
            }
        }
        lane_plot.push(Lane {
            height: 12,
            segments: label_segments,
        });

        // Lane 1: haplotype path boxes
        let mut path_features = Vec::new();
        let mut occurrence_index = 0;
        for run in &panel.runs {
            let seq = &viz.nodes[run.node_id as usize].seq;
            for _ in 0..run.count {
                let feature_type = if occurrence_index == 0 {
                    FeatureType::RectWithLeftBreak
                } else if occurrence_index + 1 == total_node_occurrences {
                    FeatureType::RectWithRightBreak
                } else {
                    FeatureType::Rect
                };
                let mut feature = Feature::new(
                    feature_type,
                    seq.len() as i32,
                    colors[run.node_id as usize].1,
                    "black",
                );
                feature.label = Some(seq.clone());
                path_features.push(feature);
                occurrence_index += 1;
            }
        }
        lane_plot.push(Lane {
            height: 18,
            segments: vec![Segment::new(0, path_features, 1.0)],
        });

        let mut consensus_by_pos = vec![0u8; hap_len];
        for mismatch in &panel.consensus_mismatches {
            consensus_by_pos[mismatch.pos as usize] = mismatch.base;
        }

        let mut read_segments = Vec::new();
        for read in &panel.reads {
            let span = (read.end - read.start) as usize;
            let start = read.start as usize;
            let mut states = vec![BaseStateKind::Match; span];
            let mut labels = vec![b' '; span];
            let mut insertions = Vec::new();
            for rel in 0..span {
                let cons = consensus_by_pos[start + rel];
                if cons != 0 {
                    states[rel] = BaseStateKind::Mismatch;
                    labels[rel] = cons;
                }
            }
            for op in &read.ops {
                let positions = op.rel_pos as usize..(op.rel_pos + op.length) as usize;
                match op.op_type {
                    OP_MISMATCH | OP_SOFTCLIP => {
                        let state = if op.op_type == OP_MISMATCH {
                            BaseStateKind::Mismatch
                        } else {
                            BaseStateKind::Softclip
                        };
                        for (index, pos) in positions.enumerate() {
                            states[pos] = state;
                            labels[pos] = op.bases[index];
                        }
                    }
                    OP_DELETION => positions.for_each(|pos| {
                        states[pos] = BaseStateKind::Deletion;
                        labels[pos] = 0;
                    }),
                    OP_REVERT => positions.for_each(|pos| {
                        states[pos] = BaseStateKind::Match;
                        labels[pos] = b' ';
                    }),
                    OP_INSERTION => insertions.push(op.rel_pos as usize),
                    _ => {}
                }
            }

            let mut iupac_index = 0;
            for rel in 0..span {
                if states[rel] == BaseStateKind::Match && !is_standard_acgt(hap_seq[start + rel]) {
                    labels[rel] = read.iupac_match_bases[iupac_index];
                    iupac_index += 1;
                }
            }

            let match_color = |pos: usize| {
                if read.is_offtarget {
                    OFFTARGET_READ_COLOR
                } else {
                    colors[node_at_pos[start + pos] as usize].0
                }
            };
            let mut features = Vec::new();
            let mut ins_index = 0;
            let not_insertion_at = |pos: usize, ins_index: usize| {
                ins_index >= insertions.len() || insertions[ins_index] != pos
            };
            let mut rel = 0;
            while rel < span {
                while ins_index < insertions.len() && insertions[ins_index] == rel {
                    features.push(Feature::new(FeatureType::VerticalLine, 0, "none", "black"));
                    ins_index += 1;
                }
                let mut run_end = rel + 1;
                match states[rel] {
                    BaseStateKind::Deletion => {
                        while run_end < span
                            && states[run_end] == BaseStateKind::Deletion
                            && not_insertion_at(run_end, ins_index)
                        {
                            run_end += 1;
                        }
                        features.push(Feature::new(
                            FeatureType::Line,
                            (run_end - rel) as i32,
                            "none",
                            "black",
                        ));
                    }
                    BaseStateKind::Mismatch | BaseStateKind::Softclip => {
                        while run_end < span
                            && matches!(
                                states[run_end],
                                BaseStateKind::Mismatch | BaseStateKind::Softclip
                            )
                            && not_insertion_at(run_end, ins_index)
                        {
                            run_end += 1;
                        }
                        let mut feature = Feature::new(
                            FeatureType::Rect,
                            (run_end - rel) as i32,
                            "#cdcdcd",
                            "none",
                        );
                        feature.label = Some(labels[rel..run_end].to_vec());
                        features.push(feature);
                    }
                    BaseStateKind::Match => {
                        let color = match_color(rel);
                        while run_end < span
                            && states[run_end] == BaseStateKind::Match
                            && match_color(run_end) == color
                            && not_insertion_at(run_end, ins_index)
                        {
                            run_end += 1;
                        }
                        let mut feature =
                            Feature::new(FeatureType::Rect, (run_end - rel) as i32, color, "none");
                        feature.label = Some(labels[rel..run_end].to_vec());
                        features.push(feature);
                    }
                }
                rel = run_end;
            }
            while ins_index < insertions.len() && insertions[ins_index] == span {
                features.push(Feature::new(FeatureType::VerticalLine, 0, "none", "black"));
                ins_index += 1;
            }

            let opacity = if read.is_ambiguous { 0.7 } else { 1.0 };
            read_segments.push(Segment::new(read.start, features, opacity));
        }

        // Exact REViewer greedy lane packing
        lane_plot.extend(segment_lanes(read_segments));

        lane_plots.push(lane_plot);
    }
    Ok(lane_plots)
}

// ---------------------------------------------------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
struct FlattenedBase {
    feature_type: FeatureType,
    fill: &'static str,
    stroke: &'static str,
    label: u8,
}

#[derive(Debug, Clone, PartialEq)]
struct FlattenedSegment {
    start: i32,
    end: i32,
    opacity: f64,
    bases: Vec<FlattenedBase>,
    insertion_positions: Vec<i32>,
}

fn flatten_read_segment(segment: &Segment) -> FlattenedSegment {
    let mut out = FlattenedSegment {
        start: segment.start,
        end: segment.end,
        opacity: segment.opacity,
        bases: Vec::new(),
        insertion_positions: Vec::new(),
    };
    let mut pos = segment.start;
    for feature in &segment.features {
        if feature.feature_type == FeatureType::VerticalLine {
            out.insertion_positions.push(pos);
            continue;
        }
        for index in 0..feature.length as usize {
            let label = feature
                .label
                .as_ref()
                .and_then(|label| label.get(index).copied())
                .unwrap_or(b' ');
            out.bases.push(FlattenedBase {
                feature_type: feature.feature_type,
                fill: feature.fill,
                stroke: feature.stroke,
                label,
            });
        }
        pos += feature.length;
    }
    out
}

fn assert_lane_plots_visually_identical(expected: &LanePlot, actual: &LanePlot) {
    assert_eq!(expected.len(), actual.len());
    for (lane_index, (expected_lane, actual_lane)) in expected.iter().zip(actual).enumerate() {
        assert_eq!(
            expected_lane.height, actual_lane.height,
            "lane {lane_index}"
        );
        assert_eq!(
            expected_lane.segments.len(),
            actual_lane.segments.len(),
            "lane {lane_index}"
        );
        for (expected_segment, actual_segment) in
            expected_lane.segments.iter().zip(&actual_lane.segments)
        {
            if lane_index < 2 {
                // Label lane (0) and haplotype path lane (1) must match feature-for-feature
                assert_eq!(expected_segment, actual_segment, "lane {lane_index}");
            } else {
                assert_eq!(
                    flatten_read_segment(expected_segment),
                    flatten_read_segment(actual_segment),
                    "lane {lane_index}"
                );
            }
        }
    }
}

fn make_flank(len: usize, pattern: &str) -> String {
    pattern.chars().cycle().take(len).collect()
}

/// A left flank, a CAG repeat and a right flank
fn three_node_graph(left_flank: &str, motif: &str, right_flank: &str) -> Graph {
    make_graph(&[left_flank, motif, right_flank], &[(0, 1), (1, 1), (1, 2)])
}

/// `SimpleRepeatVizTest`: 100 bp flanks around a CAG repeat
struct SimpleRepeatViz {
    left_flank: String,
    right_flank: String,
    graph: Graph,
}

fn simple_repeat_viz() -> SimpleRepeatViz {
    let left_flank = make_flank(100, "ACGTACGTTA");
    let right_flank = make_flank(100, "TTGCATGCGA");
    let graph = three_node_graph(&left_flank, "CAG", &right_flank);
    SimpleRepeatViz {
        left_flank,
        right_flank,
        graph,
    }
}

fn path(graph: &Graph, nodes: &[u32], end: i32) -> Path {
    Path::new(graph, 0, nodes, end)
}

/// A read pair whose reads have the given bases, orientations and alignments
fn frag_of(
    frag_id: &str,
    read_bases: &str,
    read_is_reversed: bool,
    read_align: &GraphAlignPtr,
    mate_bases: &str,
    mate_is_reversed: bool,
    mate_align: &GraphAlignPtr,
) -> Frag {
    Frag {
        read: ReadWithAlign {
            read: read(frag_id, MateNumber::FirstMate, read_bases, read_is_reversed),
            align: (**read_align).clone(),
        },
        mate: ReadWithAlign {
            read: read(
                frag_id,
                MateNumber::SecondMate,
                mate_bases,
                mate_is_reversed,
            ),
            align: (**mate_align).clone(),
        },
        is_offtarget_irr_pair: false,
    }
}

fn frag_path_align(
    graph: &Graph,
    hap: &Path,
    path_index: usize,
    read_align: (usize, &GraphAlignPtr),
    mate_align: (usize, &GraphAlignPtr),
) -> FragPathAlign {
    FragPathAlign {
        read_align: ReadPathAlign::new(graph, hap, path_index, read_align.0, read_align.1.clone()),
        mate_align: ReadPathAlign::new(graph, hap, path_index, mate_align.0, mate_align.1.clone()),
    }
}

fn assignment(frag_ids: &[&str], align_indexes: &[usize]) -> FragAssignment {
    FragAssignment {
        frag_ids: frag_ids.iter().map(|&frag_id| frag_id.to_owned()).collect(),
        align_index_by_frag: align_indexes.to_vec(),
    }
}

fn ptr(graph: &Graph, start: i32, cigar: &str) -> GraphAlignPtr {
    Arc::new(align(graph, start, cigar))
}

fn sub(text: &str, pos: usize, len: usize) -> &str {
    &text[pos..pos + len]
}

/// Encodes the reads, and checks that the decoded panels look the same as those of `generate_blueprint`. Returns the
/// decoded data and the lane plots made from it
fn assert_round_trip_matches_blueprint(
    graph: &Graph,
    paths: Vec<Path>,
    frag_by_id: &FragById,
    frag_assignment: &FragAssignment,
    frag_path_aligns_by_id: &FragPathAlignsById,
) -> (DecodedReadViz, Vec<LanePlot>) {
    let encoded = encode_compressed_read_viz(
        graph,
        paths.clone(),
        frag_by_id,
        frag_assignment,
        frag_path_aligns_by_id,
    )
    .unwrap()
    .unwrap();
    let expected_plots = generate_blueprint(
        graph,
        paths,
        frag_by_id,
        frag_assignment,
        frag_path_aligns_by_id,
    )
    .unwrap();
    let actual_plots = decode_compressed_read_viz_to_lane_plots(&encoded).unwrap();
    assert_eq!(expected_plots.len(), actual_plots.len());
    for (expected, actual) in expected_plots.iter().zip(&actual_plots) {
        assert_lane_plots_visually_identical(expected, actual);
    }
    (decode_compressed_read_viz(&encoded).unwrap(), actual_plots)
}

#[test]
fn base64_round_trip_all_remainder_lengths() {
    for len in [0usize, 1, 2, 3, 4, 5, 17, 256] {
        let data: Vec<u8> = (0..len)
            .map(|index| ((index * 37 + 13) & 0xff) as u8)
            .collect();
        let encoded = base64_url_encode(&data);
        assert!(!encoded.contains(['=', '+', '/']));
        assert_eq!(data, base64_url_decode(&encoded).unwrap());
    }
    assert!(base64_url_decode("A").is_err());
    assert!(base64_url_decode("AB!D").is_err());
}

#[test]
fn empty_reads_returns_nullopt() {
    let viz = simple_repeat_viz();
    let hap = path(&viz.graph, &[0, 1, 1, 2], 100);
    let encoded = encode_compressed_read_viz(
        &viz.graph,
        vec![hap],
        &FragById::new(),
        &FragAssignment::default(),
        &FragPathAlignsById::new(),
    );
    assert_eq!(Ok(None), encoded);
}

#[test]
fn heterozygous_locus_exact_parity_and_strand_preservation() {
    let SimpleRepeatViz {
        left_flank,
        right_flank,
        graph,
    } = simple_repeat_viz();
    let hap0 = path(&graph, &[0, 1, 1, 2], 100);
    let hap1 = path(&graph, &[0, 1, 1, 1, 1, 1, 2], 100);
    let paths = vec![hap0.clone(), hap1.clone()];

    // frag1: unambiguous spanning read on hap0 (forward), mate in right flank (filtered out)
    let r1_seq = format!(
        "{}CAGCAG{}",
        sub(&left_flank, 70, 30),
        sub(&right_flank, 0, 30)
    );
    let r1_align = ptr(&graph, 70, "0[30M]1[3M]1[3M]2[30M]");
    let m1_align = ptr(&graph, 50, "2[30M]");
    // frag2: unambiguous spanning read on hap1 (reverse strand), mate flanking on hap1 (forward)
    let r2_seq = format!(
        "{}CAGCAGCAGCAGCAG{}",
        sub(&left_flank, 80, 20),
        sub(&right_flank, 0, 25)
    );
    let r2_align = ptr(&graph, 80, "0[20M]1[3M]1[3M]1[3M]1[3M]1[3M]2[25M]");
    let m2_seq = format!("CAGCAG{}", sub(&right_flank, 0, 40));
    let m2_align = ptr(&graph, 0, "1[3M]1[3M]2[40M]");
    // frag3: ambiguous read (fits both hap0 and hap1), assigned to hap0, reverse strand
    let r3_seq = format!("{}CAGCAG", sub(&left_flank, 60, 40));
    let r3_align = ptr(&graph, 60, "0[40M]1[3M]1[3M]");
    let m3_align = ptr(&graph, 10, "0[30M]");

    let frag_by_id = FragById::from([
        (
            "frag1".to_owned(),
            frag_of(
                "frag1",
                &r1_seq,
                false,
                &r1_align,
                sub(&right_flank, 50, 30),
                true,
                &m1_align,
            ),
        ),
        (
            "frag2".to_owned(),
            frag_of("frag2", &r2_seq, true, &r2_align, &m2_seq, false, &m2_align),
        ),
        (
            "frag3".to_owned(),
            frag_of(
                "frag3",
                &r3_seq,
                true,
                &r3_align,
                sub(&left_flank, 10, 30),
                false,
                &m3_align,
            ),
        ),
    ]);
    let frag_path_aligns_by_id = FragPathAlignsById::from([
        (
            "frag1".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap0,
                0,
                (0, &r1_align),
                (3, &m1_align),
            )],
        ),
        (
            "frag2".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap1,
                1,
                (0, &r2_align),
                (4, &m2_align),
            )],
        ),
        (
            "frag3".to_owned(),
            vec![
                frag_path_align(&graph, &hap0, 0, (0, &r3_align), (0, &m3_align)),
                frag_path_align(&graph, &hap1, 1, (0, &r3_align), (0, &m3_align)),
            ],
        ),
    ]);
    let frag_assignment = assignment(&["frag1", "frag2", "frag3"], &[0, 0, 0]);

    let (decoded, _) = assert_round_trip_matches_blueprint(
        &graph,
        paths,
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    );
    assert_eq!(COMPRESSED_READ_VIZ_VERSION, decoded.version);
    assert!(decoded.has_strand());
    assert!(!decoded.is_collapsed_identical_paths());
    assert_eq!(2, decoded.panels.len());
    assert_eq!(2, decoded.panels[0].reads.len());
    assert_eq!(2, decoded.panels[1].reads.len());

    // Panel 0: frag3 starts at 10 (reverse, ambiguous), frag1 starts at 20 (forward, unambiguous)
    let panel0 = &decoded.panels[0].reads;
    assert_eq!(
        (10, true, true),
        (
            panel0[0].start,
            panel0[0].is_reversed,
            panel0[0].is_ambiguous
        )
    );
    assert_eq!(
        (20, false, false),
        (
            panel0[1].start,
            panel0[1].is_reversed,
            panel0[1].is_ambiguous
        )
    );
    // Panel 1: r2 starts at 30 (reverse), m2 starts at 59 (forward)
    let panel1 = &decoded.panels[1].reads;
    assert_eq!((30, true), (panel1[0].start, panel1[0].is_reversed));
    assert_eq!((59, false), (panel1[1].start, panel1[1].is_reversed));
}

#[test]
fn homozygous_identical_paths_collapse_to_one_combined_panel() {
    let SimpleRepeatViz {
        left_flank,
        right_flank,
        graph,
    } = simple_repeat_viz();
    let hap = path(&graph, &[0, 1, 1, 1, 2], 100);
    let paths = vec![hap.clone(), hap.clone()];

    let r1_seq = format!(
        "{}CAGCAGCAG{}",
        sub(&left_flank, 70, 30),
        sub(&right_flank, 0, 20)
    );
    let r1_align = ptr(&graph, 70, "0[30M]1[3M]1[3M]1[3M]2[20M]");
    let m1_align = ptr(&graph, 60, "2[20M]");
    let r2_seq = format!(
        "{}CAGCAGCAG{}",
        sub(&left_flank, 65, 35),
        sub(&right_flank, 0, 25)
    );
    let r2_align = ptr(&graph, 65, "0[35M]1[3M]1[3M]1[3M]2[25M]");
    let m2_align = ptr(&graph, 60, "2[20M]");

    let frag_by_id = FragById::from([
        (
            "frag1".to_owned(),
            frag_of(
                "frag1",
                &r1_seq,
                false,
                &r1_align,
                sub(&right_flank, 60, 20),
                true,
                &m1_align,
            ),
        ),
        (
            "frag2".to_owned(),
            frag_of(
                "frag2",
                &r2_seq,
                true,
                &r2_align,
                sub(&right_flank, 60, 20),
                false,
                &m2_align,
            ),
        ),
    ]);
    // frag1 assigned to path 0, frag2 assigned to path 1 (simulating REViewer's random split)
    let frag_path_aligns_by_id = FragPathAlignsById::from([
        (
            "frag1".to_owned(),
            vec![
                frag_path_align(&graph, &hap, 0, (0, &r1_align), (4, &m1_align)),
                frag_path_align(&graph, &hap, 1, (0, &r1_align), (4, &m1_align)),
            ],
        ),
        (
            "frag2".to_owned(),
            vec![
                frag_path_align(&graph, &hap, 0, (0, &r2_align), (4, &m2_align)),
                frag_path_align(&graph, &hap, 1, (0, &r2_align), (4, &m2_align)),
            ],
        ),
    ]);
    let frag_assignment = assignment(&["frag1", "frag2"], &[0, 1]);

    let encoded = encode_compressed_read_viz(
        &graph,
        paths.clone(),
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    )
    .unwrap()
    .unwrap();
    let decoded = decode_compressed_read_viz(&encoded).unwrap();
    assert!(decoded.is_collapsed_identical_paths());
    assert_eq!(1, decoded.panels.len());
    let reads = &decoded.panels[0].reads;
    assert_eq!(2, reads.len());
    // Both reads combined with full opacity (not ambiguous) and strands preserved
    assert_eq!(
        (15, true, false),
        (reads[0].start, reads[0].is_reversed, reads[0].is_ambiguous)
    );
    assert_eq!(
        (20, false, false),
        (reads[1].start, reads[1].is_reversed, reads[1].is_ambiguous)
    );

    // Compare union of read visuals with generate_blueprint() across both panels
    let blueprint = generate_blueprint(
        &graph,
        paths,
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    )
    .unwrap();
    let decoded_plots = decode_compressed_read_viz_to_lane_plots(&encoded).unwrap();
    assert_eq!(1, decoded_plots.len());

    let mut expected_reads: Vec<FlattenedSegment> = blueprint
        .iter()
        .flat_map(|panel_plot| &panel_plot[2..])
        .flat_map(|lane| &lane.segments)
        .map(|segment| FlattenedSegment {
            // The collapsed panel uses full opacity
            opacity: 1.0,
            ..flatten_read_segment(segment)
        })
        .collect();
    let mut actual_reads: Vec<FlattenedSegment> = decoded_plots[0][2..]
        .iter()
        .flat_map(|lane| &lane.segments)
        .map(flatten_read_segment)
        .collect();
    expected_reads.sort_by_key(|segment| (segment.start, segment.end));
    actual_reads.sort_by_key(|segment| (segment.start, segment.end));
    assert_eq!(expected_reads, actual_reads);
}

#[test]
fn offtarget_reads_round_trip_and_keep_their_color() {
    let SimpleRepeatViz {
        left_flank,
        right_flank,
        graph,
    } = simple_repeat_viz();
    let hap = path(&graph, &[0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2], 100);
    let paths = vec![hap.clone()];

    // frag1: read from the left flank into the repeat, mate in the right flank (outside the drawn window)
    let r1_seq = format!("{}CAGCAG", sub(&left_flank, 70, 30));
    let r1_align = ptr(&graph, 70, "0[30M]1[3M]1[3M]");
    let m1_align = ptr(&graph, 60, "2[20M]");
    // frag2: off-target in-repeat read pair
    let r2_align = ptr(&graph, 0, "1[3M]1[3M]1[3M]");
    let m2_align = ptr(&graph, 1, "1[2M]1[3M]1[3M]1[1M]");

    let mut frag2 = frag_of(
        "frag2",
        "CAGCAGCAG",
        false,
        &r2_align,
        "AGCAGCAGC",
        true,
        &m2_align,
    );
    frag2.is_offtarget_irr_pair = true;
    let frag_by_id = FragById::from([
        (
            "frag1".to_owned(),
            frag_of(
                "frag1",
                &r1_seq,
                false,
                &r1_align,
                sub(&right_flank, 60, 20),
                true,
                &m1_align,
            ),
        ),
        ("frag2".to_owned(), frag2),
    ]);
    let frag_path_aligns_by_id = FragPathAlignsById::from([
        (
            "frag1".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap,
                0,
                (0, &r1_align),
                (11, &m1_align),
            )],
        ),
        (
            "frag2".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap,
                0,
                (3, &r2_align),
                (6, &m2_align),
            )],
        ),
    ]);
    let frag_assignment = assignment(&["frag1", "frag2"], &[0, 0]);

    let (decoded, actual_plots) = assert_round_trip_matches_blueprint(
        &graph,
        paths,
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    );
    assert_eq!(1, decoded.panels.len());
    assert_eq!(3, decoded.panels[0].reads.len());
    let mut num_offtarget_reads = 0;
    for read in &decoded.panels[0].reads {
        assert!(read.ops.is_empty());
        num_offtarget_reads += i32::from(read.is_offtarget);
        assert_eq!(
            read.start >= 56,
            read.is_offtarget,
            "read at {}",
            read.start
        );
    }
    assert_eq!(2, num_offtarget_reads);

    // Off-target reads are drawn in OFFTARGET_READ_COLOR by both generate_blueprint() and the decoder
    let num_offtarget_colored_features = actual_plots[0][2..]
        .iter()
        .flat_map(|lane| &lane.segments)
        .flat_map(|segment| &segment.features)
        .filter(|feature| feature.fill == OFFTARGET_READ_COLOR)
        .count();
    assert_eq!(2, num_offtarget_colored_features);
}

#[test]
fn all_edit_types_overhanging_softclips_long_ops_and_non_acgt_bases() {
    let SimpleRepeatViz {
        left_flank,
        right_flank,
        graph,
    } = simple_repeat_viz();
    let hap = path(&graph, &[0, 1, 1, 1, 1, 2], 100);
    let paths = vec![hap.clone()];

    // Read 1: overhanging left softclip (20S at offset 60 -> -10), 1bp mismatch + 'N' mismatch, 2bp insertion, 1bp
    // deletion, 35bp long mismatch (>30 to test the inline length escape), overhanging right softclip (10S)
    let r1_bases = "G".repeat(20)
        + sub(&left_flank, 60, 10)
        + "TN"
        + sub(&left_flank, 72, 28)
        + "CAG"
        + "CA"
        + "TT"
        + "G"
        + "C"
        + "G"
        + "CAG"
        + &"A".repeat(35)
        + sub(&right_flank, 35, 15)
        + "NNNNNGGGGG";
    let r1_align = ptr(
        &graph,
        60,
        "0[20S10M2X28M]1[3M]1[2M2I1M]1[1M1D1M]1[3M]2[35X15M10S]",
    );
    // Read 2: trailing softclip visible inside plot (with 'N') and insertion right between two mismatches
    let r2_bases = format!(
        "{}CAGCAGCAGCAG{}GAATNCGTN",
        sub(&left_flank, 85, 15),
        sub(&right_flank, 0, 5)
    );
    let r2_align = ptr(&graph, 85, "0[15M]1[3M]1[3M]1[3M]1[3M]2[5M1X2I1X5S]");
    let flank_mate = ptr(&graph, 60, "2[20M]");

    let frag_by_id = FragById::from([
        (
            "f1".to_owned(),
            frag_of(
                "f1",
                &r1_bases,
                false,
                &r1_align,
                sub(&right_flank, 60, 20),
                true,
                &flank_mate,
            ),
        ),
        (
            "f2".to_owned(),
            frag_of(
                "f2",
                &r2_bases,
                true,
                &r2_align,
                sub(&right_flank, 60, 20),
                false,
                &flank_mate,
            ),
        ),
    ]);
    let frag_path_aligns_by_id = FragPathAlignsById::from([
        (
            "f1".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap,
                0,
                (0, &r1_align),
                (5, &flank_mate),
            )],
        ),
        (
            "f2".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap,
                0,
                (0, &r2_align),
                (5, &flank_mate),
            )],
        ),
    ]);
    let frag_assignment = assignment(&["f1", "f2"], &[0, 0]);

    let (decoded, _) = assert_round_trip_matches_blueprint(
        &graph,
        paths,
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    );
    assert_eq!(1, decoded.panels.len());
    assert_eq!(2, decoded.panels[0].reads.len());
}

#[test]
fn majority_consensus_dedup_with_revert_override_and_deletion() {
    let SimpleRepeatViz {
        left_flank,
        right_flank,
        graph,
    } = simple_repeat_viz();
    let hap = path(&graph, &[0, 1, 1, 1, 1, 2], 100);
    let paths = vec![hap.clone()];
    let flank_mate = ptr(&graph, 60, "2[20M]");
    let mate_bases = sub(&right_flank, 60, 20);

    let mut frag_by_id = FragById::new();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();
    let mut frag_ids = Vec::new();
    let mut add = |frag_id: String, seq: String, is_reversed: bool, aln: GraphAlignPtr| {
        frag_by_id.insert(
            frag_id.clone(),
            frag_of(
                &frag_id,
                &seq,
                is_reversed,
                &aln,
                mate_bases,
                false,
                &flank_mate,
            ),
        );
        frag_path_aligns_by_id.insert(
            frag_id.clone(),
            vec![frag_path_align(
                &graph,
                &hap,
                0,
                (0, &aln),
                (5, &flank_mate),
            )],
        );
        frag_ids.push(frag_id);
    };

    // 4 reads with clonal C->G mismatch at first base of 2nd repeat unit (clipped hap pos 53)
    for index in 0..4usize {
        let offset = 60 + index * 2;
        let seq = format!(
            "{}CAGGAGCAGCAG{}",
            &left_flank[offset..100],
            sub(&right_flank, 0, 20)
        );
        let cigar = format!("0[{}M]1[3M]1[1X2M]1[3M]1[3M]2[20M]", 100 - offset);
        add(
            format!("clonal_{index}"),
            seq,
            index % 2 == 1,
            ptr(&graph, offset as i32, &cigar),
        );
    }
    // 1 read that matches reference at pos 53 (must trigger a revert op)
    add(
        "revert".into(),
        format!(
            "{}CAGCAGCAGCAG{}",
            sub(&left_flank, 70, 30),
            sub(&right_flank, 0, 20)
        ),
        false,
        ptr(&graph, 70, "0[30M]1[3M]1[3M]1[3M]1[3M]2[20M]"),
    );
    // 1 read with a different mismatch 'T' at pos 53 (overrides consensus 'G')
    add(
        "override".into(),
        format!(
            "{}CAGTAGCAGCAG{}",
            sub(&left_flank, 72, 28),
            sub(&right_flank, 0, 20)
        ),
        true,
        ptr(&graph, 72, "0[28M]1[3M]1[1X2M]1[3M]1[3M]2[20M]"),
    );
    // 1 read with a deletion at pos 53 (must override consensus 'G' with Deletion)
    add(
        "del".into(),
        format!(
            "{}CAGAGCAGCAG{}",
            sub(&left_flank, 74, 26),
            sub(&right_flank, 0, 20)
        ),
        false,
        ptr(&graph, 74, "0[26M]1[3M]1[1D2M]1[3M]1[3M]2[20M]"),
    );

    let num_frags = frag_ids.len();
    let frag_assignment = FragAssignment {
        frag_ids,
        align_index_by_frag: vec![0; num_frags],
    };
    let (decoded, _) = assert_round_trip_matches_blueprint(
        &graph,
        paths,
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    );
    assert!(decoded.has_consensus_edits());
    assert_eq!(
        vec![VizConsensusMismatch {
            pos: 53,
            base: b'G'
        }],
        decoded.panels[0].consensus_mismatches
    );

    // The 4 clonal reads should have zero residual ops
    let reads = &decoded.panels[0].reads;
    assert_eq!(4, reads.iter().filter(|read| read.ops.is_empty()).count());
    assert_eq!(
        1,
        reads
            .iter()
            .flat_map(|read| &read.ops)
            .filter(|op| op.op_type == OP_REVERT)
            .count()
    );
}

#[test]
fn compound_multi_repeat_locus_exact_parity() {
    // HTT-like 5-node graph: leftFlank -> (CAG)* -> CAACAG -> (CCG)* -> rightFlank
    let left_flank = make_flank(80, "GCTAGCTAGG");
    let right_flank = make_flank(80, "TAGCTAGCTT");
    let graph = make_graph(
        &[&left_flank, "CAG", "CAACAG", "CCG", &right_flank],
        &[(0, 1), (1, 1), (1, 2), (2, 3), (3, 3), (3, 4)],
    );
    let hap0 = path(&graph, &[0, 1, 1, 2, 3, 3, 4], 80);
    let hap1 = path(&graph, &[0, 1, 1, 1, 2, 3, 3, 3, 4], 80);
    let paths = vec![hap0.clone(), hap1.clone()];

    let r0_seq = format!(
        "{}CAGCAGCAACAGCCGCCG{}",
        sub(&left_flank, 50, 30),
        sub(&right_flank, 0, 20)
    );
    let r0_align = ptr(&graph, 50, "0[30M]1[3M]1[3M]2[6M]3[3M]3[3M]4[20M]");
    let r1_seq = format!(
        "{}CAGCAGCAGCAACAGCCGCCGCCG{}",
        sub(&left_flank, 55, 25),
        sub(&right_flank, 0, 25)
    );
    let r1_align = ptr(
        &graph,
        55,
        "0[25M]1[3M]1[3M]1[3M]2[6M]3[3M]3[3M]3[3M]4[25M]",
    );
    let flank_mate = ptr(&graph, 55, "4[20M]");

    let frag_by_id = FragById::from([
        (
            "f0".to_owned(),
            frag_of(
                "f0",
                &r0_seq,
                false,
                &r0_align,
                sub(&right_flank, 55, 20),
                true,
                &flank_mate,
            ),
        ),
        (
            "f1".to_owned(),
            frag_of(
                "f1",
                &r1_seq,
                true,
                &r1_align,
                sub(&right_flank, 55, 20),
                false,
                &flank_mate,
            ),
        ),
    ]);
    let frag_path_aligns_by_id = FragPathAlignsById::from([
        (
            "f0".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap0,
                0,
                (0, &r0_align),
                (6, &flank_mate),
            )],
        ),
        (
            "f1".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap1,
                1,
                (0, &r1_align),
                (8, &flank_mate),
            )],
        ),
    ]);
    let frag_assignment = assignment(&["f0", "f1"], &[0, 0]);

    let (decoded, _) = assert_round_trip_matches_blueprint(
        &graph,
        paths,
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    );
    assert_eq!(2, decoded.panels.len());
}

#[test]
fn iupac_motif_and_flank_n_bases_exact_parity() {
    // RFC1-like IUPAC repeat (AARRG)* + 'N' in left flank
    let mut left_flank = make_flank(80, "ACGTACGTAC").into_bytes();
    left_flank[75] = b'N'; // inside kept 50 bp left flank (clipped pos 45)
    let left_flank = String::from_utf8(left_flank).unwrap();
    let right_flank = make_flank(80, "TGCATGCATG");
    let graph = three_node_graph(&left_flank, "AARRG", &right_flank);
    let hap = path(&graph, &[0, 1, 1, 1, 2], 80);
    let paths = vec![hap.clone()];

    // Read 1: matches 'G' at flank N, matches 'AAAGG', 'AAGAG', 'AAAAG' across AARRG copies
    let mut r1_left = sub(&left_flank, 60, 20).as_bytes().to_vec();
    r1_left[15] = b'G';
    let r1_seq = String::from_utf8(r1_left).unwrap()
        + "AAAGG"
        + "AAGAG"
        + "AAAAG"
        + sub(&right_flank, 0, 20);
    let r1_align = ptr(&graph, 60, "0[20M]1[5M]1[5M]1[5M]2[20M]");
    // Read 2: has a deletion over an 'R' IUPAC base and a mismatch over another 'R' base
    let r2_seq = format!(
        "{}AARGAACGGAAGGG{}",
        sub(&left_flank, 70, 10),
        sub(&right_flank, 0, 15)
    );
    let r2_align = ptr(&graph, 70, "0[10M]1[2M1D2M]1[2M1X2M]1[5M]2[15M]");
    let flank_mate = ptr(&graph, 55, "2[20M]");

    let frag_by_id = FragById::from([
        (
            "f1".to_owned(),
            frag_of(
                "f1",
                &r1_seq,
                false,
                &r1_align,
                sub(&right_flank, 55, 20),
                true,
                &flank_mate,
            ),
        ),
        (
            "f2".to_owned(),
            frag_of(
                "f2",
                &r2_seq,
                true,
                &r2_align,
                sub(&right_flank, 55, 20),
                false,
                &flank_mate,
            ),
        ),
    ]);
    let frag_path_aligns_by_id = FragPathAlignsById::from([
        (
            "f1".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap,
                0,
                (0, &r1_align),
                (4, &flank_mate),
            )],
        ),
        (
            "f2".to_owned(),
            vec![frag_path_align(
                &graph,
                &hap,
                0,
                (0, &r2_align),
                (4, &flank_mate),
            )],
        ),
    ]);
    let frag_assignment = assignment(&["f1", "f2"], &[0, 0]);

    let (decoded, _) = assert_round_trip_matches_blueprint(
        &graph,
        paths,
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    );
    assert_eq!(1, decoded.panels.len());
}

#[test]
fn short_flanks_zero_copy_repeat_and_empty_second_panel() {
    // Flanks shorter than 50 bp (20 bp each) + heterozygous 0/2 copies with all reads on panel 0
    let left_flank = make_flank(20, "ACGT");
    let right_flank = make_flank(20, "TGCA");
    let graph = make_str_graph(&left_flank, "CAG", &right_flank);
    let hap0 = path(&graph, &[0, 2], 20);
    let hap1 = path(&graph, &[0, 1, 1, 2], 20);
    let paths = vec![hap0.clone(), hap1];

    let r0_seq = format!("{}{}", sub(&left_flank, 5, 15), sub(&right_flank, 0, 15));
    let r0_align = ptr(&graph, 5, "0[15M]2[15M]");
    let flank_mate = ptr(&graph, 0, "2[10M]");
    let frag_by_id = FragById::from([(
        "f0".to_owned(),
        frag_of(
            "f0",
            &r0_seq,
            false,
            &r0_align,
            sub(&right_flank, 0, 10),
            true,
            &flank_mate,
        ),
    )]);
    let frag_path_aligns_by_id = FragPathAlignsById::from([(
        "f0".to_owned(),
        vec![frag_path_align(
            &graph,
            &hap0,
            0,
            (0, &r0_align),
            (1, &flank_mate),
        )],
    )]);
    let frag_assignment = assignment(&["f0"], &[0]);

    let (decoded, _) = assert_round_trip_matches_blueprint(
        &graph,
        paths,
        &frag_by_id,
        &frag_assignment,
        &frag_path_aligns_by_id,
    );
    assert_eq!(2, decoded.panels.len());
    assert_eq!(1, decoded.panels[0].reads.len());
    assert_eq!(0, decoded.panels[1].reads.len());
}

#[test]
fn malformed_payloads_throw_cleanly() {
    let SimpleRepeatViz {
        left_flank,
        right_flank,
        graph,
    } = simple_repeat_viz();
    let hap = path(&graph, &[0, 1, 1, 2], 100);
    let seq = format!(
        "{}CAGCAG{}",
        sub(&left_flank, 70, 30),
        sub(&right_flank, 0, 30)
    );
    let aln = ptr(&graph, 70, "0[30M]1[3M]1[3M]2[30M]");
    let mate = ptr(&graph, 60, "2[20M]");
    let frag_by_id = FragById::from([(
        "f1".to_owned(),
        frag_of(
            "f1",
            &seq,
            false,
            &aln,
            sub(&right_flank, 60, 20),
            true,
            &mate,
        ),
    )]);
    let aligns = FragPathAlignsById::from([(
        "f1".to_owned(),
        vec![frag_path_align(&graph, &hap, 0, (0, &aln), (3, &mate))],
    )]);
    let valid = encode_compressed_read_viz(
        &graph,
        vec![hap],
        &frag_by_id,
        &assignment(&["f1"], &[0]),
        &aligns,
    )
    .unwrap()
    .unwrap();
    let valid_bytes = base64_url_decode(&valid).unwrap();

    // Empty payload
    assert!(decode_compressed_read_viz("").is_err());
    // Unsupported version (v2)
    let mut bytes = valid_bytes.clone();
    bytes[0] = (2 << 4) | (bytes[0] & 0x0f);
    assert!(decode_compressed_read_viz(&base64_url_encode(&bytes)).is_err());
    // Unsupported deflated flag
    let mut bytes = valid_bytes.clone();
    bytes[0] |= FLAG_DEFLATED;
    assert!(decode_compressed_read_viz(&base64_url_encode(&bytes)).is_err());
    // Trailing garbage byte
    let mut bytes = valid_bytes.clone();
    bytes.push(0);
    assert!(decode_compressed_read_viz(&base64_url_encode(&bytes)).is_err());
    // Truncated at every prefix length
    for cut in 0..valid_bytes.len() {
        assert!(
            decode_compressed_read_viz(&base64_url_encode(&valid_bytes[..cut])).is_err(),
            "cut={cut}"
        );
    }
}
