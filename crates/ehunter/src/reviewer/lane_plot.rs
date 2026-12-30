//! The lane plots that REViewer draws: clipped reads, their features, and their packing into lanes (port of
//! `reviewer/LanePlot.{hh,cpp}`).

use graphtools::graphalign::graph_alignment_operations::get_query_sequences_for_each_node;
use graphtools::graphalign::linear_alignment_operations::get_sequences_for_each_operation;
use graphtools::{Graph, GraphAlignment, NodeId, Operation, OperationType, Path};

use crate::core::genomic_region::GenomicRegion;
use crate::reviewer::aligns::{
    aligns_to_single_path, FragAssignment, FragById, FragPathAlign, FragPathAlignsById,
};
use crate::{Error, Result};

/// A read placed on a haplotype path and clipped to the plotted part of it (`reviewer/LanePlot.hh:46-66`).
#[derive(Debug, Clone)]
pub struct ClippedRead<'a> {
    /// The read's bases
    pub read: &'a str,
    pub align: GraphAlignment,
    /// The read's placement: the haplotype path's index as the contig index, and the start and end on the path
    pub origin: GenomicRegion,
    pub consistent_with_multiple_haplotypes: bool,
    pub is_reversed: bool,
    /// A read of an off-target in-repeat read pair ([`Frag::is_offtarget_irr_pair`])
    ///
    /// [`Frag::is_offtarget_irr_pair`]: crate::reviewer::aligns::Frag::is_offtarget_irr_pair
    pub is_offtarget: bool,
}

/// Fill color (light teal) of the matched bases of reads from off-target in-repeat read pairs
/// (`reviewer/LanePlot.hh:69`).
pub const OFFTARGET_READ_COLOR: &str = "#9edae5";

/// The kinds of shapes in a lane plot (`reviewer/LanePlot.hh:85-93`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FeatureType {
    Rect,
    RectWithLeftBreak,
    RectWithRightBreak,
    Line,
    Arrows,
    VerticalLine,
}

/// A shape in a lane plot segment, with an optional label of one letter per base (`reviewer/LanePlot.hh:96-110`).
#[derive(Debug, Clone, PartialEq)]
pub struct Feature {
    pub feature_type: FeatureType,
    pub length: i32,
    /// The bytes drawn as letters, one per base position
    pub label: Option<Vec<u8>>,
    pub fill: &'static str,
    pub stroke: &'static str,
}

impl Feature {
    /// A feature without a label (`reviewer/LanePlot.hh:98-104`).
    pub fn new(
        feature_type: FeatureType,
        length: i32,
        fill: &'static str,
        stroke: &'static str,
    ) -> Self {
        Self {
            feature_type,
            length,
            label: None,
            fill,
            stroke,
        }
    }
}

/// Features drawn one after another from `start` (`reviewer/LanePlot.hh:113-131`).
#[derive(Debug, Clone, PartialEq)]
pub struct Segment {
    pub start: i32,
    /// `start` plus the lengths of the features
    pub end: i32,
    pub features: Vec<Feature>,
    pub opacity: f64,
}

impl Segment {
    /// `reviewer/LanePlot.hh:115-124`
    pub fn new(start: i32, features: Vec<Feature>, opacity: f64) -> Self {
        let end = features
            .iter()
            .fold(start, |end, feature| end.wrapping_add(feature.length));
        Self {
            start,
            end,
            features,
            opacity,
        }
    }
}

/// A row of a lane plot (`reviewer/LanePlot.hh:134-144`).
#[derive(Debug, Clone, PartialEq)]
pub struct Lane {
    pub height: i32,
    pub segments: Vec<Segment>,
}

/// The rows drawn for one haplotype: the repeat-unit labels, the haplotype path and the read lanes
/// (`reviewer/LanePlot.hh:147`).
pub type LanePlot = Vec<Lane>;

/// Whether the segments overlap, counting touching ends as overlapping (`overlaps`, `reviewer/LanePlot.cpp:54-60`).
fn segments_overlap(first: &Segment, second: &Segment) -> bool {
    first.start.max(second.start) <= first.end.min(second.end)
}

/// The assigned placement of read pair `frag_id`
fn assigned_frag_path_align<'b>(
    frag_path_aligns_by_id: &'b FragPathAlignsById,
    frag_id: &str,
    align_index: usize,
) -> Result<(&'b FragPathAlign, &'b [FragPathAlign])> {
    let frag_path_aligns = frag_path_aligns_by_id.get(frag_id).ok_or_else(|| {
        Error::msg(format!(
            "Read pair {frag_id} has no alignment to a haplotype path"
        ))
    })?;
    let frag_path_align = frag_path_aligns.get(align_index).ok_or_else(|| {
        Error::msg(format!(
            "Read pair {frag_id} has no alignment {align_index} to a haplotype path"
        ))
    })?;
    Ok((frag_path_align, frag_path_aligns))
}

/// Both reads of each assigned read pair, read then mate, in assignment order (`extractReadInfo`,
/// `reviewer/LanePlot.cpp:81-105`).
fn extract_read_info<'a>(
    frag_assignment: &FragAssignment,
    frag_by_id: &'a FragById,
    frag_path_aligns_by_id: &FragPathAlignsById,
) -> Result<Vec<ClippedRead<'a>>> {
    let mut read_info = Vec::with_capacity(2 * frag_assignment.frag_ids.len());
    for (frag_id, &align_index) in frag_assignment
        .frag_ids
        .iter()
        .zip(&frag_assignment.align_index_by_frag)
    {
        let frag = frag_by_id
            .get(frag_id)
            .ok_or_else(|| Error::msg(format!("There is no read pair {frag_id}")))?;
        let (frag_align, frag_path_aligns) =
            assigned_frag_path_align(frag_path_aligns_by_id, frag_id, align_index)?;
        // A pair has at least its assigned placement
        let consistent_with_multiple_paths = !aligns_to_single_path(frag_path_aligns);
        for (read, read_align) in [
            (&frag.read, &frag_align.read_align),
            (&frag.mate, &frag_align.mate_align),
        ] {
            read_info.push(ClippedRead {
                read: read.bases(),
                align: (*read_align.align).clone(),
                origin: GenomicRegion::new(
                    read_align.path_index as i32,
                    i64::from(read_align.begin),
                    i64::from(read_align.end),
                ),
                consistent_with_multiple_haplotypes: consistent_with_multiple_paths,
                is_reversed: read.read.is_reversed(),
                is_offtarget: frag.is_offtarget_irr_pair,
            });
        }
    }
    Ok(read_info)
}

/// Clips the flanks of the haplotype paths to `flank_bases_to_keep` bases, drops the reads that end up outside them,
/// clips the reads that cross the left clip point (or else the right one) and shifts the read positions to the clipped
/// paths (`clipFlanks`, `reviewer/LanePlot.cpp:107-167`).
fn clip_flanks<'a>(
    graph: &Graph,
    hap_paths: &mut [Path],
    flank_bases_to_keep: i32,
    info_by_read: Vec<ClippedRead<'a>>,
) -> Result<Vec<ClippedRead<'a>>> {
    // Each path's number of bases to clip off its left and right end, and the position of the right clip point
    let clips: Vec<(i32, i32, i32)> = hap_paths
        .iter()
        .map(|hap_path| {
            let clip = |flank| (graph.node_seq(flank).len() as i32 - flank_bases_to_keep).max(0);
            let right_clip = clip(hap_path.last_node_id());
            (
                clip(hap_path.first_node_id()),
                right_clip,
                (hap_path.length(graph) as i32).wrapping_sub(right_clip),
            )
        })
        .collect();

    let mut clipped_reads = Vec::with_capacity(info_by_read.len());
    for mut read_info in info_by_read {
        let origin = &mut read_info.origin;
        let (left_clip, _, right_clip_point) = clips[origin.contig_index as usize];
        let clip_region_start = i64::from(left_clip);
        let clip_region_end = i64::from(right_clip_point);
        if origin.end <= clip_region_start || origin.start > clip_region_end {
            continue;
        } else if origin.start < clip_region_start {
            read_info
                .align
                .shrink_start_unchecked(graph, (clip_region_start - origin.start) as i32)?;
            origin.start = clip_region_start;
        } else if origin.start < clip_region_end && clip_region_end < origin.end {
            read_info
                .align
                .shrink_end_unchecked(graph, (origin.end - clip_region_end) as i32)?;
            origin.end = clip_region_end;
        }
        origin.start -= clip_region_start;
        origin.end -= clip_region_start;
        clipped_reads.push(read_info);
    }

    // The haplotype paths and the projected alignments may skip a 0-unit unskippable repeat (see
    // get_candidate_diplotypes), so they are shrunk without checks, as in the C++ release build
    for (hap_path, (left_clip, right_clip, _)) in hap_paths.iter_mut().zip(clips) {
        hap_path.shrink_start_by_unchecked(graph, left_clip);
        hap_path.shrink_end_by_unchecked(graph, right_clip);
    }
    Ok(clipped_reads)
}

/// REViewer's fill colors for the matched read bases and the haplotype path box on a graph node: repeat (self-looping)
/// nodes alternate between two colors by their order among the repeat nodes (`loop_index`), other nodes share one.
/// Returns the read color and the path color (`getReadAndPathColorsOfNode`, `reviewer/LanePlot.cpp:169-177`).
pub fn get_read_and_path_colors_of_node(
    is_loop: bool,
    loop_index: i32,
) -> (&'static str, &'static str) {
    if !is_loop {
        ("#8da0cb", "url(#BlueWhiteBlue)")
    } else if loop_index % 2 == 0 {
        ("#fc8d62", "url(#OrangeWhiteOrange)")
    } else {
        ("#66c2a5", "url(#GreenWhiteGreen)")
    }
}

/// The read and path colors of each graph node, by node id (`ColorPicker`, `reviewer/LanePlot.cpp:179-199`).
fn node_colors(graph: &Graph) -> Vec<(&'static str, &'static str)> {
    let mut loop_index = 0;
    (0..graph.num_nodes() as NodeId)
        .map(|node| {
            let is_loop = graph.has_edge(node, node);
            let colors = get_read_and_path_colors_of_node(is_loop, loop_index);
            loop_index += i32::from(is_loop);
            colors
        })
        .collect()
}

/// The feature that draws one alignment operation: matched bases in `fill`, labeled only where the reference base is
/// not A, T, C or G; mismatched and soft-clipped bases in gray, labeled; a deletion as a line; an insertion as a tick
/// (`getFeature`, `reviewer/LanePlot.cpp:213-259`).
fn get_feature(
    fill: &'static str,
    operation: &Operation,
    reference: &str,
    query: &str,
) -> Option<Feature> {
    let op_length = operation.length() as i32;
    let labeled = |fill: &'static str, label: Vec<u8>| {
        let mut feature = Feature::new(FeatureType::Rect, op_length, fill, "none");
        feature.label = Some(label);
        Some(feature)
    };
    match operation.op_type() {
        OperationType::Match => {
            let reference = reference.as_bytes();
            let label = query
                .bytes()
                .enumerate()
                .map(|(index, base)| {
                    if matches!(reference[index], b'A' | b'T' | b'C' | b'G') {
                        b' '
                    } else {
                        base.to_ascii_uppercase()
                    }
                })
                .collect();
            labeled(fill, label)
        }
        OperationType::Mismatch | OperationType::Softclip => {
            labeled("#cdcdcd", query.as_bytes().to_ascii_uppercase())
        }
        OperationType::DeletionFromRef => {
            Some(Feature::new(FeatureType::Line, op_length, "none", "black"))
        }
        OperationType::InsertionToRef => {
            Some(Feature::new(FeatureType::VerticalLine, 0, "none", "black"))
        }
        OperationType::MissingBases => None,
    }
}

/// A read's alignment operations in order, each with its graph node and its reference and query bases
pub(crate) fn read_operations<'b>(
    graph: &'b Graph,
    read_info: &'b ClippedRead<'_>,
) -> impl Iterator<Item = (NodeId, &'b Operation, &'b str, &'b str)> {
    let align = &read_info.align;
    align
        .path()
        .node_ids()
        .iter()
        .zip(align.alignments())
        .zip(get_query_sequences_for_each_node(align, read_info.read))
        .flat_map(|((&node, node_align), node_read_piece)| {
            let op_pieces =
                get_sequences_for_each_operation(node_align, graph.node_seq(node), node_read_piece);
            node_align
                .operations()
                .iter()
                .zip(op_pieces)
                .map(move |(operation, (reference, query))| (node, operation, reference, query))
        })
}

/// The start of a read's drawing on its path: its origin, moved left by a leading soft clip
pub(crate) fn segment_start(read_info: &ClippedRead<'_>) -> i32 {
    let mut start = read_info.origin.start as i32;
    if let Some(first_operation) = read_info.align.alignments()[0].operations().first() {
        if first_operation.op_type() == OperationType::Softclip {
            start = start.wrapping_sub(first_operation.query_length() as i32);
        }
    }
    start
}

/// One segment per read placed on haplotype `hap_index`, made of the features of its alignment operations
/// (`getSegments`, `reviewer/LanePlot.cpp:261-328`).
fn get_segments(graph: &Graph, hap_index: usize, info_by_read: &[ClippedRead<'_>]) -> Vec<Segment> {
    let colors = node_colors(graph);
    let mut segments = Vec::new();
    for read_info in info_by_read {
        if read_info.origin.contig_index != hap_index as i32 {
            continue;
        }
        let features = read_operations(graph, read_info)
            .filter_map(|(node, operation, reference, query)| {
                let fill = if read_info.is_offtarget {
                    OFFTARGET_READ_COLOR
                } else {
                    colors[node as usize].0
                };
                get_feature(fill, operation, reference, query)
            })
            .collect();
        let opacity = if read_info.consistent_with_multiple_haplotypes {
            0.7
        } else {
            1.0
        };
        segments.push(Segment::new(segment_start(read_info), features, opacity));
    }
    segments
}

/// The `length` bases of a feature (and of its label) after the first `skip` ones
fn cut_feature(feature: &Feature, skip: usize, length: i32) -> Feature {
    Feature {
        length,
        label: feature.label.as_ref().map(|label| {
            label[skip..]
                .iter()
                .take(length as usize)
                .copied()
                .collect()
        }),
        ..*feature
    }
}

/// The segments with the features (and labels) cut to the haplotype `[0, length)`; a feature that starts before 0 is
/// cut there even if it also runs past the end (`trimSegments`, `reviewer/LanePlot.cpp:330-381`).
fn trim_segments(graph: &Graph, hap_path: &Path, segments: Vec<Segment>) -> Vec<Segment> {
    let haplotype_len = hap_path.length(graph) as i32;
    segments
        .into_iter()
        .map(|segment| {
            let mut trimmed_features = Vec::new();
            let mut segment_pos = segment.start;
            let mut features = segment.features.into_iter().peekable();
            while let Some(feature) = features.next_if(|feature| segment_pos + feature.length <= 0)
            {
                segment_pos += feature.length;
            }

            if segment_pos < 0 {
                if let Some(feature) = features.next() {
                    trimmed_features.push(cut_feature(
                        &feature,
                        (-segment_pos) as usize,
                        feature.length + segment_pos,
                    ));
                    segment_pos += feature.length;
                }
            }

            while let Some(feature) = features.next_if(|_| segment_pos < haplotype_len) {
                let feature_length = feature.length;
                if segment_pos + feature.length > haplotype_len {
                    trimmed_features.push(cut_feature(&feature, 0, haplotype_len - segment_pos));
                } else {
                    trimmed_features.push(feature);
                }
                segment_pos += feature_length;
            }

            Segment::new(segment.start.max(0), trimmed_features, segment.opacity)
        })
        .collect()
}

/// The lane of "N units" arrows over each repeat node's run on the path (`addLabelLane`, `reviewer/LanePlot.cpp:383-407`).
fn label_lane(graph: &Graph, path: &Path) -> Result<Lane> {
    let mut segments = Vec::new();
    for node in 0..graph.num_nodes() as NodeId {
        if !graph.has_edge(node, node) {
            continue;
        }
        let repeat_size = path
            .node_ids()
            .iter()
            .filter(|&&path_node| path_node == node)
            .count() as i32;
        if repeat_size == 0 {
            continue;
        }
        let start = path.get_distance_from_path_start(graph, node, 0)?;
        let motif_size = graph.node_seq(node).len() as i32;
        let mut feature = Feature::new(
            FeatureType::Arrows,
            motif_size.wrapping_mul(repeat_size),
            "black",
            "black",
        );
        feature.label = Some(format!("{repeat_size} units").into_bytes());
        segments.push(Segment::new(start, vec![feature], 1.0));
    }
    Ok(Lane {
        height: 12,
        segments,
    })
}

/// The lane of node boxes along the haplotype path, labeled with their sequences (`addHaplotypePathLane`,
/// `reviewer/LanePlot.cpp:409-436`).
fn haplotype_path_lane(graph: &Graph, hap_path: &Path) -> Lane {
    let colors = node_colors(graph);
    let num_nodes = hap_path.num_nodes();
    let path_features = (0..num_nodes)
        .map(|node_index| {
            let feature_type = if node_index == 0 {
                FeatureType::RectWithLeftBreak
            } else if node_index == num_nodes - 1 {
                FeatureType::RectWithRightBreak
            } else {
                FeatureType::Rect
            };
            let fill = colors[hap_path.get_node_id_by_index(node_index) as usize].1;
            let feature_len = hap_path.get_node_overlap_length_by_index(graph, node_index) as i32;
            let mut feature = Feature::new(feature_type, feature_len, fill, "black");
            feature.label = Some(hap_path.get_node_seq(graph, node_index).as_bytes().to_vec());
            feature
        })
        .collect();
    Lane {
        height: 18,
        segments: vec![Segment::new(0, path_features, 1.0)],
    }
}

/// Packs the segments into lanes greedily: sorted (stably) by end, then start, each lane takes every remaining segment
/// that doesn't overlap the lane's last one (`addSegmentLanes`, `reviewer/LanePlot.cpp:438-472`).
pub(crate) fn segment_lanes(mut hap_segments: Vec<Segment>) -> Vec<Lane> {
    hap_segments.sort_by_key(|segment| (segment.end, segment.start));
    let mut lanes = Vec::new();
    while !hap_segments.is_empty() {
        let mut lane_segments: Vec<Segment> = Vec::new();
        let mut remaining_segments = Vec::new();
        for segment in hap_segments {
            if lane_segments
                .last()
                .is_none_or(|last_segment| !segments_overlap(last_segment, &segment))
            {
                lane_segments.push(segment);
            } else {
                remaining_segments.push(segment);
            }
        }
        lanes.push(Lane {
            height: 10,
            segments: lane_segments,
        });
        hap_segments = remaining_segments;
    }
    lanes
}

/// Drops the reads that lie entirely in a flank (`removeFlankingReads`, `reviewer/LanePlot.cpp:484-510`).
fn remove_flanking_reads(graph: &Graph, info_by_read: &mut Vec<ClippedRead<'_>>) {
    let left_flank_node: NodeId = 0;
    let right_flank_node = (graph.num_nodes() as NodeId).wrapping_sub(1);
    info_by_read.retain(|read_info| {
        let inside_left_flank = read_info.align.path().last_node_id() == left_flank_node;
        let inside_right_flank = read_info.align.path().first_node_id() == right_flank_node;
        !inside_left_flank && !inside_right_flank
    });
}

/// The reads of the assigned read pair placements, read then mate, without the reads that lie in a flank, and with the
/// paths' flanks (and the reads with them) clipped to `flank_bases_to_keep` bases (`extractClippedReads`,
/// `reviewer/LanePlot.cpp:512-523`).
pub fn extract_clipped_reads<'a>(
    graph: &Graph,
    paths: &mut [Path],
    frag_by_id: &'a FragById,
    frag_assignment: &FragAssignment,
    frag_path_aligns_by_id: &FragPathAlignsById,
    flank_bases_to_keep: i32,
) -> Result<Vec<ClippedRead<'a>>> {
    let mut info_by_read = extract_read_info(frag_assignment, frag_by_id, frag_path_aligns_by_id)?;
    remove_flanking_reads(graph, &mut info_by_read);
    if paths.is_empty() {
        return Ok(info_by_read);
    }
    clip_flanks(graph, paths, flank_bases_to_keep, info_by_read)
}

/// The lane plot of each haplotype path, with 50 bases of each flank: the repeat-unit labels, the path, then the read
/// lanes. Fails when no read is left to draw (`generateBlueprint`, `reviewer/LanePlot.cpp:525-544`).
pub fn generate_blueprint(
    graph: &Graph,
    mut paths: Vec<Path>,
    frag_by_id: &FragById,
    frag_assignment: &FragAssignment,
    frag_path_aligns_by_id: &FragPathAlignsById,
) -> Result<Vec<LanePlot>> {
    let info_by_read = extract_clipped_reads(
        graph,
        &mut paths,
        frag_by_id,
        frag_assignment,
        frag_path_aligns_by_id,
        50,
    )?;
    if info_by_read.is_empty() {
        return Err(Error::msg(
            "There are no read alignments in the target region",
        ));
    }
    paths
        .iter()
        .enumerate()
        .map(|(path_index, path)| {
            let segments =
                trim_segments(graph, path, get_segments(graph, path_index, &info_by_read));
            let mut lane_plot = vec![label_lane(graph, path)?, haplotype_path_lane(graph, path)];
            lane_plot.extend(segment_lanes(segments));
            Ok(lane_plot)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use graphtools::test_support::make_graph;

    use super::*;
    use crate::reviewer::aligns::test_support::{align, frag};
    use crate::reviewer::aligns::ReadPathAlign;

    // Port of ehunter/tests/ReviewerLanePlotTest.cpp

    #[test]
    fn feature_constructor_sets_all_fields() {
        let feature = Feature::new(FeatureType::Rect, 10, "blue", "black");
        assert_eq!(FeatureType::Rect, feature.feature_type);
        assert_eq!(10, feature.length);
        assert_eq!("blue", feature.fill);
        assert_eq!("black", feature.stroke);
        assert!(feature.label.is_none());
    }

    #[test]
    fn feature_constructor_different_feature_types() {
        assert_eq!(
            FeatureType::Rect,
            Feature::new(FeatureType::Rect, 5, "red", "none").feature_type
        );
        assert_eq!(
            FeatureType::RectWithLeftBreak,
            Feature::new(FeatureType::RectWithLeftBreak, 8, "green", "black").feature_type
        );
        assert_eq!(
            FeatureType::RectWithRightBreak,
            Feature::new(FeatureType::RectWithRightBreak, 12, "yellow", "gray").feature_type
        );
        assert_eq!(
            FeatureType::Line,
            Feature::new(FeatureType::Line, 3, "none", "black").feature_type
        );
        assert_eq!(
            FeatureType::Arrows,
            Feature::new(FeatureType::Arrows, 15, "black", "black").feature_type
        );
        assert_eq!(
            FeatureType::VerticalLine,
            Feature::new(FeatureType::VerticalLine, 0, "none", "black").feature_type
        );
    }

    #[test]
    fn feature_label_can_be_set() {
        let mut feature = Feature::new(FeatureType::Rect, 10, "blue", "none");
        assert!(feature.label.is_none());
        feature.label = Some(b"ATCG".to_vec());
        assert_eq!(Some(b"ATCG".to_vec()), feature.label);
    }

    #[test]
    fn segment_constructor_empty_features_end_equals_start() {
        let segment = Segment::new(100, Vec::new(), 1.0);
        assert_eq!(100, segment.start);
        assert_eq!(100, segment.end);
        assert!(segment.features.is_empty());
        assert_eq!(1.0, segment.opacity);
    }

    #[test]
    fn segment_constructor_single_feature_end_calculated_correctly() {
        let segment = Segment::new(
            50,
            vec![Feature::new(FeatureType::Rect, 25, "blue", "none")],
            0.8,
        );
        assert_eq!(50, segment.start);
        assert_eq!(75, segment.end);
        assert_eq!(1, segment.features.len());
        assert_eq!(0.8, segment.opacity);
    }

    #[test]
    fn segment_constructor_multiple_features_end_is_sum_of_lengths() {
        let features = vec![
            Feature::new(FeatureType::Rect, 10, "blue", "none"),
            Feature::new(FeatureType::Line, 5, "none", "black"),
            Feature::new(FeatureType::Rect, 15, "red", "none"),
        ];
        let segment = Segment::new(20, features, 1.0);
        assert_eq!(20, segment.start);
        assert_eq!(50, segment.end);
        assert_eq!(3, segment.features.len());
    }

    #[test]
    fn segment_constructor_zero_length_features_handle_correctly() {
        let features = vec![
            Feature::new(FeatureType::VerticalLine, 0, "none", "black"),
            Feature::new(FeatureType::Rect, 10, "blue", "none"),
            Feature::new(FeatureType::VerticalLine, 0, "none", "black"),
        ];
        let segment = Segment::new(0, features, 1.0);
        assert_eq!(0, segment.start);
        assert_eq!(10, segment.end);
    }

    #[test]
    fn segment_constructor_negative_start_end_calculated_correctly() {
        let segment = Segment::new(
            -10,
            vec![Feature::new(FeatureType::Rect, 30, "blue", "none")],
            0.7,
        );
        assert_eq!(-10, segment.start);
        assert_eq!(20, segment.end);
    }

    #[test]
    fn segment_constructor_different_opacity_values() {
        let features = vec![Feature::new(FeatureType::Rect, 10, "blue", "none")];
        assert_eq!(1.0, Segment::new(0, features.clone(), 1.0).opacity);
        assert_eq!(0.7, Segment::new(0, features.clone(), 0.7).opacity);
        assert_eq!(0.0, Segment::new(0, features, 0.0).opacity);
    }

    /// Left flank of 100 A's, a CAG repeat and a right flank of 100 T's
    fn generate_blueprint_graph() -> Graph {
        make_graph(
            &[&"A".repeat(100), "CAG", &"T".repeat(100)],
            &[(0, 1), (1, 1), (1, 2)],
        )
    }

    #[test]
    fn generate_blueprint_empty_fragment_input_throws_exception() {
        let graph = generate_blueprint_graph();
        let path = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 100);
        let result = generate_blueprint(
            &graph,
            vec![path],
            &FragById::new(),
            &FragAssignment::default(),
            &FragPathAlignsById::new(),
        );
        assert_eq!(
            Err(Error::msg(
                "There are no read alignments in the target region"
            )),
            result
        );
    }

    /// The lane plots of the paths with one read pair placed on path `path_index`: the given read, which starts in the left
    /// flank, and a mate that lies in the right flank alone, so it isn't plotted
    fn blueprint_with_one_read(
        graph: &Graph,
        paths: Vec<Path>,
        path_index: usize,
        read_bases: &str,
        read_align: GraphAlignment,
    ) -> Vec<LanePlot> {
        let mate_align = align(graph, 50, "2[50M]");
        let path = &paths[path_index];
        let place = |start_index, align: &GraphAlignment| {
            ReadPathAlign::new(
                graph,
                path,
                path_index,
                start_index,
                Arc::new(align.clone()),
            )
        };
        let frag_path_aligns_by_id = FragPathAlignsById::from([(
            "frag".to_owned(),
            vec![FragPathAlign {
                read_align: place(0, &read_align),
                mate_align: place(path.num_nodes() - 1, &mate_align),
            }],
        )]);
        let frag_by_id = FragById::from([(
            "frag".to_owned(),
            frag("frag", read_bases, read_align, &"T".repeat(50), mate_align),
        )]);
        let assignment = FragAssignment {
            frag_ids: vec!["frag".into()],
            align_index_by_frag: vec![0],
        };
        generate_blueprint(
            graph,
            paths,
            &frag_by_id,
            &assignment,
            &frag_path_aligns_by_id,
        )
        .unwrap()
    }

    #[test]
    fn generate_blueprint_two_haplotype_paths_produces_two_lane_plots() {
        let graph = generate_blueprint_graph();
        let path1 = Path::new(&graph, 0, &[0, 1, 1, 2], 100);
        let path2 = Path::new(&graph, 0, &[0, 1, 1, 1, 2], 100);
        let read_bases = "A".repeat(20) + "CAGCAGCAG" + &"T".repeat(20);
        let read_align = align(&graph, 80, "0[20M]1[3M]1[3M]1[3M]2[20M]");
        let lane_plots =
            blueprint_with_one_read(&graph, vec![path1, path2], 1, &read_bases, read_align);

        // Each plot has a label lane and a lane of its own haplotype path; the read is drawn on the second path alone
        assert_eq!(2, lane_plots.len());
        assert_eq!(2, lane_plots[0].len());
        assert_eq!(106, lane_plots[0][1].segments[0].end);
        assert_eq!(3, lane_plots[1].len());
        assert_eq!(109, lane_plots[1][1].segments[0].end);
        assert_eq!(1, lane_plots[1][2].segments.len());
        let read_segment = &lane_plots[1][2].segments[0];
        assert_eq!((30, 79), (read_segment.start, read_segment.end));
    }

    #[test]
    fn generate_blueprint_read_overhanging_both_ends_of_plot_is_trimmed_to_it() {
        // 50 bp of each flank are plotted, so the plotted haplotype spans left flank offset 50 to right flank offset 50
        // (106 bp). The read starts at left flank offset 60 (plot position 10) after a 20 bp soft clip, so it begins
        // 10 bp before the plot; it ends at right flank offset 50 (the plot's end) followed by a 10 bp soft clip.
        let graph = generate_blueprint_graph();
        let path = Path::new(&graph, 0, &[0, 1, 1, 2], 100);
        let read_bases =
            "G".repeat(20) + &"A".repeat(40) + "CAGCAG" + &"T".repeat(50) + &"G".repeat(10);
        let read_align = align(&graph, 60, "0[20S40M]1[3M]1[3M]2[50M10S]");
        let lane_plots = blueprint_with_one_read(&graph, vec![path], 0, &read_bases, read_align);

        // Label lane, haplotype path lane and one read lane
        assert_eq!(1, lane_plots.len());
        assert_eq!(3, lane_plots[0].len());
        assert_eq!(106, lane_plots[0][1].segments[0].end);
        assert_eq!(1, lane_plots[0][2].segments.len());
        let read_segment = &lane_plots[0][2].segments[0];
        assert_eq!(0, read_segment.start);
        assert_eq!(106, read_segment.end);
    }
}
