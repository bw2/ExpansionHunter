//! Summaries of a read's alignment relative to an STR allele of a given size (port of `genotyping/StrAlign.{hh,cpp}`).

use graphtools::{Alignment, Graph, GraphAlignment, NodeId, OperationType};

use crate::{Error, Result};

/// How an alignment relates to a repeat allele (`StrAlign.hh:34-40`)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrAlignType {
    Spanning,
    Flanking,
    InRepeat,
    Outside,
}

/// An alignment's type, score, number of repeat motifs and number of indels in the repeat, relative to one allele
/// size (`StrAlign.hh:30-118`). C++ stores the counts in `uint8_t`/`uint16_t`/`int16_t`; so does this struct.
/// The C++ `operator<` (`StrAlign.hh:89-104`) is unused and not ported.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StrAlign {
    align_type: StrAlignType,
    score: i16,
    num_motifs: u16,
    num_indels: u8,
}

impl StrAlign {
    /// Fails, with the C++ message, when a value does not fit its field: more than 255 indels, more than 65535 motifs
    /// or a score outside the `i16` range (`StrAlign.hh:56-74`). C++ throws `std::runtime_error`, which aborts a
    /// seeking-mode run; here it is a per-locus error.
    pub fn new(
        align_type: StrAlignType,
        num_motifs: i32,
        score: i32,
        num_indels: i32,
    ) -> Result<Self> {
        let num_indels = u8::try_from(num_indels)
            .map_err(|_| Error::msg(format!("numIndels out of range: {num_indels}")))?;
        let num_motifs = u16::try_from(num_motifs)
            .map_err(|_| Error::msg(format!("numMotifs out of range: {num_motifs}")))?;
        let score =
            i16::try_from(score).map_err(|_| Error::msg(format!("score out of range: {score}")))?;
        Ok(Self {
            align_type,
            score,
            num_motifs,
            num_indels,
        })
    }

    /// Test-only constructor from a type code: F, S, I or O (`StrAlign(char, ...)` and `decodeType`,
    /// `StrAlign.hh:42-80`)
    #[cfg(test)]
    pub(crate) fn from_code(type_code: char, num_motifs: i32, score: i32, num_indels: i32) -> Self {
        let align_type = match type_code {
            'F' => StrAlignType::Flanking,
            'S' => StrAlignType::Spanning,
            'I' => StrAlignType::InRepeat,
            'O' => StrAlignType::Outside,
            _ => panic!("Encountered unknown StrAlign::Type: {type_code}"),
        };
        Self::new(align_type, num_motifs, score, num_indels).expect("in-range test values")
    }

    pub fn align_type(&self) -> StrAlignType {
        self.align_type
    }

    pub fn num_motifs(&self) -> i32 {
        i32::from(self.num_motifs)
    }

    pub fn score(&self) -> i32 {
        i32::from(self.score)
    }

    pub fn num_indels(&self) -> i32 {
        i32::from(self.num_indels)
    }
}

const MATCH_SCORE: i32 = 5;
const MISMATCH_SCORE: i32 = -4;
const GAP_OPEN_SCORE: i32 = -8;

/// Score and indel count of a linear alignment: +5 per matched base, -4 per mismatched base, -8 per inserted or
/// deleted base; each inserted or deleted base counts as an indel (`scoreAlignment`, `StrAlign.cpp:70-98`)
fn score_alignment(alignment: &Alignment) -> (i32, i32) {
    let mut score = 0;
    let mut indel_count = 0;
    for operation in alignment.operations() {
        match operation.op_type() {
            OperationType::Match => score += MATCH_SCORE * operation.reference_length() as i32,
            OperationType::Mismatch => {
                score += MISMATCH_SCORE * operation.reference_length() as i32
            }
            OperationType::InsertionToRef => {
                score += GAP_OPEN_SCORE * operation.query_length() as i32;
                indel_count += operation.query_length() as i32;
            }
            OperationType::DeletionFromRef => {
                score += GAP_OPEN_SCORE * operation.reference_length() as i32;
                indel_count += operation.reference_length() as i32;
            }
            OperationType::Softclip | OperationType::MissingBases => {}
        }
    }
    (score, indel_count)
}

/// Per-region scores of a graph alignment, before the flank scores are floored at 0
struct RegionScores {
    left_flank: i32,
    str_score: i32,
    right_flank: i32,
    str_indel_count: i32,
}

/// Classifies and scores an alignment clipped from one side, given the region `scores` of the clipped alignment; the
/// flank on the other side is kept: the right flank when `keeps_right_flank` (clipping from the left), else the left
/// flank. This is the part `clipFromLeft` and `clipFromRight` share (`StrAlign.cpp:100-282`). Their fall-through
/// branch that logs "Cannot summarize" is unreachable (the four flank-score cases are exhaustive) and is not ported.
fn summarize_clipped_alignment(
    scores: RegionScores,
    num_motifs_in_alignment: i32,
    num_motifs_in_allele: i32,
    keeps_right_flank: bool,
) -> Result<StrAlign> {
    let left_flank_score = scores.left_flank.max(0);
    let right_flank_score = scores.right_flank.max(0);
    let (kept_flank_score, clipped_flank_score) = if keeps_right_flank {
        (right_flank_score, left_flank_score)
    } else {
        (left_flank_score, right_flank_score)
    };
    let (str_score, str_indel_count) = (scores.str_score, scores.str_indel_count);

    // Alignment does not overlap the repeat
    if num_motifs_in_alignment == 0 && (left_flank_score == 0 || right_flank_score == 0) {
        return StrAlign::new(
            StrAlignType::Outside,
            0,
            left_flank_score + right_flank_score,
            0,
        );
    }

    let num_compatible_motifs = num_motifs_in_alignment.min(num_motifs_in_allele);
    let (align_type, score) = if left_flank_score == 0 && right_flank_score == 0 {
        // Original alignment is in-repeat
        (StrAlignType::InRepeat, str_score)
    } else if left_flank_score > 0 && right_flank_score > 0 {
        // Original alignment is spanning
        if num_motifs_in_alignment == num_motifs_in_allele {
            (
                StrAlignType::Spanning,
                left_flank_score + str_score + right_flank_score,
            )
        } else {
            (StrAlignType::Flanking, kept_flank_score + str_score)
        }
    } else if clipped_flank_score == 0 {
        // Original alignment is flanking on the kept side
        (StrAlignType::Flanking, kept_flank_score + str_score)
    } else if num_motifs_in_alignment <= num_motifs_in_allele {
        // Original alignment is flanking on the clipped side
        (StrAlignType::Flanking, clipped_flank_score + str_score)
    } else {
        (StrAlignType::InRepeat, str_score)
    };
    StrAlign::new(align_type, num_compatible_motifs, score, str_indel_count)
}

/// Finds the alignment of a read to an allele of a given size that is most consistent with the read's actual graph
/// alignment (`ConsistentAlignmentCalculator`, `StrAlign.hh:122-147`). The repeat is the node `str_node_id`; nodes
/// with smaller ids are the left flank and nodes with larger ids the right flank.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ConsistentAlignmentCalculator {
    str_node_id: NodeId,
}

impl ConsistentAlignmentCalculator {
    pub fn new(str_node_id: NodeId) -> Self {
        Self { str_node_id }
    }

    /// Number of visits of the alignment's path to the repeat node
    pub(crate) fn count_motifs(&self, alignment: &GraphAlignment) -> i32 {
        alignment
            .path()
            .node_ids()
            .iter()
            .filter(|&&node_id| node_id == self.str_node_id)
            .count() as i32
    }

    /// Scores the flanks and those repeat-node visits for which `is_scored_motif(visit index)` holds; repeat visits
    /// that are not scored contribute neither score nor indels
    fn score_regions(
        &self,
        alignment: &GraphAlignment,
        mut is_scored_motif: impl FnMut(i32) -> bool,
    ) -> RegionScores {
        let mut scores = RegionScores {
            left_flank: 0,
            str_score: 0,
            right_flank: 0,
            str_indel_count: 0,
        };
        let mut motif_index = 0;
        for (node_index, node_alignment) in alignment.alignments().iter().enumerate() {
            let node = alignment.get_node_id_by_index(node_index);
            let (node_score, node_indel_count) = score_alignment(node_alignment);
            if node < self.str_node_id {
                scores.left_flank += node_score;
            } else if self.str_node_id < node {
                scores.right_flank += node_score;
            } else {
                if is_scored_motif(motif_index) {
                    scores.str_score += node_score;
                    scores.str_indel_count += node_indel_count;
                }
                motif_index += 1;
            }
        }
        scores
    }

    /// The longest consistent alignment obtained by clipping repeat units from the left: only the last
    /// `num_motifs_in_allele` repeat-node visits are scored (`StrAlign.cpp:100-185`)
    pub fn clip_from_left(
        &self,
        num_motifs_in_allele: i32,
        alignment: &GraphAlignment,
    ) -> Result<StrAlign> {
        let num_motifs_in_alignment = self.count_motifs(alignment);
        // C++ counts the remaining motifs down from the total and scores a visit once at most
        // num_motifs_in_allele are left, i.e. visit indexes >= total - num_motifs_in_allele
        let scores = self.score_regions(alignment, |motif_index| {
            num_motifs_in_alignment - motif_index <= num_motifs_in_allele
        });
        summarize_clipped_alignment(scores, num_motifs_in_alignment, num_motifs_in_allele, true)
    }

    /// The longest consistent alignment obtained by clipping repeat units from the right: only the first
    /// `num_motifs_in_allele` repeat-node visits are scored (`StrAlign.cpp:187-282`)
    pub fn clip_from_right(
        &self,
        num_motifs_in_allele: i32,
        alignment: &GraphAlignment,
    ) -> Result<StrAlign> {
        let scores =
            self.score_regions(alignment, |motif_index| motif_index < num_motifs_in_allele);
        summarize_clipped_alignment(
            scores,
            self.count_motifs(alignment),
            num_motifs_in_allele,
            false,
        )
    }

    /// The spanning alignment to an allele of `num_motifs_in_allele` units obtained by treating the difference from
    /// the observed number of units as PCR stutter: the first `num_motifs_in_allele` repeat-node visits are scored and
    /// a gap penalty of -24 - 12 * (discrepant bases - 1) is added; Outside(0, 0, 0) unless both flank scores are
    /// positive (`StrAlign.cpp:284-334`). The motif length is that of the repeat node in `graph`.
    pub fn remove_stutter(
        &self,
        graph: &Graph,
        num_motifs_in_allele: i32,
        alignment: &GraphAlignment,
    ) -> Result<StrAlign> {
        let scores =
            self.score_regions(alignment, |motif_index| motif_index < num_motifs_in_allele);
        let left_flank_score = scores.left_flank.max(0);
        let right_flank_score = scores.right_flank.max(0);

        if left_flank_score == 0 || right_flank_score == 0 {
            return StrAlign::new(StrAlignType::Outside, 0, 0, 0);
        }

        let num_motifs_in_alignment = self.count_motifs(alignment);
        let num_discrepant_motifs = (num_motifs_in_alignment - num_motifs_in_allele).abs();
        let motif_length = graph.node_seq(self.str_node_id).len() as i32;
        let discrepant_length = motif_length * num_discrepant_motifs;
        const STUTTER_GAP_OPEN_SCORE: i32 = -24;
        const STUTTER_GAP_EXTEND_SCORE: i32 = -12;
        let penalty_score = if num_discrepant_motifs > 0 {
            STUTTER_GAP_OPEN_SCORE + STUTTER_GAP_EXTEND_SCORE * (discrepant_length - 1)
        } else {
            0
        };
        let alignment_score =
            (left_flank_score + scores.str_score + penalty_score + right_flank_score).max(0);

        StrAlign::new(
            StrAlignType::Spanning,
            num_motifs_in_allele,
            alignment_score,
            scores.str_indel_count,
        )
    }

    /// The stutter-free alignment if it scores strictly higher than both clipped alignments; otherwise the left
    /// clip if it scores strictly higher than the right clip, else the right clip (`StrAlign.cpp:336-348`)
    pub fn find_consistent_alignment(
        &self,
        graph: &Graph,
        num_motifs_in_allele: i32,
        alignment: &GraphAlignment,
    ) -> Result<StrAlign> {
        let stutter_free_align = self.remove_stutter(graph, num_motifs_in_allele, alignment)?;
        let left_clip_align = self.clip_from_left(num_motifs_in_allele, alignment)?;
        let right_clip_align = self.clip_from_right(num_motifs_in_allele, alignment)?;

        if stutter_free_align.score() > left_clip_align.score()
            && stutter_free_align.score() > right_clip_align.score()
        {
            return Ok(stutter_free_align);
        }
        Ok(if left_clip_align.score() > right_clip_align.score() {
            left_clip_align
        } else {
            right_clip_align
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyping::test_util::{align, str_graph};

    fn str_align(
        align_type: StrAlignType,
        num_motifs: i32,
        score: i32,
        num_indels: i32,
    ) -> StrAlign {
        StrAlign::new(align_type, num_motifs, score, num_indels).unwrap()
    }

    use StrAlignType::{Flanking, InRepeat, Outside, Spanning};

    // StrAlignTest.cpp

    #[test]
    fn getting_compatible_alignment_by_clipping_from_left_typical_read_compatible_alignment_found()
    {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let str_node_id = 1;
        let alignment_calculator = ConsistentAlignmentCalculator::new(str_node_id);
        let clip = |num_motifs, alignment: &GraphAlignment| {
            alignment_calculator
                .clip_from_left(num_motifs, alignment)
                .unwrap()
        };

        let spanning_align = align(0, "0[5M2I1M]1[1M]1[1M]1[1M]2[1M1D2M]", &graph);
        assert_eq!(str_align(Flanking, 2, 17, 0), clip(2, &spanning_align));
        assert_eq!(str_align(Spanning, 3, 36, 0), clip(3, &spanning_align));
        assert_eq!(str_align(Flanking, 3, 22, 0), clip(4, &spanning_align));

        let right_flanking_align = align(0, "1[1M]1[1M]1[1M]2[4M]", &graph);
        assert_eq!(
            str_align(Flanking, 2, 30, 0),
            clip(2, &right_flanking_align)
        );
        assert_eq!(
            str_align(Flanking, 3, 35, 0),
            clip(3, &right_flanking_align)
        );
        assert_eq!(
            str_align(Flanking, 3, 35, 0),
            clip(4, &right_flanking_align)
        );

        let left_flanking_align = align(3, "0[3M]1[1M]1[1M]1[1M]", &graph);
        assert_eq!(str_align(InRepeat, 0, 0, 0), clip(0, &left_flanking_align));
        assert_eq!(str_align(InRepeat, 2, 10, 0), clip(2, &left_flanking_align));
        assert_eq!(str_align(Flanking, 3, 30, 0), clip(3, &left_flanking_align));
        assert_eq!(str_align(Flanking, 3, 30, 0), clip(4, &left_flanking_align));

        let in_repeat_align = align(0, "1[1M]1[1M]1[1M]", &graph);
        assert_eq!(str_align(InRepeat, 0, 0, 0), clip(0, &in_repeat_align));
        assert_eq!(str_align(InRepeat, 2, 10, 0), clip(2, &in_repeat_align));
        assert_eq!(str_align(InRepeat, 3, 15, 0), clip(3, &in_repeat_align));
        assert_eq!(str_align(InRepeat, 3, 15, 0), clip(4, &in_repeat_align));

        let align_inside_left_flank = align(0, "0[6M]", &graph);
        assert_eq!(
            str_align(Outside, 0, 30, 0),
            clip(2, &align_inside_left_flank)
        );

        let align_inside_right_flank = align(1, "2[5M]", &graph);
        assert_eq!(
            str_align(Outside, 0, 25, 0),
            clip(2, &align_inside_right_flank)
        );
    }

    #[test]
    fn getting_compatible_alignment_by_clipping_from_right_typical_read_compatible_alignment_found()
    {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let alignment_calculator = ConsistentAlignmentCalculator::new(1);
        let clip = |num_motifs, alignment: &GraphAlignment| {
            alignment_calculator
                .clip_from_right(num_motifs, alignment)
                .unwrap()
        };

        let spanning_align = align(3, "0[3M]1[1M]1[1M]1[1M]2[4M]", &graph);
        assert_eq!(str_align(Flanking, 2, 25, 0), clip(2, &spanning_align));
        assert_eq!(str_align(Spanning, 3, 50, 0), clip(3, &spanning_align));
        assert_eq!(str_align(Flanking, 3, 30, 0), clip(4, &spanning_align));

        let left_flanking_align = align(3, "0[3M]1[1M]1[1M]1[1M]", &graph);
        assert_eq!(str_align(Flanking, 2, 25, 0), clip(2, &left_flanking_align));
        assert_eq!(str_align(Flanking, 3, 30, 0), clip(3, &left_flanking_align));
        assert_eq!(str_align(Flanking, 3, 30, 0), clip(4, &left_flanking_align));

        let right_flanking_align = align(0, "1[1M]1[1M]1[1M]2[4M]", &graph);
        assert_eq!(str_align(InRepeat, 0, 0, 0), clip(0, &right_flanking_align));
        assert_eq!(
            str_align(InRepeat, 2, 10, 0),
            clip(2, &right_flanking_align)
        );
        assert_eq!(
            str_align(Flanking, 3, 35, 0),
            clip(3, &right_flanking_align)
        );
        assert_eq!(
            str_align(Flanking, 3, 35, 0),
            clip(4, &right_flanking_align)
        );

        let in_repeat_align = align(0, "1[1M]1[1M]1[1M]", &graph);
        assert_eq!(str_align(InRepeat, 0, 0, 0), clip(0, &in_repeat_align));
        assert_eq!(str_align(InRepeat, 2, 10, 0), clip(2, &in_repeat_align));
        assert_eq!(str_align(InRepeat, 3, 15, 0), clip(3, &in_repeat_align));
        assert_eq!(str_align(InRepeat, 3, 15, 0), clip(4, &in_repeat_align));

        let align_inside_left_flank = align(0, "0[6M]", &graph);
        assert_eq!(
            str_align(Outside, 0, 30, 0),
            clip(2, &align_inside_left_flank)
        );

        let align_inside_right_flank = align(1, "2[5M]", &graph);
        assert_eq!(
            str_align(Outside, 0, 25, 0),
            clip(2, &align_inside_right_flank)
        );
    }

    #[test]
    fn getting_compatible_alignment_by_removing_stutter_typical_read_compatible_alignment_found() {
        let graph = str_graph("ATTCGA", "AT", "ATGTCG");
        let alignment_calculator = ConsistentAlignmentCalculator::new(1);
        let remove_stutter = |num_motifs, alignment: &GraphAlignment| {
            alignment_calculator
                .remove_stutter(&graph, num_motifs, alignment)
                .unwrap()
        };

        let flanking_align = align(0, "1[2M]1[2M]1[2M]2[4M]", &graph);
        assert_eq!(
            str_align(Outside, 0, 0, 0),
            remove_stutter(3, &flanking_align)
        );

        let spanning_align = align(3, "0[3M]1[2M]1[2M]1[2M]2[4M]", &graph);
        assert_eq!(
            str_align(Spanning, 0, 0, 0),
            remove_stutter(0, &spanning_align)
        );
        assert_eq!(
            str_align(Spanning, 1, 0, 0),
            remove_stutter(1, &spanning_align)
        );
        assert_eq!(
            str_align(Spanning, 2, 19, 0),
            remove_stutter(2, &spanning_align)
        );
        assert_eq!(
            str_align(Spanning, 3, 65, 0),
            remove_stutter(3, &spanning_align)
        );
        assert_eq!(
            str_align(Spanning, 4, 29, 0),
            remove_stutter(4, &spanning_align)
        );
    }

    #[test]
    fn getting_compatible_alignment_typical_read_compatible_alignment_found() {
        let graph = str_graph("ATTCGA", "AT", "ATGTCG");
        let alignment_calculator = ConsistentAlignmentCalculator::new(1);
        let find = |graph_cigar: &str, first_node_start| {
            let alignment = align(first_node_start, graph_cigar, &graph);
            alignment_calculator
                .find_consistent_alignment(&graph, 2, &alignment)
                .unwrap()
        };

        assert_eq!(
            str_align(Flanking, 2, 40, 0),
            find("0[3M]1[2M]1[2M]1[2M]2[4M]", 3)
        );
        assert_eq!(
            str_align(Flanking, 2, 35, 0),
            find("0[3M]1[2M]1[2M]1[2M]2[2M]", 3)
        );
        assert_eq!(
            str_align(Flanking, 2, 50, 0),
            find("0[6M]1[2M]1[2M]1[2M]2[6M]", 0)
        );
    }

    // Rust-only tests

    #[test]
    fn out_of_range_values_are_errors_with_the_cpp_messages() {
        let message = |result: Result<StrAlign>| result.unwrap_err().to_string();
        assert_eq!(
            message(StrAlign::new(Flanking, 1, 1, 256)),
            "numIndels out of range: 256"
        );
        assert_eq!(
            message(StrAlign::new(Flanking, 1, 1, -1)),
            "numIndels out of range: -1"
        );
        assert_eq!(
            message(StrAlign::new(Flanking, 65536, 1, 0)),
            "numMotifs out of range: 65536"
        );
        assert_eq!(
            message(StrAlign::new(Flanking, 1, 32768, 0)),
            "score out of range: 32768"
        );
        assert_eq!(
            message(StrAlign::new(Flanking, 1, -32769, 0)),
            "score out of range: -32769"
        );
        // Indels are checked first, then motifs, then the score
        assert_eq!(
            message(StrAlign::new(Flanking, 70000, 40000, 300)),
            "numIndels out of range: 300"
        );
        assert!(StrAlign::new(Flanking, 65535, -32768, 255).is_ok());
    }

    #[test]
    fn long_read_scores_overflowing_i16_are_errors() {
        // A 6,600 bp exact match scores 33,000, which does not fit the C++ int16_t score
        let graph = str_graph(&"A".repeat(7000), "C", &"G".repeat(10));
        let alignment = align(0, "0[6600M]", &graph);
        let calculator = ConsistentAlignmentCalculator::new(1);
        assert_eq!(
            calculator
                .clip_from_left(0, &alignment)
                .unwrap_err()
                .to_string(),
            "score out of range: 33000"
        );
    }

    #[test]
    fn indels_count_only_in_scored_repeat_visits() {
        let graph = str_graph("ATTCGA", "C", "ATGTCG");
        let calculator = ConsistentAlignmentCalculator::new(1);
        // An insertion in the left flank and one in the first repeat unit
        let alignment = align(3, "0[1M1I2M]1[1M2I]1[1M]2[4M]", &graph);
        // Clipping from the left keeps the last unit only: neither insertion counts
        assert_eq!(
            str_align(Flanking, 1, 25, 0),
            calculator.clip_from_left(1, &alignment).unwrap()
        );
        // Clipping from the right keeps the first unit: its insertion counts
        assert_eq!(
            str_align(Flanking, 1, -4, 2),
            calculator.clip_from_right(1, &alignment).unwrap()
        );
    }
}
