//! Counts of reads supporting each breakpoint of a variant (port of `alignment/GraphVariantAlignmentStats.{hh,cpp}`).

use std::fmt;

use graphtools::{GraphAlignment, NodeId};

use crate::alignment::classifier_of_alignments_to_variant::bundle_ends;
use crate::Result;

/// A read supports a breakpoint of a variant when it aligns to at least this many reference bases on each side of it
/// (`GraphVariantAlignmentStats.hh:34-35`).
pub const MIN_BREAKPOINT_SPAN: i32 = 10;

/// Numbers of reads supporting the variant's left and right breakpoints (`GraphVariantAlignmentStats.hh:37-52`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct GraphVariantAlignmentStats {
    pub num_reads_spanning_left_breakpoint: i32,
    pub num_reads_spanning_right_breakpoint: i32,
}

impl fmt::Display for GraphVariantAlignmentStats {
    /// "GraphVariantAlignmentStats(left, right)" (`GraphVariantAlignmentStats.cpp:144-149`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "GraphVariantAlignmentStats({}, {})",
            self.num_reads_spanning_left_breakpoint, self.num_reads_spanning_right_breakpoint
        )
    }
}

/// Accumulates [`GraphVariantAlignmentStats`] over alignments (`GraphVariantAlignmentStats.hh:54-79`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GraphVariantAlignmentStatsCalculator {
    first_variant_node: NodeId,
    last_variant_node: NodeId,
    stats: GraphVariantAlignmentStats,
}

impl GraphVariantAlignmentStatsCalculator {
    /// Fails unless the variant nodes are consecutive node ids (`GraphVariantAlignmentStats.cpp:49-67`).
    pub fn new(variant_nodes: &[NodeId]) -> Result<Self> {
        let (first_variant_node, last_variant_node) = bundle_ends(variant_nodes)?;
        Ok(Self {
            first_variant_node,
            last_variant_node,
            stats: GraphVariantAlignmentStats::default(),
        })
    }

    /// Counts the alignment toward each breakpoint it supports: the left one when it covers at least
    /// [`MIN_BREAKPOINT_SPAN`] reference bases of the nodes before the variant and as many of the variant and the nodes
    /// after it, the right one likewise (`GraphVariantAlignmentStats.cpp:69-137`).
    pub fn inspect(&mut self, alignment: &GraphAlignment) {
        // The C++ sums the node spans as int
        let mut left_flank_span = 0i32;
        let mut variant_span = 0i32;
        let mut right_flank_span = 0i32;
        for (&node, alignment_to_node) in alignment
            .path()
            .node_ids()
            .iter()
            .zip(alignment.alignments())
        {
            let node_span = alignment_to_node.reference_length() as i32;
            let span = if node < self.first_variant_node {
                &mut left_flank_span
            } else if node <= self.last_variant_node {
                &mut variant_span
            } else {
                &mut right_flank_span
            };
            *span = span.wrapping_add(node_span);
        }

        let supports_left_breakpoint = left_flank_span >= MIN_BREAKPOINT_SPAN
            && variant_span.wrapping_add(right_flank_span) >= MIN_BREAKPOINT_SPAN;
        let supports_right_breakpoint = variant_span.wrapping_add(left_flank_span)
            >= MIN_BREAKPOINT_SPAN
            && right_flank_span >= MIN_BREAKPOINT_SPAN;
        if supports_left_breakpoint {
            self.stats.num_reads_spanning_left_breakpoint += 1;
        }
        if supports_right_breakpoint {
            self.stats.num_reads_spanning_right_breakpoint += 1;
        }
    }

    /// `GraphVariantAlignmentStats.cpp:139-142`
    pub fn stats(&self) -> GraphVariantAlignmentStats {
        self.stats
    }
}

#[cfg(test)]
mod tests {
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::Error;

    #[test]
    fn variant_nodes_must_be_consecutive() {
        assert_eq!(
            Err(Error::msg("Cannot create a node bundle without nodes")),
            GraphVariantAlignmentStatsCalculator::new(&[])
        );
        assert_eq!(
            Err(Error::msg(
                "Bundle 1, 2, 4 must contain ordered and consecutive nodes"
            )),
            GraphVariantAlignmentStatsCalculator::new(&[1, 2, 4])
        );
    }

    #[test]
    fn breakpoints_need_ten_reference_bases_on_each_side() {
        //                    NodeIds =       0         1        2
        let graph = region_graph("AAAAAAAAAACCCCC(CAG)*TTTTTTTTTTGGGGG");
        let decode = |start, cigar| decode_graph_alignment(start, cigar, &graph).unwrap();
        let mut calculator = GraphVariantAlignmentStatsCalculator::new(&[1]).unwrap();

        // Left breakpoint: 10 bases before the repeat, 3 + 7 after it
        calculator.inspect(&decode(5, "0[10M]1[3M]2[7M]"));
        assert_eq!(
            GraphVariantAlignmentStats {
                num_reads_spanning_left_breakpoint: 1,
                num_reads_spanning_right_breakpoint: 0
            },
            calculator.stats()
        );

        // Both breakpoints
        calculator.inspect(&decode(5, "0[10M]1[3M]2[10M]"));
        // Neither: only 9 bases before the repeat, 3 + 9 bases after it
        calculator.inspect(&decode(6, "0[9M]1[3M]2[9M]"));
        // Right breakpoint: 9 + 3 bases before the end of the repeat, 10 after it; insertions and soft clips span nothing
        calculator.inspect(&decode(6, "0[9M]1[3M]2[3M5I7M2S]"));
        assert_eq!(
            "GraphVariantAlignmentStats(2, 2)",
            calculator.stats().to_string()
        );
    }
}
