//! Counts of reads flanking, spanning and bypassing a variant's nodes (port of
//! `alignment/ClassifierOfAlignmentsToVariant.{hh,cpp}`).

use graphtools::{GraphAlignment, NodeId};

use crate::core::count_table::CountTable;
use crate::{Error, Result};

/// Stands for "no variant node", e.g. the allele of a deletion (`ClassifierOfAlignmentsToVariant.cpp:49`).
pub const INVALID_NODE_ID: NodeId = NodeId::MAX;

/// The first and last node of a bundle of variant nodes, which must be consecutive node ids
/// (`ClassifierOfAlignmentsToVariant.cpp:38-69`; `GraphVariantAlignmentStats.cpp:38-67` is the same check).
pub(crate) fn bundle_ends(nodes: &[NodeId]) -> Result<(NodeId, NodeId)> {
    let (Some(&first_node), Some(&last_node)) = (nodes.first(), nodes.last()) else {
        return Err(Error::msg("Cannot create a node bundle without nodes"));
    };
    if nodes
        .windows(2)
        .any(|pair| pair[1] != pair[0].wrapping_add(1))
    {
        let encoding = nodes
            .iter()
            .map(NodeId::to_string)
            .collect::<Vec<_>>()
            .join(", ");
        return Err(Error::msg(format!(
            "Bundle {encoding} must contain ordered and consecutive nodes"
        )));
    }
    Ok((first_node, last_node))
}

/// Classifies alignments by how their paths relate to a bundle of variant nodes (`ClassifierOfAlignmentsToVariant.hh:35-58`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ClassifierOfAlignmentsToVariant {
    first_bundle_node: NodeId,
    last_bundle_node: NodeId,
    counts_of_reads_flanking_upstream: CountTable,
    counts_of_reads_flanking_downstream: CountTable,
    counts_of_spanning_reads: CountTable,
    num_bypassing_reads: i32,
}

impl ClassifierOfAlignmentsToVariant {
    /// Fails unless the target nodes are consecutive node ids (`ClassifierOfAlignmentsToVariant.cpp:51-69`).
    pub fn new(target_nodes: &[NodeId]) -> Result<Self> {
        let (first_bundle_node, last_bundle_node) = bundle_ends(target_nodes)?;
        Ok(Self {
            first_bundle_node,
            last_bundle_node,
            counts_of_reads_flanking_upstream: CountTable::new(),
            counts_of_reads_flanking_downstream: CountTable::new(),
            counts_of_spanning_reads: CountTable::new(),
            num_bypassing_reads: 0,
        })
    }

    /// Counts the alignment as spanning (keyed by the last target node on its path) or bypassing when its path has
    /// nodes upstream and downstream of the bundle, else as flanking upstream or downstream when it also has a target
    /// node (`ClassifierOfAlignmentsToVariant.cpp:71-118`).
    pub fn classify(&mut self, graph_alignment: &GraphAlignment) {
        let mut path_starts_upstream = false;
        let mut path_ends_downstream = false;
        let mut target_node_overlapped = None;

        for &path_node in graph_alignment.path().node_ids() {
            if path_node < self.first_bundle_node {
                path_starts_upstream = true;
            } else if self.last_bundle_node < path_node {
                path_ends_downstream = true;
            } else {
                target_node_overlapped = Some(path_node);
            }
        }

        // CountTable keys are int32_t
        match (
            path_starts_upstream,
            target_node_overlapped,
            path_ends_downstream,
        ) {
            (true, None, true) => self.num_bypassing_reads += 1,
            (true, Some(node), true) => self
                .counts_of_spanning_reads
                .increment_count_of(node as i32, 1),
            (true, Some(node), false) => self
                .counts_of_reads_flanking_upstream
                .increment_count_of(node as i32, 1),
            (false, Some(node), true) => self
                .counts_of_reads_flanking_downstream
                .increment_count_of(node as i32, 1),
            _ => {}
        }
    }

    /// `ClassifierOfAlignmentsToVariant.hh:44`
    pub fn counts_of_reads_flanking_upstream(&self) -> &CountTable {
        &self.counts_of_reads_flanking_upstream
    }

    /// `ClassifierOfAlignmentsToVariant.hh:45`
    pub fn counts_of_reads_flanking_downstream(&self) -> &CountTable {
        &self.counts_of_reads_flanking_downstream
    }

    /// `ClassifierOfAlignmentsToVariant.hh:46`
    pub fn counts_of_spanning_reads(&self) -> &CountTable {
        &self.counts_of_spanning_reads
    }

    /// `ClassifierOfAlignmentsToVariant.hh:47`
    pub fn num_bypassing_reads(&self) -> i32 {
        self.num_bypassing_reads
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use graphtools::graphalign::graph_alignment_operations::{
        check_consistency, decode_graph_alignment,
    };

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;

    // ClassifierOfAlignmentsToVariantTest.cpp

    #[test]
    fn variant_nodes_are_nonconsecutive_exception_thrown() {
        assert!(ClassifierOfAlignmentsToVariant::new(&[]).is_err());
        assert_eq!(
            Err(Error::msg(
                "Bundle 2, 4 must contain ordered and consecutive nodes"
            )),
            ClassifierOfAlignmentsToVariant::new(&[2, 4])
        );
    }

    #[test]
    fn downstream_and_upstream_alignments_classified() {
        let mut classifier = ClassifierOfAlignmentsToVariant::new(&[4]).unwrap();

        //                        NodeIds =  0  1 2 3  4   5
        let graph = region_graph("AC(T|G)CT(CA)?TGTGT");
        let decode = |start, cigar| decode_graph_alignment(start, cigar, &graph).unwrap();

        let upstream_alignment = decode(1, "0[1M]1[1M]3[2M]");
        assert!(check_consistency(&graph, &upstream_alignment, "CTCT"));

        let downstream_alignment = decode(0, "5[4M]");
        assert!(check_consistency(&graph, &downstream_alignment, "TGTG"));

        let spanning_alignment = decode(1, "0[1M]1[1M]3[2M]4[2M]5[3M]");
        assert!(check_consistency(&graph, &spanning_alignment, "CTCTCATGT"));

        let bypassing_alignment = decode(1, "0[1M]1[1M]3[2M]5[3M]");
        assert!(check_consistency(&graph, &bypassing_alignment, "CTCTTGT"));

        let upstream_flanking_alignment = decode(1, "0[1M]1[1M]3[2M]4[2M]");
        assert!(check_consistency(
            &graph,
            &upstream_flanking_alignment,
            "CTCTCA"
        ));

        let downstream_flanking_alignment = decode(0, "4[2M]5[3M]");
        assert!(check_consistency(
            &graph,
            &downstream_flanking_alignment,
            "CATGT"
        ));

        classifier.classify(&upstream_alignment);
        classifier.classify(&downstream_alignment);
        classifier.classify(&spanning_alignment);
        classifier.classify(&bypassing_alignment);
        classifier.classify(&upstream_flanking_alignment);
        classifier.classify(&downstream_flanking_alignment);

        let expected_counts = CountTable::from(BTreeMap::from([(4, 1)]));
        assert_eq!(
            &expected_counts,
            classifier.counts_of_reads_flanking_upstream()
        );
        assert_eq!(
            &expected_counts,
            classifier.counts_of_reads_flanking_downstream()
        );
        assert_eq!(&expected_counts, classifier.counts_of_spanning_reads());
        assert_eq!(1, classifier.num_bypassing_reads());
    }
}
