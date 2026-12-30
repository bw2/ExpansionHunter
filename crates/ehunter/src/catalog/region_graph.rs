//! Builds the sequence graph of a locus from its blueprint (port of `io/RegionGraph.{hh,cpp}`).

use graphtools::Graph;

use crate::catalog::blueprint::{
    is_skippable, GraphBlueprint, GraphBlueprintFeature, GraphBlueprintFeatureType,
};
use crate::Result;

/// Adds an edge from every node of `source_feature` to every node of `sink_feature` (`io/RegionGraph.cpp:61-71`).
fn connect_features(
    source_feature: &GraphBlueprintFeature,
    sink_feature: &GraphBlueprintFeature,
    graph: &mut Graph,
) -> Result<()> {
    for &node_id_of_previous_feature in &source_feature.node_ids {
        for &node_id_of_new_feature in &sink_feature.node_ids {
            graph.add_edge(node_id_of_previous_feature, node_id_of_new_feature)?;
        }
    }
    Ok(())
}

/// Connects feature `index` to every skippable feature that follows it and to the first non-skippable one
/// (`io/RegionGraph.cpp:86-102`).
fn set_outgoing_feature_edges(
    blueprint: &GraphBlueprint,
    index: usize,
    graph: &mut Graph,
) -> Result<()> {
    let current_feature = &blueprint[index];
    for next_feature in &blueprint[index + 1..] {
        connect_features(current_feature, next_feature, graph)?;
        if !is_skippable(next_feature.feature_type) {
            break;
        }
    }
    Ok(())
}

/// The graph of a blueprint: one node per feature sequence (with the ids the blueprint assigned), a self-loop on each
/// repeat node, and edges from each feature to every later feature a path can reach by skipping only skippable ones.
/// Port of `makeRegionGraph` (`io/RegionGraph.cpp:104-118`).
pub fn make_region_graph(blueprint: &GraphBlueprint, locus_id: &str) -> Result<Graph> {
    let num_nodes = blueprint
        .iter()
        .map(|feature| feature.sequences.len())
        .sum();
    let mut graph = Graph::new(num_nodes, locus_id);

    for feature in blueprint {
        // setFeatureSequences and setInternalFeatureEdges (`io/RegionGraph.cpp:51-59, 73-84`)
        for (&node_id, sequence) in feature.node_ids.iter().zip(&feature.sequences) {
            graph.set_node_seq(node_id, sequence)?;
        }
        if matches!(
            feature.feature_type,
            GraphBlueprintFeatureType::SkippableRepeat
                | GraphBlueprintFeatureType::UnskippableRepeat
        ) {
            let node_id = feature.node_ids[0];
            graph.add_edge(node_id, node_id)?;
        }
    }

    for index in 0..blueprint.len().saturating_sub(1) {
        set_outgoing_feature_edges(blueprint, index, &mut graph)?;
    }

    Ok(graph)
}

#[cfg(test)]
pub(crate) mod test_support {
    use super::*;
    use crate::catalog::blueprint::decode_features_from_regex;

    /// The graph of a locus structure, with an empty graph id
    pub(crate) fn region_graph(locus_structure: &str) -> Graph {
        make_region_graph(&decode_features_from_regex(locus_structure).unwrap(), "").unwrap()
    }
}

#[cfg(test)]
mod tests {
    use super::test_support::region_graph;
    use super::*;
    use crate::catalog::blueprint::decode_features_from_regex;

    // RegionGraphTest.cpp

    #[test]
    fn single_unit_str_graph_constructed() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");

        assert_eq!(3, graph.num_nodes());
        assert_eq!("ATTCGA", graph.node_seq(0));
        assert_eq!("C", graph.node_seq(1));
        assert_eq!("ATGTCG", graph.node_seq(2));

        assert!(graph.has_edge(0, 1));
        assert!(graph.has_edge(1, 1));
        assert!(graph.has_edge(1, 2));
    }

    #[test]
    fn multi_unit_str_graph_constructed() {
        let graph = region_graph("AAAATT(AGG)*ATG(CG)*GGGGCC");

        assert_eq!(5, graph.num_nodes());
        assert_eq!(8, graph.num_edges());

        assert_eq!("AAAATT", graph.node_seq(0));
        assert_eq!("AGG", graph.node_seq(1));
        assert_eq!("ATG", graph.node_seq(2));
        assert_eq!("CG", graph.node_seq(3));
        assert_eq!("GGGGCC", graph.node_seq(4));

        assert!(graph.has_edge(0, 1));
        assert!(graph.has_edge(0, 2));

        assert!(graph.has_edge(1, 1));
        assert!(graph.has_edge(1, 2));

        assert!(graph.has_edge(2, 3));
        assert!(graph.has_edge(2, 4));

        assert!(graph.has_edge(3, 3));
        assert!(graph.has_edge(3, 4));
    }

    #[test]
    fn trailing_skippable_without_right_flank_does_not_read_out_of_bounds() {
        let repeat_graph = region_graph("CAG(CAG)*");
        assert_eq!(2, repeat_graph.num_nodes());
        assert_eq!("CAG", repeat_graph.node_seq(0));
        assert_eq!("CAG", repeat_graph.node_seq(1));
        assert!(repeat_graph.has_edge(0, 1));
        assert!(repeat_graph.has_edge(1, 1));

        let indel_graph = region_graph("ACGT(T)?");
        assert_eq!(2, indel_graph.num_nodes());
        assert_eq!("ACGT", indel_graph.node_seq(0));
        assert_eq!("T", indel_graph.node_seq(1));
        assert!(indel_graph.has_edge(0, 1));
    }

    #[test]
    fn single_swap_without_flanks_gets_two_node_ids() {
        let swap_graph = region_graph("(A|G)");
        assert_eq!(2, swap_graph.num_nodes());
        assert_eq!("A", swap_graph.node_seq(0));
        assert_eq!("G", swap_graph.node_seq(1));
    }

    // Rust-only tests

    #[test]
    fn features_connect_through_runs_of_skippable_features() {
        // Flank, skippable repeat, deletion, swap, unskippable repeat, flank
        let graph = region_graph("AC(CAG)*(T)?(A|G)(CCG)+TT");
        let successors: Vec<Vec<u32>> = (0..graph.num_nodes() as u32)
            .map(|node| graph.successors(node).iter().copied().collect())
            .collect();
        assert_eq!(
            successors,
            [
                vec![1, 2, 3, 4],
                vec![1, 2, 3, 4],
                vec![3, 4],
                vec![5],
                vec![5],
                vec![5, 6],
                vec![],
            ]
        );
        assert_eq!(graph.graph_id(), "");
        assert_eq!(
            make_region_graph(&decode_features_from_regex("(CAG)*").unwrap(), "LOCUS")
                .unwrap()
                .graph_id(),
            "LOCUS"
        );
        assert_eq!(region_graph("").num_nodes(), 0);
    }
}
