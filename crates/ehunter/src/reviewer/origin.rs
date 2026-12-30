//! The haplotype each read pair is drawn on (port of `reviewer/Origin.{hh,cpp}`).

use crate::reviewer::aligns::{FragAssignment, FragPathAlignsById};
use crate::reviewer::rng::{uniform_int, Mt19937};
use crate::Result;

/// Picks one of each read pair's alignments uniformly at random, in fragment-id order (`getBestFragAssignment`,
/// `reviewer/Origin.cpp:34-54`, with oracle patch P7's draws). Fails if a read pair has no alignment.
pub fn get_best_frag_assignment(
    frag_path_aligns_by_id: &FragPathAlignsById,
    rng: &mut Mt19937,
) -> Result<FragAssignment> {
    let mut assignment = FragAssignment {
        frag_ids: Vec::with_capacity(frag_path_aligns_by_id.len()),
        align_index_by_frag: Vec::with_capacity(frag_path_aligns_by_id.len()),
    };
    for (frag_id, frag_path_aligns) in frag_path_aligns_by_id {
        let num_origins = frag_path_aligns.len() as i32;
        assignment.frag_ids.push(frag_id.clone());
        assignment
            .align_index_by_frag
            .push(uniform_int(rng, 0, num_origins - 1)? as usize);
    }
    Ok(assignment)
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;
    use std::sync::Arc;

    use graphtools::test_support::make_graph;
    use graphtools::{Alignment, Graph, GraphAlignment, Path};

    use super::*;
    use crate::reviewer::aligns::{FragPathAlign, GraphAlignPtr, ReadPathAlign};

    // Port of ehunter/tests/ReviewerOriginTest.cpp

    fn make_simple_graph() -> Graph {
        make_graph(&["AAAA", "CCCC", "GGGG"], &[(0, 1), (1, 2)])
    }

    fn make_graph_align(graph: &Graph, start_node: u32) -> GraphAlignPtr {
        let path = Path::new(graph, 0, &[start_node], 4);
        Arc::new(
            GraphAlignment::new(graph, path, vec![Alignment::from_cigar(0, "4M").unwrap()])
                .unwrap(),
        )
    }

    fn make_frag_path_align(
        graph: &Graph,
        hap_path: &Path,
        path_index: usize,
        align: &GraphAlignPtr,
    ) -> FragPathAlign {
        FragPathAlign {
            read_align: ReadPathAlign::new(graph, hap_path, path_index, 0, align.clone()),
            mate_align: ReadPathAlign::new(graph, hap_path, path_index, 1, align.clone()),
        }
    }

    #[test]
    fn empty_input_returns_empty_assignment() {
        let mut rng = Mt19937::new(14345);
        let assignment = get_best_frag_assignment(&FragPathAlignsById::new(), &mut rng).unwrap();
        assert!(assignment.frag_ids.is_empty());
        assert!(assignment.align_index_by_frag.is_empty());
    }

    #[test]
    fn single_fragment_assigns_to_one_haplotype() {
        let graph = make_simple_graph();
        let hap_path = Path::new(&graph, 0, &[0, 1, 2], 4);
        let align = make_graph_align(&graph, 0);
        let mut aligns = FragPathAlignsById::new();
        aligns.insert(
            "frag1".into(),
            vec![make_frag_path_align(&graph, &hap_path, 0, &align)],
        );

        let mut rng = Mt19937::new(14345);
        let assignment = get_best_frag_assignment(&aligns, &mut rng).unwrap();
        assert_eq!(vec!["frag1".to_owned()], assignment.frag_ids);
        assert_eq!(vec![0], assignment.align_index_by_frag);
    }

    #[test]
    fn multiple_fragments_each_gets_assignment() {
        let graph = make_simple_graph();
        let hap_path = Path::new(&graph, 0, &[0, 1, 2], 4);
        let align = make_graph_align(&graph, 0);
        let mut aligns = FragPathAlignsById::new();
        for frag_id in ["frag1", "frag2", "frag3"] {
            aligns.insert(
                frag_id.into(),
                vec![make_frag_path_align(&graph, &hap_path, 0, &align)],
            );
        }

        let mut rng = Mt19937::new(14345);
        let assignment = get_best_frag_assignment(&aligns, &mut rng).unwrap();
        let frag_ids: BTreeSet<&str> = assignment.frag_ids.iter().map(String::as_str).collect();
        assert_eq!(BTreeSet::from(["frag1", "frag2", "frag3"]), frag_ids);
        assert_eq!(vec![0, 0, 0], assignment.align_index_by_frag);
    }

    #[test]
    fn ambiguous_fragment_picks_one_haplotype() {
        let graph = make_simple_graph();
        let hap_path0 = Path::new(&graph, 0, &[0, 1, 2], 4);
        let hap_path1 = Path::new(&graph, 0, &[0, 1, 2], 4);
        let align = make_graph_align(&graph, 0);
        let mut aligns = FragPathAlignsById::new();
        aligns.insert(
            "ambiguous_frag".into(),
            vec![
                make_frag_path_align(&graph, &hap_path0, 0, &align),
                make_frag_path_align(&graph, &hap_path1, 1, &align),
            ],
        );

        let mut rng = Mt19937::new(14345);
        let assignment = get_best_frag_assignment(&aligns, &mut rng).unwrap();
        assert_eq!(vec!["ambiguous_frag".to_owned()], assignment.frag_ids);
        assert!(assignment.align_index_by_frag[0] <= 1);
    }

    #[test]
    fn multiple_fragments_with_multiple_alignments_all_get_valid_assignments() {
        let graph = make_simple_graph();
        let hap_path0 = Path::new(&graph, 0, &[0, 1, 2], 4);
        let hap_path1 = Path::new(&graph, 0, &[0, 1, 2], 4);
        let align = make_graph_align(&graph, 0);
        let frag_align0 = make_frag_path_align(&graph, &hap_path0, 0, &align);
        let frag_align1 = make_frag_path_align(&graph, &hap_path1, 1, &align);
        let frag_align2 = make_frag_path_align(&graph, &hap_path0, 0, &align);
        let mut aligns = FragPathAlignsById::new();
        aligns.insert(
            "frag1".into(),
            vec![frag_align0.clone(), frag_align1.clone()],
        );
        aligns.insert("frag2".into(), vec![frag_align2, frag_align0, frag_align1]);

        let mut rng = Mt19937::new(14345);
        let assignment = get_best_frag_assignment(&aligns, &mut rng).unwrap();
        assert_eq!(2, assignment.frag_ids.len());
        for (frag_id, &align_index) in assignment
            .frag_ids
            .iter()
            .zip(&assignment.align_index_by_frag)
        {
            assert!(align_index < aligns[frag_id].len());
        }
    }

    #[test]
    fn a_fragment_without_alignments_is_an_error() {
        let mut aligns = FragPathAlignsById::new();
        aligns.insert("frag".into(), Vec::new());
        assert!(get_best_frag_assignment(&aligns, &mut Mt19937::new(1)).is_err());
    }
}
