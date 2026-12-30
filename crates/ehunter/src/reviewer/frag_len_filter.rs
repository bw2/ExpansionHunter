//! Choosing read pair placements by fragment length (port of `reviewer/FragLenFilter.{hh,cpp}`).

use std::sync::Arc;

use graphtools::{Graph, NodeId, Path};

use crate::reviewer::aligns::{FragById, FragPathAlign, FragPathAlignsById, ReadPathAlign};
use crate::reviewer::projection::PairPathAlignById;
use crate::reviewer::rng::{uniform_int, Mt19937};
use crate::{Error, Result};

/// The mean fragment length of the read pairs whose mates both start in the same flank, truncated to an integer
/// (`getMeanFragLen`, `reviewer/FragLenFilter.cpp:200-244`). As in C++, each mate's end is its start plus its query
/// length. Fails when there are no read pairs or none of them lies in a flank.
pub fn get_mean_frag_len(graph: &Graph, frag_by_id: &FragById) -> Result<i32> {
    if frag_by_id.is_empty() {
        return Err(Error::msg(
            "There are no read alignments in the target region",
        ));
    }

    let left_flank_id: NodeId = 0;
    let right_flank_id = (graph.num_nodes() as NodeId).wrapping_sub(1);
    let mut frag_len_sum = 0.0f64;
    let mut num_flanking_reads = 0i32;
    for frag in frag_by_id.values() {
        let read_start_node = frag.read.align.path().first_node_id();
        let mate_start_node = frag.mate.align.path().first_node_id();
        let mates_start_on_left_flank =
            read_start_node == left_flank_id && mate_start_node == left_flank_id;
        let mates_start_on_right_flank =
            read_start_node == right_flank_id && mate_start_node == right_flank_id;
        if !mates_start_on_left_flank && !mates_start_on_right_flank {
            continue;
        }

        let read_start = frag.read.align.path().start_position();
        let read_end = read_start.wrapping_add(frag.read.align.query_length() as i32);
        let mate_start = frag.mate.align.path().start_position();
        let mate_end = mate_start.wrapping_add(frag.mate.align.query_length() as i32);
        let frag_len = if read_end <= mate_end {
            mate_end.wrapping_sub(read_start)
        } else {
            read_end.wrapping_sub(mate_start)
        };
        frag_len_sum += f64::from(frag_len);
        num_flanking_reads += 1;
    }

    if num_flanking_reads == 0 {
        return Err(Error::msg(
            "Unable to determine fragment length due to missing flanking read fragments",
        ));
    }
    Ok((frag_len_sum / f64::from(num_flanking_reads)) as i32)
}

/// The fragment length of two placements on the same path (`calcFragLen`, `reviewer/FragLenFilter.cpp:136-144`).
fn calc_frag_len(read_align: &ReadPathAlign, mate_align: &ReadPathAlign) -> i32 {
    read_align
        .end
        .max(mate_align.end)
        .wrapping_sub(read_align.begin.min(mate_align.begin))
}

/// For each read pair, the pairings of a read placement with a mate placement on the same path whose fragment length
/// is closest to `mean_frag_len`, in placement order (`resolveByFragLen`, `reviewer/FragLenFilter.cpp:146-198`).
pub fn resolve_by_frag_len(
    mean_frag_len: i32,
    pair_path_align_by_id: &PairPathAlignById,
) -> FragPathAlignsById {
    let deviation = |frag_len: i32| frag_len.wrapping_sub(mean_frag_len).wrapping_abs();
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();
    for (frag_id, pair_path_align) in pair_path_align_by_id {
        let mut best_frag_len = i32::MAX;
        for read_align in &pair_path_align.read_aligns {
            for mate_align in &pair_path_align.mate_aligns {
                if read_align.path_index != mate_align.path_index {
                    continue;
                }
                let frag_len = calc_frag_len(read_align, mate_align);
                if deviation(frag_len) < deviation(best_frag_len) {
                    best_frag_len = frag_len;
                    frag_path_aligns_by_id
                        .entry(frag_id.clone())
                        .or_default()
                        .clear();
                }
                if deviation(frag_len) == deviation(best_frag_len) {
                    frag_path_aligns_by_id
                        .entry(frag_id.clone())
                        .or_default()
                        .push(FragPathAlign {
                            read_align: read_align.clone(),
                            mate_align: mate_align.clone(),
                        });
                }
            }
        }
    }
    frag_path_aligns_by_id
}

/// The mate's start unit minus the read's start unit ("shift") of a best placement, with the read start units that
/// keep both mates on the repeat (`BestShift`, `reviewer/FragLenFilter.cpp:56-62`).
struct BestShift {
    path_index: usize,
    shift: i32,
    first_read_index: i32,
    num_read_indexes: i32,
}

/// Places in-repeat read pairs, whose mates both lie on one repeat node alone ([`Frag::is_offtarget_irr_pair`]), the
/// way projection followed by [`resolve_by_frag_len`] and a uniform choice among the results would, in O(n) time for a
/// repeat of n units instead of O(n^2). Of the paths with enough repeat units for both mates, a pair goes where its
/// fragment length is closest to `mean_frag_len`, chosen uniformly among all the placements on all the paths that fit
/// equally well. Each pair that fits on some path gets the chosen placement first, then one placement on each other
/// path that fits equally well (`placeInrepeatPairsByFragLen`, `reviewer/FragLenFilter.cpp:36-134`, with oracle patch
/// P7's draws).
///
/// [`Frag::is_offtarget_irr_pair`]: crate::reviewer::aligns::Frag::is_offtarget_irr_pair
pub fn place_inrepeat_pairs_by_frag_len(
    graph: &Graph,
    mean_frag_len: i32,
    paths: &[Path],
    inrepeat_frag_by_id: &FragById,
    rng: &mut Mt19937,
) -> Result<FragPathAlignsById> {
    let mut frag_path_aligns_by_id = FragPathAlignsById::new();
    for (frag_id, frag) in inrepeat_frag_by_id {
        let read_align = &frag.read.align;
        let mate_align = &frag.mate.align;
        let repeat_node = read_align.path().first_node_id();
        let motif_len = graph.node_seq(repeat_node).len() as i32;
        let read_units = read_align.path().num_nodes() as i32;
        let mate_units = mate_align.path().num_nodes() as i32;
        let read_start = read_align.path().start_position();
        let mate_start = mate_align.path().start_position();
        let read_end = read_start.wrapping_add(read_align.reference_length() as i32);
        let mate_len = mate_align.reference_length() as i32;

        // Collect, in path order, the shifts whose fragment length is closest to mean_frag_len across all paths, each
        // with the read's start units that keep both mates on the repeat; each (path, shift, read start) combination
        // is one best placement
        let mut best_deviation = i32::MAX;
        let mut best_shifts: Vec<BestShift> = Vec::new();
        let mut num_best_placements = 0i32;
        for (path_index, path) in paths.iter().enumerate() {
            let path_units = path
                .node_ids()
                .iter()
                .filter(|&&node| node == repeat_node)
                .count() as i32;
            if path_units < read_units.max(mate_units) {
                continue;
            }
            for shift in read_units - path_units..=path_units - mate_units {
                let mate_begin = shift.wrapping_mul(motif_len).wrapping_add(mate_start);
                let frag_len = read_end
                    .max(mate_begin.wrapping_add(mate_len))
                    .wrapping_sub(read_start.min(mate_begin));
                let deviation = frag_len.wrapping_sub(mean_frag_len).wrapping_abs();
                if deviation < best_deviation {
                    best_deviation = deviation;
                    best_shifts.clear();
                    num_best_placements = 0;
                }
                if deviation == best_deviation {
                    let first_read_index = (-shift).max(0);
                    let last_read_index =
                        (path_units - read_units).min(path_units - mate_units - shift);
                    best_shifts.push(BestShift {
                        path_index,
                        shift,
                        first_read_index,
                        num_read_indexes: last_read_index - first_read_index + 1,
                    });
                    num_best_placements += last_read_index - first_read_index + 1;
                }
            }
        }

        if best_shifts.is_empty() {
            continue;
        }

        // Choose uniformly among all the best placements, and keep one placement on each path: the chosen one, or else
        // the path's first best placement
        let mut chosen_placement = uniform_int(rng, 0, num_best_placements - 1)?;
        let read_align_ptr = Arc::new(read_align.clone());
        let mate_align_ptr = Arc::new(mate_align.clone());
        let placements = frag_path_aligns_by_id.entry(frag_id.clone()).or_default();
        let mut index = 0;
        while index != best_shifts.len() {
            let path_index = best_shifts[index].path_index;
            let mut shift = best_shifts[index].shift;
            let mut read_index = best_shifts[index].first_read_index;
            let mut is_chosen = false;
            while index != best_shifts.len() && best_shifts[index].path_index == path_index {
                let best_shift = &best_shifts[index];
                if 0 <= chosen_placement && chosen_placement < best_shift.num_read_indexes {
                    shift = best_shift.shift;
                    read_index = best_shift.first_read_index + chosen_placement;
                    is_chosen = true;
                }
                chosen_placement -= best_shift.num_read_indexes;
                index += 1;
            }
            let path = &paths[path_index];
            let repeat_start_index =
                path.node_ids()
                    .iter()
                    .position(|&node| node == repeat_node)
                    .expect("the path has enough repeat units") as i32;
            let placement = FragPathAlign {
                read_align: ReadPathAlign::new(
                    graph,
                    path,
                    path_index,
                    (repeat_start_index + read_index) as usize,
                    read_align_ptr.clone(),
                ),
                mate_align: ReadPathAlign::new(
                    graph,
                    path,
                    path_index,
                    (repeat_start_index + read_index + shift) as usize,
                    mate_align_ptr.clone(),
                ),
            };
            if is_chosen {
                placements.insert(0, placement);
            } else {
                placements.push(placement);
            }
        }
    }
    Ok(frag_path_aligns_by_id)
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::reviewer::aligns::test_support::{align, align_ptr, frag};
    use crate::reviewer::projection::PairPathAlign;

    // Port of ehunter/tests/ReviewerFragLenFilterTest.cpp

    const REGEX: &str = "AAAAAAAAAA(CAG)*TTTTTTTTTT";

    #[test]
    fn get_mean_frag_len_single_flanking_fragment_returns_correct_length() {
        let graph = region_graph(REGEX);
        let frag_by_id = FragById::from([(
            "frag1".to_owned(),
            frag(
                "frag1",
                "AAAAA",
                align(&graph, 0, "0[5M]"),
                "AAAAA",
                align(&graph, 5, "0[5M]"),
            ),
        )]);
        assert_eq!(Ok(10), get_mean_frag_len(&graph, &frag_by_id));
    }

    #[test]
    fn get_mean_frag_len_multiple_flanking_fragments_returns_correct_mean() {
        let graph = region_graph(REGEX);
        let frag_by_id = FragById::from([
            (
                "frag1".to_owned(),
                frag(
                    "frag1",
                    "AAAAA",
                    align(&graph, 0, "0[5M]"),
                    "AAAAA",
                    align(&graph, 5, "0[5M]"),
                ),
            ),
            (
                "frag2".to_owned(),
                frag(
                    "frag2",
                    "AAAA",
                    align(&graph, 0, "0[4M]"),
                    "AAAA",
                    align(&graph, 4, "0[4M]"),
                ),
            ),
        ]);
        assert_eq!(Ok(9), get_mean_frag_len(&graph, &frag_by_id));
    }

    #[test]
    fn get_mean_frag_len_empty_frag_by_id_throws_exception() {
        let graph = region_graph(REGEX);
        assert!(get_mean_frag_len(&graph, &FragById::new()).is_err());
    }

    #[test]
    fn get_mean_frag_len_no_flanking_reads_throws_exception() {
        let graph = region_graph(REGEX);
        let frag_by_id = FragById::from([(
            "frag1".to_owned(),
            frag(
                "frag1",
                "CAG",
                align(&graph, 0, "1[3M]"),
                "CAG",
                align(&graph, 0, "1[3M]"),
            ),
        )]);
        assert!(get_mean_frag_len(&graph, &frag_by_id).is_err());
    }

    #[test]
    fn get_mean_frag_len_mixed_flanking_and_non_flanking_reads_only_counts_flanking() {
        let graph = region_graph(REGEX);
        let frag_by_id = FragById::from([
            (
                "frag1".to_owned(),
                frag(
                    "frag1",
                    "AAAAA",
                    align(&graph, 0, "0[5M]"),
                    "AAAAA",
                    align(&graph, 5, "0[5M]"),
                ),
            ),
            (
                "frag2".to_owned(),
                frag(
                    "frag2",
                    "CAG",
                    align(&graph, 0, "1[3M]"),
                    "CAG",
                    align(&graph, 0, "1[3M]"),
                ),
            ),
            (
                "frag3".to_owned(),
                frag(
                    "frag3",
                    "AAAA",
                    align(&graph, 0, "0[4M]"),
                    "AAAA",
                    align(&graph, 4, "0[4M]"),
                ),
            ),
        ]);
        assert_eq!(Ok(9), get_mean_frag_len(&graph, &frag_by_id));
    }

    #[test]
    fn resolve_by_frag_len_empty_input_returns_empty_output() {
        assert!(resolve_by_frag_len(300, &PairPathAlignById::new()).is_empty());
    }

    fn pair_path_align(
        read_aligns: Vec<ReadPathAlign>,
        mate_aligns: Vec<ReadPathAlign>,
    ) -> PairPathAlign {
        PairPathAlign {
            read_aligns,
            mate_aligns,
        }
    }

    #[test]
    fn resolve_by_frag_len_consistent_fragment_length_keeps_alignment() {
        let graph = region_graph(REGEX);
        let path = Path::new(&graph, 0, &[0, 1, 2], 10);
        let read_path_align =
            ReadPathAlign::new(&graph, &path, 0, 0, align_ptr(&graph, 0, "0[5M]"));
        let mate_path_align =
            ReadPathAlign::new(&graph, &path, 0, 0, align_ptr(&graph, 5, "0[5M]1[3M]2[2M]"));
        let mean_frag_len = mate_path_align.end - read_path_align.begin;
        let input = PairPathAlignById::from([(
            "frag1".to_owned(),
            pair_path_align(vec![read_path_align], vec![mate_path_align]),
        )]);

        let result = resolve_by_frag_len(mean_frag_len, &input);
        assert_eq!(1, result.len());
        assert_eq!(1, result["frag1"].len());
    }

    #[test]
    fn resolve_by_frag_len_multiple_alignments_keeps_closest_to_mean_frag_len() {
        let graph = region_graph(REGEX);
        let path = Path::new(&graph, 0, &[0, 1, 2], 10);
        let read_path_align1 =
            ReadPathAlign::new(&graph, &path, 0, 0, align_ptr(&graph, 0, "0[5M]"));
        let mate_path_align1 =
            ReadPathAlign::new(&graph, &path, 0, 0, align_ptr(&graph, 0, "0[10M]"));
        let read_path_align2 =
            ReadPathAlign::new(&graph, &path, 0, 0, align_ptr(&graph, 0, "0[5M]"));
        let mate_path_align2 =
            ReadPathAlign::new(&graph, &path, 0, 0, align_ptr(&graph, 0, "0[5M]"));
        let mean_frag_len = mate_path_align2.end - read_path_align2.begin;
        let input = PairPathAlignById::from([(
            "frag1".to_owned(),
            pair_path_align(
                vec![read_path_align1, read_path_align2],
                vec![mate_path_align1, mate_path_align2],
            ),
        )]);

        // The pairings' lengths are 10, 5, 10 and 5: both pairings of length 5 are kept, the others removed
        let result = resolve_by_frag_len(mean_frag_len, &input);
        assert_eq!(1, result.len());
        assert_eq!(2, result["frag1"].len());
        for frag_path_align in &result["frag1"] {
            assert_eq!(
                mean_frag_len,
                calc_frag_len(&frag_path_align.read_align, &frag_path_align.mate_align)
            );
        }
    }

    #[test]
    fn resolve_by_frag_len_different_path_indices_skips_inconsistent_pairs() {
        let graph = region_graph(REGEX);
        let path0 = Path::new(&graph, 0, &[0, 1, 2], 10);
        let path1 = Path::new(&graph, 0, &[0, 1, 2], 10);
        let read_path_align =
            ReadPathAlign::new(&graph, &path0, 0, 0, align_ptr(&graph, 0, "0[5M]"));
        let mate_path_align =
            ReadPathAlign::new(&graph, &path1, 1, 0, align_ptr(&graph, 0, "0[5M]"));
        let input = PairPathAlignById::from([(
            "frag1".to_owned(),
            pair_path_align(vec![read_path_align], vec![mate_path_align]),
        )]);

        let result = resolve_by_frag_len(300, &input);
        assert!(result.get("frag1").is_none_or(Vec::is_empty));
    }

    #[test]
    fn resolve_by_frag_len_multiple_fragments_processes_each_independently() {
        let graph = region_graph(REGEX);
        let path = Path::new(&graph, 0, &[0, 1, 2], 10);
        let input = PairPathAlignById::from([
            (
                "frag1".to_owned(),
                pair_path_align(
                    vec![ReadPathAlign::new(
                        &graph,
                        &path,
                        0,
                        0,
                        align_ptr(&graph, 0, "0[5M]"),
                    )],
                    vec![ReadPathAlign::new(
                        &graph,
                        &path,
                        0,
                        0,
                        align_ptr(&graph, 5, "0[5M]"),
                    )],
                ),
            ),
            (
                "frag2".to_owned(),
                pair_path_align(
                    vec![ReadPathAlign::new(
                        &graph,
                        &path,
                        0,
                        0,
                        align_ptr(&graph, 0, "0[6M]"),
                    )],
                    vec![ReadPathAlign::new(
                        &graph,
                        &path,
                        0,
                        0,
                        align_ptr(&graph, 6, "0[4M]"),
                    )],
                ),
            ),
        ]);

        let result = resolve_by_frag_len(10, &input);
        assert_eq!(2, result.len());
        assert!(!result["frag1"].is_empty());
        assert!(!result["frag2"].is_empty());
    }

    /// Left flank (10 bp), CAG repeat, right flank (10 bp)
    fn make_repeat_path(graph: &Graph, num_units: usize) -> Path {
        let mut nodes = vec![0];
        nodes.extend(std::iter::repeat_n(1, num_units));
        nodes.push(2);
        Path::new(graph, 0, &nodes, 10)
    }

    /// One in-repeat read pair, both mates CAGCAG on two repeat units
    fn make_inrepeat_frag_by_id(graph: &Graph) -> FragById {
        FragById::from([(
            "frag".to_owned(),
            frag(
                "frag",
                "CAGCAG",
                align(graph, 0, "1[3M]1[3M]"),
                "CAGCAG",
                align(graph, 0, "1[3M]1[3M]"),
            ),
        )])
    }

    #[test]
    fn place_inrepeat_pairs_by_frag_len_long_repeat_placed_inside_repeat_at_mean_frag_len() {
        let graph = region_graph(REGEX);
        let mut rng = Mt19937::new(1);
        let result = place_inrepeat_pairs_by_frag_len(
            &graph,
            12,
            &[make_repeat_path(&graph, 20)],
            &make_inrepeat_frag_by_id(&graph),
            &mut rng,
        )
        .unwrap();

        assert_eq!(1, result["frag"].len());
        let placement = &result["frag"][0];
        assert_eq!(0, placement.read_align.path_index);
        let frag_start = placement.read_align.begin.min(placement.mate_align.begin);
        let frag_end = placement.read_align.end.max(placement.mate_align.end);
        assert_eq!(12, frag_end - frag_start);
        assert!(frag_start >= 10);
        assert!(frag_end <= 10 + 20 * 3);
    }

    #[test]
    fn place_inrepeat_pairs_by_frag_len_paths_fitting_equally_well_one_placement_on_each() {
        let graph = region_graph(REGEX);
        let mut rng = Mt19937::new(1);
        let paths = [make_repeat_path(&graph, 20), make_repeat_path(&graph, 30)];
        let result = place_inrepeat_pairs_by_frag_len(
            &graph,
            12,
            &paths,
            &make_inrepeat_frag_by_id(&graph),
            &mut rng,
        )
        .unwrap();

        assert_eq!(2, result["frag"].len());
        assert_ne!(
            result["frag"][0].read_align.path_index,
            result["frag"][1].read_align.path_index
        );
    }

    #[test]
    fn place_inrepeat_pairs_by_frag_len_chosen_placement_uniform_over_all_best_placements() {
        let graph = region_graph(REGEX);
        let frag_by_id = make_inrepeat_frag_by_id(&graph);
        let paths = [make_repeat_path(&graph, 20), make_repeat_path(&graph, 30)];

        // Every best placement, enumerated the way projection would: each 2-unit mate starts at any unit of the repeat
        // (which starts at position 10) that keeps it on the repeat, and the fragment length must be 12
        let mut best_placements = BTreeSet::new();
        for path_index in 0..2usize {
            let num_units = if path_index == 0 { 20 } else { 30 };
            for read_unit in 0..=num_units - 2 {
                for mate_unit in 0..=num_units - 2 {
                    let read_begin = 10 + 3 * read_unit;
                    let mate_begin = 10 + 3 * mate_unit;
                    if i32::max(read_begin, mate_begin) + 6 - i32::min(read_begin, mate_begin) == 12
                    {
                        best_placements.insert((path_index, read_begin, mate_begin));
                    }
                }
            }
        }
        assert_eq!(34 + 54, best_placements.len());

        let mut times_chosen: BTreeMap<(usize, i32, i32), i32> = BTreeMap::new();
        let mut rng = Mt19937::new(1);
        for _ in 0..8800 {
            let result =
                place_inrepeat_pairs_by_frag_len(&graph, 12, &paths, &frag_by_id, &mut rng)
                    .unwrap();
            let chosen = &result["frag"][0];
            *times_chosen
                .entry((
                    chosen.read_align.path_index,
                    chosen.read_align.begin,
                    chosen.mate_align.begin,
                ))
                .or_default() += 1;
        }

        // Each of the 88 best placements is expected 100 times
        assert_eq!(best_placements.len(), times_chosen.len());
        for (placement, &count) in &times_chosen {
            assert!(best_placements.contains(placement));
            assert!(
                count > 50 && count < 150,
                "{placement:?} chosen {count} times"
            );
        }
    }

    #[test]
    fn place_inrepeat_pairs_by_frag_len_path_fitting_worse_or_too_short_skipped() {
        let graph = region_graph(REGEX);
        let frag_by_id = make_inrepeat_frag_by_id(&graph);
        let mut rng = Mt19937::new(1);

        // The 3-unit path is too short for a 12 bp fragment and the 1-unit path is too short for either mate
        let paths = [
            make_repeat_path(&graph, 1),
            make_repeat_path(&graph, 3),
            make_repeat_path(&graph, 20),
        ];
        let result =
            place_inrepeat_pairs_by_frag_len(&graph, 12, &paths, &frag_by_id, &mut rng).unwrap();
        assert_eq!(1, result["frag"].len());
        assert_eq!(2, result["frag"][0].read_align.path_index);

        let one_unit_path = [make_repeat_path(&graph, 1)];
        assert!(place_inrepeat_pairs_by_frag_len(
            &graph,
            12,
            &one_unit_path,
            &frag_by_id,
            &mut rng
        )
        .unwrap()
        .is_empty());
    }
}
