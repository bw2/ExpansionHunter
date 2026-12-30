//! Global alignment of a query to a DAG of target nodes, with affine gaps, and backtracking of every best alignment
//! (port of graph-tools `DagAlignerAffine.hh` and `dagAligner/`).

mod align_matrix;
mod details;
mod penalty_matrix;

pub(crate) use details::{Cigar, CigarOp, EdgeMap, OpCode, Score};
pub(crate) use penalty_matrix::{BaseMatchingPenaltyMatrix, PenaltyMatrix};

use align_matrix::AffineAlignMatrix;
use details::SCORE_MIN;

use crate::error::{Error, Result};

/// Next backtracking step: the operation and the cell it leads to (port of graph-tools `DagAlignerAffine.hh:66-71`)
#[derive(Debug, Clone, Copy)]
struct Step {
    operation: OpCode,
    q: i32,
    t: i32,
}

/// Aligns a query globally against a DAG target and backtracks the best alignments (port of graph-tools
/// `DagAlignerAffine.hh:43-323`, class `Aligner`). With `CLIP_FRONT`, an insertion at the start of a CIGAR is written
/// as a soft clip; production uses `CLIP_FRONT = false`. The score matrices are kept and reused across alignments.
#[derive(Debug, Clone)]
pub(crate) struct DagAligner<P, const CLIP_FRONT: bool> {
    align_matrix: AffineAlignMatrix<P>,
    /// Maximum number of best alignments to backtrack
    max_repeats: usize,
}

impl<P: PenaltyMatrix, const CLIP_FRONT: bool> DagAligner<P, CLIP_FRONT> {
    /// Port of graph-tools `DagAlignerAffine.hh:51-57`
    pub(crate) fn new(penalty_matrix: P, gap_open: Score, gap_ext: Score) -> Self {
        Self {
            align_matrix: AffineAlignMatrix::new(penalty_matrix, gap_open, gap_ext),
            max_repeats: 10,
        }
    }

    /// Fills the score matrices (port of graph-tools `DagAlignerAffine.hh:59-64`)
    pub(crate) fn align(&mut self, query: &[u8], target: &[u8], edge_map: &EdgeMap) -> Result<()> {
        self.align_matrix.init(query, target, edge_map)
    }

    /// Backtracks every best alignment that ends at the last query base, in end-cell order, and returns the best
    /// score (port of graph-tools `DagAlignerAffine.hh:85-129` with `localAlign = false`). At most 10 distinct CIGARs
    /// are kept: when the 11th is found and the 10 have no duplicates, backtracking stops and keeps them, sorted.
    /// Otherwise the CIGARs end up sorted and unique.
    pub(crate) fn backtrack_all_paths(
        &self,
        edge_map: &EdgeMap,
        cigars: &mut Vec<Cigar>,
    ) -> Result<Score> {
        self.backtrack_all_paths_from_end_cells(edge_map, cigars, |after| {
            self.align_matrix
                .next_best_align(after.map_or(0, |(_, t)| t + 1))
                .map(|(t, score)| ((self.align_matrix.query_len() as i32 - 1, t), score))
        })
    }

    /// The loop of `backtrackAllPaths` over end cells (q, t); `next_best_align` returns the next best end cell after
    /// the given one (`None`: from the start)
    fn backtrack_all_paths_from_end_cells(
        &self,
        edge_map: &EdgeMap,
        cigars: &mut Vec<Cigar>,
        next_best_align: impl Fn(Option<(i32, i32)>) -> Option<((i32, i32), Score)>,
    ) -> Result<Score> {
        let mut best_score = SCORE_MIN;
        let mut best_cell = next_best_align(None);
        while let Some(((q, t), score)) = best_cell {
            if best_score > score {
                break;
            }
            best_score = score;
            let first_node_id = edge_map.node_id(t as usize);
            let start = self.start_cigar(first_node_id, q);
            if !self.backtrack_path::<true>(edge_map, start, first_node_id, q, t, cigars)? {
                // ran out of cigars buffer
                return Ok(best_score);
            }
            best_cell = next_best_align(Some((q, t)));
        }

        remove_duplicate_cigars(cigars);
        Ok(best_score)
    }

    /// The node start of the end cell, plus a soft clip of the query bases after it
    fn start_cigar(&self, first_node_id: usize, q: i32) -> Cigar {
        let mut start = Cigar::default();
        start.push(CigarOp::new(OpCode::NodeStart, first_node_id));
        let soft_clip = self.align_matrix.query_len() as i32 - 1 - q;
        if soft_clip != 0 {
            start.push(CigarOp::new(OpCode::SoftClip, soft_clip as usize));
        }
        start
    }

    /// Insertions and mismatches at the read end become soft clips while the CIGAR is still only the end node start,
    /// or already ends in a soft clip
    fn clip_or(base: &Cigar, code: OpCode) -> OpCode {
        if (base.len() == 1 && base.last_op() == OpCode::NodeStart)
            || base.last_op() == OpCode::SoftClip
        {
            OpCode::SoftClip
        } else {
            code
        }
    }

    /// Finds the step back from cell (q, t): insertion first, then for each predecessor in edge map order deletion,
    /// then match or mismatch. With `EXPLORE_ALL_PATHS`, the first option found is returned, and every later one is
    /// backtracked right away by recursion; otherwise the last option found is returned. `None` means the CIGAR
    /// buffer ran out (port of graph-tools `DagAlignerAffine.hh:162-243`).
    fn step_back<const EXPLORE_ALL_PATHS: bool>(
        &self,
        edge_map: &EdgeMap,
        base: &Cigar,
        last_node_id: usize,
        q: i32,
        t: i32,
        cigars: &mut Vec<Cigar>,
    ) -> Result<Option<Step>> {
        let matrix = &self.align_matrix;
        let mut ret: Option<Step> = None;

        if matrix.is_insertion(q, t) {
            ret = Some(Step {
                operation: Self::clip_or(base, OpCode::Insert),
                q: q - 1,
                t,
            });
        }

        // Takes the step to cell (q, t), or, with EXPLORE_ALL_PATHS when an option was already found, backtracks it
        // right away; false means the CIGAR buffer ran out
        let mut take = |operation: OpCode, q: i32, t: i32| -> Result<bool> {
            if ret.is_some() && EXPLORE_ALL_PATHS {
                // recurse if more than one path is possible
                self.backtrack_path::<true>(
                    edge_map,
                    base.plus(operation),
                    last_node_id,
                    q,
                    t,
                    cigars,
                )
            } else {
                ret = Some(Step { operation, q, t });
                Ok(true)
            }
        };
        for &p in edge_map.prev_nodes(t as usize) {
            if matrix.is_deletion(q, t, p) && !take(OpCode::Delete, q, p)? {
                return Ok(None);
            }

            let substitution = match matrix.substitution(q, t, p) {
                Some(true) => Some(OpCode::Match),
                Some(false) => Some(Self::clip_or(base, OpCode::Mismatch)),
                None => None,
            };
            if let Some(code) = substitution {
                if !take(code, q - 1, p)? {
                    return Ok(None);
                }
            }
        }

        match ret {
            Some(step) => Ok(Some(step)),
            None => Err(Error::new(
                "backtracking failure: no nodes found on best path!",
            )),
        }
    }

    /// Backtracks from cell (q, t) to the graph entry, then adds the remaining query bases as an insertion, and adds
    /// the CIGAR (reversed into reading order) to `cigars`. Returns false, without adding it, when `cigars` already
    /// holds `max_repeats` CIGARs without duplicates (port of graph-tools `DagAlignerAffine.hh:245-317`; its
    /// unreachable branch for a loop ending off row -1 is not ported).
    fn backtrack_path<const EXPLORE_ALL_PATHS: bool>(
        &self,
        edge_map: &EdgeMap,
        mut ret: Cigar,
        mut last_node_id: usize,
        mut q: i32,
        mut t: i32,
        cigars: &mut Vec<Cigar>,
    ) -> Result<bool> {
        while t != -1 {
            let cur_node_id = edge_map.node_id(t as usize);
            if last_node_id != cur_node_id {
                ret.push(CigarOp::new(OpCode::NodeEnd, last_node_id));
                ret.push(CigarOp::new(OpCode::NodeStart, cur_node_id));
                last_node_id = cur_node_id;
            }

            let Some(step) =
                self.step_back::<EXPLORE_ALL_PATHS>(edge_map, &ret, last_node_id, q, t, cigars)?
            else {
                // ran out of cigars buffer
                return Ok(false);
            };
            ret.append(step.operation);
            q = step.q;
            t = step.t;
        }

        if q != -1 {
            let insertion = CigarOp::new(OpCode::Insert, (q + 1) as usize);
            if ret.last_op() == OpCode::Delete {
                let deletion = ret.pop().expect("CIGAR is not empty");
                ret.push(insertion);
                ret.push(deletion);
            } else {
                ret.push(insertion);
            }
        }

        if CLIP_FRONT && ret.last_op() == OpCode::Insert {
            ret.set_last_op(OpCode::SoftClip);
        }
        ret.push(CigarOp::new(OpCode::NodeEnd, last_node_id));

        ret.collapse_last_empty_node();
        ret.reverse();
        if cigars.len() == self.max_repeats && !remove_duplicate_cigars(cigars) {
            return Ok(false);
        }
        cigars.push(ret);
        Ok(true)
    }
}

/// Sorts the CIGARs and removes duplicates; returns whether any were removed (port of graph-tools
/// `DagAlignerAffine.hh:73-84`)
fn remove_duplicate_cigars(cigars: &mut Vec<Cigar>) -> bool {
    cigars.sort();
    let len_before = cigars.len();
    cigars.dedup();
    cigars.len() != len_before
}

#[cfg(test)]
impl<P: PenaltyMatrix, const CLIP_FRONT: bool> DagAligner<P, CLIP_FRONT> {
    /// `backtrackAllPaths<true>`: end cells anywhere in the matrix (port of graph-tools
    /// `DagAlignerAffine.hh:85-129` with `localAlign = true`)
    fn backtrack_all_paths_local(
        &self,
        edge_map: &EdgeMap,
        cigars: &mut Vec<Cigar>,
    ) -> Result<Score> {
        self.backtrack_all_paths_from_end_cells(edge_map, cigars, |after| {
            self.align_matrix.next_best_align_local(after)
        })
    }

    /// Backtracks one best alignment, taking the last option at each step, and returns it with the best score (port
    /// of graph-tools `DagAlignerAffine.hh:131-159`)
    fn backtrack_best_path(&self, edge_map: &EdgeMap, local_align: bool) -> Result<(Cigar, Score)> {
        let best_cell = if local_align {
            self.align_matrix.next_best_align_local(None)
        } else {
            self.align_matrix
                .next_best_align(0)
                .map(|(t, score)| ((self.align_matrix.query_len() as i32 - 1, t), score))
        };
        let Some(((q, t), best_score)) = best_cell else {
            return Err(Error::new("No best path available"));
        };
        let first_node_id = edge_map.node_id(t as usize);
        let start = self.start_cigar(first_node_id, q);
        let mut cigars = Vec::new();
        self.backtrack_path::<false>(edge_map, start, first_node_id, q, t, &mut cigars)?;
        Ok((cigars.swap_remove(0), best_score))
    }
}

/// Port of graph-tools `DagAlignerAffine.hh:319-322`
#[cfg(test)]
impl<P, const CLIP_FRONT: bool> std::fmt::Display for DagAligner<P, CLIP_FRONT> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Aligner({})", self.align_matrix)
    }
}

#[cfg(test)]
mod tests {
    use super::penalty_matrix::FixedPenaltyMatrix;
    use super::*;

    // Port of graph-tools tests/DagAlignerTest.cpp (26 tests). `DagAligner<true>` there is the aligner with a
    // FixedPenaltyMatrix and clipFront = true.

    type TestAligner = DagAligner<FixedPenaltyMatrix, true>;

    fn aligner(
        match_score: Score,
        mismatch_score: Score,
        gap_open: Score,
        gap_ext: Score,
    ) -> TestAligner {
        DagAligner::new(
            FixedPenaltyMatrix::new(match_score, mismatch_score),
            gap_open,
            gap_ext,
        )
    }

    fn edges(pairs: &[(i32, i32)], node_ids: &[i32]) -> EdgeMap {
        EdgeMap::new(pairs, node_ids).unwrap()
    }

    fn align(aligner: &mut TestAligner, query: &str, reference: &str, edge_map: &EdgeMap) {
        aligner
            .align(query.as_bytes(), reference.as_bytes(), edge_map)
            .unwrap();
    }

    fn all_paths(aligner: &TestAligner, edge_map: &EdgeMap) -> (Vec<String>, Score) {
        let mut cigars = Vec::new();
        let best_score = aligner.backtrack_all_paths(edge_map, &mut cigars).unwrap();
        (cigars.iter().map(Cigar::to_string).collect(), best_score)
    }

    fn best_path(aligner: &TestAligner, edge_map: &EdgeMap, local_align: bool) -> (String, Score) {
        let (cigar, best_score) = aligner.backtrack_best_path(edge_map, local_align).unwrap();
        (cigar.to_string(), best_score)
    }

    #[test]
    fn simple_alignment_short_to_short() {
        let mut aligner = aligner(5, -4, 0, -8);
        let edge_map = edges(&[(151, 151)], &[0]);
        align(
            &mut aligner,
            "tgCccgcCCcCCCCcccC",
            "TGCAGTCCCGCCCCGTCCC",
            &edge_map,
        );

        let (cigars, best_score) = all_paths(&aligner, &edge_map);
        assert_eq!(3, cigars.len());
        assert_eq!("0[3=3X3=1X4=1X1D3=]", cigars[2]);
        assert_eq!("0[3=3X3=1X4=1D1X3=]", cigars[1]);
        assert_eq!("0[3=3X3=1D4=2X3=]", cigars[0]);
        assert_eq!(37, best_score);
    }

    #[test]
    fn simple_alignment_long_to_long() {
        let mut aligner = aligner(5, -4, 0, -8);
        let edge_map = edges(&[(151, 151)], &[0]);
        let query = "TCTCGCCCCGCCCCTCAGGCGGCCTCCCTGCtgtgCCCCGCCCCGGCCcCGCCCCgCCCCcCCCCCcCCaCgCCCCCCcCccCcCCCCgCCCC\
                     CCCCctCcCCCCccctCCCCtccCCtgCccgcCCcCCCCcccC";
        let reference = "CCGCCCCGCCCCCGTCTCGCCCCGCCCCTCAGGCGGCCTCCCTGCTGTGCCCCGCCCCGGCCTCGCCACGCCCCTACCTCACCACGCCC\
                         CCCGCATCGCCACGCCCCCCGCATCGCCACGCCTCCCTTACCATGCAGTCCCGCCCCGTCCC";
        align(&mut aligner, query, reference, &edge_map);

        let (cigars, best_score) = all_paths(&aligner, &edge_map);
        assert_eq!(3, cigars.len());
        assert_eq!(
            "0[14D48=1X4=1X6=2X2=1X1=1X11=1X1=2X1=1X2=1X8=1X1=1X2=1X2=1X1=1X6=1X1=1X2=1X3=3X3=1X4=1X1D3=]",
            cigars[2]
        );
        assert_eq!(
            "0[14D48=1X4=1X6=2X2=1X1=1X11=1X1=2X1=1X2=1X8=1X1=1X2=1X2=1X1=1X6=1X1=1X2=1X3=3X3=1X4=1D1X3=]",
            cigars[1]
        );
        assert_eq!(
            "0[14D48=1X4=1X6=2X2=1X1=1X11=1X1=2X1=1X2=1X8=1X1=1X2=1X2=1X1=1X6=1X1=1X2=1X3=3X3=1D4=2X3=]",
            cigars[0]
        );
        assert_eq!(344, best_score);
    }

    #[test]
    fn simple_alignment_aaac_to_agc() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(3, 3)], &[0]);
        align(&mut aligner, "AAAC", "AGC", &edge_map);

        let (cigars, _) = all_paths(&aligner, &edge_map);
        assert_eq!(3, cigars.len());
        assert_eq!("0[1S1=1X1=]", cigars[0]);
        assert_eq!("0[1=1I1X1=]", cigars[1]);
        assert_eq!("0[1=1X1I1=]", cigars[2]);

        assert_eq!("0[1S1=1X1=]", best_path(&aligner, &edge_map, false).0);
    }

    #[test]
    fn simple_alignment_atgc_to_agc() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(3, 3)], &[0]);
        align(&mut aligner, "ATGC", "AGC", &edge_map);
        assert_eq!("0[1=1I2=]", best_path(&aligner, &edge_map, false).0);
    }

    #[test]
    fn simple_alignment_taacttttggg_to_tgcttttaa() {
        // query:     TAACTTTTGGG
        //            |x |||||xx
        // reference: TG-CTTTTAA-
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(9, 9)], &[0]);
        align(&mut aligner, "TAACTTTTGGG", "TGCTTTTAA", &edge_map);

        let (cigars, _) = all_paths(&aligner, &edge_map);
        assert_eq!(2, cigars.len());
        assert_eq!("0[1=1I1X5=3S]", cigars[0]);
        assert_eq!("0[1=1X1I5=3S]", cigars[1]);

        assert_eq!("0[1=1I1X5=3S]", best_path(&aligner, &edge_map, false).0);
    }

    #[test]
    fn simple_alignment_tcacggaga_to_tacgagag() {
        // TCACGGAGA
        // | ||| |||
        // T-ACG-AGAG
        let mut aligner = aligner(5, -4, 0, -8);
        let edge_map = edges(&[(8, 8)], &[0]);
        align(&mut aligner, "TCACGGAGA", "TACGAGAG", &edge_map);

        let (cigars, _) = all_paths(&aligner, &edge_map);
        assert_eq!(2, cigars.len());
        assert_eq!("0[1=1I2=1I4=]", cigars[0]);
        assert_eq!("0[1=1I3=1I3=]", cigars[1]);

        assert_eq!("0[1=1I2=1I4=]", best_path(&aligner, &edge_map, false).0);
    }

    #[test]
    fn fork_alignment_aaac_to_aac_fork_aac() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(-1, 3), (6, 6)], &[0, 1]);
        align(&mut aligner, "AAAC", "AACAAC", &edge_map);

        let (cigars, _) = all_paths(&aligner, &edge_map);
        assert_eq!(6, cigars.len());
        assert_eq!("0[1S3=]", cigars[0]);
        assert_eq!("0[1=1I2=]", cigars[1]);
        assert_eq!("0[2=1I1=]", cigars[2]);
        assert_eq!("1[1S3=]", cigars[3]);
        assert_eq!("1[1=1I2=]", cigars[4]);
        assert_eq!("1[2=1I1=]", cigars[5]);

        assert_eq!("0[1S3=]", best_path(&aligner, &edge_map, false).0);
    }

    #[test]
    fn fork_alignment_aaac_to_agc_fork_aac() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(-1, 3), (6, 6)], &[0, 1]);
        align(&mut aligner, "AAAC", "AGCAAC", &edge_map);

        let (cigars, _) = all_paths(&aligner, &edge_map);
        assert_eq!(3, cigars.len());
        assert_eq!("1[1S3=]", cigars[0]);
        assert_eq!("1[1=1I2=]", cigars[1]);
        assert_eq!("1[2=1I1=]", cigars[2]);

        assert_eq!("1[1S3=]", best_path(&aligner, &edge_map, false).0);
    }

    #[test]
    fn fork_aac_to_agc_aac() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(-1, 3), (6, 6)], &[0, 1]);
        align(&mut aligner, "AAC", "AGCAAC", &edge_map);
        assert_eq!("1[3=]", best_path(&aligner, &edge_map, false).0);
    }

    //    A
    //   / \
    //  A   C
    //   \ /
    //    G
    #[test]
    fn fork_join_1_base_aac_to_agc_aac() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(0, 1), (0, 2), (1, 3), (2, 3), (4, 4)], &[0, 1, 2, 3]);
        align(&mut aligner, "AAC", "AAGC", &edge_map);
        assert_eq!("0[1=]1[1=]3[1=]", best_path(&aligner, &edge_map, false).0);
    }

    //    AA
    //   /  \
    //  A    C
    //   \  /
    //    AG
    #[test]
    fn fork_join_2_base_aagc_to_aagc_aaac() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(0, 1), (0, 3), (2, 5), (4, 5), (6, 6)], &[0, 1, 2, 3]);
        align(&mut aligner, "AAGC", "AAAAGC", &edge_map);
        assert_eq!("0[1=]2[2=]3[1=]", best_path(&aligner, &edge_map, false).0);
    }

    //    AA
    //   /  \
    //  A    C
    //   \  /
    //    AC
    #[test]
    fn fork_join_2_base_aagc_to_aaac_aacc() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(0, 1), (0, 3), (2, 5), (4, 5), (6, 6)], &[0, 1, 2, 3]);
        align(&mut aligner, "AAGC", "AAAACC", &edge_map);

        let (cigars, _) = all_paths(&aligner, &edge_map);
        assert_eq!(2, cigars.len());
        assert_eq!("0[1=]1[1=1X]3[1=]", cigars[0]);
        assert_eq!("0[1=]2[1=1X]3[1=]", cigars[1]);

        assert_eq!("0[1=]2[1=1X]3[1=]", best_path(&aligner, &edge_map, false).0);
    }

    //    AA
    //   /  \
    //  A    C
    //   \  /
    //    AC
    #[test]
    fn fork_join_2_base_aac_to_aaac_aacc() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(0, 1), (0, 3), (2, 5), (4, 5), (6, 6)], &[0, 1, 2, 3]);
        align(&mut aligner, "AAC", "AAAACC", &edge_map);
        assert_eq!("0[1=]2[2=]", best_path(&aligner, &edge_map, false).0);
    }

    //  AAAA
    //      \
    //       T
    //      /
    //  GACC
    #[test]
    fn join_start_at_offset_acct_to_aaaat_gacct() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(-1, 4), (3, 8), (7, 8), (9, 9)], &[0, 1, 2]);
        align(&mut aligner, "ACCT", "AAAAGACCT", &edge_map);
        assert_eq!("1[1D3=]2[1=]", best_path(&aligner, &edge_map, false).0);
    }

    //  AA
    //    \
    //     T
    //    /
    //   C
    #[test]
    fn join_start_at_offset_aat_to_aat_ct() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(-1, 2), (1, 3), (2, 3), (4, 4)], &[0, 1, 2]);
        align(&mut aligner, "AAT", "AACT", &edge_map);

        assert_eq!(
            "Aligner(AffineAlignMatrix(AlignMatrix(\n\
             [0\t-2\t-4\t-6]\n\
             [-2\t1\t-1\t-3]\n\
             [-4\t-1\t2\t0]\n\
             [-2\t-1\t-3\t-5]\n\
             [-4\t-3\t0\t3]\n\
             )))",
            aligner.to_string()
        );

        assert_eq!("0[2=]2[1=]", best_path(&aligner, &edge_map, false).0);
    }

    //   C
    //    \
    //     T
    //    /
    //  AA
    #[test]
    fn join_start_at_offset_aat_to_ct_aat() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(&[(-1, 1), (0, 3), (2, 3), (4, 4)], &[0, 1, 2]);
        align(&mut aligner, "AAT", "CAAT", &edge_map);

        assert_eq!(
            "Aligner(AffineAlignMatrix(AlignMatrix(\n\
             [0\t-2\t-4\t-6]\n\
             [-2\t-1\t-3\t-5]\n\
             [-2\t1\t-1\t-3]\n\
             [-4\t-1\t2\t0]\n\
             [-4\t-3\t0\t3]\n\
             )))",
            aligner.to_string()
        );

        assert_eq!("1[2=]2[1=]", best_path(&aligner, &edge_map, false).0);
    }

    //           AA
    //          /  \
    //  TCGTGTAA    CCCCCCCCTTTTT
    //          \  /
    //           GC
    #[test]
    fn fork_join_long_aagcccccccccttttt_to_tcgtgtaacccccccctttttt_tcgtgtgccccccccctttttt() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(
            &[(7, 8), (7, 10), (9, 12), (11, 12), (25, 25)],
            &[0, 1, 2, 3],
        );
        align(
            &mut aligner,
            "AAGCCCCCCCCCTTTTT",
            "TCGTGTAAAAGCCCCCCCCCTTTTT",
            &edge_map,
        );
        assert_eq!(
            "0[6D2=]2[2=]3[13=]",
            best_path(&aligner, &edge_map, false).0
        );
    }

    //           AAA
    //          /   \
    //  TCGTGTAA     CCCCCCCCTTTTT
    //          \   /
    //           GC
    #[test]
    fn fork_join_long_aagccccccccctttttt_to_tcgtgtaaaaacccccccctttttt_tcgtgtaagccccccccctttttt() {
        let mut aligner = aligner(1, -1, 0, -2);
        let edge_map = edges(
            &[(7, 8), (7, 11), (10, 13), (12, 13), (26, 26)],
            &[0, 1, 2, 3],
        );
        align(
            &mut aligner,
            "AAGCCCCCCCCCTTTTT",
            "TCGTGTAAAAAGCCCCCCCCCTTTTT",
            &edge_map,
        );
        assert_eq!(
            "0[6D2=]2[2=]3[13=]",
            best_path(&aligner, &edge_map, false).0
        );
    }

    //  A---   TT
    //      \ /
    //       T
    //      / \
    //  GACC   C
    struct SimpleGraphTest {
        reference: &'static str,
        edges: EdgeMap,
        aligner: TestAligner,
    }

    impl SimpleGraphTest {
        fn new() -> Self {
            Self {
                reference: "AGACCTTTC",
                edges: edges(
                    &[(-1, 1), (0, 5), (4, 5), (5, 6), (5, 8), (9, 9)],
                    &[0, 1, 2, 3, 4],
                ),
                aligner: aligner(1, -1, 0, -2),
            }
        }

        fn align(&mut self, query: &str) -> Result<()> {
            self.aligner
                .align(query.as_bytes(), self.reference.as_bytes(), &self.edges)
        }
    }

    #[test]
    fn simple_graph_test_off_end() {
        let mut test = SimpleGraphTest::new();
        test.align("ATCTG").unwrap();

        let (cigars, _) = all_paths(&test.aligner, &test.edges);
        assert_eq!(2, cigars.len());
        assert_eq!("0[1=]2[1=1I]3[1=1S]", cigars[0]);
        assert_eq!("0[1=]2[1=]3[1X1=1S]", cigars[1]);

        let (cigar, best_score) = best_path(&test.aligner, &test.edges, false);
        assert_eq!(0, best_score);
        assert_eq!("0[1=]2[1=1I]3[1=1S]", cigar);
    }

    #[test]
    fn simple_graph_test_query_all_n() {
        let mut test = SimpleGraphTest::new();
        test.align("N").unwrap();

        let mut cigars = Vec::new();
        test.aligner
            .backtrack_all_paths_local(&test.edges, &mut cigars)
            .unwrap();
        assert_eq!(2, cigars.len());
        assert_eq!("0[1=]", cigars[0].to_string());
        assert_eq!("1[1=]", cigars[1].to_string());

        let (cigar, best_score) = best_path(&test.aligner, &test.edges, true);
        assert_eq!(1, best_score);
        assert_eq!("0[1=]", cigar);

        let (cigar, best_score) = best_path(&test.aligner, &test.edges, false);
        assert_eq!(1, best_score);
        assert_eq!("0[1=]", cigar);

        test.align("NNNNNNNNNN").unwrap();

        cigars.clear();
        test.aligner
            .backtrack_all_paths_local(&test.edges, &mut cigars)
            .unwrap();
        assert_eq!(1, cigars.len());
        assert_eq!("1[4=]2[1=]3[2=3S]", cigars[0].to_string());

        let (cigar, best_score) = best_path(&test.aligner, &test.edges, true);
        assert_eq!(7, best_score);
        assert_eq!("1[4=]2[1=]3[2=3S]", cigar);

        let (cigar, best_score) = best_path(&test.aligner, &test.edges, false);
        assert_eq!(1, best_score);
        assert_eq!("1[3S4=]2[1=]3[2=]", cigar);
    }

    #[test]
    fn simple_graph_test_query_some_n() {
        let mut test = SimpleGraphTest::new();
        test.align("GANCNC").unwrap();
        let (cigar, best_score) = best_path(&test.aligner, &test.edges, false);
        assert_eq!(6, best_score);
        assert_eq!("1[4=]2[1=]4[1=]", cigar);
    }

    #[test]
    fn simple_graph_test_empty_query() {
        let mut test = SimpleGraphTest::new();
        assert!(test.align("").is_err());
    }

    #[test]
    fn simple_graph_test_bad_qualities() {
        let mut test = SimpleGraphTest::new();
        test.align("gACc").unwrap();
        let (cigar, best_score) = best_path(&test.aligner, &test.edges, false);
        assert_eq!(4, best_score);
        assert_eq!("1[4=]", cigar);
    }

    //     _
    //    / \
    //  G-TCC-AAAAA
    #[test]
    fn repeat_expansion_simple_repeat() {
        let mut aligner = aligner(1, -1, 0, -2);
        let reference = "GTCCTCCTCCAAAAA";
        let len = reference.len() as i32;
        let edge_map = edges(
            &[
                (0, 1),
                (3, 4),
                (6, 7),
                (3, 10),
                (6, 10),
                (9, 10),
                (len, len),
            ],
            &[0, 1, 2, 3, 4],
        );

        align(&mut aligner, "TCCTCCAA", reference, &edge_map);
        let (cigar, best_score) = best_path(&aligner, &edge_map, false);
        assert_eq!(6, best_score);
        assert_eq!("0[1D]1[3=]2[3=]4[2=]", cigar);

        align(&mut aligner, "GTCTCCCCAA", reference, &edge_map);
        let (cigars, _) = all_paths(&aligner, &edge_map);
        assert_eq!(2, cigars.len());
        assert_eq!("0[1=]1[1=1D1=]2[3=]3[1D2=]4[2=]", cigars[0]);
        assert_eq!("0[1=]1[2=1D]2[3=]3[1D2=]4[2=]", cigars[1]);

        let (cigar, best_score) = best_path(&aligner, &edge_map, false);
        assert_eq!(6, best_score);
        assert_eq!("0[1=]1[1=1D1=]2[3=]3[1D2=]4[2=]", cigar);
    }

    //  |\     |\
    //  G--TCC-C
    #[test]
    fn repeat_expansion_homo_polymers() {
        let mut aligner = aligner(1, -1, 0, -2);
        let reference = "GGGTCCCC";
        let len = reference.len() as i32;
        let edge_map = edges(
            &[
                (0, 1),
                (1, 2),
                (0, 3),
                (1, 3),
                (2, 3),
                (5, 6),
                (6, 7),
                (len, len),
            ],
            &[0, 1, 2, 3, 4, 5],
        );
        align(&mut aligner, "GGTCCGC", reference, &edge_map);

        let (cigar, best_score) = best_path(&aligner, &edge_map, false);
        assert_eq!(5, best_score);
        assert_eq!("0[1=]1[1=]3[3=]4[1X]5[1=]", cigar);
    }

    //              ---
    //             /   \
    // C-GCC-GACAAC-GAC-CTTCCTGAACT
    //   \ /        \ /
    //    -          -
    #[test]
    fn repeat_expansion_two_repeats() {
        let mut aligner = aligner(5, -4, 0, -8);
        let reference = "CGCCGCCGCCGCCGCCGCCGACAACGACGACGACGACCTTCCTGAACT";
        let len = reference.len() as i32;
        let edge_map = edges(
            &[
                (0, 1),
                (3, 4),
                (6, 7),
                (9, 10),
                (12, 13),
                (15, 16),
                (0, 19),
                (3, 19),
                (6, 19),
                (9, 19),
                (12, 19),
                (15, 19),
                (18, 19),
                (24, 25),
                (27, 28),
                (30, 31),
                (33, 34),
                (27, 37),
                (30, 37),
                (33, 37),
                (36, 37),
                (24, 37),
                (len, len),
            ],
            &[6, 7, 8, 9, 10, 11, 12, 5, 1, 2, 3, 4, 0],
        );
        align(&mut aligner, "CgCCGCCA", reference, &edge_map);

        let (cigars, best_score) = all_paths(&aligner, &edge_map);
        assert_eq!(32, best_score);
        assert_eq!("6[1=]7[3=]8[3=]5[1D1=]", cigars[0]);
    }

    // Port of the two 16-bit overflow tests of ExpansionHunter's tests/DagAlignerTest.cpp as one: the C++ SIMD and
    // scalar matrices map to the port's single `AffineAlignMatrix` (SIMD insertion pass on aarch64 and x86_64, scalar
    // elsewhere).

    fn align_all_a(query_len: usize, target_len: usize) -> Result<Score> {
        let mut aligner: DagAligner<BaseMatchingPenaltyMatrix, false> =
            DagAligner::new(BaseMatchingPenaltyMatrix::new(5, -4), -8, -2);
        let query = vec![b'A'; query_len];
        let target = vec![b'A'; target_len];
        let edge_map = EdgeMap::new(&[(target_len as i32, target_len as i32)], &[0])?;
        aligner.align(&query, &target, &edge_map)?;
        let mut cigars = Vec::new();
        aligner.backtrack_all_paths(&edge_map, &mut cigars)
    }

    #[test]
    fn dag_aligner_fails_instead_of_overflowing_scores() {
        // At the limit the scores are still exact: 3000 matches score 5 each
        assert_eq!(15000, align_all_a(3000, 3000).unwrap());
        for (query_len, target_len) in [(3001, 10), (10, 3001)] {
            let error = align_all_a(query_len, target_len).unwrap_err();
            assert_eq!(
                format!(
                    "DAG aligner: aligning a {query_len} bp query to a {target_len} bp target would overflow its \
                     16-bit alignment scores (limit is about 3000 bp)"
                ),
                error.message()
            );
        }
    }
}
