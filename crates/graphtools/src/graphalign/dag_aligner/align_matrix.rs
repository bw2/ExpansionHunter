//! Affine-gap score matrices of the DAG aligner: a port of graph-tools `dagAligner/AffineAlignMatrixVectorized.hh`,
//! the matrix production uses (always with `penalizeMove = true`).
//!
//! The C++ fills rows with one predecessor in a fused SIMD pass whose insertion (F) prefix scan saturates, and every
//! other row with wrapping scalar code. This port computes E and V_in on every row with the wrapping scalar code (which
//! the compiler vectorizes), then F with a rearranged recurrence (`recompute_for_insertion`, eight cells at a time with
//! NEON on aarch64 and SSE2 on x86_64) that equals the C++ one while no score wraps. They all agree whenever no F
//! value comes within a few gap steps of the `i16` range; the boundary check (`check_boundary_score`) guarantees that
//! for ExpansionHunter's scores (every cell stays above about -30020), so production alignments are identical. They
//! could differ only on garbage rows, which exist only with zero-predecessor rows, and the first-column boundary check
//! rejects those.

use std::cmp::max;

use super::details::{check_boundary_score, EdgeMap, Score, SCORE_MIN};
use super::penalty_matrix::PenaltyMatrix;
use crate::error::{Error, Result};

#[cfg(target_arch = "aarch64")]
use neon as simd;
#[cfg(target_arch = "x86_64")]
use sse2 as simd;

/// The V (best), F (ends in an insertion) and E (ends in a deletion) score matrices for one query against one target
/// DAG, with the q = -1 column and t = -1 row. The buffers are reused across alignments.
#[derive(Debug, Clone)]
pub(crate) struct AffineAlignMatrix<P> {
    penalty_matrix: P,
    gap_open: Score,
    gap_ext: Score,

    query: Vec<u8>,
    target: Vec<u8>,
    /// Row length of the matrices: the q = -1 column plus one column per query base
    stride: usize,
    v: Vec<Score>,
    f: Vec<Score>,
    e: Vec<Score>,
    /// Substitution score of each query base against each target character code that occurs in the target
    alignment_penalties: Vec<Vec<Score>>,
}

impl<P: PenaltyMatrix> AffineAlignMatrix<P> {
    /// Port of graph-tools `AffineAlignMatrixVectorized.hh:60-65`
    pub(crate) fn new(penalty_matrix: P, gap_open: Score, gap_ext: Score) -> Self {
        Self {
            penalty_matrix,
            gap_open,
            gap_ext,
            query: Vec::new(),
            target: Vec::new(),
            stride: 1,
            v: Vec::new(),
            f: Vec::new(),
            e: Vec::new(),
            alignment_penalties: vec![Vec::new(); usize::from(P::TARGET_CHAR_MAX) + 1],
        }
    }

    /// Fills the matrices for the query against the target (port of graph-tools
    /// `AffineAlignMatrixVectorized.hh:67-91`)
    pub(crate) fn init(&mut self, query: &[u8], target: &[u8], edge_map: &EdgeMap) -> Result<()> {
        if query.is_empty() {
            return Err(Error::new("Empty query is not allowed."));
        }
        if target.is_empty() {
            return Err(Error::new("Empty target is not allowed."));
        }

        self.query.clear();
        self.query
            .extend(query.iter().map(|&base| P::translate_query(base)));
        self.target.clear();
        self.target
            .extend(target.iter().map(|&base| P::translate_target(base)));

        self.reset(edge_map)?;
        self.fill(edge_map);
        Ok(())
    }

    pub(crate) fn query_len(&self) -> usize {
        self.query.len()
    }

    fn target_len(&self) -> usize {
        self.target.len()
    }

    /// Index of cell (q, t), where q and t may be -1
    fn cell(&self, q: i32, t: i32) -> usize {
        (t + 1) as usize * self.stride + (q + 1) as usize
    }

    pub(crate) fn v_at(&self, q: i32, t: i32) -> Score {
        self.v[self.cell(q, t)]
    }

    fn gap_open_ext(&self) -> Score {
        self.gap_open.wrapping_add(self.gap_ext)
    }

    /// The C++ compares the score difference with `gapOpen_ + gapExt_` in `int`, without narrowing
    fn is_gap_score(&self, ext_score: Score, open_score: Score) -> bool {
        self.gap_ext == ext_score
            || i32::from(self.gap_open) + i32::from(self.gap_ext) == i32::from(open_score)
    }

    /// Whether V(q, t) can come from an insertion. Score differences narrow to `i16` as in C++ (port of graph-tools
    /// `AffineAlignMatrixVectorized.hh:105-115`).
    pub(crate) fn is_insertion(&self, q: i32, t: i32) -> bool {
        if q == -1 {
            return false;
        }
        let v = self.v_at(q, t);
        let ins_ext_score = v.wrapping_sub(self.f[self.cell(q - 1, t)]);
        let ins_open_score = v.wrapping_sub(self.v_at(q - 1, t));
        self.is_gap_score(ins_ext_score, ins_open_score)
    }

    /// Whether V(q, t) can come from a deletion after target offset p; q may be -1 (port of graph-tools
    /// `AffineAlignMatrixVectorized.hh:117-123`)
    pub(crate) fn is_deletion(&self, q: i32, t: i32, p: i32) -> bool {
        let v = self.v_at(q, t);
        let del_ext_score = v.wrapping_sub(self.e[self.cell(q, p)]);
        let del_open_score = v.wrapping_sub(self.v_at(q, p));
        self.is_gap_score(del_ext_score, del_open_score)
    }

    /// If V(q, t) can come from aligning query base q to target base t after target offset p, whether the two bases
    /// match (port of graph-tools `AffineAlignMatrixVectorized.hh:125-149`: `Some(true)` is `isMatch`, `Some(false)`
    /// is `isMismatch`)
    pub(crate) fn substitution(&self, q: i32, t: i32, p: i32) -> Option<bool> {
        if q == -1 {
            return None;
        }
        let query_char = self.query[q as usize];
        let target_char = self.target[t as usize];
        let aln_score = self.v_at(q, t).wrapping_sub(self.v_at(q - 1, p));
        (self.penalty_matrix.score(query_char, target_char) == aln_score)
            .then(|| self.penalty_matrix.is_match(query_char, target_char))
    }

    /// First target offset at or after `from_t` with the best score in the last query column, and that score (port of
    /// graph-tools `Details.hh:254-278` through `AffineAlignMatrixVectorized.hh:94-98` with `localAlign = false`).
    /// The C++ passes the cell after the previous best one, which starts the search on the next row.
    pub(crate) fn next_best_align(&self, from_t: i32) -> Option<(i32, Score)> {
        let last_q = self.query_len() as i32 - 1;
        let mut best: Option<(i32, Score)> = None;
        for t in from_t..self.target_len() as i32 {
            let score = self.v_at(last_q, t);
            if best.is_none_or(|(_, best_score)| best_score < score) {
                best = Some((t, score));
            }
        }
        best
    }

    /// Port of graph-tools `AffineAlignMatrixVectorized.hh:153-229`
    fn reset(&mut self, edge_map: &EdgeMap) -> Result<()> {
        let q_len = self.query_len();
        let t_len = self.target_len();

        // Penalty rows only for the target characters that occur
        let present_chars = self
            .target
            .iter()
            .fold(0u32, |present, &target_char| present | (1 << target_char));
        for target_char in 0..=P::TARGET_CHAR_MAX {
            if present_chars & (1 << target_char) == 0 {
                continue;
            }
            let penalties = &mut self.alignment_penalties[usize::from(target_char)];
            penalties.clear();
            penalties.extend(
                self.query
                    .iter()
                    .map(|&query_char| self.penalty_matrix.score(query_char, target_char)),
            );
        }

        // The matrices only grow: every cell an alignment reads is written first (the F cells of the t = -1 row, which
        // keep values from earlier alignments, are never read), so leftover values need no clearing
        self.stride = q_len + 1;
        let matrix_len = self.stride * (t_len + 1);
        if self.v.len() < matrix_len {
            self.v.resize(matrix_len, 0);
            self.f.resize(matrix_len, 0);
            self.e.resize(matrix_len, 0);
        }

        // Top-left sentinel
        self.v[0] = 0;
        self.f[0] = 0;
        self.e[0] = 0;

        // First column (q = -1): penalize deletions. F equals V in all of its cells, because both start at 0 and take
        // the same penalty from there (the C++ computes them separately).
        let gap_open_ext = self.gap_open_ext();
        for t in 0..t_len as i32 {
            let first_column_cell = self.cell(-1, t);
            self.e[first_column_cell] = SCORE_MIN;
            let mut vt = SCORE_MIN;
            for &p in edge_map.prev_nodes(t as usize) {
                vt = max(vt, self.v[self.cell(-1, p)].wrapping_add(gap_open_ext));
            }
            check_boundary_score(i64::from(vt), q_len, t_len)?;
            self.v[first_column_cell] = vt;
            self.f[first_column_cell] = vt;
        }

        // First row (t = -1): penalize insertions
        check_boundary_score(q_len as i64 * i64::from(gap_open_ext), q_len, t_len)?;
        let mut row_val: Score = 0;
        for q in 0..q_len {
            row_val = row_val.wrapping_add(gap_open_ext);
            self.v[q + 1] = row_val;
            self.e[q + 1] = row_val;
        }
        Ok(())
    }

    /// E(q,t) = max over predecessors p of max(E(q,p) + ext, V(q,p) + open + ext); V_in(q,t) = max(E(q,t), max over p
    /// of V(q-1,p) + penalty); then the insertion pass (port of graph-tools `AffineAlignMatrixVectorized.hh:232-437`)
    fn fill(&mut self, edge_map: &EdgeMap) {
        let q_len = self.query_len();
        let stride = self.stride;
        let gap_ext = self.gap_ext;
        let gap_open_ext = self.gap_open_ext();

        for t in 0..self.target_len() {
            let row_start = (t + 1) * stride;
            // reset() rejects rows without predecessors: their first-column score is SCORE_MIN
            let (&first_predecessor, other_predecessors) = edge_map
                .prev_nodes(t)
                .split_first()
                .expect("every target offset has a predecessor");

            // The loops run over slices of length q_len so that they compile without bounds checks, into vector code
            let penalties = &self.alignment_penalties[usize::from(self.target[t])][..q_len];
            let (v_before, v_after) = self.v.split_at_mut(row_start);
            let (e_before, e_after) = self.e.split_at_mut(row_start);
            let v_row = &mut v_after[1..=q_len];
            let e_row = &mut e_after[1..=q_len];
            // V(q-1, p), V(q, p) and E(q, p) for q = 0..q_len
            let pred_rows = |predecessor: i32| {
                let pred_start = (predecessor + 1) as usize * stride;
                (
                    &v_before[pred_start..pred_start + q_len],
                    &v_before[pred_start + 1..=pred_start + q_len],
                    &e_before[pred_start + 1..=pred_start + q_len],
                )
            };

            // First predecessor: direct write
            let (v_diag, v_up, e_up) = pred_rows(first_predecessor);
            for q in 0..q_len {
                let e_val = max(
                    e_up[q].wrapping_add(gap_ext),
                    v_up[q].wrapping_add(gap_open_ext),
                );
                e_row[q] = e_val;
                v_row[q] = max(v_diag[q].wrapping_add(penalties[q]), e_val);
            }

            // Additional predecessors (DAG join rows)
            for &predecessor in other_predecessors {
                let (v_diag, v_up, e_up) = pred_rows(predecessor);
                for q in 0..q_len {
                    let e_best = max(
                        max(
                            e_up[q].wrapping_add(gap_ext),
                            v_up[q].wrapping_add(gap_open_ext),
                        ),
                        e_row[q],
                    );
                    e_row[q] = e_best;
                    v_row[q] = max(v_row[q], max(v_diag[q].wrapping_add(penalties[q]), e_best));
                }
            }

            self.recompute_for_insertion(t);
        }
    }

    /// F(q,t) = max(F(q-1,t) + ext, V(q-1,t) + open + ext) starting from the first-column cells, then V = max(V_in, F)
    /// (port of graph-tools `AffineAlignMatrixVectorized.hh:439-460`).
    ///
    /// Computed in a form with a shorter dependency chain, which gives the same values while no score wraps (see the
    /// module comment). For q > 0, V(q-1,t) = max(V_in(q-1,t), F(q-1,t)), so with `step` = max(ext, open + ext),
    /// F(q,t) = max(F(q-1,t) + step, V_in(q-1,t) + open + ext). On aarch64 and x86_64 the cells after the first go
    /// through `neon::insertion_blocks` or `sse2::insertion_blocks` eight at a time; the rest, and every cell on
    /// other targets, go through [`insertion_cells`].
    fn recompute_for_insertion(&mut self, t: usize) {
        let row = (t + 1) * self.stride..(t + 2) * self.stride;
        let gap_ext = i32::from(self.gap_ext);
        let gap_open_ext = i32::from(self.gap_open_ext());
        let step = max(gap_ext, gap_open_ext);
        let v_row = &mut self.v[row.clone()];
        let f_row = &mut self.f[row];

        let carry = first_insertion_cell(v_row, f_row, gap_ext, gap_open_ext);
        let (v_rest, f_rest) = (&mut v_row[2..], &mut f_row[2..]);
        #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
        let (v_rest, f_rest, carry) = if (simd::MIN_STEP..=0).contains(&step) {
            // SAFETY: NEON and SSE2 are part of the aarch64 and x86_64 baselines, so every CPU of the target has them
            let (done, carry) = unsafe {
                simd::insertion_blocks(v_rest, f_rest, carry, step as Score, gap_open_ext as Score)
            };
            (&mut v_rest[done..], &mut f_rest[done..], carry)
        } else {
            (v_rest, f_rest, carry)
        };
        insertion_cells(v_rest, f_rest, carry, step, gap_open_ext);
    }
}

/// F and V of the row's first cell (q = 0, `v_row[1]`) from the first-column cells; returns F and V_in of that cell
fn first_insertion_cell(
    v_row: &mut [Score],
    f_row: &mut [Score],
    gap_ext: i32,
    gap_open_ext: i32,
) -> (Score, Score) {
    let f = max(
        i32::from(f_row[0]) + gap_ext,
        i32::from(v_row[0]) + gap_open_ext,
    ) as Score;
    f_row[1] = f;
    let v_in = v_row[1];
    v_row[1] = max(v_in, f);
    (f, v_in)
}

/// The recurrence F(q) = max(F(q-1) + step, V_in(q-1) + open + ext), V(q) = max(V_in(q), F(q)) one cell at a time
/// over `v_row` (V_in on entry, V on return) and `f_row`, given F and V_in of the cell before the first (`carry`).
/// The arithmetic is done in `i32`; it gives the `i16` values since no score wraps.
fn insertion_cells(
    v_row: &mut [Score],
    f_row: &mut [Score],
    (f_before, v_in_before): (Score, Score),
    step: i32,
    gap_open_ext: i32,
) {
    let mut f_prev = i32::from(f_before);
    let mut v_in_prev = v_in_before;
    for (v, f) in v_row.iter_mut().zip(f_row) {
        f_prev = max(f_prev + step, i32::from(v_in_prev) + gap_open_ext);
        *f = f_prev as Score;
        v_in_prev = *v;
        *v = max(v_in_prev, f_prev as Score);
    }
}

/// The insertion pass with NEON, eight cells at a time (the scheme of the C++ single-predecessor SIMD pass,
/// `AffineAlignMatrixVectorized.hh:282-331`)
#[cfg(target_arch = "aarch64")]
mod neon {
    use std::arch::aarch64::*;

    use super::Score;

    /// Lowest `step` [`insertion_blocks`] accepts: eight steps must fit a `Score`
    pub(super) const MIN_STEP: i32 = Score::MIN as i32 / 8;

    /// [`super::insertion_cells`] over the whole blocks of 8 cells of `v_row` and `f_row`; returns the number of cells
    /// done and F and V_in of the last one. `step` must be in `MIN_STEP..=0`.
    ///
    /// Each block starts from X(k) = V_in(k-1) + open + ext; three shift-and-max steps (by 1, 2 and 4 cells, adding
    /// as many steps) make it the best insertion that opens within the block, O(k) = max over j <= k of X(j) +
    /// (k-j) * step, and F(k) = max(O(k), F_before + (k+1) * step) adds the insertion carried in. As in the C++, the
    /// scores are 16-bit lanes and the adds that can meet the `SCORE_MIN` brought in by the shifts saturate, so those
    /// lanes stay at the bottom; every other value is a score of the matrix and does not overflow (see the module
    /// comment), so the values are those of the scalar recurrence.
    #[target_feature(enable = "neon")]
    pub(super) fn insertion_blocks(
        v_row: &mut [Score],
        f_row: &mut [Score],
        (f_before, v_in_before): (Score, Score),
        step: Score,
        gap_open_ext: Score,
    ) -> (usize, (Score, Score)) {
        const LANES: usize = 8;
        let carry_steps: [Score; LANES] = std::array::from_fn(|k| (k as Score + 1) * step);
        // SAFETY: the pointer is to LANES scores
        let carry_steps = unsafe { vld1q_s16(carry_steps.as_ptr()) };
        let open = vdupq_n_s16(gap_open_ext);
        let bottom = vdupq_n_s16(Score::MIN);
        let (step_1, step_2, step_4) = (
            vdupq_n_s16(step),
            vdupq_n_s16(2 * step),
            vdupq_n_s16(4 * step),
        );

        let mut f_carry = vdupq_n_s16(f_before);
        let mut v_in_last = vdupq_n_s16(v_in_before);
        let mut done = 0;
        for (v_block, f_block) in v_row
            .chunks_exact_mut(LANES)
            .zip(f_row.chunks_exact_mut(LANES))
        {
            // SAFETY: the block holds LANES scores
            let v_in = unsafe { vld1q_s16(v_block.as_ptr()) };
            let mut f = vaddq_s16(vextq_s16::<7>(v_in_last, v_in), open);
            f = vmaxq_s16(f, vqaddq_s16(vextq_s16::<7>(bottom, f), step_1));
            f = vmaxq_s16(f, vqaddq_s16(vextq_s16::<6>(bottom, f), step_2));
            f = vmaxq_s16(f, vqaddq_s16(vextq_s16::<4>(bottom, f), step_4));
            f = vmaxq_s16(f, vqaddq_s16(f_carry, carry_steps));
            // SAFETY: both blocks hold LANES scores
            unsafe {
                vst1q_s16(f_block.as_mut_ptr(), f);
                vst1q_s16(v_block.as_mut_ptr(), vmaxq_s16(v_in, f));
            }
            f_carry = vdupq_laneq_s16::<7>(f);
            v_in_last = v_in;
            done += LANES;
        }
        (
            done,
            (vgetq_lane_s16::<7>(f_carry), vgetq_lane_s16::<7>(v_in_last)),
        )
    }
}

/// The insertion pass with SSE2, eight cells at a time: the scheme of `neon::insertion_blocks` with the instructions
/// of the C++ SSE2 pass (`AffineAlignMatrixVectorized.hh:336-375`)
#[cfg(target_arch = "x86_64")]
mod sse2 {
    use std::arch::x86_64::*;

    use super::Score;

    /// Lowest `step` [`insertion_blocks`] accepts: eight steps must fit a `Score`
    pub(super) const MIN_STEP: i32 = Score::MIN as i32 / 8;

    /// [`super::insertion_cells`] over the whole blocks of 8 cells of `v_row` and `f_row`; returns the number of cells
    /// done and F and V_in of the last one. `step` must be in `MIN_STEP..=0`. As NEON's `vextq_s16`, a shift by k
    /// lanes moves the 16-bit lanes up by k and brings in the lane before (the previous block's last V_in) or
    /// `SCORE_MIN`: SSE2 shifts the register by 2k bytes and ORs the incoming lanes in.
    #[target_feature(enable = "sse2")]
    pub(super) fn insertion_blocks(
        v_row: &mut [Score],
        f_row: &mut [Score],
        (f_before, v_in_before): (Score, Score),
        step: Score,
        gap_open_ext: Score,
    ) -> (usize, (Score, Score)) {
        const LANES: usize = 8;
        let carry_steps = _mm_setr_epi16(
            step,
            2 * step,
            3 * step,
            4 * step,
            5 * step,
            6 * step,
            7 * step,
            8 * step,
        );
        let open = _mm_set1_epi16(gap_open_ext);
        // SCORE_MIN in the lowest 1, 2 and 4 lanes and 0 in the others
        let bottom = _mm_set1_epi16(Score::MIN);
        let (bottom_1, bottom_2, bottom_4) = (
            _mm_srli_si128::<14>(bottom),
            _mm_srli_si128::<12>(bottom),
            _mm_srli_si128::<8>(bottom),
        );
        let (step_1, step_2, step_4) = (
            _mm_set1_epi16(step),
            _mm_set1_epi16(2 * step),
            _mm_set1_epi16(4 * step),
        );

        let mut f_carry = f_before;
        let mut v_in_last = _mm_set1_epi16(v_in_before);
        let mut done = 0;
        for (v_block, f_block) in v_row
            .chunks_exact_mut(LANES)
            .zip(f_row.chunks_exact_mut(LANES))
        {
            // SAFETY: the block holds LANES scores, and the load takes an unaligned address
            let v_in = unsafe { _mm_loadu_si128(v_block.as_ptr().cast()) };
            let v_in_left =
                _mm_or_si128(_mm_slli_si128::<2>(v_in), _mm_srli_si128::<14>(v_in_last));
            let mut f = _mm_add_epi16(v_in_left, open);
            let shifted_1 = _mm_or_si128(_mm_slli_si128::<2>(f), bottom_1);
            f = _mm_max_epi16(f, _mm_adds_epi16(shifted_1, step_1));
            let shifted_2 = _mm_or_si128(_mm_slli_si128::<4>(f), bottom_2);
            f = _mm_max_epi16(f, _mm_adds_epi16(shifted_2, step_2));
            let shifted_4 = _mm_or_si128(_mm_slli_si128::<8>(f), bottom_4);
            f = _mm_max_epi16(f, _mm_adds_epi16(shifted_4, step_4));
            f = _mm_max_epi16(f, _mm_adds_epi16(_mm_set1_epi16(f_carry), carry_steps));
            // SAFETY: both blocks hold LANES scores, and the stores take unaligned addresses
            unsafe {
                _mm_storeu_si128(f_block.as_mut_ptr().cast(), f);
                _mm_storeu_si128(v_block.as_mut_ptr().cast(), _mm_max_epi16(v_in, f));
            }
            f_carry = _mm_extract_epi16::<7>(f) as Score;
            v_in_last = v_in;
            done += LANES;
        }
        (done, (f_carry, _mm_extract_epi16::<7>(v_in_last) as Score))
    }
}

#[cfg(test)]
impl<P: PenaltyMatrix> AffineAlignMatrix<P> {
    /// End cell search with `localAlign = true`: the first best-scoring cell after the given one, scanning the whole
    /// matrix row by row (port of graph-tools `Details.hh:280-315`). The C++ walks a matrix whose rows are padded to
    /// `1 + 16k` cells and skips the q = -1 cell when it moves past the last query column; when the query length is a
    /// multiple of 16 there is no padding and the scan also visits the q = -1 cells of later rows. This keeps that
    /// behavior by walking the same padded offsets.
    pub(crate) fn next_best_align_local(
        &self,
        after: Option<(i32, i32)>,
    ) -> Option<((i32, i32), Score)> {
        let row_len = self.query_len() + 1;
        let padded_row_len = 1 + self.query_len().div_ceil(16) * 16;
        let end = self.target_len() * padded_row_len + row_len;
        let offset = |q: i32, t: i32| (t + 1) as usize * padded_row_len + (q + 1) as usize;
        let cell_at = |offset: usize| {
            let q = (offset % padded_row_len) as i32 - 1;
            let t = (offset / padded_row_len) as i32 - 1;
            ((q, t), self.v_at(q, t))
        };

        let mut it = after.map_or(offset(0, 0), |(q, t)| offset(q, t) + 1);
        if it == end {
            return None;
        }
        if it % padded_row_len == 0 {
            it += 1;
        }
        if it % padded_row_len == row_len {
            it += padded_row_len - row_len + 1;
        }
        let mut best = cell_at(it);
        it += 1;
        while it != end {
            if it % padded_row_len == row_len {
                it += padded_row_len - row_len + 1;
            }
            let candidate = cell_at(it);
            if best.1 < candidate.1 {
                best = candidate;
            }
            it += 1;
        }
        Some(best)
    }
}

/// `AffineAlignMatrix(AlignMatrix(` then one `[...]` line of V per row, t = -1 first (port of graph-tools
/// `AffineAlignMatrixVectorized.hh:462-465`, `Details.hh:320-332`)
#[cfg(test)]
impl<P> std::fmt::Display for AffineAlignMatrix<P> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("AffineAlignMatrix(AlignMatrix(\n")?;
        for row in self.v[..self.stride * (self.target.len() + 1)].chunks(self.stride) {
            let cells: Vec<String> = row.iter().map(|score| score.to_string()).collect();
            writeln!(f, "[{}]", cells.join("\t"))?;
        }
        f.write_str("))")
    }
}

#[cfg(test)]
mod tests {
    use super::super::penalty_matrix::{BaseMatchingPenaltyMatrix, FixedPenaltyMatrix};
    use super::*;
    use crate::test_support::Rng;

    // Not in the C++ suite

    /// The C++ scalar recurrence, cell by cell (`AffineAlignMatrixVectorized.hh:396-460`): E and V_in over the
    /// predecessors, then the insertion pass F(q) = max(F(q-1) + ext, V(q-1) + open + ext), V(q) = max(V_in(q), F(q)).
    /// Each row's insertion pass is also run with the scalar code alone ([`first_insertion_cell`] and
    /// [`insertion_cells`] over the whole row, as targets without SIMD run it) and checked against the recurrence.
    fn reference_fill<P: PenaltyMatrix>(matrix: &mut AffineAlignMatrix<P>, edge_map: &EdgeMap) {
        let (q_len, stride) = (matrix.query_len(), matrix.stride);
        let (gap_ext, gap_open_ext) = (matrix.gap_ext, matrix.gap_open_ext());
        for t in 0..matrix.target_len() {
            let row = (t + 1) * stride;
            for q in 1..=q_len {
                let (mut e, mut g) = (SCORE_MIN, SCORE_MIN);
                for &p in edge_map.prev_nodes(t) {
                    let pred = (p + 1) as usize * stride;
                    e = max(e, matrix.e[pred + q].wrapping_add(gap_ext));
                    e = max(e, matrix.v[pred + q].wrapping_add(gap_open_ext));
                    let penalty = matrix
                        .penalty_matrix
                        .score(matrix.query[q - 1], matrix.target[t]);
                    g = max(g, matrix.v[pred + q - 1].wrapping_add(penalty));
                }
                matrix.e[row + q] = e;
                matrix.v[row + q] = max(g, e);
            }

            let mut scalar_v_row = matrix.v[row..row + stride].to_vec();
            let mut scalar_f_row = matrix.f[row..row + stride].to_vec();
            let (gap_ext_32, gap_open_ext_32) = (i32::from(gap_ext), i32::from(gap_open_ext));
            let carry = first_insertion_cell(
                &mut scalar_v_row,
                &mut scalar_f_row,
                gap_ext_32,
                gap_open_ext_32,
            );
            insertion_cells(
                &mut scalar_v_row[2..],
                &mut scalar_f_row[2..],
                carry,
                max(gap_ext_32, gap_open_ext_32),
                gap_open_ext_32,
            );

            for q in 1..=q_len {
                let f = max(
                    matrix.f[row + q - 1].wrapping_add(gap_ext),
                    matrix.v[row + q - 1].wrapping_add(gap_open_ext),
                );
                matrix.f[row + q] = f;
                matrix.v[row + q] = max(matrix.v[row + q], f);
            }
            assert_eq!(scalar_v_row, matrix.v[row..row + stride]);
            assert_eq!(scalar_f_row, matrix.f[row..row + stride]);
        }
    }

    fn random_bases(rng: &mut Rng, len: i64) -> Vec<u8> {
        (0..len).map(|_| rng.pick(b"ACGTACGTACGTNa")).collect()
    }

    /// A random DAG target with nodes of the given lengths: a chain of nodes, each also reachable from the node two
    /// back or from the graph entry
    fn random_target(rng: &mut Rng, node_lens: &[i32]) -> (Vec<u8>, EdgeMap) {
        let starts: Vec<i32> = node_lens
            .iter()
            .scan(0, |start, &len| {
                *start += len;
                Some(*start - len)
            })
            .collect();
        let mut edges = Vec::new();
        for node in 1..node_lens.len() {
            let mut sources = vec![starts[node] - 1];
            if node >= 2 && rng.percent(50) {
                sources.push(starts[node - 1] - 1);
            }
            if rng.percent(25) {
                sources.push(-1);
            }
            sources.sort_unstable();
            edges.extend(sources.into_iter().map(|source| (source, starts[node])));
        }
        let target_len = node_lens.iter().sum::<i32>();
        edges.push((target_len, target_len));
        let node_ids: Vec<i32> = (0..node_lens.len() as i32).collect();
        let edge_map = EdgeMap::new(&edges, &node_ids).unwrap();
        (random_bases(rng, i64::from(target_len)), edge_map)
    }

    /// The query with a few random substitutions
    fn substituted(rng: &mut Rng, mut query: Vec<u8>, count: i64) -> Vec<u8> {
        for _ in 0..count {
            let position = rng.integer(0, query.len() as i64 - 1) as usize;
            query[position] = random_bases(rng, 1)[0];
        }
        query
    }

    /// Fills the matrices for random queries against random DAG targets with one reused matrix, as production does,
    /// and compares every cell an alignment can read with the reference recurrence: 400 short cases (1-5 nodes of
    /// 1-25 bases; 1-70 random bases or a target suffix with substitutions, so that the scores vary), then
    /// `long_cases` at the length limit (one node of 3,000 bases; 3,000 random bases, or the target with 30
    /// substitutions). Returns the lowest F score of the long cases.
    fn check_against_reference<P: PenaltyMatrix + Clone>(
        penalty_matrix: P,
        gap_open: Score,
        gap_ext: Score,
        long_cases: usize,
    ) -> Score {
        let mut rng = Rng(7);
        let mut matrix = AffineAlignMatrix::new(penalty_matrix.clone(), gap_open, gap_ext);
        let mut lowest_long_f = Score::MAX;
        for case in 0..400 + long_cases {
            let is_long = case >= 400;
            let node_lens: Vec<i32> = if is_long {
                vec![3000]
            } else {
                (0..rng.integer(1, 5)).map(|_| rng.int32(1, 25)).collect()
            };
            let (target, edge_map) = random_target(&mut rng, &node_lens);
            let query = match (is_long, case % 2) {
                (true, 0) => random_bases(&mut rng, 3000),
                (true, _) => substituted(&mut rng, target.clone(), 30),
                (false, 0) => {
                    let len = rng.integer(1, 70);
                    random_bases(&mut rng, len)
                }
                (false, _) => {
                    let start = rng.integer(0, target.len() as i64 - 1) as usize;
                    let count = rng.integer(0, 3);
                    substituted(&mut rng, target[start..].to_vec(), count)
                }
            };
            matrix.init(&query, &target, &edge_map).unwrap();

            let mut reference = AffineAlignMatrix::new(penalty_matrix.clone(), gap_open, gap_ext);
            reference.query = matrix.query.clone();
            reference.target = matrix.target.clone();
            reference.reset(&edge_map).unwrap();
            reference_fill(&mut reference, &edge_map);

            // the F cells of the t = -1 row, other than the first, are never written or read
            let len = matrix.stride * (target.len() + 1);
            assert_eq!(reference.v[..], matrix.v[..len]);
            assert_eq!(reference.e[..], matrix.e[..len]);
            assert_eq!(reference.f[0], matrix.f[0]);
            assert_eq!(reference.f[matrix.stride..], matrix.f[matrix.stride..len]);
            if is_long {
                let lowest_f = *matrix.f[matrix.stride..len].iter().min().unwrap();
                lowest_long_f = lowest_long_f.min(lowest_f);
            }
        }
        lowest_long_f
    }

    #[test]
    fn matrices_match_the_cpp_scalar_recurrence() {
        // ExpansionHunter's scores. At the 3,000-base limit the lowest scores are about -30,000, within a few gap
        // steps of the boundary check's floor; longer inputs are rejected, by C++ too (see `check_boundary_score`).
        let lowest_f = check_against_reference(BaseMatchingPenaltyMatrix::new(5, -4), -8, -2, 2);
        assert!(lowest_f <= -29_990, "{lowest_f}");
        // the C++ DAG aligner tests' scores
        check_against_reference(FixedPenaltyMatrix::new(1, -1), 0, -2, 0);
        check_against_reference(FixedPenaltyMatrix::new(5, -4), 0, -8, 0);
        // a gap open bonus: max(ext, open + ext) > 0, which the SIMD pass does not take
        check_against_reference(BaseMatchingPenaltyMatrix::new(5, -4), 3, -2, 0);
    }
}
