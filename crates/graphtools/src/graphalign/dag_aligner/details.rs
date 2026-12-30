//! Score type, edge map and graph CIGAR of the DAG aligner (port of graph-tools `dagAligner/Details.hh`). The
//! `PaddedAlignMatrix` class is folded into [`super::align_matrix::AffineAlignMatrix`].

use std::fmt;

use crate::error::{Error, Result};

/// 16-bit alignment score (port of graph-tools `Details.hh:46-47`)
pub(crate) type Score = i16;
pub(crate) const SCORE_MIN: Score = Score::MIN;

/// Lowest first-row/first-column score the score matrix accepts. The fill adds scores without saturation, so cells
/// wrap around once they pass `SCORE_MIN`; with ExpansionHunter's scores this floor allows queries and target paths
/// of up to 3000 bases (port of graph-tools `Details.hh:49-53`).
const MIN_BOUNDARY_SCORE: i64 = -30000;

/// The C++ throws `std::length_error` here (port of graph-tools `Details.hh:55-63`)
pub(crate) fn check_boundary_score(
    boundary_score: i64,
    query_len: usize,
    target_len: usize,
) -> Result<()> {
    if boundary_score < MIN_BOUNDARY_SCORE {
        return Err(Error::new(format!(
            "DAG aligner: aligning a {query_len} bp query to a {target_len} bp target would overflow its 16-bit \
             alignment scores (limit is about 3000 bp)"
        )));
    }
    Ok(())
}

/// Graph edges between the characters of the concatenated target sequence (port of graph-tools
/// `Details.hh:65-207`). For each target offset `t` it holds the node the character belongs to and the offsets of
/// the characters that precede it; offset -1 is the graph entry.
#[derive(Debug, Clone, Default)]
pub(crate) struct EdgeMap {
    offset_node_ids: Vec<i32>,
    /// `prev_offsets[index[t]..index[t + 1]]` are the predecessors of `t`
    index: Vec<usize>,
    prev_offsets: Vec<i32>,
}

impl EdgeMap {
    /// Builds the edge map from `(from, to)` offset pairs sorted by `to`, and the id of each node in target order.
    /// Offsets inside a node are chained implicitly, a `(-1, 0)` first edge is optional, and the last pair must be
    /// `(n, n)` for a target of length `n` (port of graph-tools `Details.hh:98-161`).
    #[cfg(test)]
    pub(crate) fn new(edges: &[(i32, i32)], node_ids: &[i32]) -> Result<Self> {
        let mut edge_map = Self::default();
        edge_map.rebuild(edges, node_ids)?;
        Ok(edge_map)
    }

    /// [`EdgeMap::new`] reusing this map's buffers. Unlike C++, too few node ids is an error instead of a read past
    /// the end, and so is an empty edge list.
    pub(crate) fn rebuild(&mut self, edges: &[(i32, i32)], node_ids: &[i32]) -> Result<()> {
        match edges.last() {
            Some(&(from, to)) if from == to => {}
            Some(_) => {
                return Err(Error::new(
                    "last pair of offsets must point to itself and last character in the graph",
                ))
            }
            None => {
                return Err(Error::new(
                    "edge map needs at least the closing pair of offsets",
                ))
            }
        }

        self.offset_node_ids.clear();
        self.index.clear();
        self.prev_offsets.clear();

        self.index.push(0);
        // root node offset is -1
        self.prev_offsets.push(-1);
        self.index.push(self.prev_offsets.len());

        // the first node's edge from -1 is optional
        let mut edge_index = usize::from(edges[0] == (-1, 0));
        let mut node_index = 0;
        while edge_index < edges.len() {
            let node_id = *node_ids
                .get(node_index)
                .ok_or_else(|| Error::new("edge map has more nodes than node ids"))?;
            let to = edges[edge_index].1;

            // fill regular offsets to the previous character within the node
            while (self.offset_node_ids.len() as i32) < to - 1 {
                self.prev_offsets.push(self.offset_node_ids.len() as i32);
                self.index.push(self.prev_offsets.len());
                self.offset_node_ids.push(node_id);
            }
            self.offset_node_ids.push(node_id);

            // insert graph edges, all incoming edges for the same target offset
            loop {
                self.prev_offsets.push(edges[edge_index].0);
                edge_index += 1;
                if edge_index == edges.len() || edges[edge_index].1 != to {
                    break;
                }
            }
            self.index.push(self.prev_offsets.len());
            node_index += 1;
        }
        // remove the closing offset reference to itself
        self.prev_offsets.pop();
        self.index.pop();
        Ok(())
    }

    /// Offsets of the characters preceding target offset `t`, on the same or a different node (port of graph-tools
    /// `Details.hh:163-181`)
    pub(crate) fn prev_nodes(&self, t: usize) -> &[i32] {
        &self.prev_offsets[self.index[t]..self.index[t + 1]]
    }

    /// Port of graph-tools `Details.hh:183`
    pub(crate) fn node_id(&self, t: usize) -> usize {
        self.offset_node_ids[t] as usize
    }
}

/// CIGAR operation codes used by the DAG aligner, with the C++ values, which order operations (port of graph-tools
/// `Details.hh:340-355`). The unused SAM codes (M, N, H, P) are left out; the C++ `UNKNOWN` sentinel is an `Option`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum OpCode {
    Insert = 1,
    Delete = 2,
    SoftClip = 4,
    Match = 7,
    Mismatch = 8,
    /// Start of a node; the value is the node id
    NodeStart = 10,
    /// End of a node; the value is the node id
    NodeEnd = 11,
}

/// One CIGAR operation; ordered by code, then value (port of graph-tools `Details.hh:357-390`)
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct CigarOp {
    pub(crate) code: OpCode,
    /// The operation length, or the node id for node starts and ends
    pub(crate) value: usize,
}

impl CigarOp {
    pub(crate) fn new(code: OpCode, value: usize) -> Self {
        Self { code, value }
    }
}

/// Graph CIGAR: operations interleaved with node starts and ends; ordered lexicographically by operation (port of
/// graph-tools `Details.hh:337-525`)
#[derive(Debug, Clone, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct Cigar {
    ops: Vec<CigarOp>,
}

impl Cigar {
    pub(crate) fn ops(&self) -> &[CigarOp] {
        &self.ops
    }

    pub(crate) fn ops_mut(&mut self) -> &mut [CigarOp] {
        &mut self.ops
    }

    pub(crate) fn len(&self) -> usize {
        self.ops.len()
    }

    pub(crate) fn push(&mut self, op: CigarOp) {
        self.ops.push(op);
    }

    pub(crate) fn pop(&mut self) -> Option<CigarOp> {
        self.ops.pop()
    }

    /// Inserts operations at the front (`cigar.insert(cigar.begin(), …)` in `PinnedDagAligner.hh:210-211`)
    pub(crate) fn prepend(&mut self, ops: &[CigarOp]) {
        self.ops.splice(0..0, ops.iter().copied());
    }

    /// Port of graph-tools `Details.hh:417-424`
    pub(crate) fn first_node(&self) -> Result<usize> {
        match self.ops.first() {
            Some(op) if op.code == OpCode::NodeStart => Ok(op.value),
            _ => Err(Error::new("First CIGAR op is expected to be a node start")),
        }
    }

    /// Code of the last operation (port of graph-tools `Details.hh:429`)
    ///
    /// # Panics
    ///
    /// If the CIGAR is empty (undefined behavior in C++); the aligner's CIGARs always start with a node start.
    pub(crate) fn last_op(&self) -> OpCode {
        self.ops.last().expect("CIGAR is not empty").code
    }

    /// Port of graph-tools `Details.hh:430`
    pub(crate) fn set_last_op(&mut self, code: OpCode) {
        self.ops.last_mut().expect("CIGAR is not empty").code = code;
    }

    /// Adds one base of the operation, extending the last operation if it has the same code (port of graph-tools
    /// `Details.hh:432-442`)
    pub(crate) fn append(&mut self, code: OpCode) {
        match self.ops.last_mut() {
            Some(last) if last.code == code => last.value += 1,
            _ => self.ops.push(CigarOp::new(code, 1)),
        }
    }

    /// Port of graph-tools `Details.hh:444-449`
    pub(crate) fn plus(&self, code: OpCode) -> Self {
        let mut cigar = self.clone();
        cigar.append(code);
        cigar
    }

    /// Reverses the operations; node starts and ends swap (port of graph-tools `Details.hh:451-465`)
    pub(crate) fn reverse(&mut self) {
        self.ops.reverse();
        for op in &mut self.ops {
            op.code = match op.code {
                OpCode::NodeStart => OpCode::NodeEnd,
                OpCode::NodeEnd => OpCode::NodeStart,
                code => code,
            };
        }
    }

    /// While the CIGAR is still backwards, drops a last node that holds only a soft clip (and a deletion), moving the
    /// soft clip to the end of the node before it (port of graph-tools `Details.hh:467-494`)
    pub(crate) fn collapse_last_empty_node(&mut self) {
        let ops = &mut self.ops;
        let n = ops.len();
        if n > 4
            && ops[n - 1].code == OpCode::NodeEnd
            && ops[n - 4].code == OpCode::NodeStart
            && ops[n - 3].code == OpCode::SoftClip
            && ops[n - 2].code == OpCode::Delete
        {
            let mut op = ops[n - 3];
            ops.truncate(n - 4);
            std::mem::swap(ops.last_mut().expect("n > 4"), &mut op);
            ops.push(op);
        } else if n > 3
            && ops[n - 1].code == OpCode::NodeEnd
            && ops[n - 3].code == OpCode::NodeStart
            && ops[n - 2].code == OpCode::SoftClip
        {
            let mut op = ops[n - 2];
            ops.truncate(n - 3);
            std::mem::swap(ops.last_mut().expect("n > 3"), &mut op);
            ops.push(op);
        }
    }
}

/// `<node id>[` for node starts, `]` for node ends and `<length><code>` otherwise, with `=` for matches and `X` for
/// mismatches (port of graph-tools `Details.hh:368-377, 496-514`)
impl fmt::Display for Cigar {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for op in &self.ops {
            match op.code {
                OpCode::NodeStart => write!(f, "{}[", op.value)?,
                OpCode::NodeEnd => f.write_str("]")?,
                code => {
                    let code_char = match code {
                        OpCode::Insert => 'I',
                        OpCode::Delete => 'D',
                        OpCode::SoftClip => 'S',
                        OpCode::Match => '=',
                        _ => 'X',
                    };
                    write!(f, "{}{code_char}", op.value)?;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Not in the C++ suite

    #[test]
    fn edge_map_chains_offsets_within_nodes_and_adds_edges() {
        // Nodes A (offsets 0-2) and B (offsets 3-5) with an edge from 2 to 3
        let edge_map = EdgeMap::new(&[(2, 3), (6, 6)], &[7, 9]).unwrap();
        assert_eq!(&[-1], edge_map.prev_nodes(0));
        assert_eq!(&[0], edge_map.prev_nodes(1));
        assert_eq!(&[2], edge_map.prev_nodes(3));
        assert_eq!(&[4], edge_map.prev_nodes(5));
        assert_eq!(7, edge_map.node_id(2));
        assert_eq!(9, edge_map.node_id(3));
        assert_eq!(9, edge_map.node_id(5));
    }

    #[test]
    fn edge_map_without_closing_pair_is_an_error() {
        assert!(EdgeMap::new(&[(2, 3)], &[0, 1]).is_err());
        assert!(EdgeMap::new(&[], &[0]).is_err());
    }

    #[test]
    fn cigars_are_ordered_by_code_then_value() {
        let mut first = Cigar::default();
        first.push(CigarOp::new(OpCode::NodeStart, 0));
        first.append(OpCode::Match);
        let mut second = first.clone();
        second.append(OpCode::Match);
        let third = first.plus(OpCode::Mismatch);
        // lexicographic: a prefix sorts first, then operations compare by code, then value
        assert!(first < third && third < second);
        assert_eq!("0[2=", second.to_string());
    }

    #[test]
    fn last_node_with_only_a_soft_clip_is_collapsed() {
        let op = CigarOp::new;
        let mut cigar = Cigar::default();
        for code_and_value in [
            (OpCode::NodeStart, 1),
            (OpCode::Match, 3),
            (OpCode::NodeEnd, 1),
            (OpCode::NodeStart, 0),
            (OpCode::SoftClip, 2),
            (OpCode::Delete, 4),
            (OpCode::NodeEnd, 0),
        ] {
            cigar.push(op(code_and_value.0, code_and_value.1));
        }
        cigar.collapse_last_empty_node();
        assert_eq!("1[3=2S]", cigar.to_string());

        let mut cigar = Cigar::default();
        for code_and_value in [
            (OpCode::NodeStart, 1),
            (OpCode::Match, 3),
            (OpCode::NodeEnd, 1),
            (OpCode::NodeStart, 0),
            (OpCode::SoftClip, 2),
            (OpCode::NodeEnd, 0),
        ] {
            cigar.push(op(code_and_value.0, code_and_value.1));
        }
        cigar.collapse_last_empty_node();
        assert_eq!("1[3=2S]", cigar.to_string());
    }
}
