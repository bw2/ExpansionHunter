//! Alignment of query pieces that start or end at a seed in the graph (port of graph-tools `PinnedDagAligner.hh`).

use std::collections::VecDeque;

use crate::error::{Error, Result};
use crate::graphalign::dag_aligner::{
    BaseMatchingPenaltyMatrix, Cigar, CigarOp, DagAligner, EdgeMap, OpCode, PenaltyMatrix, Score,
};
use crate::graphalign::linear_alignment::Alignment;
use crate::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
use crate::graphalign::operation::{Operation, OperationType};
use crate::graphalign::operation_operations::append_operation;
use crate::graphcore::graph::{Graph, GraphView, NodeId, ReverseGraph};
use crate::graphcore::path::{ConstReversePath, Path, ReversePath};
use crate::graphutils::base_matching::REFERENCE_BASE_ENCODING_TABLE;

pub type PathAndAlignment = (Path, Alignment);

/// Id of a node of the subgraph after repeat unrolling: each unrolled copy of a self-loop node gets its own id
type MappedId = i32;

/// A pair of mapped node ids: (predecessor, successor)
type IdEdge = (MappedId, MappedId);

/// The end of a path that an alignment extends: the path itself for alignments to the right of the seed, its
/// [`ReversePath`] for alignments to the left (the C++ templates over the path class)
trait PathEnd {
    fn last_node_id(&self) -> NodeId;
    fn end_position(&self, graph: &Graph) -> i32;
    fn extend_end_to_node(&mut self, graph: &Graph, node_id: NodeId);
    fn shift_end_along_node(&mut self, graph: &Graph, shift_len: i32);
}

impl PathEnd for Path {
    fn last_node_id(&self) -> NodeId {
        Path::last_node_id(self)
    }

    fn end_position(&self, _graph: &Graph) -> i32 {
        Path::end_position(self)
    }

    fn extend_end_to_node(&mut self, graph: &Graph, node_id: NodeId) {
        Path::extend_end_to_node(self, graph, node_id);
    }

    fn shift_end_along_node(&mut self, graph: &Graph, shift_len: i32) {
        Path::shift_end_along_node(self, graph, shift_len);
    }
}

impl PathEnd for ReversePath<'_> {
    fn last_node_id(&self) -> NodeId {
        ReversePath::last_node_id(self)
    }

    fn end_position(&self, graph: &Graph) -> i32 {
        ReversePath::end_position(self, graph)
    }

    fn extend_end_to_node(&mut self, graph: &Graph, node_id: NodeId) {
        ReversePath::extend_end_to_node(self, graph, node_id);
    }

    fn shift_end_along_node(&mut self, graph: &Graph, shift_len: i32) {
        ReversePath::shift_end_along_node(self, graph, shift_len);
    }
}

/// Buffers reused across alignments; one set per thread through its [`PinnedDagAligner`] (the C++ keeps some of them
/// as members, `PinnedDagAligner.hh:82-88`, and allocates the rest per call)
#[derive(Debug, Clone, Default)]
struct DagScratch {
    /// The query piece in alignment order (reversed for alignments to the left of the seed)
    query: Vec<u8>,
    /// Offset of each subgraph node's start from the start node's start, by node id; -1 marks a start node fully
    /// consumed by the seed (the C++ `std::map<NodeId, int> nodeStartSeqOffset`)
    node_start_seq_offset: Vec<Option<i32>>,
    should_visit: VecDeque<NodeId>,
    /// Original node id of each mapped id, sorted by node id
    original_ids: Vec<NodeId>,
    /// Subgraph edges, sorted by successor then predecessor
    id_edges: Vec<IdEdge>,
    /// `id_edges[id_edges_index[m]..id_edges_index[m + 1]]` are the edges into mapped id `m`
    id_edges_index: Vec<usize>,
    /// Mapped ids in topological order (start node first)
    node_ids: Vec<MappedId>,
    seen_nodes: Vec<bool>,
    dfs_stack: Vec<(MappedId, usize)>,
    has_outgoing: Vec<bool>,
    query_codes: Vec<u8>,
    mapped_id_end_offset: Vec<i32>,
    /// Target sequence: the subgraph nodes concatenated in topological order
    target: Vec<u8>,
    /// Target offset pairs (predecessor's last base, successor's first base)
    edges: Vec<(i32, i32)>,
    edge_map: EdgeMap,
    cigars: Vec<Cigar>,
}

/// Aligns query pieces that start or end at a seed in the graph; holds the per-thread alignment buffers (the C++
/// `AlignerSelector` wrapping a `PinnedDagAligner`). Port of graph-tools `PinnedDagAligner.hh:70-807`.
#[derive(Debug, Clone)]
pub struct PinnedDagAligner {
    aligner: DagAligner<BaseMatchingPenaltyMatrix, false>,
    penalty_matrix: BaseMatchingPenaltyMatrix,
    match_score: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    scratch: DagScratch,
}

impl PinnedDagAligner {
    /// The scores are narrowed to 16 bits for the alignment matrices, as in C++ (port of graph-tools
    /// `PinnedDagAligner.hh:217-226`, `GappedAligner.hh:57-77`)
    pub fn new(parameters: &LinearAlignmentParameters) -> Self {
        Self {
            aligner: DagAligner::new(
                BaseMatchingPenaltyMatrix::new(
                    parameters.match_score as Score,
                    parameters.mismatch_score as Score,
                ),
                parameters.gap_open_score as Score,
                parameters.gap_extend_score as Score,
            ),
            penalty_matrix: BaseMatchingPenaltyMatrix::new(
                parameters.match_score as Score,
                parameters.mismatch_score as Score,
            ),
            match_score: parameters.match_score,
            mismatch_score: parameters.mismatch_score,
            gap_open_score: parameters.gap_open_score,
            gap_extend_score: parameters.gap_extend_score,
            scratch: DagScratch::default(),
        }
    }

    /// Aligns the query piece to every graph path of about `extension_len` bases that starts at the end of the seed
    /// path, and returns the best alignments, each with the seed path extended by its path, plus the best score
    /// (`i32::MIN` if there is no graph sequence after the seed) (port of graph-tools `PinnedDagAligner.hh:228-276`)
    pub fn prefix_align(
        &mut self,
        graph: &Graph,
        seed_path: &Path,
        query_piece: &str,
        extension_len: usize,
    ) -> Result<(Vec<PathAndAlignment>, i32)> {
        self.scratch.query.clear();
        self.scratch.query.extend_from_slice(query_piece.as_bytes());
        let seed_node_id = seed_path.last_node_id();
        let seed_end_position = seed_path.end_position();
        self.bfs_discover_edges(
            graph,
            seed_node_id,
            seed_end_position as usize,
            extension_len,
        )?;

        let reference_start = seed_path.length(graph) as u32;
        self.align_to_target(graph, seed_node_id, seed_end_position, |cigar| {
            let mut path = seed_path.clone();
            let operations = parse_graph_cigar(graph, cigar, &mut path);
            (path, Alignment::new(reference_start, operations))
        })
    }

    /// Aligns the query piece to every graph path of about `extension_len` bases that ends at the start of the seed
    /// path, by aligning the reversed piece on the reverse graph; the returned paths are the seed path extended at
    /// its start, and the alignments start at 0 (port of graph-tools `PinnedDagAligner.hh:278-335`)
    pub fn suffix_align(
        &mut self,
        reverse_graph: &ReverseGraph,
        seed_path: &Path,
        query_piece: &str,
        extension_len: usize,
    ) -> Result<(Vec<PathAndAlignment>, i32)> {
        let graph = reverse_graph.graph();
        self.scratch.query.clear();
        self.scratch
            .query
            .extend(query_piece.as_bytes().iter().rev());
        let seed_node_id = seed_path.first_node_id();
        // the end position is on the base that belongs to the path
        let seed_end_position = ConstReversePath::new(seed_path).end_position(graph);
        self.bfs_discover_edges(
            reverse_graph,
            seed_node_id,
            seed_end_position as usize,
            extension_len,
        )?;

        self.align_to_target(graph, seed_node_id, seed_end_position, |cigar| {
            let mut path = seed_path.clone();
            let mut operations = parse_graph_cigar(graph, cigar, &mut ReversePath::new(&mut path));
            operations.reverse();
            // reversed alignments always start at the beginning of the path because the seed path gets start-extended
            // to incorporate them
            (path, Alignment::new(0, operations))
        })
    }

    /// Aligns the query to the target built by `bfs_discover_edges`; converts each best CIGAR, completed from the seed
    /// end and with the original node ids, with `extend_seed`; and returns the results plus the best score
    /// (`i32::MIN` if the target is empty)
    fn align_to_target(
        &mut self,
        graph: &Graph,
        seed_node_id: NodeId,
        seed_end_position: i32,
        extend_seed: impl Fn(&Cigar) -> PathAndAlignment,
    ) -> Result<(Vec<PathAndAlignment>, i32)> {
        let mut alignments = Vec::new();
        let scratch = &mut self.scratch;
        let target_len = scratch.target.len() as i32;
        scratch.edges.push((target_len, target_len));
        if scratch.target.is_empty() {
            return Ok((alignments, i32::MIN));
        }
        scratch
            .edge_map
            .rebuild(&scratch.edges, &scratch.node_ids)?;
        self.aligner
            .align(&scratch.query, &scratch.target, &scratch.edge_map)?;
        scratch.cigars.clear();
        let best_score = self
            .aligner
            .backtrack_all_paths(&scratch.edge_map, &mut scratch.cigars)?;

        let mut cigars = std::mem::take(&mut self.scratch.cigars);
        for cigar in &mut cigars {
            self.fix_first_node_expansion(graph, seed_node_id, seed_end_position, cigar)?;
            self.unmap_node_ids(cigar)?;
            alignments.push(extend_seed(cigar));
        }
        self.scratch.cigars = cigars;
        Ok((alignments, i32::from(best_score)))
    }

    /// If the CIGAR starts on another node than the seed's last node, or on another copy of it than the target's
    /// first node, adds a deletion of the rest of the seed's last node in front (port of graph-tools
    /// `PinnedDagAligner.hh:184-214`)
    fn fix_first_node_expansion(
        &self,
        graph: &Graph,
        seed_node_id: NodeId,
        seed_end_position: i32,
        cigar: &mut Cigar,
    ) -> Result<()> {
        let node_ids = &self.scratch.node_ids;
        let first_node = cigar.first_node()?;
        let first_original_id = *self
            .scratch
            .original_ids
            .get(first_node)
            .ok_or_else(|| Error::new("CIGAR node is not in the subgraph"))?;
        if seed_node_id != first_original_id || first_node as MappedId != node_ids[0] {
            let skip_len =
                (graph.node_seq(seed_node_id).len() as i32).wrapping_sub(seed_end_position);
            if skip_len < 0 {
                return Err(Error::new("invalid distance to skip"));
            }
            if skip_len != 0 {
                // the end position is on the base that belongs to the path
                let first_target_node = node_ids[0] as usize;
                cigar.prepend(&[
                    CigarOp::new(OpCode::NodeStart, first_target_node),
                    CigarOp::new(OpCode::Delete, skip_len as usize),
                    CigarOp::new(OpCode::NodeEnd, first_target_node),
                ]);
            }
        }
        Ok(())
    }

    /// Replaces mapped node ids by the original ones (port of graph-tools `PinnedDagAligner.hh:172-182`)
    fn unmap_node_ids(&self, cigar: &mut Cigar) -> Result<()> {
        for op in cigar.ops_mut() {
            if matches!(op.code, OpCode::NodeStart | OpCode::NodeEnd) {
                op.value = *self
                    .scratch
                    .original_ids
                    .get(op.value)
                    .ok_or_else(|| Error::new("CIGAR node is not in the subgraph"))?
                    as usize;
            }
        }
        Ok(())
    }

    /// Builds the alignment target for `seq_len` bases after `start_node_offset` on the start node: the subgraph of
    /// nodes that start within that distance, with self-loop nodes unrolled into as many copies as fit, concatenated
    /// in topological order (`scratch.target`), plus the edges between them as target offsets (`scratch.edges`) and
    /// the mapped id of each node in target order (`scratch.node_ids`) (port of graph-tools
    /// `PinnedDagAligner.hh:746-806`)
    fn bfs_discover_edges<G: GraphView>(
        &mut self,
        graph: &G,
        start_node_id: NodeId,
        start_node_offset: usize,
        seq_len: usize,
    ) -> Result<()> {
        extract_subgraph(
            graph,
            start_node_id,
            start_node_offset,
            seq_len,
            &mut self.scratch,
        );
        unroll_repeats(graph, start_node_offset + seq_len, &mut self.scratch)?;
        index_edges(&mut self.scratch);
        extract_ordered_node_ids(&mut self.scratch)?;

        let scratch = &mut self.scratch;
        if scratch.node_ids.len() != scratch.original_ids.len() {
            return Err(Error::new(format!(
                "Invalid number of nodeIds entries {} expected {}",
                scratch.node_ids.len(),
                scratch.original_ids.len()
            )));
        }
        if scratch.original_ids[scratch.node_ids[0] as usize] != start_node_id {
            // node_ids must be topologically sorted; since the subgraph is discovered from the start node, its first
            // expansion must sort to the top
            return Err(Error::new(
                "First expansion of start node must be the first node",
            ));
        }

        scratch.has_outgoing.clear();
        scratch
            .has_outgoing
            .resize(scratch.original_ids.len(), false);
        for &(predecessor, _) in &scratch.id_edges {
            scratch.has_outgoing[predecessor as usize] = true;
        }

        let max_sink_node_len = self.compute_max_sink_node_len(graph, start_node_offset);
        build_target_sequence(
            graph,
            start_node_offset,
            max_sink_node_len,
            &mut self.scratch,
        )?;

        if self.scratch.node_start_seq_offset[start_node_id as usize] == Some(-1) {
            // the first node is a start node consumed by the seed: it has no sequence in the target
            self.scratch.node_ids.remove(0);
        }
        Ok(())
    }

    /// Upper bound on how many bases of a sink node (no outgoing edges in the unrolled subgraph) an optimal alignment
    /// can use. A greedy walk along one subgraph path scores the query gaplessly for a lower bound `s` on the best
    /// score; an alignment reaching base `q + d` of a sink node (q = query length) has at most `q` matches and at
    /// least `d` deleted bases, so it scores below `s` once `q * match + open + d * extend < s` (port of graph-tools
    /// `PinnedDagAligner.hh:567-697`). Returns `usize::MAX` when there is nothing to truncate.
    fn compute_max_sink_node_len<G: GraphView>(
        &mut self,
        graph: &G,
        start_node_offset: usize,
    ) -> usize {
        let scratch = &mut self.scratch;
        let q_len = scratch.query.len();
        if q_len == 0
            || scratch.node_ids.is_empty()
            || self.match_score <= 0
            || self.mismatch_score > self.match_score
            || self.gap_open_score > 0
            || self.gap_extend_score >= 0
        {
            return usize::MAX;
        }

        let node_seq = |mapped_id: MappedId| {
            graph
                .node_seq(scratch.original_ids[mapped_id as usize])
                .as_bytes()
        };

        // Only worth computing if a sink node exceeds the query length
        let has_long_sink = scratch
            .node_ids
            .iter()
            .enumerate()
            .any(|(index, &mapped_id)| {
                // a first node fully consumed by the seed has start_node_offset equal to its length
                let offset = if index == 0 { start_node_offset } else { 0 };
                !scratch.has_outgoing[mapped_id as usize]
                    && node_seq(mapped_id).len() - offset > q_len
            });
        if !has_long_sink {
            return usize::MAX;
        }

        scratch.query_codes.clear();
        scratch.query_codes.extend(
            scratch
                .query
                .iter()
                .map(|&base| BaseMatchingPenaltyMatrix::translate_query(base)),
        );
        let query_codes = &scratch.query_codes;
        let penalty_matrix = &self.penalty_matrix;
        let score_segment =
            |seq: &[u8], seq_offset: usize, query_offset: usize, len: usize| -> i32 {
                (0..len)
                    .map(|i| {
                        let reference_code =
                            REFERENCE_BASE_ENCODING_TABLE[usize::from(seq[seq_offset + i])];
                        i32::from(
                            penalty_matrix.score(query_codes[query_offset + i], reference_code),
                        )
                    })
                    .sum()
            };

        // Walk greedily along a subgraph path of up to q_len bases. When the seed consumed the whole first node, the
        // walk takes no bases from it and moves on to its best successor.
        let mut cur_node = scratch.node_ids[0];
        let mut cur_offset = start_node_offset;
        let mut path_score: i32 = 0;
        let mut q_pos = 0;
        while q_pos < q_len {
            let seq = node_seq(cur_node);
            let take = (q_len - q_pos).min(seq.len() - cur_offset);
            path_score += score_segment(seq, cur_offset, q_pos, take);
            q_pos += take;
            if q_pos >= q_len {
                break;
            }
            if !scratch.has_outgoing[cur_node as usize] {
                // finish the remaining query bases with an insertion at the end of this sink node
                path_score += self.gap_open_score + (q_len - q_pos) as i32 * self.gap_extend_score;
                break;
            }
            let mut best_succ_score = i32::MIN;
            let mut best_succ: MappedId = -1;
            for &(predecessor, successor) in &scratch.id_edges {
                if predecessor == cur_node {
                    let next_seq = node_seq(successor);
                    let lookahead = (q_len - q_pos).min(next_seq.len()).min(16);
                    let score = score_segment(next_seq, 0, q_pos, lookahead);
                    if score > best_succ_score {
                        best_succ_score = score;
                        best_succ = successor;
                    }
                }
            }
            cur_node = best_succ;
            cur_offset = 0;
        }

        // the largest d with q_len * match + open + d * extend >= path_score
        let numerator = q_len as i32 * self.match_score + self.gap_open_score - path_score;
        let d_max = if numerator >= 0 {
            numerator / -self.gap_extend_score
        } else {
            0
        };
        q_len + d_max as usize
    }
}

/// Records the offset of each node within `seq_len` bases of the start node's start (the minimum over paths), by
/// breadth-first search; the start node gets offset -1 if the seed consumed it (port of graph-tools
/// `PinnedDagAligner.hh:338-390`)
fn extract_subgraph<G: GraphView>(
    graph: &G,
    start_node_id: NodeId,
    start_node_offset: usize,
    seq_len: usize,
    scratch: &mut DagScratch,
) {
    let offsets = &mut scratch.node_start_seq_offset;
    offsets.clear();
    offsets.resize(graph.num_nodes(), None);
    offsets[start_node_id as usize] = Some(
        if graph.node_seq(start_node_id).len() == start_node_offset {
            // flag an empty start node in a special way
            -1
        } else {
            0
        },
    );

    let should_visit = &mut scratch.should_visit;
    should_visit.clear();
    should_visit.push_back(start_node_id);
    while let Some(current_node_id) = should_visit.pop_front() {
        let current_node_len = graph.node_seq(current_node_id).len();
        let current_offset =
            offsets[current_node_id as usize].expect("visited nodes have an offset");

        // the sequence does not end in this node: enqueue successors. Offsets count from the start node's start.
        if (seq_len + start_node_offset).wrapping_sub(current_offset.max(0) as usize)
            > current_node_len
        {
            let successor_offset = if current_offset == -1 {
                0
            } else {
                current_offset + current_node_len as i32
            };
            for &successor_id in graph.successors(current_node_id) {
                let seen_offset = &mut offsets[successor_id as usize];
                if seen_offset.is_none_or(|offset| offset > successor_offset) {
                    // some successors are listed in should_visit more than once at a time
                    should_visit.push_back(successor_id);
                    *seen_offset = Some(successor_offset);
                }
            }
        }
    }
}

/// Assigns mapped ids to the subgraph nodes in node id order, unrolling each self-loop node into one chained copy per
/// node length that fits in the remaining sequence length, and collects the subgraph edges sorted by successor then
/// predecessor (port of graph-tools `PinnedDagAligner.hh:395-446`)
fn unroll_repeats<G: GraphView>(graph: &G, seq_len: usize, scratch: &mut DagScratch) -> Result<()> {
    let original_ids = &mut scratch.original_ids;
    let id_edges = &mut scratch.id_edges;
    original_ids.clear();
    id_edges.clear();
    for (node_id, offset) in scratch.node_start_seq_offset.iter().enumerate() {
        let Some(offset) = *offset else {
            continue;
        };
        let node_id = node_id as NodeId;
        if seq_len as i32 <= offset {
            return Err(Error::new("node should not be in the subgraph"));
        }

        if graph.successors(node_id).contains(&node_id) {
            let node_len = graph.node_seq(node_id).len();
            if node_len == 0 {
                // the C++ loops forever here
                return Err(Error::new("Self-loop node with an empty sequence"));
            }
            // the empty repeat start node has the special offset -1
            let mut len_left = seq_len - offset.max(0) as usize;
            while len_left != 0 {
                // chain unrolled repeat nodes together
                let mapped_id = original_ids.len() as MappedId;
                id_edges.push((mapped_id, mapped_id + 1));
                original_ids.push(node_id);
                len_left -= len_left.min(node_len);
            }
            // edges point forward, so the loop adds one edge too many
            id_edges.pop();
        } else {
            original_ids.push(node_id);
        }
    }

    link_predecessors(graph, original_ids, id_edges);

    // group edges by successor
    id_edges.sort_unstable_by_key(|&(predecessor, successor)| (successor, predecessor));
    Ok(())
}

/// Adds an edge from every copy of each predecessor to each node, or to the first copy only of an unrolled self-loop
/// node (port of graph-tools `PinnedDagAligner.hh:485-532`). `original_ids` is sorted, so the copies of a node are
/// the mapped ids of its equal range.
fn link_predecessors<G: GraphView>(graph: &G, original_ids: &[NodeId], id_edges: &mut Vec<IdEdge>) {
    let copies_of = |node_id: NodeId| {
        original_ids.partition_point(|&id| id < node_id)
            ..original_ids.partition_point(|&id| id <= node_id)
    };

    let mut mapped_id = 0;
    while mapped_id != original_ids.len() {
        let original_id = original_ids[mapped_id];

        let mut self_repeat = false;
        for &predecessor_id in graph.predecessors(original_id) {
            if predecessor_id != original_id {
                // predecessors outside the subgraph have no copies
                for predecessor_copy in copies_of(predecessor_id) {
                    id_edges.push((predecessor_copy as MappedId, mapped_id as MappedId));
                }
            } else {
                self_repeat = true;
            }
        }

        // only the first copy of a self-loop node gets edges from predecessors
        mapped_id += if self_repeat {
            copies_of(original_id).len()
        } else {
            1
        };
    }
}

/// For each mapped id m, `index[m]..index[m + 1]` is the range of its incoming edges in the sorted edge list (port of
/// graph-tools `PinnedDagAligner.hh:534-565`)
fn index_edges(scratch: &mut DagScratch) {
    let index = &mut scratch.id_edges_index;
    index.clear();
    index.resize(scratch.original_ids.len() + 1, 0);
    // count the edges into each mapped id, then accumulate the counts into range ends
    for &(_, successor) in &scratch.id_edges {
        index[successor as usize + 1] += 1;
    }
    let mut edge_count = 0;
    for end in index.iter_mut() {
        edge_count += *end;
        *end = edge_count;
    }
}

/// Topological order of the mapped ids: a depth-first search from each id in order that emits a node after its
/// predecessors (port of graph-tools `PinnedDagAligner.hh:448-483`; the C++ recursion is an explicit stack here)
fn extract_ordered_node_ids(scratch: &mut DagScratch) -> Result<()> {
    let DagScratch {
        id_edges,
        id_edges_index: index,
        node_ids,
        seen_nodes,
        dfs_stack: stack,
        ..
    } = scratch;
    node_ids.clear();
    seen_nodes.clear();
    seen_nodes.resize(index.len(), false);

    for root in 0..index.len() - 1 {
        if seen_nodes[root] {
            continue;
        }
        seen_nodes[root] = true;
        stack.push((root as MappedId, index[root]));
        while let Some(&mut (current_id, ref mut pred_offset)) = stack.last_mut() {
            if *pred_offset == index[current_id as usize + 1] {
                node_ids.push(current_id);
                stack.pop();
                continue;
            }
            let (predecessor, successor) = id_edges[*pred_offset];
            *pred_offset += 1;
            if successor != current_id {
                return Err(Error::new(format!(
                    "dfsExtractOrderedNodeIds: Invalid edge for node {current_id}"
                )));
            }
            if !seen_nodes[predecessor as usize] {
                seen_nodes[predecessor as usize] = true;
                stack.push((predecessor, index[predecessor as usize]));
            }
        }
    }
    Ok(())
}

/// Concatenates the node sequences in topological order into the target, starting at `start_node_offset` on the start
/// node and cutting sink nodes to `max_sink_node_len` bases, and records each edge as (end offset of the predecessor,
/// start offset of the successor). A start node consumed by the seed contributes no sequence; edges from it start at
/// offset -1, the graph entry (port of graph-tools `PinnedDagAligner.hh:699-744`).
fn build_target_sequence<G: GraphView>(
    graph: &G,
    start_node_offset: usize,
    max_sink_node_len: usize,
    scratch: &mut DagScratch,
) -> Result<()> {
    let DagScratch {
        node_start_seq_offset,
        original_ids,
        id_edges,
        id_edges_index,
        node_ids,
        has_outgoing,
        mapped_id_end_offset,
        target,
        edges,
        ..
    } = scratch;
    target.clear();
    edges.clear();
    mapped_id_end_offset.clear();
    mapped_id_end_offset.resize(node_ids.len(), 0);

    // when the first node is a repeat copy fully consumed by the seed, pretend that the query starts at the beginning
    // of the node rather than after its end
    let mut start_offset = start_node_offset;
    for &mapped_id in node_ids.iter() {
        let mapped_index = mapped_id as usize;
        let original_id = original_ids[mapped_index];
        let node_seq = graph.node_seq(original_id).as_bytes();
        if start_offset == 0 || node_start_seq_offset[original_id as usize] != Some(-1) {
            let mut node_part_len = node_seq.len() - start_offset;
            if node_part_len == 0 {
                return Err(Error::new(
                    "Empty node in expanded subgraph and it is not the first one",
                ));
            }
            if !has_outgoing[mapped_index] && node_part_len > max_sink_node_len {
                node_part_len = max_sink_node_len;
            }

            for &(predecessor, successor) in
                &id_edges[id_edges_index[mapped_index]..id_edges_index[mapped_index + 1]]
            {
                if successor != mapped_id {
                    return Err(Error::new("bfsDiscoverEdges: Invalid edge"));
                }
                edges.push((
                    mapped_id_end_offset[predecessor as usize],
                    target.len() as i32,
                ));
            }
            target.extend_from_slice(&node_seq[start_offset..start_offset + node_part_len]);
        }
        mapped_id_end_offset[mapped_index] = target.len() as i32 - 1;
        start_offset = 0;
    }
    Ok(())
}

/// Moves the path end along the CIGAR and returns its alignment operations. A node start moves the path to that node
/// unless the path is already on it short of its end (port of graph-tools `PinnedDagAligner.hh:102-157`).
fn parse_graph_cigar(graph: &Graph, cigar: &Cigar, path: &mut impl PathEnd) -> Vec<Operation> {
    let mut operations = Vec::new();
    for op in cigar.ops() {
        let length = op.value as u32;
        match op.code {
            OpCode::NodeStart => {
                let node_id = op.value as NodeId;
                if path.last_node_id() != node_id
                    || path.end_position(graph) as usize == graph.node_seq(node_id).len()
                {
                    path.extend_end_to_node(graph, node_id);
                }
            }
            OpCode::NodeEnd => {}
            OpCode::Match => {
                append_operation(OperationType::Match, length, &mut operations);
                path.shift_end_along_node(graph, op.value as i32);
            }
            OpCode::Mismatch => {
                append_operation(OperationType::Mismatch, length, &mut operations);
                path.shift_end_along_node(graph, op.value as i32);
            }
            OpCode::Insert => {
                append_operation(OperationType::InsertionToRef, length, &mut operations)
            }
            OpCode::SoftClip => append_operation(OperationType::Softclip, length, &mut operations),
            OpCode::Delete => {
                append_operation(OperationType::DeletionFromRef, length, &mut operations);
                path.shift_end_along_node(graph, op.value as i32);
            }
        }
    }
    operations
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::make_swap_graph;

    // Port of graph-tools tests/PinnedDagAlignerTest.cpp (2 tests)

    #[test]
    fn simple_graph_align_suffix() {
        let mut graph = make_swap_graph("AAAA", "C", "T", "GGGG");
        graph.add_edge(1, 1).unwrap();
        let seed = Path::new(&graph, 1, &[0], 3);
        let mut dag_pinned_aligner =
            PinnedDagAligner::new(&LinearAlignmentParameters::new(1, -1, 0, -2));
        let (res, top_dag_score) = dag_pinned_aligner
            .prefix_align(&graph, &seed, "ACGG", 8)
            .unwrap();
        assert_eq!(4, top_dag_score);
        assert_eq!("(0@1)-(1)-(3@2)", res[0].0.to_string());
        assert_eq!("4M", res[0].1.generate_cigar());
    }

    #[test]
    fn simple_graph_align_prefix() {
        let mut graph = make_swap_graph("AAAA", "C", "T", "GGGG");
        graph.add_edge(1, 1).unwrap();
        let seed = Path::new(&graph, 0, &[2, 3], 2);
        let mut dag_pinned_aligner =
            PinnedDagAligner::new(&LinearAlignmentParameters::new(1, -1, 0, -2));
        let (res, top_dag_score) = dag_pinned_aligner
            .suffix_align(&ReverseGraph::new(&graph), &seed, "AA", 8)
            .unwrap();
        assert_eq!(2, top_dag_score);
        assert_eq!("(0@2)-(2)-(3@2)", res[0].0.to_string());
        assert_eq!("2M", res[0].1.generate_cigar());
    }
}
