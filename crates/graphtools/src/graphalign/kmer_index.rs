//! Index of the graph paths that spell each kmer (port of graph-tools `KmerIndex.hh/.cpp`, the parts the aligner
//! uses). The per-node and per-edge unique-kmer counters, `kmers()` and the text encoding are not ported; only
//! `KmerIndexOperations` (not ported) reads them.
//!
//! The index finds each kmer's paths with a hash map, which `crates/clippy.toml` disallows because its iteration
//! order is arbitrary. This map is only used for lookups (the tests' iterations collect into ordered containers).
#![allow(clippy::disallowed_types)]

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

use crate::error::Result;
use crate::graphcore::graph::{Graph, NodeId};
use crate::graphcore::path::Path;
use crate::graphcore::path_operations::extend_path_end;
use crate::graphutils::kmer_encoding::{KmerKey, TwoBitKmerEncoder};
use crate::graphutils::sequence_operations::{expand_reference_sequence, has_expandable_symbols};

/// Maps each kmer to the paths that spell it, in the order the C++ index adds them: by start node, then start
/// offset, then path enumeration order (successors in id order), then IUPAC expansion order. That order decides
/// which path wins ties during seeding.
///
/// The C++ keeps the paths in a hash map (with a separate compact map for kmers seen once on a single node); here
/// they sit in one vector grouped by kmer key, and a hash map gives each key's range. Lookups return the same paths
/// in the same order.
#[derive(Debug, Clone)]
pub struct KmerIndex {
    kmer_coder: TwoBitKmerEncoder,
    /// `paths[start..end]` are the paths of each key
    path_ranges: HashMap<KmerKey, (u32, u32), BuildHasherDefault<KmerKeyHasher>>,
    paths: Vec<Path>,
}

/// Hashes a kmer key with one multiplication, folding the high half of the product into the low half so that the
/// bucket bits depend on every base (the default SipHash costs several times more per lookup)
#[derive(Debug, Default)]
struct KmerKeyHasher(u64);

impl Hasher for KmerKeyHasher {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, _bytes: &[u8]) {
        unreachable!("kmer keys are hashed with write_u32");
    }

    fn write_u32(&mut self, key: u32) {
        let product = u64::from(key).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = product ^ (product >> 32);
    }
}

/// Calls `visit` with the key and the path of every kmer path of the graph, in the order the C++ index adds them: by
/// start node, then start offset, then path enumeration order (successors in id order), then IUPAC expansion order.
/// Each expansion of a kmer with degenerate symbols gets its own call, keyed with [`TwoBitKmerEncoder::encode`] (port
/// of graph-tools `KmerIndex.cpp:84-155`). Fails like the C++ when the kmer length does not fit the 32-bit key, or when
/// a kmer has a degenerate base next to a symbol that is not a reference symbol (such as a lowercase base).
pub fn for_each_kmer_path(
    graph: &Graph,
    kmer_len: usize,
    mut visit: impl FnMut(KmerKey, Path),
) -> Result<()> {
    let kmer_coder = TwoBitKmerEncoder::new(kmer_len)?;
    let mut kmer_seq = String::with_capacity(kmer_len);
    for node_id in (0..graph.num_nodes()).map(|node_id| node_id as NodeId) {
        for pos in 0..graph.node_seq(node_id).len() as i32 {
            let path = Path::new(graph, pos, &[node_id], pos);
            for kmer_path in extend_path_end(graph, &path, kmer_len as i32) {
                // the path sequence (`Path::seq`), built in a reused buffer
                kmer_seq.clear();
                kmer_seq.extend(
                    (0..kmer_path.num_nodes())
                        .map(|node_index| kmer_path.get_node_seq(graph, node_index)),
                );
                // a kmer without degenerate symbols expands to itself
                if has_expandable_symbols(&kmer_seq) {
                    for expanded_kmer_seq in expand_reference_sequence(&kmer_seq)? {
                        visit(kmer_coder.encode(&expanded_kmer_seq)?, kmer_path.clone());
                    }
                } else {
                    visit(kmer_coder.encode(&kmer_seq)?, kmer_path);
                }
            }
        }
    }
    Ok(())
}

impl KmerIndex {
    /// Indexes every kmer path of the graph, as [`for_each_kmer_path`] gives them (port of graph-tools
    /// `KmerIndex.cpp:84-155, 188-191`), and fails where it fails.
    pub fn new(graph: &Graph, kmer_len: usize) -> Result<Self> {
        let kmer_coder = TwoBitKmerEncoder::new(kmer_len)?;

        // Every (key, path) pair in insertion order; about one per graph base
        let graph_len = (0..graph.num_nodes())
            .map(|node_id| graph.node_seq(node_id as NodeId).len())
            .sum();
        let mut keyed_paths: Vec<(KmerKey, Path)> = Vec::with_capacity(graph_len);
        for_each_kmer_path(graph, kmer_len, |key, kmer_path| {
            keyed_paths.push((key, kmer_path))
        })?;

        // Group the pairs by key, keeping the insertion order within each key: sort (key, insertion index) pairs
        let mut order: Vec<(KmerKey, u32)> = keyed_paths
            .iter()
            .enumerate()
            .map(|(index, &(key, _))| (key, index as u32))
            .collect();
        order.sort_unstable();

        let same_key = |a: &(KmerKey, u32), b: &(KmerKey, u32)| a.0 == b.0;
        let mut path_ranges =
            HashMap::with_capacity_and_hasher(order.chunk_by(same_key).count(), Default::default());
        let mut paths = Vec::with_capacity(order.len());
        for group in order.chunk_by(same_key) {
            let start = paths.len() as u32;
            paths.extend(
                group
                    .iter()
                    .map(|&(_, index)| keyed_paths[index as usize].1.clone()),
            );
            path_ranges.insert(group[0].0, (start, paths.len() as u32));
        }

        Ok(Self {
            kmer_coder,
            path_ranges,
            paths,
        })
    }

    /// Paths of a kmer of uppercase A, C, G and T; empty for any other kmer (the lookup behind `numPaths` and
    /// `getPaths` in `GappedAligner.cpp:135-209`)
    pub(crate) fn paths(&self, kmer: &str) -> &[Path] {
        self.kmer_coder
            .try_encode(kmer)
            .and_then(|key| self.path_ranges.get(&key))
            .map(|&(start, end)| &self.paths[start as usize..end as usize])
            .unwrap_or_default()
    }

    /// Port of graph-tools `KmerIndex.cpp:255-266`
    pub fn contains(&self, kmer: &str) -> bool {
        !self.paths(kmer).is_empty()
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use super::*;
    use crate::test_support::{make_deletion_graph, make_double_swap_graph};

    // Port of graph-tools tests/KmerIndexTest.cpp (7 tests)

    impl KmerIndex {
        /// Port of graph-tools `KmerIndex.cpp:308-320`, for the tests
        fn kmers(&self) -> BTreeSet<String> {
            self.path_ranges
                .keys()
                .map(|&key| self.kmer_coder.decode(key))
                .collect()
        }

        /// The C++ `node_kmer_counts`/`edge_kmer_counts` (`KmerIndex.cpp:157-186`): every node and edge of the
        /// path of each kmer with a single path counts once per occurrence
        fn unique_kmer_counts(
            &self,
        ) -> (BTreeMap<NodeId, usize>, BTreeMap<(NodeId, NodeId), usize>) {
            let mut node_counts = BTreeMap::new();
            let mut edge_counts = BTreeMap::new();
            for &(start, end) in self.path_ranges.values() {
                if end - start != 1 {
                    continue;
                }
                let node_ids = self.paths[start as usize].node_ids();
                for &node_id in node_ids {
                    *node_counts.entry(node_id).or_insert(0) += 1;
                }
                for edge in node_ids.windows(2) {
                    *edge_counts.entry((edge[0], edge[1])).or_insert(0) += 1;
                }
            }
            (node_counts, edge_counts)
        }
    }

    fn path(graph: &Graph, start: i32, nodes: &[NodeId], end: i32) -> Path {
        Path::new(graph, start, nodes, end)
    }

    #[test]
    fn kmer_index_initialization_1mers_index_created() {
        let graph = make_deletion_graph("AC", "GG", "CAG");
        let kmer_index = KmerIndex::new(&graph, 1).unwrap();

        let expected_a_paths = [path(&graph, 0, &[0], 1), path(&graph, 1, &[2], 2)];
        let expected_c_paths = [path(&graph, 1, &[0], 2), path(&graph, 0, &[2], 1)];
        let expected_g_paths = [
            path(&graph, 0, &[1], 1),
            path(&graph, 1, &[1], 2),
            path(&graph, 2, &[2], 3),
        ];

        assert_eq!(kmer_index.paths("A"), expected_a_paths);
        assert_eq!(kmer_index.paths("C"), expected_c_paths);
        assert_eq!(kmer_index.paths("G"), expected_g_paths);
    }

    #[test]
    fn kmer_index_initialization_2mers_index_created() {
        let graph = make_deletion_graph("AK", "GG", "CAG");
        let kmer_index = KmerIndex::new(&graph, 2).unwrap();

        let expected_ag_paths = [path(&graph, 0, &[0], 2), path(&graph, 1, &[2], 3)];
        let expected_at_paths = [path(&graph, 0, &[0], 2)];

        let expected_gg_paths = [path(&graph, 1, &[0, 1], 1), path(&graph, 0, &[1], 2)];
        let expected_tg_paths = [path(&graph, 1, &[0, 1], 1)];

        let expected_gc_paths = [path(&graph, 1, &[0, 2], 1), path(&graph, 1, &[1, 2], 1)];
        let expected_tc_paths = [path(&graph, 1, &[0, 2], 1)];

        let expected_ca_paths = [path(&graph, 0, &[2], 2)];

        assert_eq!(kmer_index.paths("AG"), expected_ag_paths);
        assert_eq!(kmer_index.paths("AT"), expected_at_paths);
        assert_eq!(kmer_index.paths("GG"), expected_gg_paths);
        assert_eq!(kmer_index.paths("TG"), expected_tg_paths);
        assert_eq!(kmer_index.paths("GC"), expected_gc_paths);
        assert_eq!(kmer_index.paths("TC"), expected_tc_paths);
        assert_eq!(kmer_index.paths("CA"), expected_ca_paths);
    }

    #[test]
    fn kmer_extraction_typical_index_kmers_extracted() {
        let graph = make_deletion_graph("AC", "GG", "CAG");
        let kmer_index = KmerIndex::new(&graph, 2).unwrap();
        let expected_kmers: BTreeSet<String> = ["AC", "CG", "CC", "GG", "GC", "CA", "AG"]
            .into_iter()
            .map(String::from)
            .collect();
        assert_eq!(expected_kmers, kmer_index.kmers());
    }

    #[test]
    fn path_extraction_typical_index_paths_extracted() {
        let graph = make_double_swap_graph("AAA", "TTT", "CCC", "AAA", "TTT", "AAA", "TTT");
        let kmer_index = KmerIndex::new(&graph, 4).unwrap();
        let paths = kmer_index.paths("AATT");
        let expected_paths = [
            path(&graph, 1, &[0, 1], 2),
            path(&graph, 1, &[3, 4], 2),
            path(&graph, 1, &[5, 6], 2),
        ];
        assert_eq!(expected_paths, paths);
    }

    #[test]
    fn checking_if_kmers_are_present_typical_kmers_check_performed() {
        let graph = make_double_swap_graph("AAA", "TTT", "CCC", "AAA", "TTT", "AAA", "TTT");
        let kmer_index = KmerIndex::new(&graph, 6).unwrap();
        assert!(kmer_index.contains("AAATTT"));
        assert!(!kmer_index.contains("AAATTG"));
        assert!(!kmer_index.contains("AAA"));
    }

    #[test]
    fn counting_number_of_paths_associated_with_kmer_typical_kmers_path_count_obtained() {
        let graph = make_double_swap_graph("AAA", "TTT", "CCC", "AAA", "TTT", "AAA", "TTT");
        {
            let kmer_index = KmerIndex::new(&graph, 6).unwrap();
            assert_eq!(3, kmer_index.paths("AAATTT").len());
            assert_eq!(0, kmer_index.paths("AAATTG").len());
            assert_eq!(1, kmer_index.paths("TTTTTT").len());
        }
        {
            let kmer_index = KmerIndex::new(&graph, 1).unwrap();
            assert_eq!(9, kmer_index.paths("A").len());
            assert_eq!(3, kmer_index.paths("C").len());
            assert_eq!(9, kmer_index.paths("T").len());
            assert_eq!(0, kmer_index.paths("G").len());
        }
    }

    #[test]
    fn unique_kmer_counting_typical_index_unique_kmers_counted() {
        let graph = make_deletion_graph("AC", "GG", "ACG");
        let kmer_index = KmerIndex::new(&graph, 3).unwrap();
        let (node_counts, edge_counts) = kmer_index.unique_kmer_counts();

        assert_eq!(Some(&1), edge_counts.get(&(0, 1)));
        assert_eq!(Some(&2), edge_counts.get(&(1, 2)));

        assert_eq!(Some(&3), node_counts.get(&0));
        assert_eq!(Some(&4), node_counts.get(&2));
    }

    // Not in the C++ suite

    #[test]
    fn lowercase_reference_bases_are_indexed_as_a() {
        // The C++ two-bit encoder maps every base other than C, G and T to A, and the index does not uppercase
        let graph = make_deletion_graph("cg", "T", "AC");
        let kmer_index = KmerIndex::new(&graph, 2).unwrap();
        assert_eq!(
            kmer_index.paths("AA"),
            [path(&graph, 0, &[0], 2), path(&graph, 1, &[0, 2], 1)]
        );
        assert!(!kmer_index.contains("CG"));
    }

    #[test]
    fn degenerate_base_next_to_lowercase_base_is_an_error() {
        // The kmer "cN" spans nodes 0 and 1 (a node holding both is already rejected by Graph::set_node_seq)
        let graph = make_deletion_graph("Ac", "N", "AC");
        let error = KmerIndex::new(&graph, 2).unwrap_err();
        assert_eq!("Symbol c is not a valid reference symbol", error.message());
    }

    #[test]
    fn kmer_longer_than_16_is_an_error() {
        let graph = make_deletion_graph("AC", "T", "AC");
        assert!(KmerIndex::new(&graph, 17).is_err());
    }
}
