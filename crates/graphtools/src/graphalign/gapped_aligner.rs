//! Graph aligner with affine gaps: seeds on a kmer index, then extends the seed on both sides with the DAG aligner
//! (port of graph-tools `GappedAligner.hh/.cpp`, `DAG_ALIGNER` only; the path aligner is not ported).

use crate::cxx::substr;
use crate::error::{Error, Result};
use crate::graphalign::graph_alignment::GraphAlignment;
use crate::graphalign::graph_alignment_operations::project_alignment_onto_graph;
use crate::graphalign::kmer_index::KmerIndex;
use crate::graphalign::linear_alignment::Alignment;
use crate::graphalign::linear_alignment_operations::{check_consistency, merge_alignments};
use crate::graphalign::operation::{Operation, OperationType};
use crate::graphalign::pinned_dag_aligner::{PathAndAlignment, PinnedDagAligner};
use crate::graphcore::graph::{Graph, ReverseGraph};
use crate::graphcore::path::Path;
use crate::graphcore::path_operations::{concatenate_paths, extend_path_matching};

/// Minimum length of a seed after trimming (`kMinPathLength`, `GappedAligner.cpp:111`)
const MIN_SEED_LENGTH: i32 = 2;

/// Kmers with more paths than this cannot seed an alignment (`kMaxPathCount`, `GappedAligner.cpp:176`)
const MAX_PATH_COUNT: usize = 10;

/// A path whose sequence matches the query exactly from a given query position (port of graph-tools
/// `GappedAligner.hh:169-178`)
struct AlignmentSeed {
    path: Path,
    start_on_query: usize,
}

/// Aligns reads to a graph whose only cycles are self-loops (port of graph-tools `GappedAligner.hh:102-182`). Holds the
/// graph's kmer index; the per-thread alignment buffers are in the [`PinnedDagAligner`] passed to [`Self::align`].
#[derive(Debug, Clone)]
pub struct GappedGraphAligner<'g> {
    graph: &'g Graph,
    reverse_graph: ReverseGraph<'g>,
    kmer_len: usize,
    padding_len: usize,
    seed_affix_trim_len: i32,
    kmer_index: KmerIndex,
}

/// Shortens the path start by up to `requested_trim_len` (keeping at least `min_path_len` bases) if the path overlaps
/// its first node by at most that much; returns the trimmed length (port of graph-tools `GappedAligner.cpp:44-70`)
fn trim_prefix_near_node_edge(
    graph: &Graph,
    requested_trim_len: i32,
    min_path_len: i32,
    path: &mut Path,
) -> i32 {
    let Some(actual_trim_len) =
        trim_len_near_node_edge(graph, requested_trim_len, min_path_len, path, 0)
    else {
        return 0;
    };
    path.shrink_start_by(graph, actual_trim_len);
    actual_trim_len
}

/// Shortens the path end like [`trim_prefix_near_node_edge`] for the last node (port of graph-tools
/// `GappedAligner.cpp:72-98`; the trimmed length it returns is unused)
fn trim_suffix_near_node_edge(
    graph: &Graph,
    requested_trim_len: i32,
    min_path_len: i32,
    path: &mut Path,
) {
    let last_node_index = path.num_nodes() - 1;
    if let Some(actual_trim_len) = trim_len_near_node_edge(
        graph,
        requested_trim_len,
        min_path_len,
        path,
        last_node_index,
    ) {
        path.shrink_end_by(graph, actual_trim_len);
    }
}

/// The trim length shared by both ends: `None` (no trim) if the path has one node, is no longer than `min_path_len`, or
/// overlaps the node at `node_index` by more than `requested_trim_len`
fn trim_len_near_node_edge(
    graph: &Graph,
    requested_trim_len: i32,
    min_path_len: i32,
    path: &Path,
    node_index: usize,
) -> Option<i32> {
    let path_len = path.length(graph) as i32;
    if path.num_nodes() == 1 || path_len <= min_path_len {
        return None;
    }
    if path.get_node_overlap_length_by_index(graph, node_index) as i32 > requested_trim_len {
        return None;
    }
    let can_be_fully_trimmed = path_len >= requested_trim_len + min_path_len;
    Some(if can_be_fully_trimmed {
        requested_trim_len
    } else {
        path_len - min_path_len
    })
}

impl<'g> GappedGraphAligner<'g> {
    /// `kmer_len`: kmer length of the seeding index; `padding_len`: how much longer than the query piece each
    /// extension target is, to allow for gaps; `seed_affix_trim_len`: how much to trim from each end of the seed when
    /// that end is close to a node edge (port of graph-tools `GappedAligner.hh:105-117`). Fails if the kmer index
    /// cannot be built.
    pub fn new(
        graph: &'g Graph,
        kmer_len: usize,
        padding_len: usize,
        seed_affix_trim_len: usize,
    ) -> Result<Self> {
        Ok(Self {
            graph,
            reverse_graph: ReverseGraph::new(graph),
            kmer_len,
            padding_len,
            seed_affix_trim_len: seed_affix_trim_len as i32,
            kmer_index: KmerIndex::new(graph, kmer_len)?,
        })
    }

    /// Aligns a read to the graph and returns its top-scoring alignments, sorted and unique; empty if no seed is found
    /// or a seed cannot be extended. Errors carry the C++ `Unable to align <query>: ` prefix (port of graph-tools
    /// `GappedAligner.cpp:100-126`).
    pub fn align(
        &self,
        query: &str,
        aligner: &mut PinnedDagAligner,
    ) -> Result<Vec<GraphAlignment>> {
        self.try_align(query, aligner)
            .map_err(|error| Error::new(format!("Unable to align {query}: {error}")))
    }

    fn try_align(
        &self,
        query: &str,
        aligner: &mut PinnedDagAligner,
    ) -> Result<Vec<GraphAlignment>> {
        let Some(AlignmentSeed {
            path: mut seed_path,
            start_on_query,
        }) = self.search_for_alignment_seed(query)
        else {
            return Ok(Vec::new());
        };

        trim_suffix_near_node_edge(
            self.graph,
            self.seed_affix_trim_len,
            MIN_SEED_LENGTH,
            &mut seed_path,
        );
        let trimmed_prefix_len = trim_prefix_near_node_edge(
            self.graph,
            self.seed_affix_trim_len,
            MIN_SEED_LENGTH,
            &mut seed_path,
        );
        self.extend_seed_to_full_alignments(
            seed_path,
            query,
            start_on_query + trimmed_prefix_len as usize,
            aligner,
        )
    }

    /// Finds the longest exact match seeded by a kmer with a single path; if there is none, but some kmer has several
    /// paths, the longest one seeded by a kmer with at most 10 paths. Ties go to the first seed found (port of
    /// graph-tools `GappedAligner.cpp:128-213`).
    fn search_for_alignment_seed(&self, query: &str) -> Option<AlignmentSeed> {
        let graph = self.graph;
        let upper_query = query.to_ascii_uppercase();
        let kmer_at = |start: usize| upper_query.get(start..start + self.kmer_len).unwrap_or("");

        // Extends every path of each kmer with 1 to max_path_count paths into an exact match, continuing the scan after
        // the kmer's longest extension. Returns the longest match (the first on ties) and whether some kmer had more
        // than max_path_count paths.
        let scan = |max_path_count: usize| {
            let mut seed: Option<AlignmentSeed> = None;
            let mut found_kmer_with_more_paths = false;
            let mut kmer_start_position = 0;
            while kmer_start_position + self.kmer_len <= upper_query.len() {
                let kmer_paths = self.kmer_index.paths(kmer_at(kmer_start_position));
                if kmer_paths.len() > max_path_count {
                    found_kmer_with_more_paths = true;
                }
                if kmer_paths.is_empty() || kmer_paths.len() > max_path_count {
                    kmer_start_position += 1;
                    continue;
                }

                let mut longest_kmer_path_extension = 0;
                let mut kmer_start_position_for_longest_extension = 0;
                for kmer_path in kmer_paths {
                    // this call moves kmer_start_position_for_kmer_path to the start of the extended path
                    let mut kmer_start_position_for_kmer_path = kmer_start_position;
                    let extended_path = extend_path_matching(
                        graph,
                        kmer_path.clone(),
                        &upper_query,
                        &mut kmer_start_position_for_kmer_path,
                    );
                    let extended_path_len = extended_path.length(graph);

                    if longest_kmer_path_extension < extended_path_len {
                        longest_kmer_path_extension = extended_path_len;
                        kmer_start_position_for_longest_extension =
                            kmer_start_position_for_kmer_path;
                    }

                    if seed
                        .as_ref()
                        .is_none_or(|seed| extended_path_len > seed.path.length(graph))
                    {
                        seed = Some(AlignmentSeed {
                            path: extended_path,
                            start_on_query: kmer_start_position_for_kmer_path,
                        });
                    }
                }
                kmer_start_position =
                    kmer_start_position_for_longest_extension + longest_kmer_path_extension;
            }
            (seed, found_kmer_with_more_paths)
        };

        // initiate seed construction from a unique kmer
        let (seed, found_multipath_kmer) = scan(1);
        if seed.is_some() || !found_multipath_kmer {
            return seed;
        }

        // the search for a unique kmer failed: consider kmers with several paths
        scan(MAX_PATH_COUNT).0
    }

    /// Extends a seed path, an exact match of the query from `seed_start_on_query`, into full-length alignments: the
    /// query prefix is aligned leftward and the suffix rightward from the seed, and every combination is projected
    /// onto the graph. A side with no query bases gets an artificial 1-base `1M` piece carved from the seed (port of
    /// graph-tools `GappedAligner.cpp:215-297`).
    fn extend_seed_to_full_alignments(
        &self,
        mut seed_path: Path,
        query: &str,
        seed_start_on_query: usize,
        aligner: &mut PinnedDagAligner,
    ) -> Result<Vec<GraphAlignment>> {
        let graph = self.graph;
        debug_assert!(seed_path.length(graph) > 1);

        // prefix extensions
        let mut query_prefix_len = seed_start_on_query;
        let prefix_extensions = if query_prefix_len != 0 {
            let query_prefix = substr(query, 0, query_prefix_len);
            let mut prefix_seed_path = seed_path.clone();
            prefix_seed_path.shrink_end_by(graph, seed_path.length(graph) as i32);
            self.extend_alignment_prefix(
                &prefix_seed_path,
                query_prefix,
                query_prefix_len + self.padding_len,
                aligner,
            )?
        } else {
            // empty alignments are not allowed, so a 1 bp prefix is made artificially
            query_prefix_len = 1;
            let mut prefix_path = seed_path.clone();
            prefix_path.shrink_end_by(graph, prefix_path.length(graph) as i32 - 1);
            seed_path.shrink_start_by(graph, 1);
            vec![(prefix_path, one_base_match())]
        };

        // suffix extensions
        let seed_len = seed_path.length(graph);
        let query_suffix_len = query
            .len()
            .wrapping_sub(seed_len)
            .wrapping_sub(query_prefix_len);
        let mut suffix_extensions = if query_suffix_len != 0 {
            let query_suffix = substr(query, query_prefix_len + seed_len, query_suffix_len);
            let mut suffix_seed_path = seed_path.clone();
            suffix_seed_path.shrink_start_by(graph, seed_len as i32);
            self.extend_alignment_suffix(
                &suffix_seed_path,
                query_suffix,
                query_suffix_len + self.padding_len,
                aligner,
            )?
        } else {
            // empty alignments are not allowed, so a 1 bp suffix is made artificially
            let mut suffix_path = seed_path.clone();
            suffix_path.shrink_start_by(graph, suffix_path.length(graph) as i32 - 1);
            seed_path.shrink_end_by(graph, 1);
            vec![(suffix_path, one_base_match())]
        };

        // merge alignments together
        let seed_len = seed_path.length(graph) as u32;
        let mut top_graph_alignments =
            Vec::with_capacity(prefix_extensions.len() * suffix_extensions.len());
        for (prefix_path, prefix_alignment) in &prefix_extensions {
            let prefix_plus_seed_path = concatenate_paths(graph, prefix_path, &seed_path)?;
            let kmer_alignment = Alignment::new(
                prefix_alignment.reference_length(),
                vec![Operation::new(OperationType::Match, seed_len)],
            );
            let prefix_plus_kmer_alignment = merge_alignments(prefix_alignment, &kmer_alignment)?;
            let prefix_plus_seed_path_len = prefix_plus_seed_path.length(graph) as u32;

            for (suffix_path, suffix_alignment) in &mut suffix_extensions {
                let full_path = concatenate_paths(graph, &prefix_plus_seed_path, suffix_path)?;
                suffix_alignment.set_reference_start(prefix_plus_seed_path_len);
                let full_alignment =
                    merge_alignments(&prefix_plus_kmer_alignment, suffix_alignment)?;
                top_graph_alignments.push(project_alignment_onto_graph(
                    graph,
                    full_alignment,
                    full_path,
                )?);
            }
        }

        top_graph_alignments.sort();
        top_graph_alignments.dedup();
        Ok(top_graph_alignments)
    }

    /// Aligns the query prefix leftward from the (zero-length) seed path; each returned path ends at the seed and
    /// starts where its alignment does (port of graph-tools `GappedAligner.cpp:299-324`)
    fn extend_alignment_prefix(
        &self,
        seed_path: &Path,
        query_piece: &str,
        extension_len: usize,
        aligner: &mut PinnedDagAligner,
    ) -> Result<Vec<PathAndAlignment>> {
        let graph = self.graph;
        debug_assert_eq!(seed_path.length(graph), 0);
        let (mut top_paths_and_alignments, _) =
            aligner.suffix_align(&self.reverse_graph, seed_path, query_piece, extension_len)?;

        for (path, alignment) in &mut top_paths_and_alignments {
            alignment.set_reference_start(0);
            let overhang =
                (path.length(graph) as u32).wrapping_sub(alignment.reference_length()) as i32;
            path.shrink_start_by(graph, overhang);

            if !check_consistency(alignment, &path.seq(graph), query_piece) {
                return Err(Error::new("Inconsistent prefix"));
            }
        }
        Ok(top_paths_and_alignments)
    }

    /// Aligns the query suffix rightward from the (zero-length) seed path; each returned path starts at the seed and
    /// ends where its alignment does (port of graph-tools `GappedAligner.cpp:326-350`)
    fn extend_alignment_suffix(
        &self,
        seed_path: &Path,
        query_piece: &str,
        extension_len: usize,
        aligner: &mut PinnedDagAligner,
    ) -> Result<Vec<PathAndAlignment>> {
        let graph = self.graph;
        debug_assert_eq!(seed_path.length(graph), 0);
        let (mut top_paths_and_alignments, _) =
            aligner.prefix_align(graph, seed_path, query_piece, extension_len)?;

        for (path, alignment) in &mut top_paths_and_alignments {
            if !check_consistency(alignment, &path.seq(graph), query_piece) {
                return Err(Error::new("Inconsistent suffix"));
            }
            let overhang =
                (path.length(graph) as u32).wrapping_sub(alignment.reference_length()) as i32;
            path.shrink_end_by(graph, overhang);
        }
        Ok(top_paths_and_alignments)
    }
}

/// `Alignment(0, "1M")`
fn one_base_match() -> Alignment {
    Alignment::new(0, vec![Operation::new(OperationType::Match, 1)])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graphalign::graph_alignment_operations::decode_graph_alignment;
    use crate::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
    use crate::test_support::{make_graph, make_str_graph};

    // Port of graph-tools tests/GappedAlignerTest.cpp: the 10 `AlignerTests` cases with the DAG_ALIGNER parameter. The
    // two DISABLED_ExtendingAlignmentSuffix cases use the path aligner, which is not ported.

    fn dag_aligner() -> PinnedDagAligner {
        PinnedDagAligner::new(&LinearAlignmentParameters::default())
    }

    fn decode(graph: &Graph, first_node_start: i32, graph_cigar: &str) -> GraphAlignment {
        decode_graph_alignment(first_node_start, graph_cigar, graph).unwrap()
    }

    #[test]
    fn extending_alignment_prefix_typical_sequences_alignment_extended() {
        let graph = make_str_graph("ATATTA", "CG", "TATTT");
        let aligner = GappedGraphAligner::new(&graph, 3, 5, 0).unwrap();
        let mut aligner_selector = dag_aligner();

        //  ATTAC-GCGC <-
        //  || || |||
        //  ATAACAGCGG <-
        //  00001 1111

        let seed_path = Path::new(&graph, 1, &[1], 1);
        let extensions = aligner
            .extend_alignment_prefix(&seed_path, "ATAACAGCGG", 10, &mut aligner_selector)
            .unwrap();

        let expected_alignment = Alignment::from_cigar(0, "2M1X2M1I3M1X").unwrap();
        let expected_path = Path::new(&graph, 2, &[0, 1, 1, 1], 1);
        assert_eq!(vec![(expected_path, expected_alignment)], extensions);
    }

    #[test]
    fn performing_gapped_alignment_uniquely_mapping_query_alignment_performed() {
        let graph = make_str_graph("ATATTA", "CG", "TATTT");
        let aligner = GappedGraphAligner::new(&graph, 3, 2, 0).unwrap();
        let mut aligner_selector =
            PinnedDagAligner::new(&LinearAlignmentParameters::new(5, -4, -8, 0));

        {
            // TTA-CG-CG-TAT
            // ||  || |  |||
            // TT--CG-C--TAT
            let alignments = aligner.align("TTCGCTAT", &mut aligner_selector).unwrap();
            let expected_alignments = vec![decode(&graph, 3, "0[2M1D]1[2M]1[1M1D]2[3M]")];
            assert_eq!(expected_alignments, alignments);
        }

        {
            let alignments = aligner.align("ATTCGCTAT", &mut aligner_selector).unwrap();
            let expected_alignments = vec![decode(&graph, 2, "0[3M1D]1[2M]1[1M1D]2[3M]")];
            assert_eq!(expected_alignments, alignments);
        }
    }

    #[test]
    fn performing_gapped_alignment_multimapping_query_best_alignments_computed() {
        let graph = make_str_graph("AAG", "CGG", "CTT");
        let aligner = GappedGraphAligner::new(&graph, 3, 0, 0).unwrap();
        let mut aligner_selector = dag_aligner();

        // G-CG-C
        // 0-11-1
        // 1-11-1

        let alignments = aligner.align("GCGGC", &mut aligner_selector).unwrap();
        let expected_alignments = vec![
            decode(&graph, 2, "0[1M]1[3M]1[1M]"),
            decode(&graph, 2, "0[1M]1[3M]2[1M]"),
            decode(&graph, 2, "1[1M]1[3M]1[1M]"),
            decode(&graph, 2, "1[1M]1[3M]2[1M]"),
        ];
        assert_eq!(expected_alignments, alignments);
    }

    #[test]
    fn performing_gapped_alignment_kmer_extension_in_both_directions_not_needed_best_alignments_computed(
    ) {
        let graph = make_str_graph("AAG", "CGG", "CTT");
        let aligner = GappedGraphAligner::new(&graph, 3, 0, 0).unwrap();
        let mut aligner_selector = dag_aligner();

        let alignments = aligner.align("CGGCT", &mut aligner_selector).unwrap();
        assert_eq!(vec![decode(&graph, 0, "1[3M]2[2M]")], alignments);

        let alignments = aligner.align("AATCGG", &mut aligner_selector).unwrap();
        assert_eq!(vec![decode(&graph, 0, "0[2M1X]1[3M]")], alignments);

        let alignments = aligner.align("CTT", &mut aligner_selector).unwrap();
        assert_eq!(vec![decode(&graph, 0, "2[3M]")], alignments);
    }

    #[test]
    fn performing_gapped_alignment_kmer_extension_is_unalignable_best_alignments_computed() {
        let graph = make_str_graph("AAG", "CGG", "CTT");
        let aligner = GappedGraphAligner::new(&graph, 3, 0, 0).unwrap();
        let mut aligner_selector = dag_aligner();

        let alignments = aligner.align("CGGAA", &mut aligner_selector).unwrap();
        assert_eq!(vec![decode(&graph, 0, "1[3M2S]")], alignments);

        let alignments = aligner.align("TTCGG", &mut aligner_selector).unwrap();
        assert_eq!(vec![decode(&graph, 0, "1[2S3M]")], alignments);

        let alignments = aligner.align("TCGGA", &mut aligner_selector).unwrap();
        assert_eq!(vec![decode(&graph, 0, "1[1S3M1S]")], alignments);
    }

    #[test]
    fn performing_gapped_alignment_polyalanine_repeat_read_aligned() {
        let graph = make_str_graph("AAG", "GCN", "ATT");
        let aligner = GappedGraphAligner::new(&graph, 4, 0, 0).unwrap();
        let mut aligner_selector = dag_aligner();

        let alignments = aligner
            .align("AGGCCGTGGCAATT", &mut aligner_selector)
            .unwrap();
        let expected_alignments = vec![decode(&graph, 1, "0[2M]1[3M]1[1M1X1M]1[3M]2[3M]")];
        assert_eq!(expected_alignments, alignments);
    }

    #[test]
    fn performing_gapped_alignment_read_with_lowquality_bases_read_aligned() {
        let graph = make_str_graph("AAG", "CGG", "CTT");
        let aligner = GappedGraphAligner::new(&graph, 4, 0, 0).unwrap();
        let mut aligner_selector = dag_aligner();

        let alignments = aligner.align("aagcggctt", &mut aligner_selector).unwrap();
        assert_eq!(vec![decode(&graph, 0, "0[3M]1[3M]2[3M]")], alignments);
    }

    #[test]
    fn performing_gapped_alignment_incorrect_seed_kmer_read_aligned() {
        let graph = make_str_graph("AAAA", "CCG", "TTTT");
        let aligner = GappedGraphAligner::new(&graph, 4, 0, 2).unwrap();
        let mut aligner_selector = dag_aligner();

        let alignments = aligner.align("CCACCGTTTT", &mut aligner_selector).unwrap();
        assert_eq!(vec![decode(&graph, 0, "1[2M1X]1[3M]2[4M]")], alignments);

        let alignments = aligner.align("CCGTCG", &mut aligner_selector).unwrap();
        assert_eq!(vec![decode(&graph, 0, "1[3M]1[1X2M]")], alignments);
    }

    #[test]
    fn performing_gapped_alignment_no_exception_thrown() {
        //     0       1          2          3  4     5       6     7
        // <left flank>(AT)*(GATATATATATATAT)*G(AT)*TTATATATG(AT)*<right flank>
        let graph = make_graph(
            &[
                "AGGATGACAGTAATATTATCTTACTATCTTACTATGTGTTACTTTATTAGTTTTTCCCTTATATGTTTGTTTTGGGATATATGACTTGGCTC",
                "AT",
                "GATATATATATATAT",
                "G",
                "AT",
                "TTATATATG",
                "AT",
                "GATATATATTTATATTAAAAGGTGCTTTGTTCTTTGCAAAACAGTCTCCTATGTTATTTCCTCATTTTATTAAAATGTAACCTAAAACTGTT",
            ],
            &[
                (0, 1),
                (1, 2),
                (2, 3),
                (3, 4),
                (4, 5),
                (5, 6),
                (6, 7),
                (1, 1),
                (0, 2),
                (0, 3),
                (2, 2),
                (1, 3),
                (4, 4),
                (3, 5),
                (6, 6),
                (5, 7),
            ],
        );

        let aligner = GappedGraphAligner::new(&graph, 14, 10, 14).unwrap();
        let mut aligner_selector = dag_aligner();

        let query = "ctTTttgaTTTtttccctcacatgTTTTTtatatGataTtTctcTtCtCtcataTAtttaTAtAtAttAtATtTAtAtataTctttTAtATAT\
                     AtaATaTaTaTATatCATATAtATaTATGATATATATATATATCATATATATATATG";
        assert!(aligner.align(query, &mut aligner_selector).is_ok());
    }

    #[test]
    fn performing_gapped_alignment_flank_with_str_kmer_read_aligned() {
        let graph = make_str_graph("AAAA", "CGG", "TTCGGCGGTT");
        let aligner = GappedGraphAligner::new(&graph, 4, 0, 2).unwrap();
        let mut aligner_selector = dag_aligner();

        let alignments = aligner
            .align("CGGCGGCGGCGGCGG", &mut aligner_selector)
            .unwrap();
        let expected_alignments = vec![decode(&graph, 0, "1[3M]1[3M]1[3M]1[3M]1[3M]")];
        assert_eq!(expected_alignments, alignments);
    }
}
