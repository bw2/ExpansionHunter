//! Aligns the reads of a locus to its graph (port of the alignment part of `locus/LocusAligner.{hh,cpp}`).
//!
//! When both reads of a pair keep their alignment after the locally-placed filter, the C++ aligner also buffers the
//! fragment (read 1 in the read slot) in the locus's alignment buffer and writes both reads to the bamlet
//! (`LocusAligner.cpp:63-92`). Here the caller does that from the returned [`AlignedPair`], whose reads are oriented.

use graphtools::graphalign::linear_alignment_parameters::LinearAlignmentParameters;
use graphtools::{GappedGraphAligner, Graph, GraphAlignment, PinnedDagAligner};

use crate::alignment::alignment_filters::check_if_locally_placed_read_pair;
use crate::alignment::operations_on_alignments::compute_canonical_alignment;
use crate::alignment::orientation_predictor::{OrientationPrediction, OrientationPredictor};
use crate::core::params::HeuristicParameters;
use crate::core::read::Read;
use crate::util::LookupMap;
use crate::Result;

/// The cache stops growing at this many sequences (`LocusAligner.hh:86`).
const MAX_ALIGN_CACHE_ENTRIES: usize = 100_000;

/// A read in the orientation it was aligned in, and its canonical alignment, if any.
#[derive(Debug, Clone)]
pub struct AlignedRead {
    /// The read as given, or reverse-complemented (with its orientation flag flipped) when its reverse complement
    /// aligns better. The C++ changes the read in place (`LocusAligner.cpp:106-120`).
    pub read: Read,
    pub alignment: Option<GraphAlignment>,
}

/// A read and its optional mate, both oriented (`LocusAligner::AlignedPair`, `LocusAligner.hh:49`).
#[derive(Debug, Clone)]
pub struct AlignedPair {
    pub read: AlignedRead,
    pub mate: Option<AlignedRead>,
}

/// The orientation and canonical alignment computed for a sequence (`LocusAligner.hh:81-85`).
#[derive(Debug, Clone)]
struct CachedAlign {
    orientation: OrientationPrediction,
    alignment: Option<GraphAlignment>,
}

/// Aligns the reads of one locus; one per locus, used by one thread (`LocusAligner.hh:43-88`).
#[derive(Debug, Clone)]
pub struct LocusAligner<'g> {
    graph: &'g Graph,
    aligner: GappedGraphAligner<'g>,
    orientation_predictor: OrientationPredictor,
    /// Orientation and canonical alignment by original (pre-orientation) read sequence: alignment depends only on
    /// the sequence, so identical reads in a deep pileup are aligned once
    align_cache: LookupMap<String, CachedAlign>,
}

impl<'g> LocusAligner<'g> {
    /// Builds the seeding and orientation kmer indexes of the graph (`LocusAligner.cpp:32-41`). Fails, like the C++
    /// constructor, if either index cannot be built.
    pub fn new(graph: &'g Graph, params: &HeuristicParameters) -> Result<Self> {
        Ok(Self {
            graph,
            aligner: GappedGraphAligner::new(
                graph,
                params.kmer_len_for_alignment as usize,
                params.padding_length as usize,
                params.seed_affix_trim_length as usize,
            )?,
            orientation_predictor: OrientationPredictor::new(
                graph,
                params.orientation_predictor_kmer_len as usize,
                params.orientation_predictor_min_kmer_count,
            )?,
            align_cache: LookupMap::new(),
        })
    }

    /// Orients and aligns a read and its optional mate, then drops both alignments unless the pair is locally placed:
    /// its alignment score to the nodes without a self-loop must reach 5 × max(10, ⌊len / 7.5⌋), where len is the
    /// length of the mate if the mate is read 1, else of the read (`LocusAligner.cpp:43-95`). Fails, as the C++
    /// throws, when the graph aligner fails (e.g. "Unable to align …" for reads of about 3 kb or more); the reads are
    /// then dropped.
    pub fn align(
        &mut self,
        read: Read,
        mate: Option<Read>,
        dag_aligner: &mut PinnedDagAligner,
    ) -> Result<AlignedPair> {
        let mut read = self.align_read(read, dag_aligner)?;
        let mut mate = mate
            .map(|mate| self.align_read(mate, dag_aligner))
            .transpose()?;

        let read_whose_length_sets_min_score = match &mate {
            Some(mate) if mate.read.is_first_mate() => &mate.read,
            _ => &read.read,
        };
        let num_matching_bases =
            ((read_whose_length_sets_min_score.sequence().len() as f64 / 7.5) as i32).max(10);
        let min_non_repeat_alignment_score =
            num_matching_bases * LinearAlignmentParameters::default().match_score;

        if !check_if_locally_placed_read_pair(
            self.graph,
            read.alignment.as_ref(),
            mate.as_ref().and_then(|mate| mate.alignment.as_ref()),
            min_non_repeat_alignment_score,
        ) {
            read.alignment = None;
            if let Some(mate) = &mut mate {
                mate.alignment = None;
            }
        }

        Ok(AlignedPair { read, mate })
    }

    /// Orients the read and computes its canonical alignment, or replays both from the cache (`LocusAligner.cpp:97-136`)
    fn align_read(
        &mut self,
        mut read: Read,
        dag_aligner: &mut PinnedDagAligner,
    ) -> Result<AlignedRead> {
        if let Some(cached) = self.align_cache.get(read.sequence()) {
            if cached.orientation == OrientationPrediction::AlignsInReverseComplementOrientation {
                read.reverse_complement();
            }
            return Ok(AlignedRead {
                read,
                alignment: cached.alignment.clone(),
            });
        }

        let sequence = read.sequence().to_owned();
        let orientation = self.orientation_predictor.predict(&sequence);
        if orientation == OrientationPrediction::AlignsInReverseComplementOrientation {
            read.reverse_complement();
        }
        let alignment = if orientation == OrientationPrediction::DoesNotAlign {
            None
        } else {
            let alignments = self.aligner.align(read.sequence(), dag_aligner)?;
            if alignments.is_empty() {
                None
            } else {
                Some(compute_canonical_alignment(self.graph, &alignments)?)
            }
        };

        if self.align_cache.len() < MAX_ALIGN_CACHE_ENTRIES {
            self.align_cache.insert(
                sequence,
                CachedAlign {
                    orientation,
                    alignment: alignment.clone(),
                },
            );
        }

        Ok(AlignedRead { read, alignment })
    }
}

#[cfg(test)]
mod tests {
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::core::read::{MateNumber, ReadId};

    fn make_read(mate_number: MateNumber, sequence: &str, is_reversed: bool) -> Read {
        Read::new(
            ReadId::new("frag1".to_string(), mate_number).unwrap(),
            sequence.to_string(),
            is_reversed,
        )
        .unwrap()
    }

    /// `HeuristicParameters params(1000, 10, 20, true, DAG_ALIGNER, 4, 0, 0, 4, 1)` of `LocusAlignerTest.cpp:39-44`
    fn make_str_aligner(graph: &Graph) -> LocusAligner<'_> {
        let params = HeuristicParameters {
            kmer_len_for_alignment: 4,
            padding_length: 0,
            seed_affix_trim_length: 0,
            orientation_predictor_kmer_len: 4,
            orientation_predictor_min_kmer_count: 1,
            ..HeuristicParameters::new(1000, 10.0)
        };
        LocusAligner::new(graph, &params).unwrap()
    }

    fn make_dag_aligner() -> PinnedDagAligner {
        PinnedDagAligner::new(&LinearAlignmentParameters::default())
    }

    // LocusAlignerTest.cpp

    #[test]
    fn read_pair_from_same_strand_aligned() {
        let read = make_read(MateNumber::FirstMate, "ATTACC", true);
        let mate = make_read(MateNumber::SecondMate, "GGCGGC", true);

        let graph = region_graph("ATATTA(C)*GGCGGC");
        let mut aligner = make_str_aligner(&graph);
        let aligned_pair = aligner
            .align(read, Some(mate), &mut make_dag_aligner())
            .unwrap();

        let expected_read_align = decode_graph_alignment(2, "0[4M]1[1M]1[1M]", &graph).unwrap();
        let expected_mate_align = decode_graph_alignment(0, "2[6M]", &graph).unwrap();

        let mate = aligned_pair.mate.unwrap();
        assert_eq!(Some(expected_read_align), aligned_pair.read.alignment);
        assert_eq!(Some(expected_mate_align), mate.alignment);
    }

    #[test]
    fn read_pair_from_opposite_strand_aligned() {
        let read = make_read(MateNumber::FirstMate, "GGTAAT", true);
        let mate = make_read(MateNumber::SecondMate, "GCCGCC", false);

        let graph = region_graph("ATATTA(C)*GGCGGC");
        let mut aligner = make_str_aligner(&graph);
        let aligned_pair = aligner
            .align(read, Some(mate), &mut make_dag_aligner())
            .unwrap();

        let expected_read_align = decode_graph_alignment(2, "0[4M]1[1M]1[1M]", &graph).unwrap();
        let expected_mate_align = decode_graph_alignment(0, "2[6M]", &graph).unwrap();

        let mate = aligned_pair.mate.unwrap();
        assert_eq!(Some(expected_read_align), aligned_pair.read.alignment);
        assert_eq!(Some(expected_mate_align), mate.alignment);
        assert!(!aligned_pair.read.read.is_reversed());
        assert!(mate.read.is_reversed());
    }

    #[test]
    fn not_locally_plased_reads_not_aligned() {
        let read = make_read(MateNumber::FirstMate, "TACCC", true);
        let mate = make_read(MateNumber::SecondMate, "CCCGG", false);

        let graph = region_graph("ATATTA(C)*GGCGGC");
        let mut aligner = make_str_aligner(&graph);
        let aligned_pair = aligner
            .align(read, Some(mate), &mut make_dag_aligner())
            .unwrap();

        assert!(aligned_pair.read.alignment.is_none());
        assert!(aligned_pair.mate.unwrap().alignment.is_none());
    }

    #[test]
    fn mates_of_different_lengths_locally_placed_pair_threshold_comes_from_read_one() {
        // One mate is 150 bp that aligns nowhere; the other is 15 bp matching the left flank, a non-repeat score of 75.
        // The threshold is 5 * max(10, int(length / 7.5)) for read 1's length: 100 when read 1 is the 150 bp mate, so
        // the pair is rejected, and 50 when read 1 is the 15 bp mate, so it is kept, in either order of the arguments.
        let left_flank = "GACGTCAGTCAGGCTACGAG";
        let graph = region_graph(&format!("{left_flank}(CAG)*GGCTACGACGTCAGTCAGGC"));
        let mut aligner = make_str_aligner(&graph);
        let mut dag_aligner = make_dag_aligner();
        let unalignable_sequence = "T".repeat(150);
        let left_flank_sequence = &left_flank[..15];

        for is_long_mate_read_one in [true, false] {
            let (long_mate_number, short_mate_number) = if is_long_mate_read_one {
                (MateNumber::FirstMate, MateNumber::SecondMate)
            } else {
                (MateNumber::SecondMate, MateNumber::FirstMate)
            };
            let long_mate = make_read(long_mate_number, &unalignable_sequence, false);
            let short_mate = make_read(short_mate_number, left_flank_sequence, false);

            let aligned_pair_with_long_mate_first = aligner
                .align(
                    long_mate.clone(),
                    Some(short_mate.clone()),
                    &mut dag_aligner,
                )
                .unwrap();
            let aligned_pair_with_short_mate_first = aligner
                .align(short_mate, Some(long_mate), &mut dag_aligner)
                .unwrap();

            assert!(aligned_pair_with_long_mate_first.read.alignment.is_none());
            assert!(aligned_pair_with_short_mate_first
                .mate
                .as_ref()
                .unwrap()
                .alignment
                .is_none());
            assert_eq!(
                !is_long_mate_read_one,
                aligned_pair_with_long_mate_first
                    .mate
                    .unwrap()
                    .alignment
                    .is_some()
            );
            assert_eq!(
                !is_long_mate_read_one,
                aligned_pair_with_short_mate_first.read.alignment.is_some()
            );
        }
    }

    #[test]
    fn a_singleton_is_judged_on_its_own_length() {
        // The 15 bp left-flank read scores 75, enough for its own threshold of 50 even when it is read 2
        let left_flank = "GACGTCAGTCAGGCTACGAG";
        let graph = region_graph(&format!("{left_flank}(CAG)*GGCTACGACGTCAGTCAGGC"));
        let mut aligner = make_str_aligner(&graph);
        let read = make_read(MateNumber::SecondMate, &left_flank[..15], false);
        let aligned_pair = aligner.align(read, None, &mut make_dag_aligner()).unwrap();
        assert!(aligned_pair.mate.is_none());
        assert_eq!(
            Some(decode_graph_alignment(0, "0[15M]", &graph).unwrap()),
            aligned_pair.read.alignment
        );
    }

    #[test]
    fn cached_alignments_replay_the_orientation() {
        let graph = region_graph("ATATTA(C)*GGCGGC");
        let mut aligner = make_str_aligner(&graph);
        let mut dag_aligner = make_dag_aligner();

        let mut aligned_pairs = Vec::new();
        for _ in 0..2 {
            let read = make_read(MateNumber::FirstMate, "GGTAAT", true);
            let mate = make_read(MateNumber::SecondMate, "GCCGCC", false);
            let aligned_pair = aligner.align(read, Some(mate), &mut dag_aligner).unwrap();
            let mate = aligned_pair.mate.as_ref().unwrap();
            assert_eq!("ATTACC", aligned_pair.read.read.sequence());
            assert!(!aligned_pair.read.read.is_reversed());
            assert_eq!("GGCGGC", mate.read.sequence());
            assert!(mate.read.is_reversed());
            aligned_pairs.push((aligned_pair.read.alignment, mate.alignment.clone()));
        }
        assert_eq!(2, aligner.align_cache.len());
        assert_eq!(aligned_pairs[0], aligned_pairs[1]);
        assert!(aligned_pairs[0].0.is_some() && aligned_pairs[0].1.is_some());
    }

    #[test]
    fn aligner_errors_reach_the_caller() {
        let left_flank = "GACGTCAGTCAGGCTACGAG";
        let right_flank = "GGCTACGACGTCAGTCAGGC";
        let graph = region_graph(&format!("{left_flank}(CAG)*{right_flank}"));
        let params = HeuristicParameters::new(1000, 10.0);
        let mut aligner = LocusAligner::new(&graph, &params).unwrap();
        // Aligning the 3.5 kb that follow the seed (the left flank and the repeat) overflows the DAG aligner's 16-bit
        // scores
        let sequence = format!("{left_flank}{}{}", "CAG".repeat(10), "T".repeat(3500));
        let read = make_read(MateNumber::FirstMate, &sequence, false);
        let error = aligner
            .align(read, None, &mut make_dag_aligner())
            .unwrap_err();
        assert!(error
            .to_string()
            .starts_with(&format!("Unable to align {sequence}: ")));
        assert_eq!(0, aligner.align_cache.len());
    }
}
