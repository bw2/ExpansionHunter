//! Read orientation, canonical alignments, the locally-placed pair filter and per-variant classification of graph
//! alignments (port of the live part of `ehunter/alignment`).

pub mod alignment_filters;
pub mod classifier_of_alignments_to_variant;
pub mod graph_variant_alignment_stats;
pub mod greedy_alignment_intersector;
pub mod operations_on_alignments;
pub mod orientation_predictor;
