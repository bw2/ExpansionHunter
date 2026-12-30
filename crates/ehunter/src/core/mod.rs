//! Core types: genomic regions, reads, reference access, count tables, locus statistics, purity scores, program
//! parameters and worker threads.

pub mod common;
pub mod contig_info;
pub mod count_table;
pub mod genomic_region;
pub mod locus_stats;
pub mod log_sum;
pub mod params;
pub mod read;
pub mod read_pairs;
pub mod read_support;
pub mod reference;
pub mod repeat_purity;
pub mod weighted_purity;
pub mod worker_threads;
