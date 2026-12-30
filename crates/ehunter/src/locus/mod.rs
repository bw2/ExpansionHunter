//! Locus specifications (the graph, reference regions, variants and genotyping parameters of a decoded catalog locus),
//! the aligner of a locus's reads to its graph, the locus and variant analyzers that genotype a locus from its reads
//! and the findings they produce, and the self-contained helpers of the locus pipeline: in-repeat read pairs, the
//! alignment buffer, off-target region building and repeat tract edges; and the annotations computed after genotyping
//! (motif composition, the longest pure segments and the RFC1 motif analysis).

pub mod alignment_buffer;
pub mod allele_quality_metrics;
pub mod flanking_variants;
pub mod irr_pair_finder;
pub mod locus_aligner;
pub mod locus_analyzer;
pub mod locus_findings;
pub mod locus_specification;
pub mod longest_pure_segments;
pub mod motif_composition;
pub mod offtarget_region_discovery;
pub mod repeat_analyzer;
pub mod repeat_tract_edges;
pub mod rfc1_motif_analysis;
pub mod small_variant_analyzer;
pub mod variant_analyzer;
pub mod variant_findings;
pub mod variant_specification;
