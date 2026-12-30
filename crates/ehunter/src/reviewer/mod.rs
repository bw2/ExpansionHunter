//! Read visualization (REViewer): the haplotype paths of a genotype, the placement of the buffered read pairs on them,
//! what is drawn from that placement (lane plots, SVG, CompressedReadViz, flanking variants, allele quality metrics,
//! consensus sequences, the pairing of repeat alleles), and the self-contained
//! helpers that the optimized-streaming quick genotyper also uses (the strand-bias test, consensus votes and the plot
//! decision).

pub mod aligns;
pub mod compressed_read_viz;
pub mod consensus;
pub mod flanking_variants_by_allele;
pub mod frag_len_filter;
pub mod generate_svg;
pub mod genotype_paths;
pub mod kfunc;
pub mod lane_plot;
pub mod metrics;
pub mod origin;
pub mod phasing;
pub mod projection;
pub mod rng;
pub mod workflow;
