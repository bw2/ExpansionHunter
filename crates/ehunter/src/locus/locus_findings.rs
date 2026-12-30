//! What genotyping found at a locus: its read statistics and the findings of each of its variants (port of
//! `locus/LocusFindings.hh`).

use std::collections::BTreeMap;

use crate::core::locus_stats::LocusStats;
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::locus::flanking_variants::AlleleFlankingVariants;
use crate::locus::variant_findings::VariantFindings;

/// For a locus with more than one repeat variant (e.g. HTT's CAG and CCG repeats): which allele of each repeat sits on
/// the same haplotype as which allele of the others, as REViewer pairs them (`locus/LocusFindings.hh:37-54`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RepeatAllelePhasing {
    /// One entry per haplotype: each variant's repeat size in repeat units on that haplotype. Haplotypes are ordered
    /// by their repeat sizes, compared in catalog variant order.
    pub repeat_size_by_variant_id_on_each_haplotype: Vec<BTreeMap<String, i32>>,
    /// Distinct ways of pairing the genotyped alleles onto haplotypes: 1 when at most one repeat is heterozygous; the
    /// fields below are meaningful only when it is more than 1
    pub number_of_possible_pairings: i32,
    /// Fragments whose best alignment scores higher on the chosen pairing's haplotypes than on the next-best
    /// pairing's haplotypes, and vice versa
    pub fragments_supporting_chosen_pairing_over_next_best: i32,
    pub fragments_supporting_next_best_pairing_over_chosen: i32,
}

/// The results of analyzing a locus (`locus/LocusFindings.hh:56-74`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LocusFindings {
    pub stats: LocusStats,
    /// The findings of each variant, by VariantId. C++ keeps them in an `unordered_map`; consumers that need an order
    /// follow the locus specification's variant order.
    pub findings_for_each_variant: BTreeMap<String, VariantFindings>,
    /// Set only for loci with more than one repeat variant, when REViewer ran successfully
    pub repeat_allele_phasing: Option<RepeatAllelePhasing>,
    /// At a locus with more than one repeat variant, the consensus sequence of each haplotype from the start of the
    /// first repeat to the end of the last one, with the read support of each base, in the order of the haplotypes of
    /// `repeat_allele_phasing`; empty when they were not built (not in C++). The consensus of a locus's only repeat is
    /// in the findings of that repeat.
    pub haplotype_consensus_sequences: Vec<String>,
    pub haplotype_consensus_read_support: Vec<String>,
    /// SNVs and indels in the flanks with their read counts for each distinct haplotype, in the order of the genotype or
    /// of `repeat_allele_phasing`, under `--output-flanking-variants` (in C++, in the findings of the only repeat)
    pub flanking_variants: Option<Vec<AlleleFlankingVariants>>,
    /// The compact read visualization (URL-safe Base64) of a full-genotyped repeat locus, unless
    /// `--disable-compressed-readviz-output`
    pub compressed_read_viz: Option<String>,
    /// The same for the genotype with off-target reads, at a locus with listed or discovered off-target regions where
    /// that genotype differs from the regular one
    pub compressed_read_viz_with_offtarget_reads: Option<String>,
}

impl LocusFindings {
    /// Findings with the given statistics and no variant findings (`locus/LocusFindings.hh:59-62`)
    pub fn new(stats: LocusStats) -> Self {
        Self {
            stats,
            ..Self::default()
        }
    }

    /// The genotype of each repeat variant that has one, by VariantId: what the read-visualization plot conditions are
    /// evaluated against (`reviewer::workflow::should_plot_read_visualization`)
    pub fn genotyped_repeats(&self) -> BTreeMap<&str, &RepeatGenotype> {
        self.findings_for_each_variant
            .iter()
            .filter_map(|(variant_id, findings)| {
                let genotype = findings.as_repeat()?.genotype.as_ref()?;
                Some((variant_id.as_str(), genotype))
            })
            .collect()
    }
}
