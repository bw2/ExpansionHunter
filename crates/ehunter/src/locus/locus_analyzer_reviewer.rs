//! The REViewer step of the locus analyzer (port of `locus/LocusAnalyzer.cpp:335-769`): REViewer runs once on the
//! locus's buffered fragments, and its result gives the pairing of the repeat alleles, the allele quality metrics, the
//! consensus sequences, the flanking variants, the compact read visualization and the image; then the visualization
//! with off-target reads is added. Each output has the error boundary C++ gives it: a failure is logged and leaves
//! that output unset, keeping the outputs that already succeeded, and is never a locus failure.

use super::{
    has_more_than_one_repeat_variant, has_small_variant, lay_inrepeat_pair_on_repeat_node,
    LocusAnalyzer,
};
use crate::core::count_table::CountTable;
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::locus::allele_quality_metrics::AlleleMetrics;
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::LocusSpecification;
use crate::locus::longest_pure_segments::{
    PartsOfAlleleMissingFromConsensus,
    LONGEST_PURE_SEGMENT_MIN_READS_SUPPORTING_EACH_CONSENSUS_BASE,
};
use crate::locus::variant_findings::{RepeatFindings, VariantFindings};
use crate::locus::variant_specification::VariantSpecification;
use crate::reviewer::compressed_read_viz::encode_compressed_read_viz;
use crate::reviewer::flanking_variants_by_allele::find_flanking_variants_by_allele;
use crate::reviewer::generate_svg::generate_svg;
use crate::reviewer::lane_plot::generate_blueprint;
use crate::reviewer::metrics::{compute_strand_bias_binomial_phred, get_metrics, Metrics};
use crate::reviewer::phasing::summarize_repeat_allele_phasing;
use crate::reviewer::workflow::{
    run_reviewer_workflow, should_plot_read_visualization, ReviewerContext,
};
use crate::Result;

/// The findings of a repeat variant, or None if it has none (`findRepeatFindings`, `locus/LocusAnalyzer.cpp:90-97`)
fn find_repeat_findings<'f>(
    repeat_variant_spec: &VariantSpecification,
    locus_findings: &'f LocusFindings,
) -> Option<&'f RepeatFindings> {
    locus_findings
        .findings_for_each_variant
        .get(repeat_variant_spec.id())
        .and_then(VariantFindings::as_repeat)
}

/// [`find_repeat_findings`], mutable; with [`LocusSpecification::only_repeat_variant_spec`] it is
/// `findOnlyRepeatFindings` (`locus/LocusAnalyzer.cpp:99-104`)
fn find_repeat_findings_mut<'f>(
    repeat_variant_spec: &VariantSpecification,
    locus_findings: &'f mut LocusFindings,
) -> Option<&'f mut RepeatFindings> {
    locus_findings
        .findings_for_each_variant
        .get_mut(repeat_variant_spec.id())
        .and_then(VariantFindings::as_repeat_mut)
}

/// The depth-weighted mean of a per-haplotype metric over the haplotypes that have both values; 0 when the total depth
/// is not positive (`locus/LocusAnalyzer.cpp:417-467`)
fn depth_weighted_mean(values: &[f64], depths: &[f64], total_depth: f64) -> f64 {
    let weighted_sum = values
        .iter()
        .zip(depths)
        .fold(0.0, |sum, (&value, &depth)| sum + value * depth);
    if total_depth > 0.0 {
        weighted_sum / total_depth
    } else {
        0.0
    }
}

/// The allele quality metrics of a repeat genotype from REViewer's per-haplotype metrics, and the high-quality
/// unambiguous reads counted by allele size (`locus/LocusAnalyzer.cpp:384-570`).
///
/// A homozygous or hemizygous call gets one allele (the short one) that pools the haplotypes: summed depth and read
/// counts, depth-weighted QD, indel means and flank depths, ReadRepeatPurity weighted by the depth of the haplotypes
/// that have it (-1 if none does), and the strand bias recomputed from the summed strand counts. A heterozygous call
/// gets one allele per haplotype, the short allele where the haplotype's repeat size equals it and the long allele
/// otherwise, with the short allele first as in the genotype (C++ lists them in the order of the haplotypes).
fn aggregate_allele_quality_metrics(
    metrics: &Metrics,
    genotype: &RepeatGenotype,
) -> (Vec<AlleleMetrics>, CountTable) {
    let mut allele_quality_metrics = Vec::new();
    let mut counts_of_high_quality_unambiguous_reads = CountTable::new();
    let short_size = genotype.short_allele_size_in_units();
    let long_size = genotype.long_allele_size_in_units();

    if genotype.num_alleles() == 1 || short_size == long_size {
        let depths = &metrics.allele_depth;
        let total_depth = depths.iter().fold(0.0, |sum, &depth| sum + depth);

        // ReadRepeatPurity: only the haplotypes with repeat-region read bases (purity >= 0)
        let mut total_read_repeat_purity_weighted = 0.0;
        let mut total_read_repeat_purity_depth = 0.0;
        for (&purity, &depth) in metrics.read_repeat_purity.iter().zip(depths) {
            if purity >= 0.0 {
                total_read_repeat_purity_weighted += purity * depth;
                total_read_repeat_purity_depth += depth;
            }
        }

        let total_high_qual_unambiguous: i32 = metrics.high_quality_unambiguous_reads.iter().sum();
        if total_high_qual_unambiguous > 0 {
            counts_of_high_quality_unambiguous_reads
                .increment_count_of(short_size, total_high_qual_unambiguous);
        }

        // Summed strand counts with the binomial test recomputed (averaging phred-scaled p-values would be invalid)
        let total_forward_reads: i32 = metrics.forward_strand_reads.iter().sum();
        let total_reverse_reads: i32 = metrics.reverse_strand_reads.iter().sum();

        allele_quality_metrics.push(AlleleMetrics {
            allele_number: 1,
            allele_size: short_size,
            depth: total_depth,
            qd: depth_weighted_mean(&metrics.qd, depths, total_depth),
            mean_inserted_bases_within_repeats: depth_weighted_mean(
                &metrics.mean_inserted_bases_within_repeats,
                depths,
                total_depth,
            ),
            mean_deleted_bases_within_repeats: depth_weighted_mean(
                &metrics.mean_deleted_bases_within_repeats,
                depths,
                total_depth,
            ),
            read_repeat_purity: if total_read_repeat_purity_depth > 0.0 {
                total_read_repeat_purity_weighted / total_read_repeat_purity_depth
            } else {
                -1.0
            },
            strand_bias_binomial_phred: compute_strand_bias_binomial_phred(
                total_forward_reads,
                total_reverse_reads,
            ),
            left_flank_normalized_depth: depth_weighted_mean(
                &metrics.left_flank_normalized_depth,
                depths,
                total_depth,
            ),
            right_flank_normalized_depth: depth_weighted_mean(
                &metrics.right_flank_normalized_depth,
                depths,
                total_depth,
            ),
            high_quality_unambiguous_reads: total_high_qual_unambiguous,
        });
    } else {
        // Haplotype i has depth allele_depth[i] and carries the allele of size genotype[i]
        for (index, (&haplotype_size, &depth)) in metrics
            .genotype
            .iter()
            .zip(&metrics.allele_depth)
            .enumerate()
        {
            let is_short_allele = haplotype_size == short_size;
            let allele_size = if is_short_allele {
                short_size
            } else {
                long_size
            };
            let high_quality_unambiguous_reads = metrics.high_quality_unambiguous_reads[index];
            if high_quality_unambiguous_reads > 0 {
                counts_of_high_quality_unambiguous_reads
                    .increment_count_of(allele_size, high_quality_unambiguous_reads);
            }
            allele_quality_metrics.push(AlleleMetrics {
                allele_number: if is_short_allele { 1 } else { 2 },
                allele_size,
                depth,
                qd: metrics.qd[index],
                mean_inserted_bases_within_repeats: metrics.mean_inserted_bases_within_repeats
                    [index],
                mean_deleted_bases_within_repeats: metrics.mean_deleted_bases_within_repeats[index],
                read_repeat_purity: metrics.read_repeat_purity[index],
                strand_bias_binomial_phred: metrics.strand_bias_binomial_phred[index],
                left_flank_normalized_depth: metrics.left_flank_normalized_depth[index],
                right_flank_normalized_depth: metrics.right_flank_normalized_depth[index],
                high_quality_unambiguous_reads,
            });
        }
        // At a locus with several repeats, the first haplotype can have the long allele of this one
        allele_quality_metrics.sort_by_key(|allele| allele.allele_number);
    }
    (
        allele_quality_metrics,
        counts_of_high_quality_unambiguous_reads,
    )
}

/// Sets the allele quality metrics and the high-quality unambiguous read counts of each genotyped repeat variant
/// (`locus/LocusAnalyzer.cpp:375-578`)
fn add_allele_quality_metrics(
    locus_spec: &LocusSpecification,
    context: &ReviewerContext,
    locus_findings: &mut LocusFindings,
) -> Result<()> {
    let metrics_by_variant = get_metrics(
        locus_spec,
        locus_findings,
        &context.paths,
        &context.frag_by_id,
        &context.frag_assignment,
        &context.frag_path_aligns_by_id,
    )?;
    for metrics in &metrics_by_variant {
        let Some(repeat_findings) = locus_findings
            .findings_for_each_variant
            .get_mut(&metrics.variant_id)
            .and_then(VariantFindings::as_repeat_mut)
        else {
            continue;
        };
        let Some(genotype) = &repeat_findings.genotype else {
            continue;
        };
        let (allele_quality_metrics, counts) = aggregate_allele_quality_metrics(metrics, genotype);
        repeat_findings.allele_quality_metrics = Some(allele_quality_metrics);
        repeat_findings.counts_of_high_quality_unambiguous_reads = counts;
    }
    Ok(())
}

/// Gives the locus's single repeat variant the consensus sequence, read support and interrupting indels of each
/// allele (`locus/LocusAnalyzer.cpp:580-609`), or a locus with several repeats the consensus sequence and read support
/// of each haplotype (not in C++)
fn add_consensus_sequences(
    locus_spec: &LocusSpecification,
    context: &ReviewerContext,
    locus_findings: &mut LocusFindings,
) {
    let allele_consensuses = &context.consensus_result.allele_consensuses;
    if allele_consensuses.is_empty() {
        return;
    }
    let consensus_sequences = allele_consensuses.iter().map(ToString::to_string).collect();
    let consensus_read_support = allele_consensuses
        .iter()
        .map(|allele_consensus| allele_consensus.to_read_support_string())
        .collect();
    if has_more_than_one_repeat_variant(locus_spec) {
        // The haplotype paths are in the order of the phasing summary: fewer units of the first repeat first, then of
        // the next one
        locus_findings.haplotype_consensus_sequences = consensus_sequences;
        locus_findings.haplotype_consensus_read_support = consensus_read_support;
        return;
    }
    let Some(repeat_variant_spec) = locus_spec.only_repeat_variant_spec() else {
        return;
    };
    let Some(repeat_findings) = find_repeat_findings_mut(repeat_variant_spec, locus_findings)
    else {
        return;
    };
    // In the genotype's order, shorter allele first
    repeat_findings.consensus_sequences = consensus_sequences;
    repeat_findings.consensus_read_support = consensus_read_support;
    repeat_findings.parts_of_alleles_missing_from_consensus = allele_consensuses
        .iter()
        .map(|allele_consensus| PartsOfAlleleMissingFromConsensus {
            interrupting_indels: allele_consensus.find_interrupting_indels(
                LONGEST_PURE_SEGMENT_MIN_READS_SUPPORTING_EACH_CONSENSUS_BASE,
            ),
            ..PartsOfAlleleMissingFromConsensus::default()
        })
        .collect();
    log::debug!(
        "Consensus sequences for locus {}: {} alleles, {} total anchors",
        locus_spec.locus_id(),
        allele_consensuses.len(),
        context.consensus_result.total_anchors
    );
}

/// Finds the variants in the flanks of the locus, by haplotype, under `--output-flanking-variants`
/// (`locus/LocusAnalyzer.cpp:611-636`, which does this only at loci with a single repeat)
fn add_flanking_variants(
    locus_spec: &LocusSpecification,
    context: &ReviewerContext,
    locus_findings: &mut LocusFindings,
) {
    locus_findings.flanking_variants = find_flanking_variants_by_allele(
        locus_spec.region_graph(),
        locus_spec.reference_projection_of_nodes(),
        locus_spec.reference_base_before_right_flank(),
        &context.paths,
        &context.frag_by_id,
        &context.frag_path_aligns_by_id,
        &context.frag_assignment,
        &context.frag_ids_placed_on_one_path_by_alignment_score,
    );
    if locus_findings.flanking_variants.is_none() {
        log::debug!(
            "Skipping flanking variants for locus {}: a flank has no reference region",
            locus_spec.locus_id()
        );
    }
}

/// The compact read visualization of the context's placements (`encodeCompressedReadViz`)
fn encode_context(
    locus_spec: &LocusSpecification,
    context: &ReviewerContext,
) -> Result<Option<String>> {
    encode_compressed_read_viz(
        locus_spec.region_graph(),
        context.paths.clone(),
        &context.frag_by_id,
        &context.frag_assignment,
        &context.frag_path_aligns_by_id,
    )
}

/// Draws the context's placements to an SVG file at `svg_path` (`generateBlueprint`, then `generateSvg`)
fn draw_context(
    locus_spec: &LocusSpecification,
    context: &ReviewerContext,
    svg_path: &str,
) -> Result<()> {
    let lane_plots = generate_blueprint(
        locus_spec.region_graph(),
        context.paths.clone(),
        &context.frag_by_id,
        &context.frag_assignment,
        &context.frag_path_aligns_by_id,
    )?;
    generate_svg(&lane_plots, svg_path)
}

impl LocusAnalyzer<'_> {
    /// The REViewer step (`LocusAnalyzer.cpp:335-680`). REViewer runs once on the alignment buffer when the locus has
    /// one and needs REViewer ([`Self::needs_reviewer`]) and no small variant (a locus with a small variant is skipped,
    /// with an info message). From its result:
    /// - at a locus with several repeats, the pairing of their alleles onto haplotypes;
    /// - the allele quality metrics, if requested (a failure is logged as an error);
    /// - the consensus sequences of the locus's single repeat, or of the haplotypes of a locus with several repeats,
    ///   when they were built;
    /// - the flanking variants, if requested;
    /// - the compact read visualization, if requested (a failure is logged at debug level);
    /// - the image `<output prefix>.<LocusId>.svg` when the plot policy calls for one (a failure is logged as an
    ///   error).
    ///
    /// Then the visualization with off-target reads is added ([`Self::add_read_visualizations_with_offtarget_reads`];
    /// a failure is logged as an error). A failure of the REViewer workflow itself is logged at debug level and leaves
    /// every REViewer output unset. No failure here fails the locus.
    pub(super) fn run_reviewer(&self, locus_findings: &mut LocusFindings) {
        let locus_spec = self.locus_spec;
        let locus_id = locus_spec.locus_id();
        let outputs = self.settings.reviewer_outputs;

        let mut reviewer_context = None;
        if let (true, Some(buffer)) = (self.needs_reviewer(locus_findings), &self.alignment_buffer)
        {
            if has_small_variant(locus_spec) {
                log::info!(
                    "Skipping reviewer workflow for locus {locus_id}: contains SmallVariant specs which REViewer doesn't support"
                );
            } else {
                match run_reviewer_workflow(
                    locus_spec,
                    buffer,
                    locus_findings,
                    locus_findings.stats.mean_frag_length(),
                    outputs.consensus_sequences,
                ) {
                    Ok(context) => reviewer_context = context,
                    Err(error) => {
                        log::debug!("Failed to run reviewer workflow for locus {locus_id}: {error}")
                    }
                }
            }
        }

        if let Some(context) = &reviewer_context {
            if has_more_than_one_repeat_variant(locus_spec) {
                locus_findings.repeat_allele_phasing = Some(summarize_repeat_allele_phasing(
                    locus_spec,
                    &context.paths,
                    &context.diplotype_choice_support,
                ));
            }
            if outputs.allele_quality_metrics {
                if let Err(error) = add_allele_quality_metrics(locus_spec, context, locus_findings)
                {
                    log::error!(
                        "Failed to compute allele quality metrics for locus {locus_id}: {error}"
                    );
                }
            }
            add_consensus_sequences(locus_spec, context, locus_findings);
            if outputs.flanking_variants {
                add_flanking_variants(locus_spec, context, locus_findings);
            }
            if outputs.compressed_read_viz {
                match encode_context(locus_spec, context) {
                    Ok(compressed_read_viz) => {
                        locus_findings.compressed_read_viz = compressed_read_viz
                    }
                    Err(error) => {
                        log::debug!(
                            "Failed to encode CompressedReadViz for locus {locus_id}: {error}"
                        )
                    }
                }
            }
            if should_plot_read_visualization(locus_spec, &locus_findings.genotyped_repeats()) {
                let svg_path = format!("{}.{locus_id}.svg", self.settings.output_prefix);
                match draw_context(locus_spec, context, &svg_path) {
                    Ok(()) => {
                        log::info!("REViewer: Generated SVG for locus {locus_id} at {svg_path}")
                    }
                    Err(error) => {
                        log::error!("Failed to generate image for locus {locus_id}: {error}")
                    }
                }
            }
        }

        if let Err(error) = self.add_read_visualizations_with_offtarget_reads(locus_findings) {
            log::error!(
                "Failed to visualize the reads of locus {locus_id} with off-target reads: {error}"
            );
        }
    }

    /// Whether REViewer runs on the locus's buffered fragments: the locus has an alignment buffer, and its read
    /// visualization is drawn, or the buffer has fragments and a REViewer output is requested or the locus has more
    /// than one repeat (`LocusAnalyzer.cpp:335-342`)
    pub(super) fn needs_reviewer(&self, locus_findings: &LocusFindings) -> bool {
        let Some(buffer) = &self.alignment_buffer else {
            return false;
        };
        should_plot_read_visualization(self.locus_spec, &locus_findings.genotyped_repeats())
            || ((self.settings.reviewer_outputs.any()
                || has_more_than_one_repeat_variant(self.locus_spec))
                && !buffer.is_empty())
    }

    /// At a locus with a repeat whose genotype with off-target reads differs from its regular genotype (in either allele
    /// size), draws the reads again on the haplotypes of that genotype with off-target reads and of the regular genotypes
    /// of any other repeats, adding the off-target in-repeat read pairs it counts ([`Self::offtarget_read_pairs`], laid
    /// on that repeat's node): the compact read visualization, if requested, and the image
    /// `<output prefix>.<LocusId>.with_offtarget_reads.svg` when the plot policy calls for one with either genotype of
    /// that repeat (`addReadVisualizationsWithOfftargetReads`, `locus/LocusAnalyzer.cpp:685-769`). A locus with a small
    /// variant gets neither, as for the regular visualizations.
    ///
    /// Fails, and the caller logs it, when laying a pair on the repeat node, the REViewer workflow, the encoding or the
    /// image fails; a visualization set before the failure is kept.
    fn add_read_visualizations_with_offtarget_reads(
        &self,
        locus_findings: &mut LocusFindings,
    ) -> Result<()> {
        let locus_spec = self.locus_spec;
        let Some(buffer) = &self.alignment_buffer else {
            return Ok(());
        };
        let Some(offtarget_variant_index) = locus_spec.offtarget_variant_index() else {
            return Ok(());
        };
        if has_small_variant(locus_spec) {
            return Ok(());
        }
        let repeat_variant_spec = &locus_spec.variant_specs()[offtarget_variant_index];
        let Some(repeat_findings) = find_repeat_findings(repeat_variant_spec, locus_findings)
        else {
            return Ok(());
        };
        let (Some(genotype), Some(genotype_with_offtarget_reads)) = (
            &repeat_findings.genotype,
            &repeat_findings.genotype_with_offtarget_reads,
        ) else {
            return Ok(());
        };
        if genotype_with_offtarget_reads.short_allele_size_in_units()
            == genotype.short_allele_size_in_units()
            && genotype_with_offtarget_reads.long_allele_size_in_units()
                == genotype.long_allele_size_in_units()
        {
            return Ok(());
        }

        // REViewer reads only the genotypes from the findings
        let findings_with_genotype = |findings: &RepeatFindings, genotype: &RepeatGenotype| {
            RepeatFindings::new(
                CountTable::new(),
                CountTable::new(),
                CountTable::new(),
                findings.allele_count,
                Some(genotype.clone()),
                findings.genotype_filter,
            )
        };
        let variant_id = repeat_variant_spec.id();
        let mut findings_with_offtarget_reads = LocusFindings::new(locus_findings.stats);
        findings_with_offtarget_reads
            .findings_for_each_variant
            .insert(
                variant_id.to_owned(),
                VariantFindings::Repeat(Box::new(findings_with_genotype(
                    repeat_findings,
                    genotype_with_offtarget_reads,
                ))),
            );

        // Drawn wherever the regular image is, and also where only the genotype with off-target reads meets a condition
        let mut genotyped_repeats = locus_findings.genotyped_repeats();
        let plot_image = should_plot_read_visualization(locus_spec, &genotyped_repeats) || {
            genotyped_repeats.insert(variant_id, genotype_with_offtarget_reads);
            should_plot_read_visualization(locus_spec, &genotyped_repeats)
        };
        let encode = self.settings.reviewer_outputs.compressed_read_viz;
        if !encode && !plot_image {
            return Ok(());
        }

        // REViewer draws every repeat of the locus: the others with their regular genotypes. A variant whose id repeats
        // an earlier one's is left out, as C++'s `unordered_map::emplace` does.
        for (variant_index, variant_spec) in locus_spec.variant_specs().iter().enumerate() {
            if variant_index == offtarget_variant_index {
                continue;
            }
            let Some(other_repeat_findings) = find_repeat_findings(variant_spec, locus_findings)
            else {
                continue;
            };
            let Some(other_genotype) = &other_repeat_findings.genotype else {
                continue;
            };
            findings_with_offtarget_reads
                .findings_for_each_variant
                .entry(variant_spec.id().to_owned())
                .or_insert_with(|| {
                    VariantFindings::Repeat(Box::new(findings_with_genotype(
                        other_repeat_findings,
                        other_genotype,
                    )))
                });
        }

        let mut buffer_with_offtarget_reads = buffer.clone();
        let repeat_node = repeat_variant_spec.nodes()[0];
        for (read, mate) in &self.offtarget_read_pairs {
            buffer_with_offtarget_reads.insert_fragment(lay_inrepeat_pair_on_repeat_node(
                locus_spec.region_graph(),
                repeat_node,
                read,
                mate,
            )?);
        }
        let Some(context) = run_reviewer_workflow(
            locus_spec,
            &buffer_with_offtarget_reads,
            &findings_with_offtarget_reads,
            locus_findings.stats.mean_frag_length(),
            false,
        )?
        else {
            return Ok(());
        };

        if encode {
            locus_findings.compressed_read_viz_with_offtarget_reads =
                encode_context(locus_spec, &context)?;
        }
        if plot_image {
            let svg_path = format!(
                "{}.{}.with_offtarget_reads.svg",
                self.settings.output_prefix,
                locus_spec.locus_id()
            );
            draw_context(locus_spec, &context, &svg_path)?;
            log::info!(
                "REViewer: Generated SVG with off-target reads for locus {} at {svg_path}",
                locus_spec.locus_id()
            );
        }
        Ok(())
    }
}
