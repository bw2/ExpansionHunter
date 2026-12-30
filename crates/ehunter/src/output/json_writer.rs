//! The JSON output (port of `io/JsonWriter.{hh,cpp}`): SampleParameters, RunInfo, LocusResults and RunStats, in that
//! order, each written as nlohmann's `dump(2)` writes it ([`crate::output::json_format`]).
//!
//! Records are built as `serde_json` values, whose objects keep their keys sorted (the `preserve_order` feature must
//! stay off), like nlohmann's `std::map`. As in C++, genotypes and the tables of read counts by size (e.g.
//! CountsOfSpanningReads) are strings, while single read counts (e.g. CountOfRefReads) and motif counts are numbers.

use std::collections::BTreeMap;

use gqmodel::GenotypeQualityModel;
use serde_json::{json, Map, Value};

use crate::catalog::loading::SkippedLoci;
use crate::core::common::current_epoch_seconds;
use crate::core::common::{format_local_timestamp, format_runtime, peak_rss_memory_mb};
use crate::core::contig_info::ReferenceContigInfo;
use crate::core::genomic_region::encode;
use crate::core::params::{AnalysisMode, GenotypingApproach, SampleParameters};
use crate::genotype_quality::annotator::predict_allele;
use crate::genotype_quality::features::allele_feature_inputs;
use crate::genotyping::repeat_genotype::RepeatGenotype;
use crate::locus::allele_quality_metrics::AlleleMetrics;
use crate::locus::locus_findings::{LocusFindings, RepeatAllelePhasing};
use crate::locus::locus_specification::{LocusSpecification, RegionCatalog};
use crate::locus::longest_pure_segments::MotifLongestPureSegments;
use crate::locus::motif_composition::MotifCompositionCounts;
use crate::locus::variant_analyzer::is_locus_low_depth;
use crate::locus::variant_findings::{RepeatFindings, SmallVariantFindings, VariantFindings};
use crate::locus::variant_specification::VariantSpecification;
use crate::output::json_format::{write_json_string, write_json_value};
use crate::output::TextOutput;
use crate::util::strings::format_like_ostream;
use crate::{Result, COMMIT_SHA, VERSION_NUMBER};

/// The source repository reported in RunInfo (C++ `kSourceUrl`, `app/Version.hh`)
pub const SOURCE_URL: &str = "github.com/bw2/ExpansionHunter";

/// How the run was made, for the RunInfo and RunStats records.
#[derive(Debug, Clone, Copy)]
pub struct RunMetadata<'a> {
    pub analysis_mode: AnalysisMode,
    /// Written only in optimized-streaming mode
    pub genotyping_approach: GenotypingApproach,
    pub thread_count: usize,
    /// The probed read length, which decides which loci are too large to genotype
    pub typical_read_length: i32,
    /// Whether `--output-motif-composition` or the catalog turns on motif composition at any locus
    pub motif_composition_enabled: bool,
    /// The command line, its arguments joined with spaces
    pub command_line: &'a str,
    /// When the run started, in epoch seconds
    pub started_epoch: i64,
    /// The genotype-quality model, when one is loaded: RunInfo names its version, and the seeking-mode writer adds its
    /// predictions to the repeat alleles
    pub genotype_quality_model: Option<&'a GenotypeQualityModel>,
}

/// Rounds to 3 decimals (`round3`, `io/JsonWriter.cpp:46-49`)
fn round3(value: f64) -> f64 {
    (value * 1000.0).round() / 1000.0
}

/// The RunInfo record; GenotypingApproach is written only in optimized-streaming mode, and C++ doesn't write ReadLength
/// or MotifCompositionEnabled, which is written only if it is true (`buildRunInfoRecord`,
/// `io/JsonWriter.cpp:57-78`). C++ writes the release as ProgramVersion and the commit as Version.
pub fn build_run_info_record(run: &RunMetadata) -> Value {
    let mut record = Map::new();
    record.insert("Source".into(), SOURCE_URL.into());
    record.insert("Version".into(), VERSION_NUMBER.into());
    record.insert("Commit".into(), COMMIT_SHA.into());
    record.insert("AnalysisMode".into(), run.analysis_mode.to_string().into());
    if run.analysis_mode == AnalysisMode::OptimizedStreaming {
        record.insert(
            "GenotypingApproach".into(),
            run.genotyping_approach.to_string().into(),
        );
    }
    record.insert("Threads".into(), run.thread_count.into());
    record.insert("ReadLength".into(), run.typical_read_length.into());
    record.insert("CommandLine".into(), run.command_line.into());
    if run.motif_composition_enabled {
        record.insert("MotifCompositionEnabled".into(), true.into());
    }
    if let Some(model) = run.genotype_quality_model {
        record.insert("GenotypeQualityModelVersion".into(), model.version().into());
    }
    Value::Object(record)
}

/// The RunStats record: when the run started and finished, how long it took and its peak memory
/// (`buildRunStatsRecord`, `io/JsonWriter.cpp:80-92`). C++ leaves out Completed and Runtime for a run that did not
/// complete normally, which only its iterative writer's destructor reports; the port has no such path.
pub fn build_run_stats_record(started_epoch: i64) -> Value {
    let mut record = Map::new();
    record.insert(
        "Started".into(),
        format_local_timestamp(started_epoch).into(),
    );
    let completed_epoch = current_epoch_seconds();
    record.insert(
        "Completed".into(),
        format_local_timestamp(completed_epoch).into(),
    );
    record.insert(
        "Runtime".into(),
        format_runtime(completed_epoch - started_epoch).into(),
    );
    record.insert("PeakRssMemoryMb".into(), peak_rss_memory_mb().into());
    Value::Object(record)
}

/// The locus-level RepeatAllelePhasing record: how strongly the fragments favor the pairing of the repeat alleles that
/// the Haplotypes have over the next-best one. None with a single possible pairing, where there is nothing to compare
/// (`encodeRepeatAllelePhasing`, `io/JsonWriter.cpp:212-234`, which also writes RepeatSizesOnEachHaplotype,
/// NumberOfPossiblePairings and ChosenPairingIsTiedWithNextBest).
fn encode_repeat_allele_phasing(phasing: &RepeatAllelePhasing) -> Option<Value> {
    (phasing.number_of_possible_pairings > 1).then(|| {
        json!({
            "FragmentsSupportingChosenPairingOverNextBest":
                phasing.fragments_supporting_chosen_pairing_over_next_best,
            "FragmentsSupportingNextBestPairingOverChosen":
                phasing.fragments_supporting_next_best_pairing_over_chosen,
        })
    })
}

/// "a" for a haploid genotype, "a/b" for a diploid one (`encodeGenotype`, `io/JsonWriter.cpp:236-246`)
fn encode_genotype(genotype: &RepeatGenotype) -> String {
    if genotype.num_alleles() == 2 {
        format!(
            "{}/{}",
            genotype.short_allele_size_in_units(),
            genotype.long_allele_size_in_units()
        )
    } else {
        genotype.short_allele_size_in_units().to_string()
    }
}

/// Adds the FlankingVariantsRegion of one haplotype, null when no flank position is covered by enough of its reads, and
/// its FlankingVariants, if they were looked for: how many of its read pairs show the REF allele, the ALT allele or another allele of
/// each variant, as `"<contig>:<1-based position>-<REF>-<ALT>": "<REF>,<ALT>,<other>"`. C++ writes the first two counts
/// in a FlankingVariants list (`encodeFlankingVariants`, `io/JsonWriter.cpp:279-308`).
fn add_flanking_variants(
    record: &mut Map<String, Value>,
    contig_info: &ReferenceContigInfo,
    locus_spec: &LocusSpecification,
    locus_findings: &LocusFindings,
    haplotype_index: usize,
) {
    // Those of two haplotypes with the same repeat alleles are together in the first one, like the metrics
    let Some(haplotype) = locus_findings
        .flanking_variants
        .iter()
        .flatten()
        .nth(haplotype_index)
    else {
        return;
    };
    record.insert(
        "FlankingVariantsRegion".into(),
        haplotype
            .haplotype_region
            .map_or(Value::Null, |region| encode(contig_info, &region).into()),
    );
    let contig_name =
        contig_info.contig_name(locus_spec.variant_specs()[0].reference_locus().contig_index);
    let read_counts: Map<String, Value> = haplotype
        .variants
        .iter()
        .map(|counts| {
            let variant = &counts.variant;
            (
                format!(
                    "{contig_name}:{}-{}-{}",
                    variant.position + 1,
                    variant.ref_allele,
                    variant.alt_allele
                ),
                format!(
                    "{},{},{}",
                    counts.ref_reads, counts.alt_reads, counts.other_reads
                )
                .into(),
            )
        })
        .collect();
    record.insert("FlankingVariants".into(), read_counts.into());
}

/// Adds the motif and motif-pair counts of one group of reads to a record, as the fields with the given names: objects
/// keyed `"<id>:<motif>"` and `"[<id>][<id>]"`, each value `{"count": <occurrences>, "reads": <reads>}`
/// (`encodeMotifCompositionCounts`, `io/JsonWriter.cpp:248-278`).
fn add_motif_counts(
    record: &mut Map<String, Value>,
    motifs_field: &str,
    motif_pairs_field: &str,
    counts: &MotifCompositionCounts,
    motifs: &[String],
) {
    let encode_counts =
        |&(count, reads): &(i32, i32)| -> Value { json!({"count": count, "reads": reads}) };
    let motif_counts: Map<String, Value> = counts
        .motifs
        .iter()
        .map(|(id, occurrences_and_reads)| {
            (
                format!("{id}:{}", motifs[*id as usize - 1]),
                encode_counts(occurrences_and_reads),
            )
        })
        .collect();
    let pair_counts: Map<String, Value> = counts
        .motif_pairs
        .iter()
        .map(|((first, second), occurrences_and_reads)| {
            (
                format!("[{first}][{second}]"),
                encode_counts(occurrences_and_reads),
            )
        })
        .collect();
    record.insert(motifs_field.into(), motif_counts.into());
    record.insert(motif_pairs_field.into(), pair_counts.into());
}

/// Adds LPS and LPSRange, each an object with a value for every written motif: the length of its longest pure segment
/// in the haplotype, or null when it is unknown, and the range as `"<lowest>-<highest>"`. A haplotype that stands for
/// both alleles of a homozygous call (`is_only_haplotype`) gets the larger LPS and a range that covers both alleles,
/// which differ only where their confidence intervals do. C++ writes the values of both alleles in LongestPureSegments.
fn add_longest_pure_segments(
    record: &mut Map<String, Value>,
    longest_pure_segments: &[MotifLongestPureSegments],
    haplotype_index: usize,
    is_only_haplotype: bool,
) {
    if longest_pure_segments.is_empty() {
        return;
    }
    let mut lps_by_motif = Map::new();
    let mut lps_range_by_motif = Map::new();
    for MotifLongestPureSegments { motif, alleles } in longest_pure_segments {
        let mut segment = alleles[haplotype_index];
        if is_only_haplotype {
            for allele in alleles {
                // An unknown LPS (None) is less than any known one
                segment.lps = segment.lps.max(allele.lps);
                segment.lowest_lps = segment.lowest_lps.min(allele.lowest_lps);
                segment.highest_lps = segment.highest_lps.max(allele.highest_lps);
            }
        }
        lps_by_motif.insert(motif.clone(), json!(segment.lps));
        lps_range_by_motif.insert(
            motif.clone(),
            format!("{}-{}", segment.lowest_lps, segment.highest_lps).into(),
        );
    }
    record.insert("LPS".into(), lps_by_motif.into());
    record.insert("LPSRange".into(), lps_range_by_motif.into());
}

/// The record of a repeat variant (`VariantJsonWriter::visit(const RepeatFindings*)`, `io/JsonWriter.cpp:310-549`).
/// What C++ writes here about each allele is in the locus's Haplotypes (see [`build_haplotype_records`]), and the motif
/// counts of all reads are in the locus record.
fn build_repeat_record(
    contig_info: &ReferenceContigInfo,
    locus_spec: &LocusSpecification,
    variant_spec: &VariantSpecification,
    findings: &RepeatFindings,
) -> Value {
    let mut record = Map::new();
    record.insert("VariantId".into(), variant_spec.id().into());
    record.insert(
        "ReferenceRegion".into(),
        encode(contig_info, variant_spec.reference_locus()).into(),
    );
    let classification = variant_spec.classification();
    record.insert(
        "VariantType".into(),
        classification.variant_type.to_string().into(),
    );
    record.insert(
        "VariantSubtype".into(),
        classification.subtype.to_string().into(),
    );
    record.insert(
        "RepeatUnit".into(),
        repeat_unit_of(locus_spec, variant_spec).into(),
    );

    // Omitted when not computed (-1)
    if variant_spec.reference_repeat_purity() >= 0.0 {
        record.insert(
            "ReferenceRepeatPurity".into(),
            round3(variant_spec.reference_repeat_purity()).into(),
        );
    }

    record.insert(
        "CountsOfSpanningReads".into(),
        findings.counts_of_spanning_reads.to_string().into(),
    );
    record.insert(
        "CountsOfFlankingReads".into(),
        findings.counts_of_flanking_reads.to_string().into(),
    );
    record.insert(
        "CountsOfInrepeatReads".into(),
        findings.counts_of_inrepeat_reads.to_string().into(),
    );

    if let Some(genotype) = &findings.genotype {
        record.insert("Genotype".into(), encode_genotype(genotype).into());
        record.insert(
            "GenotypeConfidenceInterval".into(),
            genotype.to_string().into(),
        );
    }

    // Only at the repeat of a locus that lists or discovers off-target regions
    if let Some(genotype) = &findings.genotype_with_offtarget_reads {
        record.insert(
            "GenotypeWithOfftargetReads".into(),
            encode_genotype(genotype).into(),
        );
        record.insert(
            "GenotypeConfidenceIntervalWithOfftargetReads".into(),
            genotype.to_string().into(),
        );
    }
    if let Some(count) = findings.count_of_offtarget_read_pairs {
        record.insert("CountOfOfftargetReadPairs".into(), count.into());
    }

    // Only for genotypes of the optimized-streaming quick genotyper
    if findings.quick_genotype {
        record.insert("QuickGenotype".into(), true.into());
    }
    // Only for loci whose reads were reservoir-sampled down to the --max-depth cap
    if findings.reservoir_sampling {
        record.insert("ReservoirSampling".into(), true.into());
    }
    // Only under --output-genotype-timing
    if let Some(millis) = findings.genotyping_time_millis {
        record.insert("GenotypingTimeMillis".into(), round3(millis).into());
    }

    // Only at a locus with RFC1 motif analysis whose repeat has a genotype (`io/JsonWriter.cpp:380-387`)
    if let Some(rfc1_status) = &findings.rfc1_status {
        let mut rfc1_results = Map::new();
        rfc1_results.insert("Call".into(), rfc1_status.call.label().into());
        rfc1_results.insert("Description".into(), rfc1_status.description.clone().into());
        record.insert("RFC1MotifAnalysis".into(), Value::Object(rfc1_results));
    }
    Value::Object(record)
}

/// The motif of a repeat variant
fn repeat_unit_of<'a>(
    locus_spec: &'a LocusSpecification,
    variant_spec: &VariantSpecification,
) -> &'a str {
    locus_spec.region_graph().node_seq(variant_spec.nodes()[0])
}

/// Adds the quality metrics of one allele of a repeat to the allele's record, with the predictions of the
/// genotype-quality model if there is one (`io/JsonWriter.cpp:389-474`, which also writes the AlleleNumber and
/// ConfidenceIntervalDividedByAlleleSize). `locus_coverage` is the locus's Coverage as written, the model's `coverage`
/// feature.
fn add_allele_quality_metrics(
    allele_record: &mut Map<String, Value>,
    locus_spec: &LocusSpecification,
    variant_spec: &VariantSpecification,
    findings: &RepeatFindings,
    allele: &AlleleMetrics,
    quality_model: Option<&GenotypeQualityModel>,
    locus_coverage: f64,
) {
    allele_record.insert("Depth".into(), round3(allele.depth).into());
    // QD and the flank-normalized depths are not computed on the quick path
    if !findings.quick_genotype {
        allele_record.insert("QD".into(), round3(allele.qd).into());
        allele_record.insert(
            "LeftFlankNormalizedDepth".into(),
            round3(allele.left_flank_normalized_depth).into(),
        );
        allele_record.insert(
            "RightFlankNormalizedDepth".into(),
            round3(allele.right_flank_normalized_depth).into(),
        );
    }
    allele_record.insert(
        "MeanInsertedBasesWithinRepeats".into(),
        round3(allele.mean_inserted_bases_within_repeats).into(),
    );
    allele_record.insert(
        "MeanDeletedBasesWithinRepeats".into(),
        round3(allele.mean_deleted_bases_within_repeats).into(),
    );
    // Omitted when not computed (-1)
    if allele.read_repeat_purity >= 0.0 {
        allele_record.insert(
            "ReadRepeatPurity".into(),
            round3(allele.read_repeat_purity).into(),
        );
    }
    allele_record.insert(
        "StrandBiasBinomialPhred".into(),
        round3(allele.strand_bias_binomial_phred).into(),
    );
    allele_record.insert(
        "HighQualityUnambiguousReads".into(),
        allele.high_quality_unambiguous_reads.into(),
    );
    if let (Some(model), Some(genotype)) = (quality_model, &findings.genotype) {
        add_genotype_quality_predictions(
            allele_record,
            model,
            genotype,
            variant_spec,
            findings,
            allele,
            repeat_unit_of(locus_spec, variant_spec).len(),
            locus_coverage,
        );
    }
}

/// Adds the genotype-quality model's predictions for one allele of a repeat, each rounded to 3 decimals:
/// PredictedLengthCorrectionFactor (1 where the written pOk is 0.5 or more), pOk, pTooShort and pTooLong
/// (`io/JsonWriter.cpp:432-470`).
#[allow(clippy::too_many_arguments)]
fn add_genotype_quality_predictions(
    allele_record: &mut Map<String, Value>,
    model: &GenotypeQualityModel,
    genotype: &RepeatGenotype,
    variant_spec: &VariantSpecification,
    findings: &RepeatFindings,
    allele: &AlleleMetrics,
    motif_size: usize,
    locus_coverage: f64,
) {
    let (allele_rank, ci, ctx) = allele_feature_inputs(
        genotype,
        findings,
        allele.allele_number,
        variant_spec.reference_repeat_purity(),
        locus_coverage,
        motif_size as i32,
        variant_spec.reference_locus().length() as i32,
    );
    let prediction = predict_allele(
        model,
        findings.quick_genotype,
        &ctx,
        allele_rank,
        allele.allele_size,
        ci.start,
        ci.end,
        allele,
    );
    allele_record.insert(
        "PredictedLengthCorrectionFactor".into(),
        round3(prediction.length_correction_factor).into(),
    );
    allele_record.insert("pOk".into(), round3(prediction.p_ok).into());
    allele_record.insert("pTooShort".into(), round3(prediction.p_too_short).into());
    allele_record.insert("pTooLong".into(), round3(prediction.p_too_long).into());
}

/// The record of a small variant (`VariantJsonWriter::visit(const SmallVariantFindings*)`, `io/JsonWriter.cpp:551-569`).
/// The log-likelihood ratios are written as a C++ stream writes a double (6 significant digits).
fn build_small_variant_record(
    contig_info: &ReferenceContigInfo,
    variant_spec: &VariantSpecification,
    findings: &SmallVariantFindings,
) -> Value {
    let mut record = Map::new();
    record.insert("VariantId".into(), variant_spec.id().into());
    let classification = variant_spec.classification();
    record.insert(
        "VariantType".into(),
        classification.variant_type.to_string().into(),
    );
    record.insert(
        "VariantSubtype".into(),
        classification.subtype.to_string().into(),
    );
    record.insert(
        "ReferenceRegion".into(),
        encode(contig_info, variant_spec.reference_locus()).into(),
    );
    record.insert("CountOfRefReads".into(), findings.num_ref_reads.into());
    record.insert("CountOfAltReads".into(), findings.num_alt_reads.into());
    record.insert(
        "StatusOfRefAllele".into(),
        findings
            .ref_allele_presence_status
            .status
            .to_string()
            .into(),
    );
    record.insert(
        "LogLikelihoodRefAllelePresent".into(),
        format_like_ostream(findings.ref_allele_presence_status.log_likelihood_ratio).into(),
    );
    record.insert(
        "StatusOfAltAllele".into(),
        findings
            .alt_allele_presence_status
            .status
            .to_string()
            .into(),
    );
    record.insert(
        "LogLikelihoodAltAllelePresent".into(),
        format_like_ostream(findings.alt_allele_presence_status.log_likelihood_ratio).into(),
    );
    if let Some(genotype) = &findings.genotype {
        record.insert("Genotype".into(), genotype.to_string().into());
    }
    Value::Object(record)
}

/// Whether the consensus sequences of the two haplotypes of a locus, if it has them, differ
fn has_two_sequences(consensus_sequences: &[String]) -> bool {
    matches!(consensus_sequences, [first, second] if first != second)
}

/// Adds the consensus sequence of a haplotype and its read support, if they were built
fn add_consensus_sequence(
    record: &mut Map<String, Value>,
    consensus_sequences: &[String],
    read_support: &[String],
    haplotype_index: usize,
) {
    if let (Some(sequence), Some(support)) = (
        consensus_sequences.get(haplotype_index),
        read_support.get(haplotype_index),
    ) {
        record.insert("ConsensusSequence".into(), sequence.clone().into());
        record.insert(
            "ConsensusSequenceReadSupport".into(),
            support.clone().into(),
        );
    }
}

/// The Haplotypes of a locus: everything that describes one allele of its genotype, or one haplotype at a locus with
/// several repeats. C++ writes these fields in the records of the repeats and in RepeatAllelePhasing.
///
/// There is one record if every repeat is homozygous or hemizygous and the reads don't show two different consensus
/// sequences, and otherwise two. The quality metrics are computed per allele size, so those of a homozygous repeat are
/// only in the first of two records.
fn build_haplotype_records(
    contig_info: &ReferenceContigInfo,
    locus_spec: &LocusSpecification,
    locus_findings: &LocusFindings,
    write_consensus_sequences: bool,
    quality_model: Option<&GenotypeQualityModel>,
    locus_coverage: f64,
) -> Result<Vec<Value>> {
    match (
        only_repeat(locus_spec, locus_findings),
        &locus_findings.repeat_allele_phasing,
    ) {
        (Some((variant_spec, findings)), _) => Ok(build_haplotypes_with_one_repeat(
            contig_info,
            locus_spec,
            locus_findings,
            variant_spec,
            findings,
            write_consensus_sequences,
            quality_model,
            locus_coverage,
        )),
        (None, Some(phasing)) => build_haplotypes_with_several_repeats(
            contig_info,
            locus_spec,
            locus_findings,
            phasing,
            write_consensus_sequences,
            quality_model,
            locus_coverage,
        ),
        (None, None) => Ok(Vec::new()),
    }
}

/// The [`build_haplotype_records`] of a locus with one repeat, in the order of its Genotype. A record that would only
/// have the AlleleSize, which the Genotype already has, is left out.
#[allow(clippy::too_many_arguments)]
fn build_haplotypes_with_one_repeat(
    contig_info: &ReferenceContigInfo,
    locus_spec: &LocusSpecification,
    locus_findings: &LocusFindings,
    variant_spec: &VariantSpecification,
    findings: &RepeatFindings,
    write_consensus_sequences: bool,
    quality_model: Option<&GenotypeQualityModel>,
    locus_coverage: f64,
) -> Vec<Value> {
    let Some(genotype) = &findings.genotype else {
        return Vec::new();
    };
    let mut sizes = vec![genotype.short_allele_size_in_units()];
    if !genotype.is_homozygous() || has_two_sequences(&findings.consensus_sequences) {
        sizes.push(genotype.long_allele_size_in_units());
    }
    let mut haplotypes = Vec::new();
    for (index, &size) in sizes.iter().enumerate() {
        let mut record = Map::new();
        // The metrics have one entry for each distinct size, in the same order
        if let Some(allele) = findings.allele_quality_metrics.iter().flatten().nth(index) {
            add_allele_quality_metrics(
                &mut record,
                locus_spec,
                variant_spec,
                findings,
                allele,
                quality_model,
                locus_coverage,
            );
        }
        if write_consensus_sequences {
            add_consensus_sequence(
                &mut record,
                &findings.consensus_sequences,
                &findings.consensus_read_support,
                index,
            );
        }
        add_longest_pure_segments(
            &mut record,
            &findings.longest_pure_segments,
            index,
            sizes.len() == 1,
        );
        if let Some(composition) = &findings.motif_composition {
            if composition.has_allele_blocks {
                add_motif_counts(
                    &mut record,
                    "Motifs",
                    "MotifPairs",
                    [&composition.allele1, &composition.allele2][index],
                    &composition.motifs,
                );
            }
        }
        add_flanking_variants(&mut record, contig_info, locus_spec, locus_findings, index);
        if !record.is_empty() {
            record.insert("AlleleSize".into(), size.into());
            haplotypes.push(record.into());
        }
    }
    haplotypes
}

/// The [`build_haplotype_records`] of a locus with several repeats, in the order of the phasing. The fields of each
/// repeat's allele are by VariantId, under Repeats.
fn build_haplotypes_with_several_repeats(
    contig_info: &ReferenceContigInfo,
    locus_spec: &LocusSpecification,
    locus_findings: &LocusFindings,
    phasing: &RepeatAllelePhasing,
    write_consensus_sequences: bool,
    quality_model: Option<&GenotypeQualityModel>,
    locus_coverage: f64,
) -> Result<Vec<Value>> {
    let sizes_on_each_haplotype = &phasing.repeat_size_by_variant_id_on_each_haplotype;
    let consensus_sequences = &locus_findings.haplotype_consensus_sequences;
    let mut haplotypes = Vec::new();
    for (index, sizes) in sizes_on_each_haplotype.iter().enumerate() {
        let earlier_haplotypes = &sizes_on_each_haplotype[..index];
        if earlier_haplotypes.contains(sizes) && !has_two_sequences(consensus_sequences) {
            continue;
        }
        let mut repeats = Map::new();
        for (variant_id, size) in sizes {
            let mut allele_record = Map::new();
            allele_record.insert("AlleleSize".into(), (*size).into());
            if let Some(VariantFindings::Repeat(findings)) =
                locus_findings.findings_for_each_variant.get(variant_id)
            {
                let is_first_with_this_size = !earlier_haplotypes
                    .iter()
                    .any(|earlier_sizes| earlier_sizes[variant_id] == *size);
                for allele in findings.allele_quality_metrics.iter().flatten() {
                    if is_first_with_this_size && allele.allele_size == *size {
                        add_allele_quality_metrics(
                            &mut allele_record,
                            locus_spec,
                            locus_spec.get_variant_spec_by_id(variant_id)?,
                            findings,
                            allele,
                            quality_model,
                            locus_coverage,
                        );
                    }
                }
            }
            repeats.insert(variant_id.clone(), allele_record.into());
        }
        let mut record = Map::new();
        record.insert("Repeats".into(), repeats.into());
        if write_consensus_sequences {
            add_consensus_sequence(
                &mut record,
                consensus_sequences,
                &locus_findings.haplotype_consensus_read_support,
                index,
            );
        }
        add_flanking_variants(&mut record, contig_info, locus_spec, locus_findings, index);
        haplotypes.push(record.into());
    }
    Ok(haplotypes)
}

/// The locus's repeat and its findings, or None unless it has exactly one repeat
fn only_repeat<'a>(
    locus_spec: &'a LocusSpecification,
    locus_findings: &'a LocusFindings,
) -> Option<(&'a VariantSpecification, &'a RepeatFindings)> {
    let variant_spec = locus_spec.only_repeat_variant_spec()?;
    let findings = locus_findings
        .findings_for_each_variant
        .get(variant_spec.id())?;
    Some((variant_spec, findings.as_repeat()?))
}

/// The LocusResults record of one locus, shared by the seeking-mode and optimized-streaming writers. With
/// `copy_catalog_fields`, the locus's extra catalog fields are copied in first, so a computed field wins over a catalog
/// field of the same name. Coverage is the depth rounded to 2 decimals. The consensus sequences are left out unless
/// `write_consensus_sequences`, as they can also be built only for the longest pure segments. With a genotype-quality
/// model, the repeat alleles get its predictions. What is known about each allele is listed in Haplotypes (see
/// [`build_haplotype_records`]), and the motif counts of all reads are in MotifsInAllReads and MotifPairsInAllReads,
/// unlike in C++, which also doesn't write the MissingGenotypeReason of a variant without a genotype. Port of
/// `buildLocusRecord` (`io/JsonWriter.cpp:110-164`); fails if the findings name a variant the locus does not have.
pub fn build_locus_record(
    contig_info: &ReferenceContigInfo,
    locus_spec: &LocusSpecification,
    locus_findings: &LocusFindings,
    copy_catalog_fields: bool,
    write_consensus_sequences: bool,
    quality_model: Option<&GenotypeQualityModel>,
) -> Result<Value> {
    let mut record = Map::new();
    if copy_catalog_fields {
        if let Some(extra_fields) = locus_spec.extra_fields() {
            for (key, value) in extra_fields {
                record.insert(key.clone(), value.clone());
            }
        }
    }

    record.insert("LocusId".into(), locus_spec.locus_id().into());
    let coverage = (locus_findings.stats.depth() * 100.0).round() / 100.0;
    record.insert("Coverage".into(), coverage.into());
    record.insert(
        "ReadLength".into(),
        locus_findings.stats.mean_read_length().into(),
    );
    record.insert(
        "FragmentLength".into(),
        locus_findings.stats.mean_frag_length().into(),
    );
    record.insert(
        "AlleleCount".into(),
        (locus_findings.stats.allele_count() as i32).into(),
    );

    let mut variant_records = Map::new();
    for (variant_id, findings) in &locus_findings.findings_for_each_variant {
        let variant_spec = locus_spec.get_variant_spec_by_id(variant_id)?;
        let mut variant_record = match findings {
            VariantFindings::Repeat(findings) => {
                build_repeat_record(contig_info, locus_spec, variant_spec, findings)
            }
            VariantFindings::Small(findings) => {
                build_small_variant_record(contig_info, variant_spec, findings)
            }
        };
        if variant_record.get("Genotype").is_none() {
            let min_locus_coverage = locus_spec.genotyper_parameters().min_locus_coverage;
            variant_record["MissingGenotypeReason"] =
                if is_locus_low_depth(&locus_findings.stats, min_locus_coverage) {
                    "low_coverage"
                } else {
                    // Only a small variant: a repeat always gets a genotype at a locus with enough coverage
                    "no_supporting_reads"
                }
                .into();
        }
        variant_records.insert(variant_id.clone(), variant_record);
    }
    if !variant_records.is_empty() {
        record.insert("Variants".into(), Value::Object(variant_records));
    }
    let haplotypes = build_haplotype_records(
        contig_info,
        locus_spec,
        locus_findings,
        write_consensus_sequences,
        quality_model,
        coverage,
    )?;
    if !haplotypes.is_empty() {
        record.insert("Haplotypes".into(), haplotypes.into());
    }
    if let Some(phasing) = locus_findings
        .repeat_allele_phasing
        .as_ref()
        .and_then(encode_repeat_allele_phasing)
    {
        record.insert("RepeatAllelePhasing".into(), phasing);
    }
    // Only under --output-motif-composition, and only at loci with one repeat
    if let Some(composition) = only_repeat(locus_spec, locus_findings)
        .and_then(|(_, findings)| findings.motif_composition.as_ref())
    {
        add_motif_counts(
            &mut record,
            "MotifsInAllReads",
            "MotifPairsInAllReads",
            &composition.locus,
            &composition.motifs,
        );
    }
    if let Some(viz) = &locus_findings.compressed_read_viz {
        record.insert("CompressedReadViz".into(), viz.clone().into());
    }
    if let Some(viz) = &locus_findings.compressed_read_viz_with_offtarget_reads {
        record.insert(
            "CompressedReadVizWithOfftargetReads".into(),
            viz.clone().into(),
        );
    }
    Ok(Value::Object(record))
}

/// The record of a locus that was not genotyped, with the reason. C++ writes `"Status": "skipped"` and the reason as
/// Reason instead (`addSkippedRecord`, `io/IterativeJsonWriter.cpp:189-201`).
pub fn build_skipped_record(locus_id: &str, reason: &str) -> Value {
    json!({"LocusId": locus_id, "LocusSkippedReason": reason})
}

/// Writes the JSON output of a seeking-mode run: `catalog[i]` was genotyped into `sample_findings[i]`. LocusResults
/// holds one record per locus, including the `skipped_loci`, which C++ doesn't write, by LocusId, and is left out when
/// there are no loci. Port of `JsonWriter::write` (`io/JsonWriter.cpp:183-210`); the records are written one at a time
/// rather than built into one document. The repeat alleles get the predictions of the run's genotype-quality model, if
/// any.
#[allow(clippy::too_many_arguments)]
pub fn write_json(
    out: &mut impl TextOutput,
    sample: &SampleParameters,
    run: &RunMetadata,
    contig_info: &ReferenceContigInfo,
    catalog: &RegionCatalog,
    sample_findings: &[LocusFindings],
    skipped_loci: &SkippedLoci,
    copy_catalog_fields: bool,
    write_consensus_sequences: bool,
) -> Result<()> {
    let sample_record = json!({"SampleId": sample.id, "Sex": sample.sex.to_string()});
    let mut text = String::from("{\n  \"SampleParameters\": ");
    write_json_value(&mut text, &sample_record, 2);
    text.push_str(",\n  \"RunInfo\": ");
    write_json_value(&mut text, &build_run_info_record(run), 2);

    // The index in the catalog of each genotyped locus, and the reason of each skipped one, by LocusId
    let loci: BTreeMap<&str, std::result::Result<usize, &str>> = catalog
        .iter()
        .enumerate()
        .map(|(index, locus_spec)| (locus_spec.locus_id(), Ok(index)))
        .chain(
            skipped_loci
                .iter()
                .map(|(locus_id, &reason)| (locus_id.as_str(), Err(reason))),
        )
        .collect();
    if !loci.is_empty() {
        text.push_str(",\n  \"LocusResults\": {\n");
        for (position, (locus_id, locus)) in loci.iter().enumerate() {
            text.push_str("    ");
            write_json_string(&mut text, locus_id);
            text.push_str(": ");
            let record = match locus {
                Ok(index) => build_locus_record(
                    contig_info,
                    &catalog[*index],
                    &sample_findings[*index],
                    copy_catalog_fields,
                    write_consensus_sequences,
                    run.genotype_quality_model,
                )?,
                Err(reason) => build_skipped_record(locus_id, reason),
            };
            write_json_value(&mut text, &record, 4);
            text.push_str(if position + 1 < loci.len() {
                ",\n"
            } else {
                "\n"
            });
            out.write_text(&text)?;
            text.clear();
        }
        text.push_str("  }");
    }

    text.push_str(",\n  \"RunStats\": ");
    write_json_value(&mut text, &build_run_stats_record(run.started_epoch), 2);
    text.push_str("\n}\n");
    out.write_text(&text)
}

#[cfg(test)]
mod tests {
    use crate::locus::flanking_variants::{
        AlleleFlankingVariants, FlankingVariant, FlankingVariantReadCounts,
    };
    use std::sync::Arc;

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::core::common::{AlleleCount, ChromType, Sex};
    use crate::core::count_table::CountTable;
    use crate::core::genomic_region::GenomicRegion;
    use crate::core::locus_stats::LocusStats;
    use crate::core::params::GenotyperParameters;
    use crate::genotyping::allele_checker::{AlleleCheckSummary, AlleleStatus};
    use crate::genotyping::small_variant_genotype::{AlleleType, SmallVariantGenotype};
    use crate::locus::motif_composition::MotifComposition;
    use crate::locus::variant_findings::GenotypeFilter;
    use crate::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};
    use crate::output::json_format::dump_json;

    fn contig_info() -> ReferenceContigInfo {
        ReferenceContigInfo::new(vec![("chr1".to_string(), 4008)])
    }

    /// The example's SNV_AND_STR locus: a swap at chr1:2000-2001 and a CAG repeat at chr1:2005-2008
    fn snv_and_str_locus(extra_fields: Option<Map<String, Value>>) -> LocusSpecification {
        let graph = region_graph("ATTCGA(C|T)ATG(CAG)*ATGTCG");
        let mut locus_spec = LocusSpecification::new(
            "SNV_AND_STR".to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, 994, 3014)],
            graph,
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            Vec::new(),
            extra_fields,
            Vec::new(),
        );
        locus_spec
            .add_variant_specification(
                "SNV_AND_STR_chr1:2000-2001".to_string(),
                VariantClassification::new(VariantType::SmallVariant, VariantSubtype::Swap),
                GenomicRegion::new(0, 2000, 2001),
                vec![1, 2],
                Some(1),
                -1.0,
            )
            .unwrap();
        locus_spec
            .add_variant_specification(
                "SNV_AND_STR_chr1:2005-2008".to_string(),
                VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
                GenomicRegion::new(0, 2005, 2008),
                vec![4],
                Some(4),
                1.0,
            )
            .unwrap();
        locus_spec
    }

    fn snv_and_str_findings() -> LocusFindings {
        let mut findings = LocusFindings::new(LocusStats::new(
            AlleleCount::Two,
            150,
            351,
            99.64864864864865,
        ));
        findings.findings_for_each_variant.insert(
            "SNV_AND_STR_chr1:2000-2001".to_string(),
            VariantFindings::Small(SmallVariantFindings {
                num_ref_reads: 47,
                num_alt_reads: 39,
                ref_allele_presence_status: AlleleCheckSummary {
                    status: AlleleStatus::Present,
                    log_likelihood_ratio: 54.26035,
                },
                alt_allele_presence_status: AlleleCheckSummary {
                    status: AlleleStatus::Present,
                    log_likelihood_ratio: 40.26244,
                },
                allele_count: AlleleCount::Two,
                genotype: Some(SmallVariantGenotype::Diploid(
                    AlleleType::Ref,
                    AlleleType::Alt,
                )),
                genotype_filter: GenotypeFilter::Pass,
            }),
        );
        let mut genotype = RepeatGenotype::new(3, &[2, 10]).unwrap();
        genotype.set_short_allele_size_in_units_ci(2, 2);
        genotype.set_long_allele_size_in_units_ci(10, 10);
        findings.findings_for_each_variant.insert(
            "SNV_AND_STR_chr1:2005-2008".to_string(),
            VariantFindings::Repeat(Box::new(RepeatFindings::new(
                CountTable::from(
                    [(2, 47), (10, 35)]
                        .into_iter()
                        .collect::<std::collections::BTreeMap<_, _>>(),
                ),
                CountTable::from(
                    [(1, 2), (10, 3)]
                        .into_iter()
                        .collect::<std::collections::BTreeMap<_, _>>(),
                ),
                CountTable::new(),
                AlleleCount::Two,
                Some(genotype),
                GenotypeFilter::Pass,
            ))),
        );
        findings
    }

    #[test]
    fn locus_records_have_the_cpp_fields_and_formats() {
        let record = build_locus_record(
            &contig_info(),
            &snv_and_str_locus(None),
            &snv_and_str_findings(),
            false,
            true,
            None,
        )
        .unwrap();
        // The layout and values of the C++ oracle's example output (tests/golden/example/seeking), apart from the
        // flanking-read counts, which are shortened here
        let expected = r#"{
  "AlleleCount": 2,
  "Coverage": 99.65,
  "FragmentLength": 351,
  "LocusId": "SNV_AND_STR",
  "ReadLength": 150,
  "Variants": {
    "SNV_AND_STR_chr1:2000-2001": {
      "CountOfAltReads": 39,
      "CountOfRefReads": 47,
      "Genotype": "0/1",
      "LogLikelihoodAltAllelePresent": "40.2624",
      "LogLikelihoodRefAllelePresent": "54.2604",
      "ReferenceRegion": "chr1:2000-2001",
      "StatusOfAltAllele": "Present",
      "StatusOfRefAllele": "Present",
      "VariantId": "SNV_AND_STR_chr1:2000-2001",
      "VariantSubtype": "Swap",
      "VariantType": "SmallVariant"
    },
    "SNV_AND_STR_chr1:2005-2008": {
      "CountsOfFlankingReads": "(1, 2), (10, 3)",
      "CountsOfInrepeatReads": "()",
      "CountsOfSpanningReads": "(2, 47), (10, 35)",
      "Genotype": "2/10",
      "GenotypeConfidenceInterval": "2-2/10-10",
      "ReferenceRegion": "chr1:2005-2008",
      "ReferenceRepeatPurity": 1.0,
      "RepeatUnit": "CAG",
      "VariantId": "SNV_AND_STR_chr1:2005-2008",
      "VariantSubtype": "Repeat",
      "VariantType": "Repeat"
    }
  }
}"#;
        assert_eq!(dump_json(&record), expected);
    }

    #[test]
    fn variants_without_a_genotype_have_the_reason() {
        let locus_spec = snv_and_str_locus(None);
        let reasons = |findings: &LocusFindings| {
            let record =
                build_locus_record(&contig_info(), &locus_spec, findings, false, true, None)
                    .unwrap();
            ["SNV_AND_STR_chr1:2000-2001", "SNV_AND_STR_chr1:2005-2008"].map(|variant_id| {
                record["Variants"][variant_id]
                    .get("MissingGenotypeReason")
                    .cloned()
            })
        };
        let mut findings = snv_and_str_findings();
        assert_eq!(reasons(&findings), [None, None]);

        // No read supports either allele of the swap
        let no_genotype = VariantFindings::Small(SmallVariantFindings::low_depth(AlleleCount::Two));
        findings
            .findings_for_each_variant
            .insert("SNV_AND_STR_chr1:2000-2001".to_string(), no_genotype);
        assert_eq!(
            reasons(&findings),
            [Some(json!("no_supporting_reads")), None]
        );

        // Below the locus's minimum coverage of 10
        findings.stats = LocusStats::new(AlleleCount::Two, 150, 351, 9.5);
        findings.findings_for_each_variant.insert(
            "SNV_AND_STR_chr1:2005-2008".to_string(),
            VariantFindings::Repeat(Box::new(RepeatFindings::low_depth(AlleleCount::Two))),
        );
        let low_coverage = Some(json!("low_coverage"));
        assert_eq!(reasons(&findings), [low_coverage.clone(), low_coverage]);
    }

    #[test]
    fn computed_fields_win_over_copied_catalog_fields() {
        let mut extra_fields = Map::new();
        extra_fields.insert("Coverage".into(), "from catalog".into());
        extra_fields.insert("Gene".into(), "HTT".into());
        extra_fields.insert("Frequency".into(), json!(0.00001));
        let locus_spec = snv_and_str_locus(Some(extra_fields));
        let findings = snv_and_str_findings();

        let record =
            build_locus_record(&contig_info(), &locus_spec, &findings, true, true, None).unwrap();
        assert_eq!(record["Coverage"], json!(99.65));
        assert_eq!(record["Gene"], json!("HTT"));
        assert!(dump_json(&record).contains("\"Frequency\": 1e-05,"));

        let record =
            build_locus_record(&contig_info(), &locus_spec, &findings, false, true, None).unwrap();
        assert!(record.get("Gene").is_none());
    }

    #[test]
    fn documents_have_the_top_level_records_in_order_and_skip_empty_locus_results() {
        let sample = SampleParameters {
            id: "sample".to_string(),
            sex: Sex::Male,
        };
        let run = RunMetadata {
            analysis_mode: AnalysisMode::Seeking,
            genotyping_approach: GenotypingApproach::OnlyFull,
            thread_count: 2,
            typical_read_length: 150,
            motif_composition_enabled: false,
            command_line: "ExpansionHunter --reads x",
            started_epoch: current_epoch_seconds(),
            genotype_quality_model: None,
        };
        let catalog: RegionCatalog = vec![Arc::new(snv_and_str_locus(None))];
        let skipped_loci = SkippedLoci::from([
            ("A".to_string(), "contig_not_in_reads_file"),
            ("Z".to_string(), "too_close_to_contig_end"),
        ]);
        let mut document = String::new();
        write_json(
            &mut document,
            &sample,
            &run,
            &contig_info(),
            &catalog,
            &[snv_and_str_findings()],
            &skipped_loci,
            false,
            true,
        )
        .unwrap();
        assert!(document.starts_with(
            "{\n  \"SampleParameters\": {\n    \"SampleId\": \"sample\",\n    \"Sex\": \"Male\"\n  },\n  \
             \"RunInfo\": {\n    \"AnalysisMode\": \"seeking\",\n    \"CommandLine\": \"ExpansionHunter --reads x\",\n"
        ));
        assert!(!document.contains("GenotypingApproach"));
        assert!(document.contains(
            "  },\n  \"LocusResults\": {\n    \"A\": {\n      \"LocusId\": \"A\",\n      \
             \"LocusSkippedReason\": \"contig_not_in_reads_file\"\n    },\n    \
             \"SNV_AND_STR\": {\n      \"AlleleCount\": 2,\n"
        ));
        assert!(document.contains(
            "    \"Z\": {\n      \"LocusId\": \"Z\",\n      \
             \"LocusSkippedReason\": \"too_close_to_contig_end\"\n    }\n  },\n"
        ));
        assert!(document.contains("\n    }\n  },\n  \"RunStats\": {\n    \"Completed\": "));
        assert!(document.ends_with("\n  }\n}\n"));
        let parsed: Value = serde_json::from_str(&document).unwrap();
        assert_eq!(parsed["RunInfo"]["Version"], VERSION_NUMBER);
        assert_eq!(parsed["RunInfo"]["Commit"], COMMIT_SHA);
        assert_eq!(parsed["RunInfo"]["ReadLength"], 150);
        assert!(!document.contains("MotifCompositionEnabled"));
        let run_info = build_run_info_record(&RunMetadata {
            motif_composition_enabled: true,
            ..run
        });
        assert_eq!(run_info["MotifCompositionEnabled"], true);
        assert_eq!(
            parsed["LocusResults"]["SNV_AND_STR"],
            build_locus_record(
                &contig_info(),
                &catalog[0],
                &snv_and_str_findings(),
                false,
                true,
                None
            )
            .unwrap()
        );

        let mut document = String::new();
        write_json(
            &mut document,
            &sample,
            &run,
            &contig_info(),
            &Vec::new(),
            &[],
            &SkippedLoci::new(),
            false,
            true,
        )
        .unwrap();
        assert!(!document.contains("LocusResults"));
        assert!(document.contains("  },\n  \"RunStats\": {"));
    }

    fn quality_metrics(allele_number: i32, allele_size: i32, depth: f64) -> AlleleMetrics {
        AlleleMetrics {
            allele_number,
            allele_size,
            depth,
            ..AlleleMetrics::default()
        }
    }

    /// The Haplotypes of a record, each with the Depth as the only quality metric
    fn haplotypes_of(mut record: Value) -> Value {
        fn remove_other_metrics(value: &mut Value) {
            if let Value::Object(fields) = value {
                for name in [
                    "HighQualityUnambiguousReads",
                    "LeftFlankNormalizedDepth",
                    "MeanDeletedBasesWithinRepeats",
                    "MeanInsertedBasesWithinRepeats",
                    "QD",
                    "RightFlankNormalizedDepth",
                    "StrandBiasBinomialPhred",
                ] {
                    assert_eq!(fields.remove(name).is_some(), fields.contains_key("Depth"));
                }
                if let Some(Value::Object(repeats)) = fields.get_mut("Repeats") {
                    repeats.values_mut().for_each(remove_other_metrics);
                }
            }
        }
        let haplotypes = record["Haplotypes"].as_array_mut().unwrap();
        haplotypes.iter_mut().for_each(remove_other_metrics);
        record["Haplotypes"].take()
    }

    /// The record of the SNV_AND_STR locus with changed findings of its repeat
    fn snv_and_str_record(
        write_consensus_sequences: bool,
        change: impl Fn(&mut RepeatFindings),
    ) -> Value {
        snv_and_str_record_with_flanking_variants(write_consensus_sequences, change, None)
    }

    fn snv_and_str_record_with_flanking_variants(
        write_consensus_sequences: bool,
        change: impl Fn(&mut RepeatFindings),
        flanking_variants: Option<Vec<AlleleFlankingVariants>>,
    ) -> Value {
        let mut findings = snv_and_str_findings();
        findings.flanking_variants = flanking_variants;
        change(
            findings
                .findings_for_each_variant
                .get_mut("SNV_AND_STR_chr1:2005-2008")
                .and_then(VariantFindings::as_repeat_mut)
                .unwrap(),
        );
        build_locus_record(
            &contig_info(),
            &snv_and_str_locus(None),
            &findings,
            false,
            write_consensus_sequences,
            None,
        )
        .unwrap()
    }

    fn segment(
        lps: Option<i32>,
        lowest_lps: i32,
        highest_lps: i32,
    ) -> crate::locus::longest_pure_segments::AlleleLongestPureSegment {
        crate::locus::longest_pure_segments::AlleleLongestPureSegment {
            lps,
            lowest_lps,
            highest_lps,
        }
    }

    #[test]
    fn the_haplotypes_of_a_heterozygous_repeat_are_in_the_order_of_the_genotype() {
        let record = snv_and_str_record(true, |findings| {
            findings.allele_quality_metrics = Some(vec![
                quality_metrics(1, 2, 20.5),
                quality_metrics(2, 10, 9.0),
            ]);
            findings.consensus_sequences = vec!["CAGCAG".into(), "CAGCAA".into()];
            findings.consensus_read_support = vec!["999999".into(), "332211".into()];
            findings.longest_pure_segments = vec![
                MotifLongestPureSegments {
                    motif: "CAG".to_string(),
                    alleles: vec![segment(Some(2), 2, 2), segment(None, 0, 10)],
                },
                MotifLongestPureSegments {
                    motif: "CAA".to_string(),
                    alleles: vec![segment(Some(0), 0, 0), segment(Some(3), 1, 4)],
                },
            ];
            // No read was assigned to the long allele
            findings.motif_composition = Some(MotifComposition {
                motifs: vec!["CAG".to_string(), "CAA".to_string()],
                locus: MotifCompositionCounts {
                    motifs: [(1, (56, 6)), (2, (1, 1))].into(),
                    motif_pairs: [((1, 1), (50, 6)), ((1, 2), (1, 1))].into(),
                    ..MotifCompositionCounts::default()
                },
                has_allele_blocks: true,
                allele1: MotifCompositionCounts {
                    motifs: [(1, (50, 5))].into(),
                    motif_pairs: [((1, 1), (45, 5))].into(),
                    ..MotifCompositionCounts::default()
                },
                allele2: MotifCompositionCounts::default(),
            });
        });
        assert_eq!(
            record["MotifsInAllReads"],
            json!({"1:CAG": {"count": 56, "reads": 6}, "2:CAA": {"count": 1, "reads": 1}})
        );
        assert_eq!(
            record["MotifPairsInAllReads"],
            json!({"[1][1]": {"count": 50, "reads": 6}, "[1][2]": {"count": 1, "reads": 1}})
        );
        assert_eq!(
            haplotypes_of(record),
            json!([
                {
                    "AlleleSize": 2,
                    "ConsensusSequence": "CAGCAG",
                    "ConsensusSequenceReadSupport": "999999",
                    "Depth": 20.5,
                    "LPS": {"CAA": 0, "CAG": 2},
                    "LPSRange": {"CAA": "0-0", "CAG": "2-2"},
                    "MotifPairs": {"[1][1]": {"count": 45, "reads": 5}},
                    "Motifs": {"1:CAG": {"count": 50, "reads": 5}},
                },
                {
                    "AlleleSize": 10,
                    "ConsensusSequence": "CAGCAA",
                    "ConsensusSequenceReadSupport": "332211",
                    "Depth": 9.0,
                    "LPS": {"CAA": 3, "CAG": null},
                    "LPSRange": {"CAA": "1-4", "CAG": "0-10"},
                    "MotifPairs": {},
                    "Motifs": {},
                },
            ])
        );
    }

    #[test]
    fn a_homozygous_repeat_has_one_haplotype_unless_its_consensus_sequences_differ() {
        let haplotypes = |second_sequence: &str, write_consensus_sequences| {
            haplotypes_of(snv_and_str_record(write_consensus_sequences, |findings| {
                let mut genotype = RepeatGenotype::new(3, &[3, 3]).unwrap();
                genotype.set_short_allele_size_in_units_ci(2, 3);
                genotype.set_long_allele_size_in_units_ci(3, 5);
                findings.genotype = Some(genotype);
                findings.allele_quality_metrics = Some(vec![quality_metrics(1, 3, 30.0)]);
                findings.consensus_sequences = vec!["CAGCAGCAG".into(), second_sequence.into()];
                findings.consensus_read_support = vec!["999999999".into(); 2];
                // As the confidence intervals of the alleles differ, so can their longest pure segments
                findings.longest_pure_segments = vec![MotifLongestPureSegments {
                    motif: "CAG".to_string(),
                    alleles: vec![segment(Some(3), 2, 3), segment(Some(4), 3, 5)],
                }];
            }))
        };
        assert_eq!(
            haplotypes("CAGCAGCAG", true),
            json!([{
                "AlleleSize": 3,
                "ConsensusSequence": "CAGCAGCAG",
                "ConsensusSequenceReadSupport": "999999999",
                "Depth": 30.0,
                "LPS": {"CAG": 4},
                "LPSRange": {"CAG": "2-5"},
            }])
        );
        // The metrics cover both alleles, so they are written once
        let mut two_haplotypes = json!([
            {
                "AlleleSize": 3,
                "ConsensusSequence": "CAGCAGCAG",
                "ConsensusSequenceReadSupport": "999999999",
                "Depth": 30.0,
                "LPS": {"CAG": 3},
                "LPSRange": {"CAG": "2-3"},
            },
            {
                "AlleleSize": 3,
                "ConsensusSequence": "CAGCAACAG",
                "ConsensusSequenceReadSupport": "999999999",
                "LPS": {"CAG": 4},
                "LPSRange": {"CAG": "3-5"},
            },
        ]);
        assert_eq!(haplotypes("CAGCAACAG", true), two_haplotypes);
        // Leaving out the consensus sequences changes nothing else
        for haplotype in two_haplotypes.as_array_mut().unwrap() {
            let fields = haplotype.as_object_mut().unwrap();
            fields.remove("ConsensusSequence");
            fields.remove("ConsensusSequenceReadSupport");
        }
        assert_eq!(haplotypes("CAGCAACAG", false), two_haplotypes);
    }

    #[test]
    fn haploid_genotypes_have_one_allele() {
        let mut genotype = RepeatGenotype::new(3, &[7]).unwrap();
        genotype.set_short_allele_size_in_units_ci(6, 8);
        assert_eq!(encode_genotype(&genotype), "7");
        assert_eq!(genotype.to_string(), "6-8");
    }

    #[test]
    fn repeat_allele_phasing_is_written_only_when_there_are_several_pairings() {
        let mut phasing = RepeatAllelePhasing {
            number_of_possible_pairings: 1,
            fragments_supporting_chosen_pairing_over_next_best: 3,
            fragments_supporting_next_best_pairing_over_chosen: 1,
            ..RepeatAllelePhasing::default()
        };
        assert_eq!(encode_repeat_allele_phasing(&phasing), None);
        phasing.number_of_possible_pairings = 2;
        assert_eq!(
            encode_repeat_allele_phasing(&phasing),
            Some(json!({
                "FragmentsSupportingChosenPairingOverNextBest": 3,
                "FragmentsSupportingNextBestPairingOverChosen": 1,
            }))
        );
    }

    #[test]
    fn the_haplotypes_of_a_locus_with_several_repeats_have_the_allele_of_each_repeat() {
        let mut locus_spec = LocusSpecification::new(
            "HTT".to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, 994, 3014)],
            region_graph("ATTCGA(CAG)*ATG(CCG)*ATGTCG"),
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            Vec::new(),
            None,
            Vec::new(),
        );
        for (variant_id, start, node) in [("CAG", 2000, 1), ("CCG", 2009, 3)] {
            locus_spec
                .add_variant_specification(
                    variant_id.to_string(),
                    VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
                    GenomicRegion::new(0, start, start + 6),
                    vec![node],
                    None,
                    1.0,
                )
                .unwrap();
        }
        let (flanking_variants, flanking_variant_fields) = flanking_variants_and_fields();
        // The CAG and CCG sizes on each haplotype, and their consensus sequences
        let haplotypes = |sizes: [[i32; 2]; 2],
                          consensus_sequences: [&str; 2],
                          has_flanking_variants: bool| {
            let mut findings = LocusFindings::new(LocusStats::default());
            for (repeat, variant_id) in ["CAG", "CCG"].into_iter().enumerate() {
                let mut alleles = sizes.map(|haplotype| haplotype[repeat]).to_vec();
                alleles.sort_unstable();
                let mut repeat_findings = RepeatFindings::new(
                    CountTable::new(),
                    CountTable::new(),
                    CountTable::new(),
                    AlleleCount::Two,
                    Some(RepeatGenotype::new(3, &alleles).unwrap()),
                    GenotypeFilter::Pass,
                );
                alleles.dedup();
                repeat_findings.allele_quality_metrics = Some(
                    (1..)
                        .zip(alleles)
                        .map(|(number, size)| quality_metrics(number, size, f64::from(size) / 2.0))
                        .collect(),
                );
                findings.findings_for_each_variant.insert(
                    variant_id.to_string(),
                    VariantFindings::Repeat(Box::new(repeat_findings)),
                );
            }
            findings.repeat_allele_phasing = Some(RepeatAllelePhasing {
                repeat_size_by_variant_id_on_each_haplotype: sizes
                    .map(|[cag, ccg]| {
                        BTreeMap::from([("CAG".to_string(), cag), ("CCG".to_string(), ccg)])
                    })
                    .to_vec(),
                ..RepeatAllelePhasing::default()
            });
            findings.haplotype_consensus_sequences = consensus_sequences.map(String::from).to_vec();
            findings.haplotype_consensus_read_support = vec!["99".into(), "11".into()];
            findings.flanking_variants = has_flanking_variants.then(|| flanking_variants.clone());
            let record =
                build_locus_record(&contig_info(), &locus_spec, &findings, false, true, None)
                    .unwrap();
            haplotypes_of(record)
        };
        let haplotype = |repeats: Value, sequence: &str, read_support: &str| {
            json!({
                "ConsensusSequence": sequence,
                "ConsensusSequenceReadSupport": read_support,
                "Repeats": repeats,
            })
        };

        // The first haplotype can have the longer CCG allele
        let mut expected = json!([
            haplotype(
                json!({"CAG": {"AlleleSize": 17, "Depth": 8.5}, "CCG": {"AlleleSize": 12, "Depth": 6.0}}),
                "CA",
                "99"
            ),
            haplotype(
                json!({"CAG": {"AlleleSize": 19, "Depth": 9.5}, "CCG": {"AlleleSize": 9, "Depth": 4.5}}),
                "GC",
                "11"
            ),
        ]);
        assert_eq!(
            haplotypes([[17, 12], [19, 9]], ["CA", "GC"], false),
            expected
        );
        for (haplotype, fields) in expected
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .zip(flanking_variant_fields)
        {
            for (field, value) in fields.as_object().unwrap() {
                haplotype[field] = value.clone();
            }
        }
        assert_eq!(
            haplotypes([[17, 12], [19, 9]], ["CA", "GC"], true),
            expected
        );
        // The metrics of a homozygous repeat, which cover both haplotypes, are written once
        assert_eq!(
            haplotypes([[17, 7], [19, 7]], ["CA", "GC"], false),
            json!([
                haplotype(
                    json!({"CAG": {"AlleleSize": 17, "Depth": 8.5}, "CCG": {"AlleleSize": 7, "Depth": 3.5}}),
                    "CA",
                    "99"
                ),
                haplotype(
                    json!({"CAG": {"AlleleSize": 19, "Depth": 9.5}, "CCG": {"AlleleSize": 7}}),
                    "GC",
                    "11"
                ),
            ])
        );
        // One haplotype if every repeat is homozygous, unless the consensus sequences differ
        let homozygous = json!({"CAG": {"AlleleSize": 17, "Depth": 8.5}, "CCG": {"AlleleSize": 7, "Depth": 3.5}});
        assert_eq!(
            haplotypes([[17, 7], [17, 7]], ["CA", "CA"], false),
            json!([haplotype(homozygous.clone(), "CA", "99")])
        );
        assert_eq!(
            haplotypes([[17, 7], [17, 7]], ["CA", "GC"], false),
            json!([
                haplotype(homozygous, "CA", "99"),
                haplotype(
                    json!({"CAG": {"AlleleSize": 17}, "CCG": {"AlleleSize": 7}}),
                    "GC",
                    "11"
                ),
            ])
        );
    }

    /// The flanking variants of two haplotypes and the fields they give in the output
    fn flanking_variants_and_fields() -> (Vec<AlleleFlankingVariants>, [Value; 2]) {
        let haplotype = |region, first_counts: [i32; 3], second_counts: [i32; 3]| {
            let variants = [("A", first_counts), ("ACC", second_counts)]
                .into_iter()
                .map(|(alt_allele, [ref_reads, alt_reads, other_reads])| {
                    FlankingVariantReadCounts {
                        variant: FlankingVariant {
                            position: 1990,
                            ref_allele: "AC".to_string(),
                            alt_allele: alt_allele.to_string(),
                        },
                        ref_reads,
                        alt_reads,
                        other_reads,
                    }
                })
                .collect();
            AlleleFlankingVariants {
                haplotype_region: region,
                variants,
            }
        };
        (
            vec![
                haplotype(
                    Some(GenomicRegion::new(0, 1950, 2060)),
                    [10, 0, 1],
                    [10, 1, 0],
                ),
                haplotype(None, [0, 5, 3], [0, 3, 5]),
            ],
            [
                json!({
                    "FlankingVariants": {"chr1:1991-AC-A": "10,0,1", "chr1:1991-AC-ACC": "10,1,0"},
                    "FlankingVariantsRegion": "chr1:1950-2060",
                }),
                json!({
                    "FlankingVariants": {"chr1:1991-AC-A": "0,5,3", "chr1:1991-AC-ACC": "0,3,5"},
                    "FlankingVariantsRegion": null,
                }),
            ],
        )
    }

    #[test]
    fn flanking_variants_are_written_for_each_haplotype() {
        let (mut flanking_variants, [mut first, mut second]) = flanking_variants_and_fields();
        first["AlleleSize"] = 2.into();
        second["AlleleSize"] = 10.into();
        let record = snv_and_str_record_with_flanking_variants(
            true,
            |_| {},
            Some(flanking_variants.clone()),
        );
        assert_eq!(record["Haplotypes"], json!([first, second]));

        // Those of a homozygous repeat cover both alleles, so they are only in the first of two haplotypes
        flanking_variants.truncate(1);
        let record = snv_and_str_record_with_flanking_variants(
            true,
            |findings| {
                findings.genotype = Some(RepeatGenotype::new(3, &[2, 2]).unwrap());
                findings.consensus_sequences = vec!["CAGCAG".into(), "CAGCAA".into()];
                findings.consensus_read_support = vec!["999999".into(), "332211".into()];
            },
            Some(flanking_variants),
        );
        first["ConsensusSequence"] = "CAGCAG".into();
        first["ConsensusSequenceReadSupport"] = "999999".into();
        let second = json!({
            "AlleleSize": 2,
            "ConsensusSequence": "CAGCAA",
            "ConsensusSequenceReadSupport": "332211",
        });
        assert_eq!(record["Haplotypes"], json!([first, second]));
    }
}
