//! Differential check of the genotype-quality features, annotator and JSON fields against the C++ oracle.
//!
//! Reads a case dump written by the C++ harness (`tests/compare_with_cpp/parity/gq/gq_harness.cpp`, modes `seeking`
//! and `random`) and prints, for every case, what the harness's `eval` mode prints: for each allele of the case's
//! quality metrics, the regime, the canonical feature vector, the model input vector and the embedded model's
//! prediction (bit patterns, NaN as "nan"), the same under the Quick regime for a full-genotyper call, and, if the
//! metrics are those of the genotype's alleles, the four genotype-quality fields the JSON writer writes for the variant
//! (or "absent").
//! `tests/compare_with_cpp/parity/gq/run_gq_parity.sh` compares the two outputs.
//!
//! Usage: `cargo run --release --example gq_parity -- <dump.txt>`

use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, BufWriter, Write as _};

use gqmodel::{GenotypeQualityModel, GenotypingRegime};
use serde_json::Value;

use ehunter::catalog::blueprint::decode_features_from_regex;
use ehunter::catalog::region_graph::make_region_graph;
use ehunter::core::common::{AlleleCount, ChromType, NumericInterval};
use ehunter::core::contig_info::ReferenceContigInfo;
use ehunter::core::count_table::CountTable;
use ehunter::core::genomic_region::GenomicRegion;
use ehunter::core::locus_stats::LocusStats;
use ehunter::core::params::GenotyperParameters;
use ehunter::genotype_quality::annotator::predict_allele;
use ehunter::genotype_quality::features::{
    allele_feature_inputs, assemble_features, genotyping_regime_of, LocusFeatureContext,
};
use ehunter::genotyping::repeat_genotype::RepeatGenotype;
use ehunter::locus::allele_quality_metrics::AlleleMetrics;
use ehunter::locus::locus_findings::LocusFindings;
use ehunter::locus::locus_specification::LocusSpecification;
use ehunter::locus::variant_findings::{GenotypeFilter, RepeatFindings, VariantFindings};
use ehunter::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};
use ehunter::output::json_format::{dump_json, format_float};
use ehunter::output::json_writer::build_locus_record;
use graphtools::test_support::{from_hex_bits, hex_bits};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn hex_or_nan(value: f64) -> String {
    if value.is_nan() {
        "nan".to_string()
    } else {
        hex_bits(value)
    }
}

fn decode_table(text: &str) -> Result<CountTable> {
    let mut entries = BTreeMap::new();
    if text != "-" {
        for item in text.split(',') {
            let (size, count) = item.split_once(':').ok_or("bad table entry")?;
            entries.insert(size.parse()?, count.parse()?);
        }
    }
    Ok(CountTable::from(entries))
}

fn encode_regime(regime: GenotypingRegime) -> &'static str {
    match regime {
        GenotypingRegime::Quick => "quick",
        GenotypingRegime::FullSpanning => "full_spanning",
        GenotypingRegime::FullNonspanning => "full_nonspanning",
    }
}

fn encode_vector(values: &[f64]) -> String {
    values
        .iter()
        .map(|&value| hex_or_nan(value))
        .collect::<Vec<_>>()
        .join(",")
}

/// The line of one allele's regime, canonical features, model input and prediction (`writePrediction` of the harness)
fn prediction_line(
    tag: &str,
    model: &GenotypeQualityModel,
    quick: bool,
    ctx: &LocusFeatureContext,
    allele_rank: i32,
    ci: NumericInterval,
    allele: &AlleleMetrics,
) -> String {
    let regime = genotyping_regime_of(quick, ctx.spanning_reads.count_of(allele.allele_size));
    let canonical = assemble_features(
        ctx,
        allele_rank,
        allele.allele_size,
        ci.start,
        ci.end,
        allele,
        regime,
    );
    let x: Vec<f64> = model
        .canonical_feature_indices(regime)
        .iter()
        .map(|&index| canonical[index])
        .collect();
    let prediction = predict_allele(
        model,
        quick,
        ctx,
        allele_rank,
        allele.allele_size,
        ci.start,
        ci.end,
        allele,
    );
    format!(
        "{tag}\t{}\t{}\tF={}\tX={}\tP={}\n",
        allele.allele_number,
        encode_regime(regime),
        encode_vector(&canonical),
        encode_vector(&x),
        encode_vector(&[
            prediction.length_correction_factor,
            prediction.p_ok,
            prediction.p_too_short,
            prediction.p_too_long
        ])
    )
}

/// Whether the metrics are those of the distinct alleles of the genotype, the shorter one first (`areMetricsOfGenotype`
/// of the harness)
fn are_metrics_of_genotype(alleles: &[AlleleMetrics], genotype: &RepeatGenotype) -> bool {
    let mut sizes = vec![genotype.short_allele_size_in_units()];
    if genotype.num_alleles() == 2 && !genotype.is_homozygous() {
        sizes.push(genotype.long_allele_size_in_units());
    }
    alleles
        .iter()
        .map(|allele| (allele.allele_number, allele.allele_size))
        .eq((1..).zip(sizes))
}

/// The four genotype-quality fields of each allele of the locus record's Haplotypes (`writeAlleleFields` of the
/// harness), numbers as nlohmann's `dump()` writes them
fn write_allele_fields(
    out: &mut impl std::io::Write,
    locus_id: &str,
    variant_id: &str,
    record: &Value,
) -> Result<()> {
    let Some(alleles) = record.get("Haplotypes") else {
        return Ok(());
    };
    for allele in alleles.as_array().ok_or("not a list")? {
        write!(
            out,
            "J\t{locus_id}\t{variant_id}\t{}",
            dump_json(&allele["AlleleSize"])
        )?;
        for key in [
            "PredictedLengthCorrectionFactor",
            "pOk",
            "pTooShort",
            "pTooLong",
        ] {
            match allele.get(key) {
                Some(value) => write!(
                    out,
                    "\t{key}={}",
                    format_float(value.as_f64().ok_or("not a number")?)
                )?,
                None => write!(out, "\t{key}=absent")?,
            }
        }
        writeln!(out)?;
    }
    Ok(())
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 2 {
        return Err("usage: gq_parity <dump.txt>".into());
    }
    let model = GenotypeQualityModel::load_embedded()?;
    let contig_info = ReferenceContigInfo::new(vec![("chr1".to_string(), 1_000_000_000)]);
    let mut lines = BufReader::new(std::fs::File::open(&args[1])?).lines();
    let mut out = BufWriter::new(std::io::stdout().lock());
    let mut line = lines.next().transpose()?;
    while let Some(case_line) = line {
        let f: Vec<&str> = case_line.split('\t').collect();
        if f[0] != "V" {
            return Err(format!("expected a V line: {case_line}").into());
        }
        let (locus_id, variant_id) = (f[1], f[2]);
        let quick = f[3] == "1";
        let motif = f[4];
        let (ref_start, ref_end): (i64, i64) = (f[5].parse()?, f[6].parse()?);
        let purity = from_hex_bits(f[7])?;
        let depth = from_hex_bits(f[8])?;
        let num_alleles: usize = f[9].parse()?;
        let mut field = 10;
        let mut genotype = None;
        if num_alleles > 0 {
            let mut sizes = Vec::new();
            let mut cis = Vec::new();
            for _ in 0..num_alleles {
                sizes.push(f[field].parse::<i32>()?);
                cis.push((f[field + 1].parse::<i32>()?, f[field + 2].parse::<i32>()?));
                field += 3;
            }
            let mut called = RepeatGenotype::new(motif.len() as i32, &sizes)?;
            called.set_short_allele_size_in_units_ci(cis[0].0, cis[0].1);
            called.set_long_allele_size_in_units_ci(cis[num_alleles - 1].0, cis[num_alleles - 1].1);
            genotype = Some(called);
        }
        let spanning = decode_table(f[field])?;
        let flanking = decode_table(f[field + 1])?;
        let inrepeat = decode_table(f[field + 2])?;
        let hq = decode_table(f[field + 3])?;
        let aqm_state: i32 = f[field + 4].parse()?;
        let num_aqm_alleles: usize = f[field + 5].parse()?;

        let mut metrics = Vec::new();
        for _ in 0..num_aqm_alleles {
            let allele_line = lines.next().ok_or("missing A line")??;
            let a: Vec<&str> = allele_line.split('\t').collect();
            metrics.push(AlleleMetrics {
                allele_number: a[1].parse()?,
                allele_size: a[2].parse()?,
                depth: from_hex_bits(a[3])?,
                qd: from_hex_bits(a[4])?,
                mean_inserted_bases_within_repeats: from_hex_bits(a[5])?,
                mean_deleted_bases_within_repeats: from_hex_bits(a[6])?,
                read_repeat_purity: from_hex_bits(a[7])?,
                strand_bias_binomial_phred: from_hex_bits(a[8])?,
                left_flank_normalized_depth: from_hex_bits(a[9])?,
                right_flank_normalized_depth: from_hex_bits(a[10])?,
                high_quality_unambiguous_reads: a[11].parse()?,
            });
        }
        line = lines.next().transpose()?;

        let mut findings = RepeatFindings::new(
            spanning,
            flanking,
            inrepeat,
            AlleleCount::Two,
            genotype,
            GenotypeFilter::Pass,
        );
        findings.counts_of_high_quality_unambiguous_reads = hq;
        findings.quick_genotype = quick;

        // The predictions, as the JSON writer computes them
        let coverage = (depth * 100.0).round() / 100.0;
        writeln!(out, "C\t{locus_id}\t{variant_id}")?;
        if let (Some(genotype), true) = (&findings.genotype, aqm_state == 2) {
            for allele in &metrics {
                let (allele_rank, ci, ctx) = allele_feature_inputs(
                    genotype,
                    &findings,
                    allele.allele_number,
                    purity,
                    coverage,
                    motif.len() as i32,
                    (ref_end - ref_start) as i32,
                );
                out.write_all(
                    prediction_line("R", &model, quick, &ctx, allele_rank, ci, allele).as_bytes(),
                )?;
                if !quick {
                    out.write_all(
                        prediction_line("Q", &model, true, &ctx, allele_rank, ci, allele)
                            .as_bytes(),
                    )?;
                }
            }
        }

        let are_metrics_of_genotype = findings
            .genotype
            .as_ref()
            .is_some_and(|genotype| are_metrics_of_genotype(&metrics, genotype));
        // The JSON record of the variant at a one-variant locus built from the case
        // State 1 (the C++ hasMetrics is false) is the same as having no metrics
        if aqm_state == 2 {
            findings.allele_quality_metrics = Some(metrics);
        }
        let flank = "ACGTTGCA";
        let graph = make_region_graph(
            &decode_features_from_regex(&format!("{flank}({motif})*{flank}"))?,
            locus_id,
        )?;
        let mut locus_spec = LocusSpecification::new(
            locus_id.to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, ref_start - 1000, ref_end + 1000)],
            graph,
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            Vec::new(),
            None,
            Vec::new(),
        );
        locus_spec.add_variant_specification(
            variant_id.to_string(),
            VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
            GenomicRegion::new(0, ref_start, ref_end),
            vec![1],
            None,
            purity,
        )?;
        let mut locus_findings =
            LocusFindings::new(LocusStats::new(AlleleCount::Two, 150, 300, depth));
        locus_findings.findings_for_each_variant.insert(
            variant_id.to_string(),
            VariantFindings::Repeat(Box::new(findings)),
        );
        let record = build_locus_record(
            &contig_info,
            &locus_spec,
            &locus_findings,
            false,
            true,
            Some(&model),
        )?;
        if are_metrics_of_genotype {
            write_allele_fields(&mut out, locus_id, variant_id, &record)?;
        }
    }
    out.flush()?;
    Ok(())
}
