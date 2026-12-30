//! Finds samples with candidate pathogenic expansions at the RFC1 locus in ExpansionHunter output JSONs. `help.txt`, which
//! --help prints, describes the inputs and the rules.

mod calls;
mod motifs;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicUsize, Ordering};

use clap::Parser;
use serde_json::value::RawValue;

use crate::cli::{
    check_output_path, find_input_files, output_would_overwrite_an_input, read_ids_to_exclude,
    usage_error,
};
use crate::counts::{count_with_noun, with_commas};
use crate::files::{base_name, map_in_threads, strip_suffix, JSON_SUFFIXES};
use crate::json::{Header, Loci};
use crate::value::Value;
use crate::{failed, failed_at, Result};
use calls::{
    evaluate, Evaluation, Fields, Section, AAAGG_PATHOGENIC_MIN_REPEAT_UNITS, UNAVAILABLE,
};

/// Illumina's standard RFC1 repeat region on hg38/GRCh38, hg19/GRCh37 and CHM13 v2.0, with and without "chr". The same
/// regions as in `ehunter`, whose RFC1 motif analysis runs at them.
const STANDARD_RFC1_REFERENCE_REGIONS: [&str; 6] = [
    "chr4:39348424-39348479",
    "4:39348424-39348479",
    "chr4:39350044-39350099",
    "4:39350044-39350099",
    "chr4:39318077-39318132",
    "4:39318077-39318132",
];
const STANDARD_RFC1_REPEAT_UNIT: &str = "AARRG";

#[derive(Parser)]
#[command(name = "check_for_pathogenic_RFC1_expansions", version, about = include_str!("help.txt"), infer_long_args = true, allow_negative_numbers = true)]
struct Args {
    /// Output JSON file (a local path). Default: RFC1_pathogenic_expansions.<N>_samples.json in the current directory, N
    /// being the number of inputs
    #[arg(short, long)]
    output_path: Option<String>,
    /// Number of threads. Each reads one input at a time
    #[arg(short, long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..))]
    threads: u32,
    /// A file listing more input paths, one per line (local or gs:// paths)
    #[arg(long)]
    input_paths_file: Option<String>,
    /// A file of samples to skip: a TSV whose header has a SampleId column, or one SampleId per line. Every input with a
    /// listed SampleId is skipped
    #[arg(long)]
    samples_to_exclude: Option<String>,
    /// Show how many inputs have been checked
    #[arg(long)]
    show_progress_bar: bool,
    /// Do not fall back to RFC1MotifAnalysis / consensus sequences when motif composition is absent (outside
    /// --output-motif-composition loci-with-non-ref-motifs mode)
    #[arg(long)]
    require_motif_composition: bool,
    #[command(flatten)]
    thresholds: Thresholds,
    /// ExpansionHunter output JSON files (.json, .json.gz, .json.bgz), local or gs:// paths
    input_paths: Vec<String>,
}

#[derive(clap::Args)]
struct Thresholds {
    /// Minimum allele size in repeat units that counts as expanded. Default: a fifth of the read length
    #[arg(long, value_name = "UNITS", value_parser = clap::value_parser!(i64).range(1..))]
    min_expanded_allele_size: Option<i64>,
    /// If one allele is expanded and total spanning reads are at most this value (without strong short-allele reference
    /// support), both alleles count as expanded
    #[arg(long, value_name = "READS", default_value_t = 1)]
    max_spanning_reads_for_biallelic_expansion: i64,
    /// Minimum distinct reads supporting a non-reference motif for it to count as well-supported
    #[arg(long, value_name = "READS", default_value_t = 3, value_parser = clap::value_parser!(i64).range(1..))]
    min_non_ref_reads: i64,
    /// Minimum non-reference repeat unit count divided by locus coverage. Calls whose non-reference motifs are under
    /// --min-motif-share of the motif counts need at least this many non-reference units per unit of coverage;
    /// predominantly non-reference calls below it get a low-depth warning
    #[arg(long, value_name = "UNITS", default_value_t = 1.5)]
    min_non_ref_units_per_coverage: f64,
    /// Minimum consecutive non-reference motif pairs in MotifPairs, filtering out isolated 1-unit point interruptions
    #[arg(long, value_name = "PAIRS", default_value_t = 3)]
    min_non_ref_tandem_pairs: i64,
    /// Minimum share of motif counts on the expanded allele (or locus when both alleles are expanded) that must be
    /// non-reference for a carrier call
    #[arg(long, value_name = "SHARE", default_value_t = 0.1)]
    min_non_ref_share_for_carrier: f64,
    /// Minimum non-AARRG motif units divided by coverage to rescue an expansion when ExpansionHunter's genotype is short,
    /// e.g. for ACAGG or CAGGG
    #[arg(long, value_name = "UNITS", default_value_t = 2.0)]
    min_non_aarrg_units_per_coverage_for_rescue: f64,
    /// Minimum non-reference motif units divided by coverage (together with long mean units/read) to rescue an under-sized
    /// AARRG-matching expansion when genotype is short
    #[arg(long, value_name = "UNITS", default_value_t = 6.0)]
    min_short_genotype_general_rescue_units_per_coverage: f64,
    /// Minimum share of motif counts. When both alleles are expanded, it is the share of all locus motif counts that
    /// pathogenic motifs need for a candidate diagnosis, and that non-reference motifs need for a biallelic uncertain
    /// expansion. For a carrier's expanded allele, it is the share of that allele's non-reference motif counts (reference
    /// AAAAG units are not counted) that pathogenic motifs need for a purely pathogenic label, so an allele whose units are
    /// mostly AAAAG can still be labeled pathogenic
    #[arg(long, value_name = "SHARE", default_value_t = 0.8)]
    min_motif_share: f64,
    /// Minimum share of motif counts for a secondary pathogenic motif in a mixed or compound heterozygous expansion
    #[arg(long, value_name = "SHARE", default_value_t = 0.15)]
    min_secondary_motif_share: f64,
    /// Maximum fraction of adjacent motif pairs involving non-reference motifs that transition to/from the reference motif
    /// for the non-reference stretch to be inferred as a separate allele
    #[arg(long, value_name = "FRACTION", default_value_t = 0.25)]
    max_mixed_motif_pair_fraction: f64,
}

impl Thresholds {
    fn check(&self) -> Result<()> {
        if !(self.min_motif_share > 0.0 && self.min_motif_share <= 1.0) {
            return usage_error("--min-motif-share must be in (0, 1]");
        }
        if !(0.0..=self.min_motif_share).contains(&self.min_secondary_motif_share) {
            return usage_error("--min-secondary-motif-share must be in [0, --min-motif-share]");
        }
        if !(0.0..=1.0).contains(&self.min_non_ref_share_for_carrier) {
            return usage_error("--min-non-ref-share-for-carrier must be in [0, 1]");
        }
        if !(0.0..=1.0).contains(&self.max_mixed_motif_pair_fraction) {
            return usage_error("--max-mixed-motif-pair-fraction must be in [0, 1]");
        }
        // The output lists the thresholds, and JSON has no infinity or NaN
        if ![
            self.min_non_ref_units_per_coverage,
            self.min_non_aarrg_units_per_coverage_for_rescue,
            self.min_short_genotype_general_rescue_units_per_coverage,
        ]
        .iter()
        .all(|threshold| threshold.is_finite())
        {
            return usage_error("The units per coverage thresholds must be finite numbers");
        }
        Ok(())
    }

    /// The Thresholds of the output.
    fn output(&self, require_motif_composition: bool) -> Value {
        [
            (
                "min_expanded_allele_size",
                self.min_expanded_allele_size.into(),
            ),
            (
                "max_spanning_reads_for_biallelic_expansion",
                self.max_spanning_reads_for_biallelic_expansion.into(),
            ),
            ("min_non_ref_reads", self.min_non_ref_reads.into()),
            (
                "min_non_ref_units_per_coverage",
                self.min_non_ref_units_per_coverage.into(),
            ),
            (
                "min_non_ref_tandem_pairs",
                self.min_non_ref_tandem_pairs.into(),
            ),
            (
                "min_non_ref_share_for_carrier",
                self.min_non_ref_share_for_carrier.into(),
            ),
            (
                "min_non_aarrg_units_per_coverage_for_rescue",
                self.min_non_aarrg_units_per_coverage_for_rescue.into(),
            ),
            (
                "min_short_genotype_general_rescue_units_per_coverage",
                self.min_short_genotype_general_rescue_units_per_coverage
                    .into(),
            ),
            ("min_motif_share", self.min_motif_share.into()),
            (
                "min_secondary_motif_share",
                self.min_secondary_motif_share.into(),
            ),
            (
                "max_mixed_motif_pair_fraction",
                self.max_mixed_motif_pair_fraction.into(),
            ),
            (
                "require_motif_composition",
                require_motif_composition.into(),
            ),
        ]
        .into()
    }
}

/// The RFC1 locus of a JSON.
struct Rfc1Locus {
    locus_id: String,
    locus: Value,
    repeat: Value,
}

/// Returns the first repeat of a JSON with the standard RFC1 locus definition, or the reason why there is none.
///
/// The JSON is read up to that repeat. Loci are parsed only if they can be the RFC1 locus.
fn find_rfc1_locus(path: &str) -> Result<std::result::Result<Rfc1Locus, String>> {
    let mut reason = None;
    let mut loci = Loci::<Box<RawValue>>::open(path)?;
    while let Some((locus_id, record)) = loci.next_locus()? {
        let is_named_rfc1 = locus_id.to_uppercase().contains("RFC1");
        if !is_named_rfc1 && !record.get().contains(STANDARD_RFC1_REPEAT_UNIT) {
            continue;
        }
        let locus: Value = serde_json::from_str(record.get()).map_err(failed_at(path))?;
        if let Some(skip_reason) = locus.get("LocusSkippedReason").as_str() {
            if is_named_rfc1 && reason.is_none() {
                reason = Some(format!(
                    "Locus {locus_id} was skipped by ExpansionHunter: {skip_reason}"
                ));
            }
            continue;
        }
        let is_standard_rfc1 = |repeat: &Value| {
            repeat.get("VariantType").as_str() == Some("Repeat")
                && repeat.get("RepeatUnit").as_str() == Some(STANDARD_RFC1_REPEAT_UNIT)
                && repeat
                    .get("ReferenceRegion")
                    .as_str()
                    .is_some_and(|region| STANDARD_RFC1_REFERENCE_REGIONS.contains(&region))
        };
        // The consensus sequences of a locus with several repeats cover all of them
        let repeat = match locus.get("Variants").members() {
            [(_, variant)] if is_standard_rfc1(variant) => variant.clone(),
            _ => continue,
        };
        return Ok(Ok(Rfc1Locus {
            locus_id,
            locus,
            repeat,
        }));
    }
    Ok(Err(reason.unwrap_or_else(|| {
        format!(
            "No locus with RepeatUnit {STANDARD_RFC1_REPEAT_UNIT} at the standard RFC1 reference region as its only repeat \
             (not in input catalog, or skipped)"
        )
    })))
}

/// An input's sample and what was found in it.
struct CheckedSample {
    sample_id: String,
    path: String,
    /// The output fields that say which sample it is.
    fields: Fields,
    evaluation: Evaluation,
}

/// Checks one input. Returns None if its sample is one to exclude.
fn check_json(
    path: &str,
    samples_to_exclude: &BTreeSet<String>,
    args: &Args,
) -> Result<Option<CheckedSample>> {
    let header = Header::read(path)?;
    if samples_to_exclude.contains(&header.sample_id) {
        return Ok(None);
    }
    let mut fields: Fields = vec![
        ("SampleId".to_string(), header.sample_id.as_str().into()),
        ("Sex".to_string(), header.sex.into()),
        ("InputPath".to_string(), path.into()),
    ];
    let evaluation = match find_rfc1_locus(path)? {
        Ok(rfc1) => {
            fields.extend([
                ("LocusId".to_string(), rfc1.locus_id.into()),
                (
                    "ReferenceRegion".to_string(),
                    rfc1.repeat.get("ReferenceRegion").clone(),
                ),
            ]);
            evaluate(
                &rfc1.locus,
                &rfc1.repeat,
                &header.command_line,
                args.require_motif_composition,
                &args.thresholds,
            )
        }
        Err(reason) => without_record(reason),
    };
    Ok(Some(CheckedSample {
        sample_id: header.sample_id,
        path: path.to_string(),
        fields,
        evaluation,
    }))
}

fn without_record(reason: String) -> Evaluation {
    Evaluation::without_call(vec![
        ("EvaluationMethod".to_string(), UNAVAILABLE.into()),
        ("Reason".to_string(), reason.into()),
    ])
}

/// Returns the entries of a section of the output, sorted by whether they have a pathogenic motif (those that do come
/// first), whether that depends on AAAGG (those that don't come first), SampleId and path.
fn entries_of(samples: &[CheckedSample], section: Section) -> Vec<&CheckedSample> {
    let mut entries: Vec<&CheckedSample> = samples
        .iter()
        .filter(|sample| sample.evaluation.section == Some(section))
        .collect();
    entries.sort_by_key(|sample| {
        (
            !sample.evaluation.contains_pathogenic_motif,
            sample.evaluation.depends_on_aaagg,
            &sample.sample_id,
            &sample.path,
        )
    });
    entries
}

fn count_entries(entries: &[&CheckedSample], is_counted: impl Fn(&Evaluation) -> bool) -> usize {
    entries
        .iter()
        .filter(|sample| is_counted(&sample.evaluation))
        .count()
}

fn output_entries(entries: Vec<&CheckedSample>) -> Value {
    Value::List(
        entries
            .into_iter()
            .map(|sample| Value::Object([&sample.fields[..], &sample.evaluation.fields].concat()))
            .collect(),
    )
}

/// The STRchiveRFC1Annotations of the output.
fn strchive_annotations() -> Value {
    fn list(motifs: &[&str]) -> Value {
        motifs.to_vec().into()
    }
    [
        (
            "Source",
            "https://github.com/dashnowlab/STRchive/blob/213b602/data/STRchive-loci.json".into(),
        ),
        ("LocusUrl", "https://strchive.org/loci/canvas_rfc1/".into()),
        ("LocusId", "CANVAS_RFC1".into()),
        ("Gene", "RFC1".into()),
        (
            "Disease",
            "Cerebellar ataxia, neuropathy, and vestibular areflexia syndrome (CANVAS)".into(),
        ),
        ("Inheritance", "AR".into()),
        (
            "ReferenceOrientationMotifs",
            [
                ("Reference", list(&[motifs::REFERENCE_MOTIF])),
                ("Pathogenic", list(&motifs::PATHOGENIC_MOTIFS)),
                ("Benign", list(&motifs::BENIGN_MOTIFS)),
                (
                    "UnknownSignificance",
                    list(&motifs::UNKNOWN_SIGNIFICANCE_MOTIFS),
                ),
            ]
            .into(),
        ),
        (
            "GeneOrientationMotifs",
            [
                (
                    "Pathogenic",
                    list(&motifs::PATHOGENIC_MOTIFS_GENE_ORIENTATION),
                ),
                ("Benign", list(&motifs::BENIGN_MOTIFS_GENE_ORIENTATION)),
                (
                    "UnknownSignificance",
                    list(&motifs::UNKNOWN_SIGNIFICANCE_MOTIFS_GENE_ORIENTATION),
                ),
            ]
            .into(),
        ),
        (
            "SizeRanges",
            [
                ("BenignMaxRepeatUnits", 11i64.into()),
                ("IntermediateRepeatUnitsRange", vec![11i64, 200].into()),
                ("PathogenicMinRepeatUnits", 400i64.into()),
                ("PathogenicMaxRepeatUnits", 2750i64.into()),
                (
                    "AAAGGPathogenicMinRepeatUnits",
                    AAAGG_PATHOGENIC_MIN_REPEAT_UNITS.into(),
                ),
            ]
            .into(),
        ),
        (
            "ShortReadSizingNote",
            "Short-read WGS cannot distinguish intermediate expansions (11-200 units) from full pathogenic expansions \
             (>=400 units; >=600 for AAAGG). Orthogonal confirmation (RP-PCR, Southern blot, long-read sequencing, or \
             optical genome mapping) is required for candidate diagnoses."
                .into(),
        ),
    ]
    .into()
}

pub fn main() -> Result<()> {
    let args = Args::parse();
    args.thresholds.check()?;
    let input_paths: Vec<String> = find_input_files(
        args.input_paths.clone(),
        args.input_paths_file.as_deref(),
        &JSON_SUFFIXES,
    )?
    .into_iter()
    .map(|file| file.path)
    .collect();
    let output_path = args.output_path.clone().unwrap_or_else(|| {
        format!(
            "RFC1_pathogenic_expansions.{}_samples.json",
            input_paths.len()
        )
    });
    check_output_path("--output-path", &output_path)?;
    if output_would_overwrite_an_input(&output_path, input_paths.iter().map(String::as_str)) {
        return failed(format!(
            "The output, {output_path}, would overwrite an input; pass a different -o"
        ));
    }
    let samples_to_exclude = match &args.samples_to_exclude {
        Some(path) => read_ids_to_exclude(path, "SampleId")?,
        None => BTreeSet::new(),
    };

    println!(
        "Checking the RFC1 locus in {}",
        count_with_noun(input_paths.len(), "ExpansionHunter JSON file")
    );
    let num_checked = AtomicUsize::new(0);
    let results = map_in_threads(&input_paths, args.threads as usize, |path| {
        let result = check_json(path, &samples_to_exclude, &args);
        if args.show_progress_bar {
            let num_checked = num_checked.fetch_add(1, Ordering::Relaxed) + 1;
            eprint!("\rChecked {} of {}", num_checked, input_paths.len());
        }
        Ok(result)
    })?;
    if args.show_progress_bar {
        eprintln!();
    }
    let mut samples = Vec::with_capacity(results.len());
    for (path, result) in input_paths.iter().zip(results) {
        match result {
            Ok(sample) => samples.extend(sample),
            // The sample is listed in SamplesWithoutRFC1Call, under its file name, instead of stopping the run
            Err(error) => {
                println!("ERROR: {error}");
                let sample_id = base_name(strip_suffix(path, &JSON_SUFFIXES)).to_string();
                if !samples_to_exclude.contains(&sample_id) {
                    samples.push(CheckedSample {
                        fields: vec![
                            ("SampleId".to_string(), sample_id.as_str().into()),
                            ("InputPath".to_string(), path.as_str().into()),
                        ],
                        sample_id,
                        path: path.clone(),
                        evaluation: without_record(format!("The file could not be read: {error}")),
                    });
                }
            }
        }
    }

    let mut inputs_by_sample_id: BTreeMap<&str, usize> = BTreeMap::new();
    for sample in &samples {
        *inputs_by_sample_id.entry(&sample.sample_id).or_default() += 1;
    }
    inputs_by_sample_id.retain(|_, num_inputs| *num_inputs > 1);
    if !inputs_by_sample_id.is_empty() {
        println!(
            "WARNING: {} SampleId(s) are in more than one input JSON, so tell their entries apart by InputPath: {}",
            with_commas(inputs_by_sample_id.len()),
            inputs_by_sample_id
                .into_keys()
                .collect::<Vec<_>>()
                .join(", ")
        );
    }

    let mut inputs_by_method: BTreeMap<&str, usize> = BTreeMap::new();
    for sample in &samples {
        *inputs_by_method
            .entry(sample.evaluation.method)
            .or_default() += 1;
    }
    let inputs_by_method = inputs_by_method
        .into_iter()
        .map(|(method, num_inputs)| (method.to_string(), num_inputs.into()))
        .collect();
    let candidate_diagnoses = entries_of(&samples, Section::CandidateDiagnoses);
    let biallelic_uncertain = entries_of(
        &samples,
        Section::BiallelicExpansionsOfUncertainSignificance,
    );
    let carriers = entries_of(&samples, Section::Carriers);
    let without_call = entries_of(&samples, Section::SamplesWithoutRfc1Call);
    let num_without_reportable_expansion = samples
        .iter()
        .filter(|sample| sample.evaluation.section.is_none())
        .count();
    let depends_on_aaagg = |evaluation: &Evaluation| evaluation.depends_on_aaagg;
    let has_pathogenic_motif = |evaluation: &Evaluation| evaluation.contains_pathogenic_motif;
    let num_candidate_diagnoses = candidate_diagnoses.len();
    let num_candidate_diagnoses_excluding_aaagg =
        num_candidate_diagnoses - count_entries(&candidate_diagnoses, depends_on_aaagg);
    let num_biallelic_uncertain = biallelic_uncertain.len();
    let num_biallelic_uncertain_with_pathogenic =
        count_entries(&biallelic_uncertain, has_pathogenic_motif);
    let num_carriers = carriers.len();
    let num_pathogenic_carriers = count_entries(&carriers, has_pathogenic_motif);
    let num_pathogenic_carriers_excluding_aaagg = count_entries(&carriers, |evaluation| {
        evaluation.contains_pathogenic_motif && !evaluation.depends_on_aaagg
    });
    let num_uncertain_carriers = num_carriers - num_pathogenic_carriers;
    let num_without_call = without_call.len();

    let first_paragraph = include_str!("help.txt")
        .split("\n\n")
        .next()
        .unwrap_or_default();
    let output: Value = [
        ("Description", first_paragraph.replace('\n', " ").into()),
        ("STRchiveRFC1Annotations", strchive_annotations()),
        (
            "Thresholds",
            args.thresholds.output(args.require_motif_composition),
        ),
        (
            "Summary",
            [
                ("NumSamplesChecked", samples.len().into()),
                (
                    "NumSamplesExcluded",
                    (input_paths.len() - samples.len()).into(),
                ),
                ("NumCandidateDiagnoses", num_candidate_diagnoses.into()),
                (
                    "NumCandidateDiagnosesExcludingAAAGGDependent",
                    num_candidate_diagnoses_excluding_aaagg.into(),
                ),
                (
                    "NumBiallelicExpansionsOfUncertainSignificance",
                    num_biallelic_uncertain.into(),
                ),
                (
                    "NumBiallelicExpansionsOfUncertainSignificanceWithPathogenicMotif",
                    num_biallelic_uncertain_with_pathogenic.into(),
                ),
                ("NumCarriers", num_carriers.into()),
                (
                    "NumCarriersWithPathogenicMotif",
                    num_pathogenic_carriers.into(),
                ),
                (
                    "NumCarriersWithPathogenicMotifExcludingAAAGGDependent",
                    num_pathogenic_carriers_excluding_aaagg.into(),
                ),
                (
                    "NumCarriersWithUncertainSignificanceMotif",
                    num_uncertain_carriers.into(),
                ),
                (
                    "NumSamplesWithoutReportableExpansion",
                    num_without_reportable_expansion.into(),
                ),
                ("NumSamplesWithoutRFC1Call", num_without_call.into()),
                ("EvaluationMethodCounts", Value::Object(inputs_by_method)),
            ]
            .into(),
        ),
        (
            Section::CandidateDiagnoses.name(),
            output_entries(candidate_diagnoses),
        ),
        (
            Section::BiallelicExpansionsOfUncertainSignificance.name(),
            output_entries(biallelic_uncertain),
        ),
        (Section::Carriers.name(), output_entries(carriers)),
        (
            Section::SamplesWithoutRfc1Call.name(),
            output_entries(without_call),
        ),
    ]
    .into();
    std::fs::write(&output_path, output.to_json() + "\n").map_err(failed_at(&output_path))?;

    println!(
        "{}: {} ({num_candidate_diagnoses_excluding_aaagg} excluding AAAGG-dependent)",
        Section::CandidateDiagnoses.name(),
        count_with_noun(num_candidate_diagnoses, "sample")
    );
    println!(
        "{}: {} ({num_biallelic_uncertain_with_pathogenic} containing pathogenic motif)",
        Section::BiallelicExpansionsOfUncertainSignificance.name(),
        count_with_noun(num_biallelic_uncertain, "sample")
    );
    println!(
        "{}: {} ({num_pathogenic_carriers} pathogenic [{num_pathogenic_carriers_excluding_aaagg} excluding \
         AAAGG-dependent], {num_uncertain_carriers} uncertain significance)",
        Section::Carriers.name(),
        count_with_noun(num_carriers, "sample")
    );
    println!(
        "Samples without a reportable expansion: {}",
        count_with_noun(num_without_reportable_expansion, "sample")
    );
    println!(
        "{}: {}",
        Section::SamplesWithoutRfc1Call.name(),
        count_with_noun(num_without_call, "sample")
    );
    println!("Wrote {output_path}");
    Ok(())
}
