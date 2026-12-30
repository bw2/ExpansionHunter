//! Combines ExpansionHunter output JSONs from many samples into one TSV with one row per repeat. `help.txt`, which --help
//! prints, describes the inputs, the options and the columns.

mod summary;

use std::cell::RefCell;
use std::collections::BTreeSet;
use std::ops::ControlFlow;
use std::sync::Arc;

use clap::Parser;

use crate::cli::{
    check_file_exists, check_output_path, check_samples_are_distinct, find_input_files,
    leave_out_samples, move_output, output_would_overwrite_an_input, read_ids_to_exclude,
    usage_error, InputFile,
};
use crate::counts::{count_with_noun, with_commas};
use crate::files::{
    base_name, check_files, has_suffix, is_gcs_path, strip_suffix, GzipWriter, Lines,
    TemporaryDirectory, JSON_SUFFIXES, OUTPUT_COMPRESSION_LEVEL,
};
use crate::json::{repeats_of_loci, Header};
use crate::left_out::{self, Catalog, LeftOut};
use crate::merge::{
    limit_threads, merge_shards, pass_on, split_into_shards, Merged, Progress, Receive,
};
use crate::order::{
    checking_that_keys_increase, in_genomic_order, DefinitionCounter, Key, Repeats, Table,
};
use crate::{failed, failed_at, Result};
use summary::{
    Columns, Count, LocusRecord, Summary, TsvTable, ALLELE_SEQUENCES_COLUMN,
    MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN,
};

const TSV_SUFFIXES: [&str; 3] = [".tsv", ".tsv.gz", ".tsv.bgz"];

#[derive(Parser)]
#[command(name = "generate_multisample_tsv", version, about = include_str!("help.txt"), infer_long_args = true)]
struct Args {
    /// Writes <prefix>.tsv.gz (a local path). Default: the input file name without its suffix for one input, otherwise
    /// combined.<N>_samples.<R>_rows in the current directory, N being the number of samples and R the number of rows
    /// written
    #[arg(short, long)]
    output_prefix: Option<String>,
    /// Write only the first N rows: the first N repeats in genomic order. Useful for testing
    #[arg(short = 'n', long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..))]
    max_rows_to_write: Option<u64>,
    /// Keep only the repeats of this LocusId (every repeat of a locus with several, such as HTT). Can be given more than
    /// once, or as a comma-separated list: -L HTT -L ATXN1, or -L HTT,ATXN1
    #[arg(short = 'L', long, value_name = "LOCUS_ID", value_delimiter = ',')]
    loci: Option<Vec<String>>,
    /// Number of threads. Each merges a share of the inputs, and their results are merged as they come
    #[arg(short, long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..))]
    threads: u32,
    /// Add the MaxOutlierSampleIds, OutlierSampleIds_AllAlleles, OutlierSampleIds_ShortAlleles and
    /// OutlierSampleIds_HemizygousAlleles columns
    #[arg(long)]
    add_outlier_sample_id_columns: bool,
    /// Number of samples with the largest alleles to list in each outlier column
    #[arg(long, default_value_t = 10)]
    n_outlier_sample_ids: u32,
    /// Leave out the MotifComposition and MotifPairs columns even if the inputs have motif composition
    #[arg(long)]
    skip_motif_composition_columns: bool,
    /// Add the MotifOccurrenceDistributions column: for each motif, the number of samples with each number of occurrences
    /// of it, such as "1:CAG:10x:23,11x:23|2:CAA:1x:40". TSV inputs with motif composition columns must have it too
    #[arg(long)]
    output_motif_occurrence_distributions: bool,
    /// Add the AlleleSequences column, from the inputs' consensus sequences. It is empty at loci with more than one
    /// repeat
    #[arg(long)]
    add_consensus_sequence_column: bool,
    /// Allow a SampleId to appear in more than one JSON input. Intended to be used when inputs contain data for
    /// non-overlapping sets of loci (such as per-chromosome runs of the same samples)
    #[arg(long)]
    allow_overlapping_samples: bool,
    /// A file of samples to leave out: a TSV whose header has a SampleId column, such as the samples_to_exclude.tsv that
    /// start_multisample_qc_dashboard.py exports, or one SampleId per line. Only JSON inputs can be left out
    #[arg(long)]
    samples_to_exclude: Option<String>,
    /// A file of loci to leave out of the output, all repeats of each: a TSV whose header has a LocusId column, such as
    /// the loci_to_exclude.tsv that start_multisample_qc_dashboard.py exports, or one LocusId per line. Loci are matched
    /// by LocusId only
    #[arg(long)]
    loci_to_exclude: Option<String>,
    /// The catalog that ExpansionHunter was run with (.json or .json.gz), to add the records that its --skip-hom-ref,
    /// --skip-missing-genotypes or --genotyping-approach only-quick option left out of JSON inputs. Without it, the
    /// samples run with them aren't counted at those repeats
    #[arg(long)]
    catalog: Option<String>,
    /// A file listing more input paths, one per line, for cohorts too large to list on the command line
    #[arg(long)]
    input_paths_file: Option<String>,
    /// Show how many repeats have been merged
    #[arg(long)]
    show_progress_bar: bool,
    /// ExpansionHunter output JSON files (.json, .json.gz, .json.bgz) and/or TSVs written by earlier runs (.tsv, .tsv.gz,
    /// .tsv.bgz), local or gs:// paths
    input_paths: Vec<String>,
}

struct JsonInput {
    file: InputFile,
    header: Header,
    left_out: LeftOut,
}

enum Input {
    Json(JsonInput),
    Tsv { file: InputFile, columns: Columns },
}

impl Input {
    fn file(&self) -> &InputFile {
        match self {
            Self::Json(JsonInput { file, .. }) | Self::Tsv { file, .. } => file,
        }
    }

    fn json(&self) -> Option<&JsonInput> {
        match self {
            Self::Json(json) => Some(json),
            Self::Tsv { .. } => None,
        }
    }

    fn has_motif_composition(&self) -> bool {
        match self {
            Self::Json(json) => json.header.has_motif_composition,
            Self::Tsv { columns, .. } => columns.motif_composition,
        }
    }

    /// Reads a JSON's header, or checks a TSV's columns.
    fn open(file: &InputFile, args: &Args) -> Result<Self> {
        let file = file.clone();
        if has_suffix(&file.path, &JSON_SUFFIXES) {
            let header = Header::read(&file.path)?;
            return Ok(Self::Json(JsonInput {
                file,
                left_out: LeftOut::new(&header.command_line),
                header,
            }));
        }
        let columns = check_tsv_columns(&file.path, args)?;
        Ok(Self::Tsv { file, columns })
    }
}

/// Checks that a TSV input has the columns of a TSV written by this tool, and those this run needs, and returns them.
fn check_tsv_columns(path: &str, args: &Args) -> Result<Columns> {
    let mut lines = Lines::open(path)?;
    let header = lines.next_line()?.unwrap_or_default().to_string();
    let Some(columns) = Columns::from_header(&header) else {
        return failed(format!(
            "{path} doesn't have the columns of a TSV written by this script: {}",
            header.replace('\t', ", ")
        ));
    };
    if args.output_motif_occurrence_distributions
        && columns.motif_composition
        && !columns.motif_occurrence_distributions
    {
        return failed(format!(
            "{path} has motif composition columns but no {MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN} column, so its samples' \
             numbers of motif occurrences are unknown. Remake it with --output-motif-occurrence-distributions."
        ));
    }
    if args.add_outlier_sample_id_columns {
        if !columns.outlier_sample_ids {
            return failed(format!(
                "{path} has no outlier sample ID columns. It was made without --add-outlier-sample-id-columns, so its \
                 outlier samples are unknown."
            ));
        }
        if let Some(row) = lines.next_line()? {
            let max_outlier_sample_ids_column = Columns::default().names().len();
            let limit: u32 = match row
                .split('\t')
                .nth(max_outlier_sample_ids_column)
                .map(str::parse)
            {
                Some(Ok(limit)) => limit,
                _ => {
                    return failed(format!(
                        "{path} has an invalid MaxOutlierSampleIds in its first row"
                    ))
                }
            };
            if limit < args.n_outlier_sample_ids {
                return failed(format!(
                    "{path} was made with --n-outlier-sample-ids {limit}, smaller than this run's {0}, so it left out \
                     samples this run would list. Remake it with --n-outlier-sample-ids {0} or more.",
                    args.n_outlier_sample_ids
                ));
            }
        }
    }
    Ok(columns)
}

/// What every merge needs to know about the run.
struct Settings {
    table: TsvTable,
    max_rows_to_write: Option<u64>,
    locus_ids_to_exclude: BTreeSet<String>,
    /// The LocusIds given with -L, or None to keep every locus.
    locus_ids_to_include: Option<BTreeSet<String>>,
    /// The catalog given with --catalog, without the loci that -L leaves out.
    catalog: Option<Catalog>,
}

impl Settings {
    fn includes(&self, locus_id: &str) -> bool {
        self.locus_ids_to_include
            .as_ref()
            .is_none_or(|included| included.contains(locus_id))
    }
}

/// What was seen in an input.
#[derive(Default)]
struct InputStats {
    tsv_rows: u64,
    /// The number of repeat records of a JSON that each count applies to, in the order in which they were first seen.
    counts: Vec<(Count, u64)>,
}

impl InputStats {
    fn add(&mut self, count: Count) {
        match self.counts.iter_mut().find(|(other, _)| *other == count) {
            Some((_, number)) => *number += 1,
            None => self.counts.push((count, 1)),
        }
    }

    fn get(&self, count: Count) -> u64 {
        self.counts
            .iter()
            .find(|(other, _)| *other == count)
            .map_or(0, |(_, number)| *number)
    }
}

/// The repeats of a JSON, in file order.
fn repeats_of_json<'a>(
    input: &'a JsonInput,
    settings: &'a Settings,
    stats: &'a RefCell<InputStats>,
) -> Result<impl Iterator<Item = Result<(Key, Summary)>> + 'a> {
    let sample_id: Arc<str> = input.header.sample_id.as_str().into();
    let repeats = repeats_of_loci(&input.file.path, move |locus_id, locus: LocusRecord| {
        if !settings.includes(locus_id) {
            return Ok(Vec::new());
        }
        settings.table.summarize_locus(locus_id, locus, &sample_id)
    })?;
    Ok(repeats.map(|repeat| {
        let summary::RepeatOfJson {
            key,
            summary,
            counts,
        } = repeat?;
        for count in counts {
            stats.borrow_mut().add(count);
        }
        Ok((key, summary))
    }))
}

/// The repeats of a TSV written by this tool.
fn repeats_of_tsv<'a>(
    path: &'a str,
    columns: Columns,
    settings: &'a Settings,
    stats: &'a RefCell<InputStats>,
) -> Result<impl Iterator<Item = Result<(Key, Summary)>> + 'a> {
    let mut lines = Lines::open(path)?;
    lines.next_line()?;
    let mut next_repeat = move || loop {
        let Some(line) = lines.next_line()? else {
            return Ok(None);
        };
        if settings.includes(line.split('\t').next().unwrap_or_default()) {
            stats.borrow_mut().tsv_rows += 1;
            let row = settings.table.parse_row_with_columns(line, columns);
            return row
                .map(Some)
                .map_err(|reason| crate::Error::Failed(format!("{path} {reason}")));
        }
    };
    Ok(checking_that_keys_increase(
        std::iter::from_fn(move || next_repeat().transpose()),
        path,
    ))
}

/// Merges some inputs, leaving out the loci to exclude and stopping after -n rows. Returns what was seen in each input
/// and the LocusIds that were left out.
fn merge_inputs(
    settings: &Settings,
    inputs: &[Input],
    temp_dir: &TemporaryDirectory,
    receive: &mut Receive<Summary>,
) -> Result<(Vec<InputStats>, BTreeSet<String>)> {
    let table = &settings.table;
    let stats: Vec<RefCell<InputStats>> = inputs.iter().map(|_| RefCell::default()).collect();
    let mut iterators: Vec<Repeats<Summary>> = Vec::with_capacity(inputs.len());
    for (input, stats) in inputs.iter().zip(&stats) {
        let path = &input.file().path;
        iterators.push(match input {
            Input::Tsv { columns, .. } => {
                Box::new(repeats_of_tsv(path, *columns, settings, stats)?)
            }
            Input::Json(json) => {
                let repeats = repeats_of_json(json, settings, stats)?;
                let repeats = in_genomic_order(table, repeats, &json.header, path, temp_dir)?;
                match &settings.catalog {
                    Some(catalog) if json.left_out.can_be_filled_in() => {
                        let sample_id: Arc<str> = json.header.sample_id.as_str().into();
                        let make_record = move |key, alleles| {
                            stats.borrow_mut().add(Count::AddedFromCatalog);
                            (key, table.summarize_left_out_repeat(alleles, &sample_id))
                        };
                        catalog.fill_in(repeats, path, &json.header, make_record)?
                    }
                    _ => repeats,
                }
            }
        });
    }
    let mut left_out_locus_ids = BTreeSet::new();
    let mut num_rows = 0;
    pass_on(Merged::new(table, iterators)?, &mut |key, summary| {
        if settings.locus_ids_to_exclude.contains(&key.locus_id) {
            left_out_locus_ids.insert(key.locus_id);
            return Ok(ControlFlow::Continue(()));
        }
        num_rows += 1;
        let next = receive(key, summary)?;
        Ok(if Some(num_rows) == settings.max_rows_to_write {
            ControlFlow::Break(())
        } else {
            next
        })
    })?;
    Ok((
        stats.into_iter().map(RefCell::into_inner).collect(),
        left_out_locus_ids,
    ))
}

/// Returns warnings about inputs without the optional data that others have or that was asked for.
fn check_optional_columns(inputs: &[(&Input, &InputStats)], args: &Args) -> Vec<String> {
    let mut with_motif_composition = Vec::new();
    let mut without_motif_composition = Vec::new();
    let mut without_consensus_sequences = Vec::new();
    for (input, stats) in inputs {
        let path = &input.file().path;
        let lacks_consensus_sequences = match input {
            Input::Tsv { columns, .. } => !columns.allele_sequences,
            // Consensus sequences are counted only for called repeats at loci with one repeat, so a JSON without any
            // such call (or with only such loci left out by -L or -n) has none to contribute rather than missing them
            Input::Json(_) => {
                stats.get(Count::WithConsensusSequences) == 0
                    && stats.get(Count::WithGenotypeAtLocusWithOneRepeat) > 0
            }
        };
        if lacks_consensus_sequences {
            without_consensus_sequences.push(path);
        }
        if input.has_motif_composition() {
            with_motif_composition.push(path);
        } else {
            without_motif_composition.push(path);
        }
    }

    let mut warnings = Vec::new();
    if !args.skip_motif_composition_columns {
        if let (Some(with), Some(without)) = (
            with_motif_composition.first(),
            without_motif_composition.first(),
        ) {
            warnings.push(format!(
                "Motif composition is missing from {} (e.g. {without}) but present in {} (e.g. {with}), so the motif \
                 composition columns count only the samples in the inputs that have it. Run ExpansionHunter with \
                 --output-motif-composition on the others to count every sample, or pass \
                 --skip-motif-composition-columns to leave the columns out.",
                count_with_noun(without_motif_composition.len(), "input"),
                count_with_noun(with_motif_composition.len(), "other input")
            ));
        }
    }
    if let Some(path) = without_consensus_sequences
        .first()
        .filter(|_| args.add_consensus_sequence_column)
    {
        warnings.push(format!(
            "--add-consensus-sequence-column was given, but consensus sequences are missing from {} (e.g. {path}), so \
             the {ALLELE_SEQUENCES_COLUMN} column counts only the samples in the other inputs. (A JSON has none if it \
             has called repeats but no consensus sequences, as when ExpansionHunter is run with \
             --disable-consensus-sequences; a TSV, if it was made without --add-consensus-sequence-column.)",
            count_with_noun(without_consensus_sequences.len(), "input")
        ));
    }
    warnings
}

fn print_input_stats(inputs: &[(&Input, &InputStats)]) {
    println!("Inputs:");
    for (input, stats) in inputs {
        let name = base_name(&input.file().path);
        let Some(json) = input.json() else {
            println!("  {name}: {}", count_with_noun(stats.tsv_rows, "row"));
            continue;
        };
        let mut text = format!(
            "  {name} (sample {}, sex {}): {}",
            json.header.sample_id,
            json.header.sex,
            count_with_noun(stats.get(Count::RepeatRecords), "repeat record")
        );
        for (count, number) in &stats.counts {
            let description = match count {
                Count::RepeatRecords | Count::WithGenotypeAtLocusWithOneRepeat => continue,
                Count::WithGenotype => "with genotype",
                Count::WithMotifComposition => "with motif composition",
                Count::WithConsensusSequences => "with consensus sequences",
                Count::WithConsensusSequencesNotMatchingGenotype => {
                    CONSENSUS_SEQUENCES_NOT_MATCHING_GENOTYPE
                }
                Count::AddedFromCatalog => "added from the catalog",
            };
            text += &format!(", {} {description}", with_commas(*number));
        }
        println!("{text}");
    }
    let total: u64 = inputs
        .iter()
        .map(|(_, stats)| stats.get(Count::WithConsensusSequencesNotMatchingGenotype))
        .sum();
    if total > 0 {
        println!(
            "WARNING: {} {CONSENSUS_SEQUENCES_NOT_MATCHING_GENOTYPE}",
            count_with_noun(total, "genotype")
        );
    }
}

const CONSENSUS_SEQUENCES_NOT_MATCHING_GENOTYPE: &str =
    "whose number of consensus sequences doesn't match the genotype";

/// Returns the output prefix for several inputs when -o isn't given: combined.<N>_samples.<R>_rows, in the current
/// directory, R being the number of rows written.
///
/// A TSV input doesn't record which samples went into it, so N is the larger of the number of distinct SampleIds of the
/// JSON inputs and the largest SampleCount among the output's rows (the number of samples at the most complete repeat).
/// That counts both batches of different samples and batches of the same samples split by chromosome. With -n, the largest
/// SampleCount is taken over the rows written.
fn default_combined_output_prefix(
    num_json_samples: usize,
    largest_sample_count: u32,
    num_rows: u64,
) -> String {
    let num_samples = (num_json_samples as u64).max(largest_sample_count.into());
    let plural = |count| if count == 1 { "" } else { "s" };
    format!(
        "combined.{num_samples}_sample{}.{num_rows}_row{}",
        plural(num_samples),
        plural(num_rows)
    )
}

/// Checks the options that depend on each other, and returns the input files and the output prefix, if it is known yet.
fn check_args(args: &Args) -> Result<(Vec<InputFile>, Option<String>)> {
    let suffixes = [JSON_SUFFIXES, TSV_SUFFIXES].concat();
    let input_files = find_input_files(
        args.input_paths.clone(),
        args.input_paths_file.as_deref(),
        &suffixes,
    )?;
    for (option, path) in [
        ("--samples-to-exclude", &args.samples_to_exclude),
        ("--loci-to-exclude", &args.loci_to_exclude),
        ("--catalog", &args.catalog),
    ] {
        if let Some(path) = path {
            check_file_exists(option, path)?;
        }
    }
    if args.samples_to_exclude.is_some()
        && input_files
            .iter()
            .any(|file| has_suffix(&file.path, &TSV_SUFFIXES))
    {
        return usage_error(
            "--samples-to-exclude can only leave out JSON inputs, since a TSV from an earlier run has its samples merged \
             already. Pass it to the runs that make those TSVs.",
        );
    }
    if args.catalog.is_some() && args.allow_overlapping_samples {
        return usage_error(
            "--catalog can't be combined with --allow-overlapping-samples: each of a sample's JSONs would get the records \
             of the loci in the others, so the sample would be counted more than once. Combine the JSONs that cover the \
             same loci first, with the catalog of those loci, then the resulting TSVs.",
        );
    }
    if let Some(output_prefix) = &args.output_prefix {
        check_output_path("--output-prefix", output_prefix)?;
    }
    if args
        .loci
        .as_ref()
        .is_some_and(|loci| loci.iter().all(String::is_empty))
    {
        return usage_error("-L was given without a LocusId");
    }
    if args.output_motif_occurrence_distributions && args.skip_motif_composition_columns {
        return usage_error(
            "--output-motif-occurrence-distributions can't be combined with --skip-motif-composition-columns",
        );
    }
    if args.n_outlier_sample_ids < 2 {
        return usage_error(
            "--n-outlier-sample-ids must be at least 2: the outlier walk stops at the first allele size that this many \
             samples have, so with 1 the outlier columns would always be empty",
        );
    }
    let output_prefix = match (&args.output_prefix, input_files.as_slice()) {
        (Some(output_prefix), _) => Some(output_prefix.clone()),
        // Next to a local input; in the current directory for a gs:// one
        (None, [InputFile { path, .. }]) => {
            let path = if is_gcs_path(path) {
                base_name(path)
            } else {
                path
            };
            Some(strip_suffix(path, &suffixes).to_string())
        }
        (None, _) => None,
    };
    if let Some(output_prefix) = &output_prefix {
        let output_path = format!("{output_prefix}.tsv.gz");
        if output_would_overwrite_an_input(
            &output_path,
            input_files.iter().map(|file| file.path.as_str()),
        ) {
            return usage_error(format!(
                "The output, {output_path}, would overwrite an input; pass a different -o"
            ));
        }
    }
    Ok((input_files, output_prefix))
}

pub fn main() -> Result<()> {
    let args = Args::parse();
    let (input_files, output_prefix) = check_args(&args)?;
    let json_count = input_files
        .iter()
        .filter(|file| has_suffix(&file.path, &JSON_SUFFIXES))
        .count();
    let tsv_count = input_files.len() - json_count;
    match (json_count, tsv_count) {
        (_, 0) => println!(
            "Combining {}",
            count_with_noun(json_count, "ExpansionHunter JSON file")
        ),
        (0, _) => println!("Combining {}", count_with_noun(tsv_count, "TSV file")),
        _ => println!(
            "Combining {} inputs: {} and {}",
            with_commas(input_files.len()),
            count_with_noun(tsv_count, "TSV"),
            count_with_noun(json_count, "ExpansionHunter JSON file")
        ),
    }
    let mut inputs = check_files(&input_files, |file| Input::open(file, &args))?;
    if !args.allow_overlapping_samples {
        check_samples_are_distinct(
            inputs
                .iter()
                .filter_map(Input::json)
                .map(|json| (json.header.sample_id.as_str(), json.file.path.as_str())),
            |sample_id, path, other_path| {
                let advice = if args.catalog.is_some() {
                    "combine the JSONs that cover the same loci first, with the catalog of those loci, then the \
                     resulting TSVs"
                } else {
                    "pass --allow-overlapping-samples"
                };
                format!(
                    "{path} and {other_path} have the same SampleId, {sample_id}. If the inputs cover different loci, \
                     such as per-chromosome runs of the same sample, {advice}."
                )
            },
        )?;
    }
    if let Some(path) = &args.samples_to_exclude {
        let samples_to_exclude = read_ids_to_exclude(path, "SampleId")?;
        inputs = leave_out_samples(inputs, &samples_to_exclude, path, |input| {
            input.json().map(|json| json.header.sample_id.as_str())
        })?;
    }
    let locus_ids_to_exclude = match &args.loci_to_exclude {
        Some(path) => read_ids_to_exclude(path, "LocusId")?,
        None => BTreeSet::new(),
    };
    let jsons = || inputs.iter().filter_map(Input::json);
    let num_json_samples = jsons()
        .map(|json| &json.header.sample_id)
        .collect::<BTreeSet<_>>()
        .len();
    let mut settings = Settings {
        table: TsvTable {
            max_outlier_sample_ids: args.n_outlier_sample_ids as usize,
            columns: Columns {
                outlier_sample_ids: args.add_outlier_sample_id_columns,
                motif_composition: !args.skip_motif_composition_columns
                    && inputs.iter().any(Input::has_motif_composition),
                motif_occurrence_distributions: args.output_motif_occurrence_distributions,
                allele_sequences: args.add_consensus_sequence_column,
            },
        },
        max_rows_to_write: args.max_rows_to_write,
        locus_ids_to_exclude,
        locus_ids_to_include: args.loci.as_ref().map(|loci| {
            loci.iter()
                .filter(|locus_id| !locus_id.is_empty())
                .cloned()
                .collect()
        }),
        catalog: None,
    };
    if let Some(path) = &args.catalog {
        settings.catalog = Some(Catalog::read(
            path,
            |locus_id| settings.includes(locus_id),
            jsons().map(|json| json.file.path.as_str()),
        )?);
    }
    if let Some(loci) = &settings.locus_ids_to_include {
        println!(
            "Keeping only the repeats of the {} given with -L, so the input counts below cover only their records",
            count_with_noun(loci.len(), "LocusId")
        );
    }
    if let Some(max_rows) = args.max_rows_to_write {
        println!(
            "Writing only the first {} (-n), so the input counts below cover only the records read for them",
            count_with_noun(max_rows, "row")
        );
    }

    let num_inputs = inputs.len();
    let threads = limit_threads(args.threads as usize);
    let shards = split_into_shards(inputs, threads, |input| {
        (input.file().size, &input.file().path)
    });
    let num_workers = threads.min(shards.len());
    // Without -o, several inputs are named after their number of samples and rows, which are only known once merged, so
    // until then the temporary files go where that output will: in the current directory, named "combined"
    let temp_dir = TemporaryDirectory::next_to(output_prefix.as_deref().unwrap_or("combined"))?;
    let merged_path = temp_dir.new_path(".tsv.gz");
    println!(
        "Merging {}{}",
        count_with_noun(num_inputs, "input file"),
        if num_workers > 1 {
            format!(" using {} threads", with_commas(num_workers))
        } else {
            String::new()
        }
    );
    let mut progress = Progress::new(args.show_progress_bar);
    let merged = write_merged(
        &settings,
        &shards,
        threads,
        &temp_dir,
        &merged_path,
        &mut progress,
    )?;
    let stats: Vec<InputStats> = merged.stats;
    let inputs: Vec<(&Input, &InputStats)> = shards.iter().flatten().zip(&stats).collect();
    print_input_stats(&inputs);
    let samples_with_left_out_records = inputs
        .iter()
        .filter_map(|(input, _)| input.json())
        .filter(|json| json.left_out.has_analyzed_repeats())
        .map(|json| (json.header.sample_id.as_str(), json.left_out))
        .collect();
    let catalog_advice = Some(if args.allow_overlapping_samples {
        "To add them, combine the JSONs that cover the same loci first, with the catalog that ExpansionHunter was run \
         with as --catalog and without --allow-overlapping-samples, then the resulting TSVs"
    } else {
        left_out::PASS_THE_CATALOG
    });
    let warnings = check_optional_columns(&inputs, &args);
    for warning in warnings.into_iter().chain(left_out::warnings(
        samples_with_left_out_records,
        catalog_advice.filter(|_| settings.catalog.is_none()),
        "SampleCount (and after --skip-hom-ref, CalledAlleleCount and the histograms) doesn't count every repeat of",
    )) {
        println!("WARNING: {warning}");
    }
    merged.definitions.warn();
    if let Some(path) = &args.loci_to_exclude {
        report_left_out_loci(path, &settings, &merged.left_out_locus_ids);
    }
    let output_prefix = output_prefix.unwrap_or_else(|| {
        default_combined_output_prefix(
            num_json_samples,
            merged.largest_sample_count,
            progress.rows(),
        )
    });
    let output_path = output_prefix + ".tsv.gz";
    // -o and a single input's name were checked at the start; the combined name is only known now. It is a TSV
    // input's own name when that input is an earlier default-named output with the same numbers of samples and rows,
    // e.g. a new sample at loci the input already has, when no row of the input had every one of its samples.
    if output_would_overwrite_an_input(
        &output_path,
        input_files.iter().map(|file| file.path.as_str()),
    ) {
        return failed(format!(
            "The output, {output_path}, would overwrite an input; pass -o"
        ));
    }
    move_output(&merged_path, &output_path)?;
    report_output(
        &args,
        &settings,
        &merged.locus_ids_without_rows,
        progress.rows(),
        &output_path,
    );
    Ok(())
}

/// What came out of a merge.
struct MergedOutput {
    /// For each input, in the order of the shards.
    stats: Vec<InputStats>,
    left_out_locus_ids: BTreeSet<String>,
    largest_sample_count: u32,
    definitions: DefinitionCounter,
    /// The LocusIds given with -L that have no row.
    locus_ids_without_rows: BTreeSet<String>,
}

/// Merges the shards into a TSV.
fn write_merged(
    settings: &Settings,
    shards: &[Vec<Input>],
    threads: usize,
    temp_dir: &TemporaryDirectory,
    output_path: &std::path::Path,
    progress: &mut Progress,
) -> Result<MergedOutput> {
    let mut output = GzipWriter::create(output_path, OUTPUT_COMPRESSION_LEVEL)?;
    output.write(&(settings.table.columns.names().join("\t") + "\n"))?;
    let mut line = String::new();
    let mut largest_sample_count = 0;
    let mut definitions = DefinitionCounter::default();
    let mut locus_ids_without_rows = settings.locus_ids_to_include.clone().unwrap_or_default();
    let results = merge_shards(
        &settings.table,
        shards,
        threads,
        temp_dir,
        |inputs, receive| merge_inputs(settings, inputs, temp_dir, receive),
        |key, summary| {
            line.clear();
            settings.table.write_row(&key, &summary, &mut line);
            line.push('\n');
            output.write(&line)?;
            progress.add_row();
            largest_sample_count = largest_sample_count.max(summary.sample_count);
            definitions.add_row(&key);
            locus_ids_without_rows.remove(&key.locus_id);
            Ok(if Some(progress.rows()) == settings.max_rows_to_write {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            })
        },
    )?;
    progress.finish();
    output.finish().map_err(failed_at("the output"))?;
    let (stats, left_out_locus_ids): (Vec<_>, Vec<_>) = results.into_iter().unzip();
    Ok(MergedOutput {
        stats: stats.into_iter().flatten().collect(),
        left_out_locus_ids: left_out_locus_ids.into_iter().flatten().collect(),
        largest_sample_count,
        definitions,
        locus_ids_without_rows,
    })
}

fn report_left_out_loci(path: &str, settings: &Settings, left_out_locus_ids: &BTreeSet<String>) {
    let listed = &settings.locus_ids_to_exclude;
    let noun = |count| if count == 1 { "locus" } else { "loci" };
    println!(
        "Left out the repeats of {} of the {} {} listed in {path}",
        with_commas(left_out_locus_ids.len()),
        with_commas(listed.len()),
        noun(listed.len())
    );
    // -n stops the merge before it reaches most repeats, and -L skips the other loci, so only a full merge can tell which
    // aren't in it
    if settings.max_rows_to_write.is_some() || settings.locus_ids_to_include.is_some() {
        return;
    }
    let missing: Vec<&String> = listed.difference(left_out_locus_ids).collect();
    if let Some(locus_id) = missing.first() {
        println!(
            "WARNING: {} {} listed in {path} {} not in the inputs (e.g. {locus_id})",
            with_commas(missing.len()),
            noun(missing.len()),
            if missing.len() == 1 { "is" } else { "are" }
        );
    }
}

fn report_output(
    args: &Args,
    settings: &Settings,
    locus_ids_without_rows: &BTreeSet<String>,
    num_rows: u64,
    output_path: &str,
) {
    if let Some(locus_id) = locus_ids_without_rows
        .first()
        .filter(|_| args.max_rows_to_write.is_none())
    {
        println!(
            "WARNING: {} given with -L {} no rows in the output (e.g. {locus_id})",
            count_with_noun(locus_ids_without_rows.len(), "LocusId"),
            if locus_ids_without_rows.len() == 1 {
                "has"
            } else {
                "have"
            }
        );
    }
    let columns = settings.table.columns;
    if args.output_motif_occurrence_distributions && !columns.motif_composition {
        println!(
            "WARNING: --output-motif-occurrence-distributions was given, but no input has motif composition, so there is \
             no {MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN} column"
        );
    }
    let added_columns: Vec<&str> = [
        ("outlier sample ID", columns.outlier_sample_ids),
        ("motif composition", columns.motif_composition),
        (
            MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN,
            columns.motif_composition && columns.motif_occurrence_distributions,
        ),
        (ALLELE_SEQUENCES_COLUMN, columns.allele_sequences),
    ]
    .into_iter()
    .filter_map(|(name, is_added)| is_added.then_some(name))
    .collect();
    println!(
        "Wrote {} to {output_path}{}",
        count_with_noun(num_rows, "row"),
        if added_columns.is_empty() {
            String::new()
        } else {
            format!(" (with {} columns)", added_columns.join(", "))
        }
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_default_name_has_the_numbers_of_samples_and_rows() {
        assert_eq!(
            default_combined_output_prefix(3, 2, 10),
            "combined.3_samples.10_rows"
        );
        assert_eq!(
            default_combined_output_prefix(0, 1, 1),
            "combined.1_sample.1_row"
        );
        assert_eq!(
            default_combined_output_prefix(1, 1200, 0),
            "combined.1200_samples.0_rows"
        );
    }
}
