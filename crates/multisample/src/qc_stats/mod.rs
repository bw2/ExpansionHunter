//! Combines ExpansionHunter output JSONs from many samples into one QC stats file. `help.txt`, which --help prints,
//! describes the inputs, the options and the file's columns.

mod totals;

use std::cell::RefCell;
use std::collections::BTreeSet;
use std::ops::ControlFlow;
use std::path::Path;

use clap::Parser;

use crate::cli::{
    check_file_exists, check_output_path, check_samples_are_distinct, find_input_files,
    leave_out_samples, move_output, output_would_overwrite_an_input, read_ids_to_exclude,
    InputFile,
};
use crate::counts::{count_with_noun, with_commas};
use crate::files::{
    check_files, has_suffix, GzipWriter, Lines, TemporaryDirectory, JSON_SUFFIXES,
    OUTPUT_COMPRESSION_LEVEL,
};
use crate::json::{repeats_of_loci, Header};
use crate::left_out::{describe, warnings, Catalog, LeftOut, PASS_THE_CATALOG};
use crate::merge::{
    limit_threads, merge_shards, pass_on, split_into_shards, Merged, Progress, Receive,
};
use crate::order::{
    checking_that_keys_increase, in_genomic_order, DefinitionCounter, Key, Repeats, Table,
};
use crate::{failed, Result};
use totals::{LocusTotals, QcTable, SampleTotals};

const QC_STATS_SUFFIX: &str = ".qc_stats.tsv.gz";
const FILE_TYPE_LINE: &str = "##ExpansionHunterMultisampleQcStats\tversion=1";
const SAMPLE_IDS_LINE_START: &str = "##SampleIds";
// The rows of each part start with a letter, so that a reader can tell them apart
const LOCI_HEADER_LINE: &str = "#Loci\tLocusId\tVariantId\tReferenceRegion\tMotif\tSampleCount\tGenotypedSampleCount\t\
    CallRateSampleCount\tCallRateGenotypedSampleCount\tAlleleSizeHistogram\tLargestAlleleSize\t\
    NumSamplesWithLargestAllele\tOnlySampleWithLargestAllele\tSmallestAlleleSize\tNumSamplesWithSmallestAllele\t\
    OnlySampleWithSmallestAllele\tDiploidGenotypedSampleCount\tHeterozygousSampleCount";
const SAMPLES_HEADER_LINE: &str = "#Samples\tSampleId\tSex\tPath\tRepeatRecords\tGenotypedRepeats\tCallRate\t\
    MostCommonReadLength\tMedianLocusCoverage\tMedianFragmentLength\tChrXCoverageRatio\tChrYCoverageRatio\t\
    MeanDifferenceFromReference\tAutosomalDiploidGenotypes\tHeterozygosityRate\t\
    FractionOfReadsDisagreeingWithHomozygousCalls\tMeanLongerAlleleReadFractionAtHeterozygousCalls";
const LOCUS_ROW_START: &str = "L\t";
const SAMPLE_ROW_START: &str = "S\t";

#[derive(Parser)]
#[command(name = "generate_multisample_qc_stats", version, about = include_str!("help.txt"), infer_long_args = true)]
struct Args {
    /// Writes <prefix>.qc_stats.tsv.gz (a local path). Default: combined.<N>_samples in the current directory, N being
    /// the number of samples
    #[arg(short, long)]
    output_prefix: Option<String>,
    /// Number of threads. Each merges a share of the inputs, and their results are merged as they come
    #[arg(short, long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..))]
    threads: u32,
    /// A file listing more input paths, one per line, for cohorts too large to list on the command line
    #[arg(long)]
    input_paths_file: Option<String>,
    /// A file of samples to leave out: a TSV whose header has a SampleId column, such as the samples_to_exclude.tsv that
    /// start_multisample_qc_dashboard.py exports, or one SampleId per line. Only JSON inputs can be left out.
    #[arg(long)]
    samples_to_exclude: Option<String>,
    /// The catalog that ExpansionHunter was run with (.json or .json.gz), to add the records that its --skip-hom-ref,
    /// --skip-missing-genotypes or --genotyping-approach only-quick option left out of JSON inputs. Without it, the
    /// metrics that need those records are left blank
    #[arg(long)]
    catalog: Option<String>,
    /// Show how many repeats have been merged
    #[arg(long)]
    show_progress_bar: bool,
    /// ExpansionHunter output JSON files (.json, .json.gz, .json.bgz) from any of its modes, and/or QC stats files written
    /// by earlier runs (.qc_stats.tsv.gz), local or gs:// paths
    input_paths: Vec<String>,
}

enum Input {
    Json {
        file: InputFile,
        header: Header,
        left_out: LeftOut,
    },
    QcStats {
        file: InputFile,
        sample_ids: Vec<String>,
    },
}

impl Input {
    fn file(&self) -> &InputFile {
        match self {
            Self::Json { file, .. } | Self::QcStats { file, .. } => file,
        }
    }

    fn sample_ids(&self) -> &[String] {
        match self {
            Self::Json { header, .. } => std::slice::from_ref(&header.sample_id),
            Self::QcStats { sample_ids, .. } => sample_ids,
        }
    }

    /// Reads a JSON's SampleId, Sex, mode and command line, or a QC stats file's SampleIds.
    fn open(file: &InputFile) -> Result<Self> {
        let file = file.clone();
        if has_suffix(&file.path, &JSON_SUFFIXES) {
            let header = Header::read(&file.path)?;
            return Ok(Self::Json {
                file,
                left_out: LeftOut::new(&header.command_line),
                header,
            });
        }
        let sample_ids = read_qc_stats_header(&mut Lines::open(&file.path)?)?;
        Ok(Self::QcStats { file, sample_ids })
    }
}

/// Reads the lines that start a QC stats file, through the locus header, and returns its SampleIds.
fn read_qc_stats_header(lines: &mut Lines) -> Result<Vec<String>> {
    let path = lines.path().to_string();
    let first_line = lines.next_line()?.unwrap_or_default();
    if first_line != FILE_TYPE_LINE {
        return failed(format!(
            "{path} isn't a QC stats file written by this version of generate_multisample_qc_stats: its first line is \
             {:?} rather than {FILE_TYPE_LINE:?}",
            start_of(first_line)
        ));
    }
    let mut sample_ids = lines
        .next_line()?
        .unwrap_or_default()
        .split('\t')
        .map(String::from);
    if sample_ids.next().as_deref() != Some(SAMPLE_IDS_LINE_START) {
        return failed(format!(
            "{path}'s second line doesn't start with {SAMPLE_IDS_LINE_START}"
        ));
    }
    let sample_ids = sample_ids.collect();
    if lines.next_line()? != Some(LOCI_HEADER_LINE) {
        return failed(format!(
            "{path}'s locus columns differ from the ones this version of the script writes"
        ));
    }
    Ok(sample_ids)
}

fn start_of(line: &str) -> String {
    line.chars().take(100).collect()
}

/// Returns the next locus row of a QC stats file open after its header, or None at the sample header, so that the file
/// is left at its first sample row.
fn next_locus_row(table: &QcTable, lines: &mut Lines) -> Result<Option<(Key, LocusTotals)>> {
    let path = lines.path().to_string();
    match lines.next_line()? {
        Some(line) if line.starts_with(LOCUS_ROW_START) => table.parse_row(line).map(Some),
        Some(SAMPLES_HEADER_LINE) => Ok(None),
        Some(line) => failed(format!(
            "{path} has an unexpected line among its locus rows: {:?}",
            start_of(line)
        )),
        None => failed(format!(
            "{path} ends before its sample rows, so it is incomplete"
        )),
    }
}

/// A sample's ID and its row.
type SampleRow = (String, String);

/// Reads the sample rows of a QC stats file open at the first of them, checking that they are the header's samples in
/// sorted order.
fn read_sample_rows(lines: &mut Lines, sample_ids: &[String]) -> Result<Vec<SampleRow>> {
    let path = lines.path().to_string();
    let expected: BTreeSet<&String> = sample_ids.iter().collect();
    let mut expected = expected.into_iter();
    let mut rows = Vec::with_capacity(sample_ids.len());
    while let Some(line) = lines.next_line()? {
        let Some(columns) = line.strip_prefix(SAMPLE_ROW_START) else {
            return failed(format!(
                "{path} has an unexpected line among its sample rows: {:?}",
                start_of(line)
            ));
        };
        let sample_id = columns.split('\t').next().unwrap_or_default();
        if expected.next().map(String::as_str) != Some(sample_id) {
            return failed(format!(
                "{path}'s sample rows don't match the SampleIds in its header (at {sample_id})"
            ));
        }
        rows.push((sample_id.to_string(), line.to_string()));
    }
    if expected.next().is_some() {
        return failed(format!(
            "{path} has fewer sample rows than SampleIds in its header, so it is incomplete"
        ));
    }
    Ok(rows)
}

/// The repeats of a JSON, in genomic order. They are added to the sample's totals as they are read. If a catalog is given,
/// it is used to add the records that were left out.
fn repeats_of_json<'a>(
    table: &'a QcTable,
    file: &'a InputFile,
    header: &'a Header,
    sample_totals: &'a RefCell<SampleTotals>,
    catalog: Option<&'a Catalog>,
    temp_dir: &'a TemporaryDirectory,
) -> Result<Repeats<'a, LocusTotals>> {
    let repeats = repeats_of_loci(&file.path, |locus_id, locus| {
        sample_totals.borrow_mut().add_locus(locus_id, locus)
    })?;
    let repeats = in_genomic_order(table, repeats, header, &file.path, temp_dir)?;
    let Some(catalog) = catalog else {
        return Ok(repeats);
    };
    let make_record = |key, alleles| sample_totals.borrow_mut().add_left_out_repeat(key, alleles);
    catalog.fill_in(repeats, &file.path, header, make_record)
}

/// Merges the locus rows of some inputs, and returns their sample rows.
fn merge_inputs(
    table: &QcTable,
    inputs: &[Input],
    catalog: Option<&Catalog>,
    temp_dir: &TemporaryDirectory,
    receive: &mut Receive<LocusTotals>,
) -> Result<Vec<SampleRow>> {
    // What the inputs' iterators fill in, and what is left in them, once the locus rows have been read
    enum Source<'a> {
        Json {
            file: &'a InputFile,
            header: &'a Header,
            catalog: Option<&'a Catalog>,
            sample_totals: Box<RefCell<SampleTotals>>,
        },
        QcStats(&'a InputFile, &'a [String], RefCell<Lines>),
    }
    let sources = inputs
        .iter()
        .map(|input| {
            Ok(match input {
                Input::Json {
                    file,
                    header,
                    left_out,
                } => {
                    let catalog = catalog.filter(|_| left_out.can_be_filled_in());
                    Source::Json {
                        file,
                        header,
                        catalog,
                        sample_totals: Box::new(RefCell::new(SampleTotals::new(
                            header,
                            &file.path,
                            *left_out,
                            catalog.is_some(),
                        ))),
                    }
                }
                Input::QcStats { file, sample_ids } => {
                    let mut lines = Lines::open(&file.path)?;
                    read_qc_stats_header(&mut lines)?;
                    Source::QcStats(file, sample_ids, RefCell::new(lines))
                }
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let mut iterators: Vec<Repeats<LocusTotals>> = Vec::with_capacity(inputs.len());
    for source in &sources {
        iterators.push(match source {
            Source::Json {
                file,
                header,
                catalog,
                sample_totals,
            } => repeats_of_json(table, file, header, sample_totals, *catalog, temp_dir)?,
            Source::QcStats(file, _, lines) => {
                let rows = std::iter::from_fn(move || {
                    next_locus_row(table, &mut lines.borrow_mut()).transpose()
                });
                Box::new(checking_that_keys_increase(rows, &file.path))
            }
        });
    }
    pass_on(Merged::new(table, iterators)?, receive)?;
    // Every input has now been read through its last locus
    let mut sample_rows = Vec::new();
    for source in sources {
        match source {
            Source::Json { sample_totals, .. } => {
                sample_rows.push(sample_totals.into_inner().into_row());
            }
            Source::QcStats(_, sample_ids, lines) => {
                sample_rows.extend(read_sample_rows(&mut lines.into_inner(), sample_ids)?);
            }
        }
    }
    Ok(sample_rows)
}

/// Returns an error if a sample to exclude is in a QC stats file input, whose totals already include it.
fn check_samples_to_exclude_are_not_in_qc_stats_files(
    inputs: &[Input],
    samples_to_exclude: &BTreeSet<String>,
    samples_to_exclude_path: &str,
) -> Result<()> {
    for input in inputs {
        let Input::QcStats { file, sample_ids } = input else {
            continue;
        };
        let listed: BTreeSet<&String> = sample_ids
            .iter()
            .filter(|id| samples_to_exclude.contains(*id))
            .collect();
        if let Some(sample_id) = listed.first() {
            return failed(format!(
                "{samples_to_exclude_path} lists {} in the QC data file {} (e.g. {sample_id}), whose totals already \
                 include them. Only JSON inputs can be left out, so rerun the runs that made that file with \
                 --samples-to-exclude.",
                count_with_noun(listed.len(), "sample"),
                file.path
            ));
        }
    }
    Ok(())
}

/// Reports which samples' JSONs lack repeat records because of ExpansionHunter's options, and whether the catalog is used
/// to add them.
fn report_left_out_records(inputs: &[Input], catalog_is_given: bool) {
    let samples: Vec<(&str, LeftOut)> = inputs
        .iter()
        .filter_map(|input| match input {
            Input::Json {
                header, left_out, ..
            } if left_out.has_analyzed_repeats() => Some((header.sample_id.as_str(), *left_out)),
            _ => None,
        })
        .collect();
    let fillable: Vec<_> = samples
        .iter()
        .filter(|(_, left_out)| left_out.can_be_filled_in())
        .copied()
        .collect();
    if catalog_is_given && !fillable.is_empty() {
        println!(
            "Adding the repeat records left out of {} from the catalog",
            describe(&fillable)
        );
    }
    for warning in warnings(
        samples,
        (!catalog_is_given).then_some(PASS_THE_CATALOG),
        "call rates, and the other metrics that need every repeat's record (see --help), are left blank for",
    ) {
        println!("WARNING: {warning}");
    }
}

pub fn main() -> Result<()> {
    let args = Args::parse();
    for (option, path) in [
        ("--samples-to-exclude", &args.samples_to_exclude),
        ("--catalog", &args.catalog),
    ] {
        if let Some(path) = path {
            check_file_exists(option, path)?;
        }
    }
    if let Some(output_prefix) = &args.output_prefix {
        check_output_path("--output-prefix", output_prefix)?;
    }
    let suffixes = [&JSON_SUFFIXES[..], &[QC_STATS_SUFFIX]].concat();
    let input_files = find_input_files(
        args.input_paths,
        args.input_paths_file.as_deref(),
        &suffixes,
    )?;
    let json_count = input_files
        .iter()
        .filter(|file| has_suffix(&file.path, &JSON_SUFFIXES))
        .count();
    println!(
        "Reading the headers of {} and {}",
        count_with_noun(json_count, "ExpansionHunter JSON file"),
        count_with_noun(input_files.len() - json_count, "QC stats file")
    );
    let mut inputs = check_files(&input_files, Input::open)?;
    check_samples_are_distinct(
        inputs.iter().flat_map(|input| {
            input
                .sample_ids()
                .iter()
                .map(|id| (id.as_str(), input.file().path.as_str()))
        }),
        |sample_id, path, other_path| {
            format!("{path} and {other_path} both have SampleId {sample_id}")
        },
    )?;
    if let Some(path) = &args.samples_to_exclude {
        let samples_to_exclude = read_ids_to_exclude(path, "SampleId")?;
        check_samples_to_exclude_are_not_in_qc_stats_files(&inputs, &samples_to_exclude, path)?;
        inputs = leave_out_samples(inputs, &samples_to_exclude, path, |input| match input {
            Input::Json { header, .. } => Some(&header.sample_id),
            Input::QcStats { .. } => None,
        })?;
    }
    let sample_ids: BTreeSet<String> = inputs
        .iter()
        .flat_map(|input| input.sample_ids().to_vec())
        .collect();
    let output_prefix = args
        .output_prefix
        .unwrap_or_else(|| format!("combined.{}_samples", sample_ids.len()));
    let output_path = output_prefix + QC_STATS_SUFFIX;
    if output_would_overwrite_an_input(
        &output_path,
        input_files.iter().map(|file| file.path.as_str()),
    ) {
        return failed(format!(
            "The output, {output_path}, would overwrite an input; pass a different -o"
        ));
    }

    let catalog = match &args.catalog {
        Some(path) => Some(Catalog::read(
            path,
            |_| true,
            inputs.iter().filter_map(|input| match input {
                Input::Json { file, .. } => Some(file.path.as_str()),
                Input::QcStats { .. } => None,
            }),
        )?),
        None => None,
    };
    report_left_out_records(&inputs, catalog.is_some());
    let num_inputs = inputs.len();
    let threads = limit_threads(args.threads as usize);
    let shards = split_into_shards(inputs, threads, |input| {
        (input.file().size, &input.file().path)
    });
    let num_workers = threads.min(shards.len());
    let temp_dir = TemporaryDirectory::next_to(&output_path)?;
    let merged_path = temp_dir.new_path(QC_STATS_SUFFIX);
    println!(
        "Merging {} with {}{}{}",
        count_with_noun(num_inputs, "input"),
        count_with_noun(sample_ids.len(), "sample"),
        if shards.len() > 1 {
            format!(" in {}", count_with_noun(shards.len(), "shard"))
        } else {
            String::new()
        },
        if num_workers > 1 {
            format!(" using {} threads", with_commas(num_workers))
        } else {
            String::new()
        }
    );
    let (num_repeats, definitions) = write_merged(
        &shards,
        &sample_ids,
        catalog.as_ref(),
        threads,
        &temp_dir,
        &merged_path,
        args.show_progress_bar,
    )?;
    definitions.warn();
    move_output(&merged_path, &output_path)?;
    println!(
        "Wrote {} and {} to {output_path}",
        count_with_noun(num_repeats, "repeat"),
        count_with_noun(sample_ids.len(), "sample")
    );
    Ok(())
}

/// Merges the shards into a QC stats file, and returns its number of locus rows and which repeats have several.
fn write_merged(
    shards: &[Vec<Input>],
    sample_ids: &BTreeSet<String>,
    catalog: Option<&Catalog>,
    threads: usize,
    temp_dir: &TemporaryDirectory,
    output_path: &Path,
    show_progress_bar: bool,
) -> Result<(u64, DefinitionCounter)> {
    let mut output = GzipWriter::create(output_path, OUTPUT_COMPRESSION_LEVEL)?;
    output.write(&format!("{FILE_TYPE_LINE}\n{SAMPLE_IDS_LINE_START}"))?;
    for sample_id in sample_ids {
        output.write("\t")?;
        output.write(sample_id)?;
    }
    output.write(&format!("\n{LOCI_HEADER_LINE}\n"))?;
    let mut progress = Progress::new(show_progress_bar);
    let mut definitions = DefinitionCounter::default();
    let mut line = String::new();
    let sample_rows = merge_shards(
        &QcTable,
        shards,
        threads,
        temp_dir,
        |inputs, receive| merge_inputs(&QcTable, inputs, catalog, temp_dir, receive),
        |key, locus_totals| {
            line.clear();
            QcTable.write_row(&key, &locus_totals, &mut line);
            line.push('\n');
            progress.add_row();
            definitions.add_row(&key);
            output.write(&line).map(ControlFlow::Continue)
        },
    )?;
    progress.finish();
    let mut sample_rows: Vec<SampleRow> = sample_rows.into_iter().flatten().collect();
    sample_rows.sort();
    output.write(&format!("{SAMPLES_HEADER_LINE}\n"))?;
    for (_, row) in sample_rows {
        output.write(&row)?;
        output.write("\n")?;
    }
    output.finish()?;
    Ok((progress.rows(), definitions))
}
