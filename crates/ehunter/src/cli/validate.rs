//! Validation of the command-line options and their decoding into [`ProgramParameters`]
//! (`io/ParameterLoading.cpp:215-696`).

use std::ffi::OsString;
use std::path::Path;
use std::sync::Arc;

use gqmodel::GenotypeQualityModel;

use crate::cli::options::{parse_user_parameters, UserParameters};
use crate::core::common::{decode_sample_sex, is_url};
use crate::core::genomic_region::parse_region_string;
use crate::core::params::{
    AnalysisMode, GenotypingApproach, HeuristicParameters, InputPaths, LogLevel,
    MotifCompositionMode, OutputPaths, ProgramParameters, SampleParameters, SortCatalogBy,
};
use crate::{Error, Result};

/// The warning for `--analysis-mode streaming`, which runs as the optimized-streaming setup closest to the C++ streaming
/// mode.
pub const STREAMING_ALIAS_MESSAGE: &str =
    "--analysis-mode streaming runs as '--analysis-mode optimized-streaming --genotyping-approach only-full \
     --max-depth 0', the closest equivalent of the former streaming mode";

/// The message for `--aligner path-aligner`, which the Rust port does not implement.
pub const PATH_ALIGNER_REMOVED_MESSAGE: &str =
    "the path aligner was removed; only --aligner dag-aligner is supported";

fn invalid(message: impl Into<String>) -> Error {
    Error::msg(message)
}

/// The output prefix's file name must be a portable POSIX name (`[A-Za-z0-9._-]+`) and its directory, if any, must
/// exist (`assertWritablePath`, `io/ParameterLoading.cpp:215-228`). File name and directory are split as by
/// Boost.Filesystem v3, which gives "dir/" the file name "." (so it is accepted) and "/" the file name "/".
fn assert_writable_path(path: &str) -> Result<()> {
    let (directory, file_name) = match path.rsplit_once('/') {
        None => ("", path),
        Some(("", "")) => ("", "/"),
        Some((directory, file_name)) => (
            if directory.is_empty() { "/" } else { directory },
            if file_name.is_empty() { "." } else { file_name },
        ),
    };
    let file_name_is_valid = !file_name.is_empty()
        && file_name
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'.' | b'_' | b'-'));
    if !file_name_is_valid || !(directory.is_empty() || Path::new(directory).is_dir()) {
        return Err(invalid(format!("{path} is not a valid output path")));
    }
    Ok(())
}

/// `assertPathToExistingFile` (`io/ParameterLoading.cpp:230-239`)
fn assert_path_to_existing_file(path: &str) -> Result<()> {
    if !Path::new(path).is_file() {
        return Err(invalid(format!("{path} is not a path to an existing file")));
    }
    Ok(())
}

/// A local reads file needs an index next to it: the path with ".bai", ".csi" or ".crai" appended, or with its ".bam"
/// or ".cram" extension replaced by one of them (`assertIndexExists`, `io/ParameterLoading.cpp:241-275`).
fn assert_index_exists(hts_file_path: &str) -> Result<()> {
    const INDEX_EXTENSIONS: [&str; 3] = [".bai", ".csi", ".crai"];
    let exists = |path: String| Path::new(&path).exists();
    if INDEX_EXTENSIONS
        .iter()
        .any(|extension| exists(format!("{hts_file_path}{extension}")))
    {
        return Ok(());
    }
    for data_extension in [".bam", ".cram"] {
        if let Some(stem) = hts_file_path.strip_suffix(data_extension) {
            if INDEX_EXTENSIONS
                .iter()
                .any(|extension| exists(format!("{stem}{extension}")))
            {
                return Ok(());
            }
        }
    }
    Err(invalid(format!("Could not find index of {hts_file_path}")))
}

/// Checks the options in the order of `assertValidity` (`io/ParameterLoading.cpp:277-451`), so the same problem is
/// reported first. Differences: `--analysis-mode streaming` is accepted and runs as optimized-streaming, which also
/// requires a reads index and `--sort-catalog-by position`, and works with `--output-motif-composition`;
/// `--aligner path-aligner` is rejected with its own message; the base-quality-cutoff range check is not ported, since
/// it can no longer fail.
pub fn assert_validity(params: &UserParameters) -> Result<()> {
    if params.plot_all && params.disable_all_plots {
        return Err(invalid(
            "--plot-all and --disable-all-plots are mutually exclusive",
        ));
    }
    if params.discover_offtarget_regions && params.disable_offtarget_discovery {
        return Err(invalid(
            "--discover-offtarget-regions and --disable-offtarget-discovery are mutually exclusive",
        ));
    }

    let analysis_mode = params.analysis_mode.as_str();
    decode_analysis_mode(analysis_mode)?;

    let genotyping_approach = decode_genotyping_approach(&params.genotyping_approach)?;
    // Seeking mode has no quick heuristic path: it always runs the full genotyper
    if genotyping_approach != GenotypingApproach::Auto && analysis_mode != "optimized-streaming" {
        return Err(invalid(format!(
            "--genotyping-approach only applies to optimized-streaming mode, not to {analysis_mode} mode"
        )));
    }

    // Seeking mode keeps every result in memory and writes the output only once all loci have been genotyped, so an
    // interrupted run leaves nothing to resume from
    if params.resume && analysis_mode != "optimized-streaming" {
        return Err(invalid(format!(
            "--resume only works in optimized-streaming mode, not in {analysis_mode} mode, which writes its output \
             only once all loci have been genotyped"
        )));
    }
    // The bamlet is rewritten from scratch on every run, so a resumed run would replace it with one holding only the
    // loci that run genotyped
    if params.resume && params.enable_bamlet_output {
        return Err(invalid(
            "--resume and --enable-bamlet-output cannot be used together: the bamlet is rewritten from scratch on \
             each run, so a resumed run would produce one covering only the loci it genotyped",
        ));
    }

    decode_motif_composition_mode(params.output_motif_composition.as_deref())?;

    let reads = params.reads.as_deref().unwrap_or_default();
    let reads_index = params.reads_index.as_deref().unwrap_or_default();
    if !is_url(reads) {
        assert_path_to_existing_file(reads)?;
        if reads_index.is_empty() {
            assert_index_exists(reads)?;
        }
    }
    if !reads_index.is_empty() && !is_url(reads_index) {
        assert_path_to_existing_file(reads_index)?;
    }

    // Streaming mode runs as optimized-streaming, which needs the catalog in position order
    if analysis_mode != "seeking" && params.sort_catalog_by != "position" {
        return Err(invalid(format!(
            "--sort-catalog-by position must be specified when --analysis-mode is set to '{analysis_mode}'"
        )));
    }

    let reference = params.reference.as_deref().unwrap_or_default();
    if !is_url(reference) {
        assert_path_to_existing_file(reference)?;
    }
    assert_path_to_existing_file(params.catalog_path())?;

    assert_writable_path(params.output_prefix.as_deref().unwrap_or_default())?;

    let sample_id = params.sample_id.as_deref().unwrap_or_default();
    const MAX_SAMPLE_ID_LENGTH: usize = 10000;
    if sample_id.len() > MAX_SAMPLE_ID_LENGTH {
        return Err(invalid(format!(
            "--sample-id is {} characters long, more than the {MAX_SAMPLE_ID_LENGTH} allowed",
            sample_id.len()
        )));
    }
    if sample_id.contains([' ', '\t', '\r', '\n']) {
        return Err(invalid(format!(
            "--sample-id '{sample_id}' must not contain whitespace"
        )));
    }

    if params.sex != "female" && params.sex != "male" {
        return Err(invalid(format!(
            "{} is not a valid sex encoding",
            params.sex
        )));
    }

    match params.aligner.as_str() {
        "dag-aligner" => {}
        "path-aligner" => return Err(invalid(PATH_ALIGNER_REMOVED_MESSAGE)),
        aligner => return Err(invalid(format!("{aligner} is not a valid aligner type"))),
    }

    // A region with a colon must be a full region (chr:start-end); without one it is a contig name, which is checked
    // when the catalog is loaded
    if let Some(region) = &params.region {
        if region.contains(':') && parse_region_string(region).is_err() {
            return Err(invalid(format!("{region} is not a valid genomic region")));
        }
    }

    const MIN_EXTENSION_LENGTH: i32 = 500;
    const MAX_EXTENSION_LENGTH: i32 = 1500;
    if !(MIN_EXTENSION_LENGTH..=MAX_EXTENSION_LENGTH).contains(&params.region_extension_length) {
        return Err(invalid(format!(
            "Extension length of size {} is not supported; the range of allowed extensions is between \
             {MIN_EXTENSION_LENGTH} and {MAX_EXTENSION_LENGTH}",
            params.region_extension_length
        )));
    }

    let max_locus_width = params.max_locus_width_in_read_lengths;
    if !max_locus_width.is_finite() || max_locus_width < 0.0 {
        return Err(invalid(format!(
            "--max-locus-width-in-read-lengths must be a positive number, or 0 for no limit, not {max_locus_width}"
        )));
    }

    if params.threads < 1 {
        return Err(invalid("Thread count cannot be less than 1"));
    }
    Ok(())
}

/// Decodes `--analysis-mode` (`decodeAnalysisMode`, `io/ParameterLoading.cpp:461-479`). "streaming" runs as
/// optimized-streaming (see [`STREAMING_ALIAS_MESSAGE`]).
pub fn decode_analysis_mode(encoding: &str) -> Result<AnalysisMode> {
    match encoding {
        "seeking" => Ok(AnalysisMode::Seeking),
        "optimized-streaming" | "streaming" => Ok(AnalysisMode::OptimizedStreaming),
        "low-mem-streaming" => Err(invalid(
            "low-mem-streaming is no longer a separate analysis mode: use '--analysis-mode optimized-streaming \
             --genotyping-approach only-full' instead",
        )),
        _ => Err(invalid(format!("{encoding} is not a valid analysis mode"))),
    }
}

/// `io/ParameterLoading.cpp:481-499`
fn decode_genotyping_approach(encoding: &str) -> Result<GenotypingApproach> {
    match encoding {
        "auto" => Ok(GenotypingApproach::Auto),
        "only-quick" => Ok(GenotypingApproach::OnlyQuick),
        "only-full" => Ok(GenotypingApproach::OnlyFull),
        _ => Err(invalid(format!(
            "--genotyping-approach must be set to auto, only-quick or only-full, not '{encoding}'"
        ))),
    }
}

/// `io/ParameterLoading.cpp:501-527` and the message it is turned into at `:620-629`.
fn decode_log_level(encoding: &str) -> Result<LogLevel> {
    match encoding {
        "trace" => Ok(LogLevel::Trace),
        "debug" => Ok(LogLevel::Debug),
        "info" => Ok(LogLevel::Info),
        "warn" => Ok(LogLevel::Warn),
        "error" => Ok(LogLevel::Error),
        _ => Err(invalid(
            "Log level must be set to either trace, debug, info, warn, or error",
        )),
    }
}

/// `io/ParameterLoading.cpp:545-567`
fn decode_motif_composition_mode(encoding: Option<&str>) -> Result<MotifCompositionMode> {
    match encoding {
        None => Ok(MotifCompositionMode::FromCatalog),
        Some("never") => Ok(MotifCompositionMode::Never),
        Some("all-loci") => Ok(MotifCompositionMode::AllLoci),
        Some("loci-with-non-ref-motifs") => Ok(MotifCompositionMode::LociWithNonRefMotifs),
        Some("loci-with-known-motifs") => Ok(MotifCompositionMode::LociWithKnownMotifs),
        Some(encoding) => Err(invalid(format!(
            "--output-motif-composition must be set to all-loci, loci-with-non-ref-motifs, loci-with-known-motifs or \
             never, not '{encoding}'"
        ))),
    }
}

/// `io/ParameterLoading.cpp:569-587` and the message it is turned into at `:642-651`.
fn decode_sort_catalog_by(encoding: &str) -> Result<SortCatalogBy> {
    match encoding {
        "position" => Ok(SortCatalogBy::Position),
        "id" => Ok(SortCatalogBy::LocusId),
        "none" => Ok(SortCatalogBy::None),
        _ => Err(invalid(
            "Sort catalog by must be set to either position, id, or none",
        )),
    }
}

/// The file name of a path without its extension, as Boost.Filesystem v3 `path::stem()` computes it (used for the
/// default sample id, `io/ParameterLoading.cpp:453-459`).
fn path_stem(path: &str) -> &str {
    let file_name = path
        .rsplit_once('/')
        .map_or(path, |(_, file_name)| file_name);
    if file_name == "." || file_name == ".." {
        return file_name;
    }
    file_name
        .rfind('.')
        .map_or(file_name, |dot| &file_name[..dot])
}

/// Parses and validates the command line (`args` includes the program name) into program parameters, and loads the
/// genotype-quality model. Returns `None` after printing the help or the version. Port of `tryLoadingProgramParameters`
/// (`io/ParameterLoading.cpp:589-696`).
pub fn load_program_parameters<I, T>(args: I) -> Result<Option<ProgramParameters>>
where
    I: IntoIterator<Item = T>,
    T: Into<OsString> + Clone,
{
    let Some(params) = parse_user_parameters(args)? else {
        return Ok(None);
    };
    assert_validity(&params)?;

    let required = |value: &Option<String>| value.clone().unwrap_or_default();
    let output_prefix = required(&params.output_prefix);
    let compression_suffix = if params.compress_output_files {
        ".gz"
    } else {
        ""
    };
    let reads = required(&params.reads);
    let sample_id = match params.sample_id.as_deref() {
        None | Some("") => path_stem(&reads).to_string(),
        Some(sample_id) => sample_id.to_string(),
    };
    let analysis_mode = decode_analysis_mode(&params.analysis_mode)?;
    let mut heuristics =
        HeuristicParameters::new(params.region_extension_length, params.min_locus_coverage);
    // The read-length-saturated mixing weight is enabled in optimized-streaming mode only
    heuristics.is_optimized_streaming_mode = analysis_mode == AnalysisMode::OptimizedStreaming;
    heuristics.enable_reference_repeat_purity = !params.disable_quality_metrics;

    let log_level = decode_log_level(&params.log_level)?;
    let sort_catalog_by = decode_sort_catalog_by(&params.sort_catalog_by)?;

    let mut program_params = ProgramParameters {
        input_paths: InputPaths {
            hts_file: reads.clone(),
            reference: required(&params.reference),
            catalog: params.catalog_path().to_string(),
            hts_index_file: params.reads_index.clone().unwrap_or_default(),
        },
        sort_catalog_by,
        output_paths: OutputPaths {
            vcf: format!("{output_prefix}.vcf{compression_suffix}"),
            json: format!("{output_prefix}.json{compression_suffix}"),
            bamlet: format!("{output_prefix}_realigned.bam"),
            output_prefix,
        },
        sample: SampleParameters {
            id: sample_id,
            sex: decode_sample_sex(&params.sex)?,
        },
        heuristics,
        analysis_mode,
        locus: params.locus.clone().unwrap_or_default(),
        region: params.region.clone().unwrap_or_default(),
        start_with: params.start_with,
        n_loci: params.n_loci,
        max_locus_width_in_read_lengths: params.max_locus_width_in_read_lengths,
        plot_all: params.plot_all,
        disable_all_plots: params.disable_all_plots,
        log_level,
        thread_count: params.threads as usize,
        enable_bamlet_output: params.enable_bamlet_output,
        cache_mates: params.cache_mates,
        enable_allele_quality_metrics: !params.disable_quality_metrics,
        copy_catalog_fields: params.copy_catalog_fields,
        skip_hom_ref: params.skip_hom_ref,
        skip_missing_genotypes: params.skip_missing_genotypes,
        genotyping_approach: decode_genotyping_approach(&params.genotyping_approach)?,
        enable_consensus_sequences: !params.disable_consensus_sequences,
        max_depth: params.max_depth,
        output_genotype_timing: params.output_genotype_timing,
        resume: params.resume,
        abort_after_loci: params.internal_abort_after_loci,
        motif_composition_mode: decode_motif_composition_mode(
            params.output_motif_composition.as_deref(),
        )?,
        enable_flanking_variants: params.output_flanking_variants,
        enable_compressed_read_viz: !params.disable_compressed_readviz_output,
        discover_offtarget_regions: params.discover_offtarget_regions,
        disable_offtarget_discovery: params.disable_offtarget_discovery,
        genotype_quality_model: None,
    };
    // Like C++ streaming mode: the full genotyper at every locus and no --max-depth downsampling. Unlike there
    // (`app/ExpansionHunter.cpp:333-344`), off-target region discovery stays on: this mode has the index it needs.
    if params.analysis_mode == "streaming" {
        log::warn!("{STREAMING_ALIAS_MESSAGE}");
        program_params.genotyping_approach = GenotypingApproach::OnlyFull;
        program_params.max_depth = 0;
    }
    program_params.genotype_quality_model = load_genotype_quality_model(&params)?;
    Ok(Some(program_params))
}

/// The genotype-quality model: the `--genotype-quality-model` file, else the model compiled into the binary. It
/// annotates the allele quality metrics, so none is loaded when they are disabled (`io/ParameterLoading.cpp:653-680`).
fn load_genotype_quality_model(
    params: &UserParameters,
) -> Result<Option<Arc<GenotypeQualityModel>>> {
    if params.disable_quality_metrics {
        return Ok(None);
    }
    let model = match params.genotype_quality_model.as_deref() {
        Some(path) if !path.is_empty() => GenotypeQualityModel::load(path).map_err(|error| {
            invalid(format!(
                "Failed to load --genotype-quality-model '{path}': {error}"
            ))
        })?,
        _ => {
            GenotypeQualityModel::load_embedded().map_err(|error| Error::msg(error.to_string()))?
        }
    };
    Ok(Some(Arc::new(model)))
}

#[cfg(test)]
#[path = "validate_tests.rs"]
mod tests;
