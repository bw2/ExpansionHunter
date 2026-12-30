//! The ExpansionHunter program: reads the command line, the reference and the catalog, genotypes every locus and writes
//! the VCF and JSON outputs (port of `app/ExpansionHunter.cpp`).

use std::ffi::OsString;
use std::sync::Arc;

use crate::catalog::loading::{load_catalog_for_analysis, SkippedLoci};
use crate::catalog::locus_description::LocusDescription;
use crate::catalog::spec_decoding::convert_locus_descriptions_to_locus_specs;
use crate::cli::load_program_parameters;
use crate::core::common::current_epoch_seconds;
use crate::core::contig_info::ReferenceContigInfo;
use crate::core::params::{AnalysisMode, ProgramParameters};
use crate::core::reference::FastaReference;
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::{LocusSpecification, RegionCatalog};
use crate::modes::optimized_streaming::hts_low_mem_streaming_sample_analysis;
use crate::modes::seeking::hts_seeking_sample_analysis;
use crate::modes::{plot_policy, should_filter_locus};
use crate::output::json_writer::{write_json, RunMetadata};
use crate::output::vcf_writer::write_vcf;
use crate::output::OutputFile;
use crate::util::logging;
use crate::{Result, PROGRAM_VERSION};

/// Runs the program on its command line (`args` includes the program name) and returns its exit code: 0, or 1 after
/// logging the error that stopped the run (`main`, `app/ExpansionHunter.cpp:231-370`).
pub fn run(args: Vec<OsString>) -> i32 {
    use_system_ca_bundle();
    logging::init();
    let started_epoch = current_epoch_seconds();
    // The command line for RunInfo: the arguments joined with spaces, unquoted (`joinCommandLine`, `:217-229`)
    let command_line = args
        .iter()
        .map(|arg| arg.to_string_lossy())
        .collect::<Vec<_>>()
        .join(" ");
    log::info!("Starting {PROGRAM_VERSION}");
    match run_analysis(args, started_epoch, &command_line) {
        Ok(()) => 0,
        Err(error) => {
            log::error!("{error}");
            1
        }
    }
}

/// Certificate bundles of common systems: Debian and Ubuntu, Fedora and RHEL, openSUSE, and macOS and Alpine.
const SYSTEM_CA_BUNDLES: [&str; 4] = [
    "/etc/ssl/certs/ca-certificates.crt",
    "/etc/pki/tls/certs/ca-bundle.crt",
    "/etc/ssl/ca-bundle.pem",
    "/etc/ssl/cert.pem",
];

/// The libcurl that hts-sys links statically has no certificate bundle configured, so every https:// and gs:// read
/// fails certificate verification ("Libcurl reported error 60") unless `CURL_CA_BUNDLE`, which htslib passes to
/// libcurl, names one. Unless it is set already, sets it to the first of [`SYSTEM_CA_BUNDLES`] that exists. Called
/// before any other thread starts, since it changes the environment.
fn use_system_ca_bundle() {
    if std::env::var_os("CURL_CA_BUNDLE").is_some() {
        return;
    }
    if let Some(path) = SYSTEM_CA_BUNDLES
        .iter()
        .find(|path| std::path::Path::new(path).is_file())
    {
        std::env::set_var("CURL_CA_BUNDLE", path);
    }
}

fn run_analysis(args: Vec<OsString>, started_epoch: i64, command_line: &str) -> Result<()> {
    let Some(params) = load_program_parameters(args)? else {
        return Ok(());
    };
    logging::set_level(params.log_level);

    let input_paths = &params.input_paths;
    log::info!(
        "Analyzing sample {} from {}",
        params.sample.id,
        input_paths.hts_file
    );
    log::info!("Initializing reference from {}", input_paths.reference);
    let reference = FastaReference::new(
        &input_paths.reference,
        ReferenceContigInfo::from_reads_header(&input_paths.hts_file)?,
    )?;

    log::info!("Reading catalog from {}", input_paths.catalog);
    let (locus_descriptions, mut skipped_loci, typical_read_length) =
        load_catalog_for_analysis(&params, reference.contig_info())?;
    if params.analysis_mode == AnalysisMode::OptimizedStreaming {
        log::info!("Running sample analysis in {} mode", params.analysis_mode);
        return hts_low_mem_streaming_sample_analysis(
            &params,
            reference.contig_info(),
            locus_descriptions,
            &skipped_loci,
            typical_read_length,
            started_epoch,
            command_line,
        );
    }

    let (region_catalog, undecodable_loci) = convert_locus_descriptions_to_locus_specs(
        &locus_descriptions,
        &params.heuristics,
        &reference,
        plot_policy(&params),
    );
    let motif_composition_enabled = locus_descriptions
        .iter()
        .any(LocusDescription::output_motif_composition);
    drop(locus_descriptions);

    log::info!("Running sample analysis in seeking mode");
    let sample_findings = hts_seeking_sample_analysis(
        &params,
        &region_catalog,
        reference.contig_info(),
        typical_read_length,
    )?;
    let (region_catalog, sample_findings, failed_loci) =
        keep_loci_to_write(&params, region_catalog, sample_findings)?;
    if !params.skip_missing_genotypes {
        skipped_loci.extend(undecodable_loci);
        skipped_loci.extend(failed_loci);
    }

    log::info!("Writing output to disk");
    let output_paths = &params.output_paths;
    let mut vcf_file = OutputFile::create(&output_paths.vcf)?;
    write_vcf(
        &mut vcf_file,
        &params.sample.id,
        &reference,
        &region_catalog,
        &sample_findings,
    )?;
    vcf_file.finish()?;

    let run = RunMetadata {
        analysis_mode: params.analysis_mode,
        genotyping_approach: params.genotyping_approach,
        thread_count: params.thread_count,
        typical_read_length,
        motif_composition_enabled,
        command_line,
        started_epoch,
        genotype_quality_model: params.genotype_quality_model.as_deref(),
    };
    let mut json_file = OutputFile::create(&output_paths.json)?;
    write_json(
        &mut json_file,
        &params.sample,
        &run,
        reference.contig_info(),
        &region_catalog,
        &sample_findings,
        &skipped_loci,
        params.copy_catalog_fields,
        params.enable_consensus_sequences,
    )?;
    json_file.finish()
}

/// The loci that get full output records, with their findings: those that were genotyped and that `--skip-hom-ref` /
/// `--skip-missing-genotypes` keep. The VCF header declares the contigs of these loci only. Also returns the loci whose
/// genotyping failed, with their `LocusSkippedReason`s. Port of `filterSkippedLoci` (`app/ExpansionHunter.cpp:67-90`).
fn keep_loci_to_write(
    params: &ProgramParameters,
    region_catalog: RegionCatalog,
    sample_findings: Vec<std::result::Result<LocusFindings, &'static str>>,
) -> Result<(RegionCatalog, Vec<LocusFindings>, SkippedLoci)> {
    let mut kept_catalog: Vec<Arc<LocusSpecification>> = Vec::new();
    let mut kept_findings = Vec::new();
    let mut failed_loci = SkippedLoci::new();
    for (locus_spec, locus_findings) in region_catalog.into_iter().zip(sample_findings) {
        let locus_findings = match locus_findings {
            Ok(locus_findings) => locus_findings,
            Err(reason) => {
                failed_loci.insert(locus_spec.locus_id().to_string(), reason);
                continue;
            }
        };
        if should_filter_locus(
            &locus_spec,
            &locus_findings,
            params.skip_hom_ref,
            params.skip_missing_genotypes,
        )? {
            continue;
        }
        kept_catalog.push(locus_spec);
        kept_findings.push(locus_findings);
    }
    Ok((kept_catalog, kept_findings, failed_loci))
}
