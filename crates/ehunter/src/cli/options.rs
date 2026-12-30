//! Command-line options: every flag of the C++ tool with its default, short alias and help text
//! (`io/ParameterLoading.cpp:100-213`).

use std::ffi::OsString;

use clap::{CommandFactory, Parser};

use crate::{Error, Result, PROGRAM_VERSION};

/// The command-line options as parsed, before validation (C++ `UserParameters`). Options without a default are
/// `None` when not given. Like Boost.Program_options, an unambiguous prefix of a long option is accepted.
#[derive(Debug, Clone, Parser)]
#[command(
    name = "ExpansionHunter",
    about = None,
    long_about = None,
    disable_help_flag = true,
    disable_version_flag = true,
    infer_long_args = true
)]
pub struct UserParameters {
    #[arg(
        short = 'h',
        long,
        help_heading = "Basic options",
        help = "Print help message"
    )]
    pub help: bool,

    #[arg(
        short = 'v',
        long,
        help_heading = "Basic options",
        help = "Print version number"
    )]
    pub version: bool,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "aligned reads BAM/CRAM file/URL"
    )]
    pub reads: Option<String>,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "BAM/CRAM index file/URL (default: auto-detected from --reads path)"
    )]
    pub reads_index: Option<String>,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "reference genome FASTA file"
    )]
    pub reference: Option<String>,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "JSON file with variants to genotype"
    )]
    pub catalog: Option<String>,

    #[arg(
        short = 'b',
        long,
        default_value = "position",
        help_heading = "Basic options",
        help = "sort the catalog by 'position' (to sort loci by their genomic coordinates), 'id' (to sort by LocusId), or 'none' (meaning don't sort). The sorting will happen before applying --start-with or --n-loci filters if specified."
    )]
    pub sort_catalog_by: String,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "prefix for the output files"
    )]
    pub output_prefix: Option<String>,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "sample id to use in the output VCF and JSON (default: the --reads filename prefix)"
    )]
    pub sample_id: Option<String>,

    #[arg(
        long,
        default_value = "female",
        help_heading = "Basic options",
        help = "sample sex; must be either 'male' or 'female'"
    )]
    pub sex: String,

    #[arg(
        short = 'l',
        long,
        help_heading = "Basic options",
        help = "filter the input catalog by LocusId (or a list of comma-separated LocusIds)"
    )]
    pub locus: Option<String>,

    #[arg(
        short = 'L',
        long,
        help_heading = "Basic options",
        help = "filter the input catalog to this genomic region (e.g. chr1:1000-2000)"
    )]
    pub region: Option<String>,

    #[arg(
        short = 's',
        long,
        default_value_t = 0,
        help_heading = "Basic options",
        help = "after sorting the catalog, skip this many loci"
    )]
    pub start_with: usize,

    #[arg(
        short = 'n',
        long,
        default_value_t = 0,
        help_heading = "Basic options",
        help = "after sorting the catalog, process only this many loci after applying --start-with"
    )]
    pub n_loci: usize,

    #[arg(
        short = 'z',
        long,
        help_heading = "Basic options",
        help = "compress the vcf and json output files, adding .gz to their filenames"
    )]
    pub compress_output_files: bool,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "Generate REViewer images for all loci"
    )]
    pub plot_all: bool,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "Disable read visualization output (overrides any PlotReadVisualization conditions specified in the catalog)"
    )]
    pub disable_all_plots: bool,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "Find off-target regions for each sample and output GenotypeWithOfftargetReads at loci whose only variant is a repeat and that have no OfftargetRegions, as if their catalog record had \"DiscoverOfftargetRegions\": true. A locus with several variants gets discovery only from a DiscoverOfftargetRegions list in its catalog record. In optimized-streaming mode, discovery runs only at loci genotyped by the full genotyper (see --genotyping-approach) whose reads were not reservoir-sampled (see --max-depth)"
    )]
    pub discover_offtarget_regions: bool,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "Turn off off-target region discovery at every locus (overrides any \"DiscoverOfftargetRegions\": true in the catalog)"
    )]
    pub disable_offtarget_discovery: bool,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "Copy any extra fields from the input catalog (e.g., Gene, Diseases) to the output JSON"
    )]
    pub copy_catalog_fields: bool,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "Exclude loci with homozygous reference genotypes from the VCF and JSON outputs"
    )]
    pub skip_hom_ref: bool,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "Exclude loci with missing genotypes (eg. due to low coverage) from the VCF and JSON outputs"
    )]
    pub skip_missing_genotypes: bool,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "Add motif counts (of each motif and of each pair of adjacent motifs in the repeat sequence of the reads, per locus and, where the alleles differ enough in length or sequence, per allele) to the JSON output for repeat loci whose motif is 2 bp or longer and at most a third of the read length. 'all-loci' adds them to every such locus; 'loci-with-non-ref-motifs' adds them only where the reads contain a motif that the reference repeat sequence does not (a catalog motif made only of A, C, G and T always counts as present); 'loci-with-known-motifs' adds them only to loci whose catalog record has a non-empty KnownMotifs list; 'never' adds them to no locus. Overrides the catalog: only without this option do the loci whose catalog record has \"OutputMotifComposition\": true get them. Only for loci with a single repeat."
    )]
    pub output_motif_composition: Option<String>,

    #[arg(
        long,
        help_heading = "Basic options",
        help = "Add a FlankingVariants field to each haplotype in the JSON output, containing the SNVs and indels in the flanks of each locus, along with the number of read pairs that support each variant allele. The variants are phased with the repeat alleles by assigning each read pair to a haplotype, based on the repeat allele it aligns to best, or on the alleles that it shares, at nearby variants, with read pairs that were assigned that way. Only for loci that contain only repeats and are genotyped by the full genotyper; in optimized-streaming mode, add --genotyping-approach only-full to genotype every locus that way."
    )]
    pub output_flanking_variants: bool,

    #[arg(
        long,
        default_value_t = 1000,
        help_heading = "Advanced options",
        help = "How far from the target regions of a locus to search for informative reads, and the length of the reference flanks added on each side of the locus. OfftargetRegions listed in the catalog are searched as given, without this extension."
    )]
    pub region_extension_length: i32,

    #[arg(
        long,
        default_value = "4",
        help_heading = "Advanced options",
        help = "Minimum read coverage depth for diploid loci (set to half for loci on haploid chromosomes). In optimized-streaming mode, it applies only to the loci genotyped by the full genotyper."
    )]
    pub min_locus_coverage: f64,

    #[arg(
        long,
        default_value = "2",
        help_heading = "Advanced options",
        help = "Skip loci whose reference region is wider than this many times the read length (e.g. 2 or 1.5). 0 turns this limit off"
    )]
    pub max_locus_width_in_read_lengths: f64,

    #[arg(
        long,
        default_value = "dag-aligner",
        help_heading = "Advanced options",
        help = "Graph aligner to use (only dag-aligner is supported)"
    )]
    pub aligner: String,

    #[arg(
        long,
        default_value = "seeking",
        help_heading = "Advanced options",
        help = "Analysis workflow to use ('seeking' or 'optimized-streaming'). 'streaming' runs as optimized-streaming with --genotyping-approach only-full --max-depth 0, the closest equivalent of the former streaming mode"
    )]
    pub analysis_mode: String,

    #[arg(
        long,
        help_heading = "Advanced options",
        help = "In seeking mode, cache reads across loci to speed up execution. In optimized-streaming mode, this applies only to reading off-target regions"
    )]
    pub cache_mates: bool,

    #[arg(
        long,
        default_value_t = 1,
        help_heading = "Advanced options",
        help = "Number of threads to use"
    )]
    pub threads: i32,

    #[arg(
        long,
        default_value = "info",
        help_heading = "Advanced options",
        help = "'trace', 'debug', 'info', 'warn', or 'error'"
    )]
    pub log_level: String,

    // The aliases of this option and the next are their names in version 6.0.0
    #[arg(
        long,
        alias = "dont-output-quality-metrics",
        help_heading = "Advanced options",
        help = "Disable quality metrics (Depth, QD, pOk, etc. of each allele, and ReferenceRepeatPurity) in JSON output"
    )]
    pub disable_quality_metrics: bool,

    #[arg(
        long,
        alias = "dont-output-consensus-sequences",
        help_heading = "Advanced options",
        help = "Leave the consensus allele sequences (ConsensusSequence and ConsensusSequenceReadSupport) out of the JSON output"
    )]
    pub disable_consensus_sequences: bool,

    #[arg(
        long,
        help_heading = "Advanced options",
        help = "Disable compact read visualization strings (CompressedReadViz) in JSON output"
    )]
    pub disable_compressed_readviz_output: bool,

    #[arg(
        long,
        help_heading = "Advanced options",
        help = "Enable bamlet output (BAM file of realigned reads)"
    )]
    pub enable_bamlet_output: bool,

    #[arg(
        long,
        default_value = "auto",
        help_heading = "Advanced options",
        help = "In optimized-streaming mode, this selects which genotyper(s) run on each locus. 'auto': evaluates the read data at a locus and automatically decides whether to use the fast spanning-read heuristics to genotype the locus, or, if there's evidence of a larger expansion, whether to fall back on the original computationally-heavy ExpansionHunter genotyper which realigns reads to a graph. 'only-quick': tries to use fast heuristics for all loci, skipping those that cannot be genotyped using spanning reads. Mainly for benchmarking and debugging. 'only-full': disables the fast heuristic genotyper and uses the original ExpansionHunter genotyper on all loci (this mode was previously available as a separate --analysis-mode called 'low-mem-streaming'). RareRepeat loci that list OfftargetRegions always go to the original genotyper."
    )]
    pub genotyping_approach: String,

    #[arg(
        long,
        default_value_t = 150,
        help_heading = "Advanced options",
        help = "In optimized-streaming mode, cap the average base-level depth processed per locus (reads * read length / locus-window width) using reservoir sampling, to bound memory and runtime at pathological high-coverage loci (e.g. centromeric/satellite repeats). Not applied to RareRepeat loci that list OfftargetRegions. 0 disables the cap"
    )]
    pub max_depth: i32,

    #[arg(
        long,
        help_heading = "Advanced options",
        help = "Record each locus's thread-CPU genotyping time, in milliseconds, in the output JSON as GenotypingTimeMillis. Applies only to optimized-streaming mode."
    )]
    pub output_genotype_timing: bool,

    #[arg(
        long,
        help_heading = "Advanced options",
        help = "Path to a genotype-quality model (.json or .json.gz) used to add per-allele PredictedLengthCorrectionFactor / pOk / pTooShort / pTooLong fields. Overrides the model compiled into the binary."
    )]
    pub genotype_quality_model: Option<String>,

    #[arg(
        long,
        help_heading = "Advanced options",
        help = "Make an interrupted run restartable: keep the per-contig temp output files (<output-prefix>.contig<N>.{json,vcf}) and a list of finished loci (<output-prefix>.processed_loci.txt) up to date as the run proceeds, and, if they are already present from an interrupted run, skip the loci the list names and continue from there. These files are deleted once the final output files have been written. Only works in optimized-streaming mode."
    )]
    pub resume: bool,

    #[arg(long, hide = true, help = "Alias for --catalog (deprecated)")]
    pub variant_catalog: Option<String>,

    #[arg(
        long,
        default_value_t = 0,
        hide = true,
        help = "Test hook: abort the process (without unwinding) once this many loci have been checkpointed, to produce a deterministically interrupted --resume run"
    )]
    pub internal_abort_after_loci: usize,

    /// Positional arguments, which Boost.Program_options (with no positional options declared) silently ignores
    #[arg(hide = true)]
    pub ignored_positional_arguments: Vec<String>,
}

impl UserParameters {
    /// The catalog path, from `--catalog` or its hidden alias `--variant-catalog` (resolved by
    /// [`parse_user_parameters`]).
    pub fn catalog_path(&self) -> &str {
        self.catalog.as_deref().unwrap_or_default()
    }
}

/// The help text of the visible options.
pub fn help_text() -> String {
    UserParameters::command().render_help().to_string()
}

/// Parses the command line (`args` includes the program name). Running with no arguments or with `--help` prints the
/// help to stderr, and `--version` prints `Starting <version>` to stderr; both then return `None`. Port of
/// `tryParsingUserParameters` (`io/ParameterLoading.cpp:100-213`): after parsing, exactly one of `--catalog` and
/// `--variant-catalog` must be given (checked before the required options), and then `--output-prefix`, `--reads`
/// and `--reference` are required, reported in that (alphabetical, as Boost does) order.
pub fn parse_user_parameters<I, T>(args: I) -> Result<Option<UserParameters>>
where
    I: IntoIterator<Item = T>,
    T: Into<OsString> + Clone,
{
    let args: Vec<OsString> = args.into_iter().map(Into::into).collect();
    let mut params = UserParameters::try_parse_from(&args)
        .map_err(|error| Error::msg(clap_error_message(&error)))?;

    if args.len() <= 1 || params.help {
        eprintln!("{}", help_text());
        return Ok(None);
    }
    if params.version {
        eprintln!("Starting {PROGRAM_VERSION}");
        return Ok(None);
    }

    match (params.catalog.is_some(), params.variant_catalog.is_some()) {
        (true, true) => {
            return Err(Error::msg(
                "Cannot specify both --catalog and --variant-catalog",
            ))
        }
        (false, true) => params.catalog = params.variant_catalog.take(),
        (true, false) => {}
        (false, false) => return Err(Error::msg("--catalog is required")),
    }

    for (name, value) in [
        ("output-prefix", &params.output_prefix),
        ("reads", &params.reads),
        ("reference", &params.reference),
    ] {
        if value.is_none() {
            return Err(Error::msg(format!(
                "the option '--{name}' is required but missing"
            )));
        }
    }
    Ok(Some(params))
}

/// The first line of a clap error, without its "error: " prefix and the usage hint that follows it.
fn clap_error_message(error: &clap::Error) -> String {
    let rendered = error.render().to_string();
    let first_line = rendered.lines().next().unwrap_or_default();
    first_line
        .strip_prefix("error: ")
        .unwrap_or(first_line)
        .to_string()
}
