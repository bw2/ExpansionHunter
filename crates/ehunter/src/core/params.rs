//! Program parameters (port of `core/Parameters.{hh,cpp}`).

use std::fmt;
use std::sync::Arc;

use gqmodel::GenotypeQualityModel;

use crate::core::common::Sex;

/// The analysis workflow (`core/Parameters.hh:45-50`). C++'s `streaming` mode has no variant of its own:
/// `--analysis-mode streaming` runs as optimized-streaming (see `cli::validate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnalysisMode {
    Seeking,
    OptimizedStreaming,
}

impl fmt::Display for AnalysisMode {
    /// Spelled as on the command line, which is also the JSON `RunInfo.AnalysisMode` value
    /// (`analysisModeToString`, `core/Parameters.cpp:27-39`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            AnalysisMode::Seeking => "seeking",
            AnalysisMode::OptimizedStreaming => "optimized-streaming",
        })
    }
}

/// `--genotyping-approach`: which genotyper(s) optimized-streaming mode runs on each locus
/// (`OptimizedStreamingGenotypingApproach`, `core/Parameters.hh:58-64`). RareRepeat loci that list OfftargetRegions
/// always go to the full genotyper, which alone uses off-target reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenotypingApproach {
    /// The quick spanning-read heuristic where it resolves the locus, the full graph-based genotyper elsewhere
    Auto,
    /// The quick heuristic only, except on the RareRepeat loci that list OfftargetRegions
    OnlyQuick,
    /// The full genotyper on every locus (the former low-mem-streaming analysis mode)
    OnlyFull,
}

impl fmt::Display for GenotypingApproach {
    /// `core/Parameters.cpp:41-53`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            GenotypingApproach::Auto => "auto",
            GenotypingApproach::OnlyQuick => "only-quick",
            GenotypingApproach::OnlyFull => "only-full",
        })
    }
}

/// `--log-level` (`core/Parameters.hh:70-77`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LogLevel {
    Trace,
    Debug,
    Info,
    Warn,
    Error,
}

/// `--sort-catalog-by` (`core/Parameters.hh:79-84`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SortCatalogBy {
    Position,
    LocusId,
    None,
}

/// `--output-motif-composition`: which loci get a MotifComposition record (`core/Parameters.hh:87-93`). C++ has neither
/// `FromCatalog` nor `Never`: without the option, no locus gets one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MotifCompositionMode {
    /// The option isn't given: the loci whose catalog record has `"OutputMotifComposition": true`
    FromCatalog,
    /// No locus, whatever the catalog says
    Never,
    AllLoci,
    LociWithNonRefMotifs,
    /// Only loci whose catalog record has a non-empty KnownMotifs list
    LociWithKnownMotifs,
}

impl fmt::Display for MotifCompositionMode {
    /// Spelled as on the command line, "from-catalog" when the option is not given (`core/Parameters.cpp:55-69`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            MotifCompositionMode::FromCatalog => "from-catalog",
            MotifCompositionMode::Never => "never",
            MotifCompositionMode::AllLoci => "all-loci",
            MotifCompositionMode::LociWithNonRefMotifs => "loci-with-non-ref-motifs",
            MotifCompositionMode::LociWithKnownMotifs => "loci-with-known-motifs",
        })
    }
}

/// Input files (`core/Parameters.hh:98-119`). An empty `hts_index_file` means the index is found next to the reads.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct InputPaths {
    pub hts_file: String,
    pub reference: String,
    pub catalog: String,
    pub hts_index_file: String,
}

/// Output files (`core/Parameters.hh:121-145`; the unused `timing` path is not ported).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct OutputPaths {
    pub vcf: String,
    pub json: String,
    pub bamlet: String,
    pub output_prefix: String,
}

/// Sample id and sex (`core/Parameters.hh:147-162`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SampleParameters {
    pub id: String,
    pub sex: Sex,
}

/// Locus-independent settings of the read extraction and alignment heuristics (`core/Parameters.hh:164-210`). The
/// fixed, unexposed `qualityCutoffForGoodBaseCall` and `skipUnaligned`, and the aligner type (only the DAG aligner is
/// ported), are left out.
#[derive(Debug, Clone, PartialEq)]
pub struct HeuristicParameters {
    /// How far from the target regions to look for reads, and the length of the reference flanks added on each side of
    /// the locus (`--region-extension-length`). The catalog's off-target regions are not extended.
    pub region_extension_length: i32,
    /// `--min-locus-coverage`
    pub min_locus_coverage: f64,
    pub kmer_len_for_alignment: i32,
    pub padding_length: i32,
    pub seed_affix_trim_length: i32,
    pub orientation_predictor_kmer_len: i32,
    pub orientation_predictor_min_kmer_count: i32,
    /// Caps the repeat tract at one read length in the genotyper's per-allele mixing weight
    pub is_optimized_streaming_mode: bool,
    /// Whether repeats get a ReferenceRepeatPurity (off with `--disable-quality-metrics`)
    pub enable_reference_repeat_purity: bool,
}

impl HeuristicParameters {
    /// The C++ constructor's defaults for everything but the two command-line values.
    pub fn new(region_extension_length: i32, min_locus_coverage: f64) -> Self {
        Self {
            region_extension_length,
            min_locus_coverage,
            kmer_len_for_alignment: 14,
            padding_length: 10,
            seed_affix_trim_length: 14,
            orientation_predictor_kmer_len: 10,
            orientation_predictor_min_kmer_count: 3,
            is_optimized_streaming_mode: false,
            enable_reference_repeat_purity: true,
        }
    }
}

/// Per-locus genotyping parameters, some of which the catalog can set (`core/Parameters.hh:213-229`).
#[derive(Debug, Clone, PartialEq)]
pub struct GenotyperParameters {
    /// Base error rate assumed by the SNV key-allele genotyping model
    pub error_rate: f64,
    /// Threshold to call an SNV key allele confidently present or absent
    pub likelihood_ratio_threshold: f64,
    /// Minimal estimated locus depth to attempt genotyping
    pub min_locus_coverage: f64,
    /// Minimal number of reads spanning a variant breakpoint
    pub min_breakpoint_spanning_reads: i32,
    /// Caps the repeat tract at one read length in the per-allele read-yield mixing weight (optimized-streaming)
    pub is_optimized_streaming_mode: bool,
}

impl GenotyperParameters {
    /// The defaults: error rate 0.02, likelihood-ratio threshold 10000, 5 breakpoint-spanning reads.
    pub fn new(min_locus_coverage: f64) -> Self {
        Self {
            error_rate: 0.02,
            likelihood_ratio_threshold: 10000.0,
            min_locus_coverage,
            min_breakpoint_spanning_reads: 5,
            is_optimized_streaming_mode: false,
        }
    }
}

/// Everything the command line sets (`core/Parameters.hh:231-383`), and the genotype-quality model it selects.
#[derive(Debug, Clone, PartialEq)]
pub struct ProgramParameters {
    pub input_paths: InputPaths,
    pub sort_catalog_by: SortCatalogBy,
    pub output_paths: OutputPaths,
    pub sample: SampleParameters,
    pub heuristics: HeuristicParameters,
    pub analysis_mode: AnalysisMode,
    /// `--locus`: comma-separated LocusIds to keep (empty: all)
    pub locus: String,
    /// `--region`: "chr:start-end" or a contig name (empty: all)
    pub region: String,
    pub start_with: usize,
    pub n_loci: usize,
    /// Loci whose reference region is wider than this many read lengths are skipped (0: no limit)
    pub max_locus_width_in_read_lengths: f64,
    pub plot_all: bool,
    pub disable_all_plots: bool,
    pub log_level: LogLevel,
    pub thread_count: usize,
    pub enable_bamlet_output: bool,
    pub cache_mates: bool,
    pub enable_allele_quality_metrics: bool,
    pub copy_catalog_fields: bool,
    pub skip_hom_ref: bool,
    pub skip_missing_genotypes: bool,
    /// Ignored by seeking mode, which always runs the full genotyper
    pub genotyping_approach: GenotypingApproach,
    /// Whether the consensus sequences are written; see `modes::needs_consensus_sequences` for when they are built
    pub enable_consensus_sequences: bool,
    /// Target maximum average depth per locus window in optimized-streaming mode (0: unlimited)
    pub max_depth: i32,
    pub output_genotype_timing: bool,
    pub resume: bool,
    /// Test hook (`--internal-abort-after-loci`): abort once this many loci are checkpointed; 0 disables it
    pub abort_after_loci: usize,
    pub motif_composition_mode: MotifCompositionMode,
    pub enable_flanking_variants: bool,
    pub enable_compressed_read_viz: bool,
    /// `--discover-offtarget-regions` and `--disable-offtarget-discovery`, applied when the catalog is loaded
    pub discover_offtarget_regions: bool,
    pub disable_offtarget_discovery: bool,
    /// The model given by `--genotype-quality-model`, else the embedded one; None when quality metrics are disabled
    pub genotype_quality_model: Option<Arc<GenotypeQualityModel>>,
}

impl Default for ProgramParameters {
    /// The command-line defaults, with empty paths (for tests and the parity examples).
    fn default() -> Self {
        Self {
            input_paths: InputPaths::default(),
            sort_catalog_by: SortCatalogBy::Position,
            output_paths: OutputPaths::default(),
            sample: SampleParameters::default(),
            heuristics: HeuristicParameters::new(1000, 4.0),
            analysis_mode: AnalysisMode::Seeking,
            locus: String::new(),
            region: String::new(),
            start_with: 0,
            n_loci: 0,
            max_locus_width_in_read_lengths: 2.0,
            plot_all: false,
            disable_all_plots: false,
            log_level: LogLevel::Info,
            thread_count: 1,
            enable_bamlet_output: false,
            cache_mates: false,
            enable_allele_quality_metrics: true,
            copy_catalog_fields: false,
            skip_hom_ref: false,
            skip_missing_genotypes: false,
            genotyping_approach: GenotypingApproach::Auto,
            enable_consensus_sequences: true,
            max_depth: 150,
            output_genotype_timing: false,
            resume: false,
            abort_after_loci: 0,
            motif_composition_mode: MotifCompositionMode::FromCatalog,
            enable_flanking_variants: false,
            enable_compressed_read_viz: true,
            discover_offtarget_regions: false,
            disable_offtarget_discovery: false,
            genotype_quality_model: None,
        }
    }
}
