//! Tests of command-line parsing and validation: the ported C++ AnalysisMode suite (adapted to streaming mode running
//! as optimized-streaming) and Rust tests of every check of `io/ParameterLoading.cpp`.

use super::*;
use crate::cli::options::help_text;
use crate::core::common::Sex;
use crate::util::temp_dir::TempDir;

// AnalysisModeTest.cpp, adapted: streaming mode runs as optimized-streaming

#[test]
fn valid_modes_decoded() {
    assert_eq!(decode_analysis_mode("seeking"), Ok(AnalysisMode::Seeking));
    assert_eq!(
        decode_analysis_mode("optimized-streaming"),
        Ok(AnalysisMode::OptimizedStreaming)
    );
    assert_eq!(
        decode_analysis_mode("streaming"),
        Ok(AnalysisMode::OptimizedStreaming)
    );
}

#[test]
fn region_parallel_streaming_rejected() {
    assert!(decode_analysis_mode("region-parallel-streaming").is_err());
}

#[test]
fn low_mem_streaming_rejected() {
    assert!(decode_analysis_mode("low-mem-streaming").is_err());
}

#[test]
fn unknown_mode_rejected() {
    assert!(decode_analysis_mode("not-a-real-mode").is_err());
}

// Rust-only tests

/// A directory with empty stand-ins for the input files (only their existence is checked)
struct InputFiles(TempDir);

impl InputFiles {
    fn new() -> Self {
        let dir = TempDir::new();
        for file in [
            "sample.bam",
            "sample.bam.bai",
            "reference.fa",
            "catalog.json",
        ] {
            dir.file(file, "");
        }
        Self(dir)
    }

    fn path(&self, file: &str) -> String {
        self.0.path(file)
    }

    /// A valid command line followed by `extra_args`.
    fn args(&self, extra_args: &[&str]) -> Vec<String> {
        let mut args = vec!["ExpansionHunter".to_string()];
        for (option, file) in [
            ("--reads", "sample.bam"),
            ("--reference", "reference.fa"),
            ("--catalog", "catalog.json"),
            ("--output-prefix", "out"),
        ] {
            args.push(option.to_string());
            args.push(self.path(file));
        }
        args.extend(extra_args.iter().map(|arg| arg.to_string()));
        args
    }

    fn load(&self, extra_args: &[&str]) -> ProgramParameters {
        load_program_parameters(self.args(extra_args))
            .unwrap()
            .unwrap()
    }

    fn error(&self, extra_args: &[&str]) -> String {
        load_program_parameters(self.args(extra_args))
            .unwrap_err()
            .to_string()
    }
}

fn error_for(args: &[&str]) -> String {
    load_program_parameters(args).unwrap_err().to_string()
}

#[test]
fn defaults_are_decoded() {
    let files = InputFiles::new();
    let params = files.load(&[]);
    assert_eq!(params.input_paths.hts_file, files.path("sample.bam"));
    assert_eq!(params.input_paths.catalog, files.path("catalog.json"));
    assert_eq!(params.input_paths.hts_index_file, "");
    assert_eq!(params.output_paths.vcf, files.path("out.vcf"));
    assert_eq!(params.output_paths.json, files.path("out.json"));
    assert_eq!(params.output_paths.bamlet, files.path("out_realigned.bam"));
    assert_eq!(params.output_paths.output_prefix, files.path("out"));
    // The sample id defaults to the reads file name without its extension
    assert_eq!(params.sample.id, "sample");
    assert_eq!(params.sample.sex, Sex::Female);
    assert_eq!(params.heuristics, HeuristicParameters::new(1000, 4.0));
    assert_eq!(params.analysis_mode, AnalysisMode::Seeking);
    assert_eq!(params.sort_catalog_by, SortCatalogBy::Position);
    assert_eq!(params.log_level, LogLevel::Info);
    assert_eq!(params.genotyping_approach, GenotypingApproach::Auto);
    assert_eq!(
        params.motif_composition_mode,
        MotifCompositionMode::FromCatalog
    );
    assert_eq!(
        (
            params.thread_count,
            params.max_depth,
            params.start_with,
            params.n_loci
        ),
        (1, 150, 0, 0)
    );
    assert_eq!(params.max_locus_width_in_read_lengths, 2.0);
    assert!(params.enable_allele_quality_metrics && params.enable_consensus_sequences);
    assert!(params.enable_compressed_read_viz);
    assert!(!params.resume && !params.enable_bamlet_output && !params.copy_catalog_fields);
    // The embedded genotype-quality model
    assert_eq!(
        params
            .genotype_quality_model
            .as_deref()
            .map(GenotypeQualityModel::version),
        Some(gqmodel::EMBEDDED_MODEL_VERSION)
    );
}

#[test]
fn options_are_decoded() {
    let files = InputFiles::new();
    let params = files.load(&[
        "--analysis-mode",
        "optimized-streaming",
        "--genotyping-approach",
        "only-full",
        "--sex",
        "male",
        "--sample-id",
        "NA12878",
        "-z",
        "--threads",
        "4",
        "--min-locus-coverage",
        "2.5",
        "--region-extension-length",
        "500",
        "--max-locus-width-in-read-lengths",
        "3.5",
        "--output-motif-composition",
        "loci-with-known-motifs",
        "--log-level",
        "warn",
        "--disable-quality-metrics",
        "--genotype-quality-model",
        "model.json.gz",
        "--resume",
        "--internal-abort-after-loci",
        "3",
    ]);
    assert_eq!(params.analysis_mode, AnalysisMode::OptimizedStreaming);
    assert!(params.heuristics.is_optimized_streaming_mode);
    assert_eq!(params.heuristics.region_extension_length, 500);
    assert_eq!(params.heuristics.min_locus_coverage, 2.5);
    assert_eq!(params.max_locus_width_in_read_lengths, 3.5);
    assert_eq!(params.genotyping_approach, GenotypingApproach::OnlyFull);
    assert_eq!(
        params.sample,
        SampleParameters {
            id: "NA12878".to_string(),
            sex: Sex::Male
        }
    );
    assert_eq!(params.output_paths.json, files.path("out.json.gz"));
    assert_eq!(params.output_paths.vcf, files.path("out.vcf.gz"));
    assert_eq!(params.thread_count, 4);
    assert_eq!(
        params.motif_composition_mode,
        MotifCompositionMode::LociWithKnownMotifs
    );
    assert_eq!(params.log_level, LogLevel::Warn);
    assert!(!params.enable_allele_quality_metrics);
    // Without quality metrics no genotype-quality model is loaded, so the missing model file is not noticed
    assert!(params.genotype_quality_model.is_none());
    assert!(params.resume);
    assert_eq!(params.abort_after_loci, 3);
}

#[test]
fn short_aliases_and_long_option_prefixes_are_accepted() {
    let files = InputFiles::new();
    let params = files.load(&[
        "-b",
        "id",
        "-l",
        "A,B",
        "-L",
        "chr1:1-100",
        "-s",
        "2",
        "-n",
        "5",
        "--ana",
        "seeking",
    ]);
    assert_eq!(params.sort_catalog_by, SortCatalogBy::LocusId);
    assert_eq!(
        (params.locus.as_str(), params.region.as_str()),
        ("A,B", "chr1:1-100")
    );
    assert_eq!((params.start_with, params.n_loci), (2, 5));

    let reference = files.path("reference.fa");
    let catalog = files.path("catalog.json");
    let reads = files.path("sample.bam");
    let out = files.path("out");
    let args = [
        "ExpansionHunter",
        "--ref",
        &reference,
        "--cat",
        &catalog,
        "--reads",
        &reads,
        "--output-p",
        &out,
    ];
    let params = load_program_parameters(args).unwrap().unwrap();
    assert_eq!(params.input_paths.reference, reference);
    // "--re" could be --reads, --reads-index, --reference or --region-extension-length
    assert!(files.error(&["--re", "x"]).contains("--re"));
}

#[test]
fn the_variant_catalog_alias_is_accepted() {
    let files = InputFiles::new();
    let mut args = files.args(&[]);
    let catalog_index = args.iter().position(|arg| arg == "--catalog").unwrap();
    args[catalog_index] = "--variant-catalog".to_string();
    let params = load_program_parameters(args).unwrap().unwrap();
    assert_eq!(params.input_paths.catalog, files.path("catalog.json"));
}

#[test]
fn the_old_names_of_disable_quality_metrics_and_disable_consensus_sequences_are_accepted() {
    let files = InputFiles::new();
    let params = files.load(&[]);
    assert!(params.enable_allele_quality_metrics && params.enable_consensus_sequences);
    for option in [
        "--disable-quality-metrics",
        "--dont-output-quality-metrics",
        "--dont-output-q",
    ] {
        assert!(
            !files.load(&[option]).enable_allele_quality_metrics,
            "{option}"
        );
    }
    for option in [
        "--disable-consensus-sequences",
        "--dont-output-consensus-sequences",
        "--dont-output-c",
    ] {
        assert!(
            !files.load(&[option]).enable_consensus_sequences,
            "{option}"
        );
    }
}

#[test]
fn help_and_version_print_and_stop() {
    assert_eq!(load_program_parameters(["ExpansionHunter"]), Ok(None));
    assert_eq!(
        load_program_parameters(["ExpansionHunter", "--help"]),
        Ok(None)
    );
    assert_eq!(
        load_program_parameters(["ExpansionHunter", "-h", "--reads", "x"]),
        Ok(None)
    );
    assert_eq!(
        load_program_parameters(["ExpansionHunter", "--version"]),
        Ok(None)
    );
    assert_eq!(load_program_parameters(["ExpansionHunter", "-v"]), Ok(None));
    // As in Boost, an unknown option is reported even next to --help
    assert!(load_program_parameters(["ExpansionHunter", "--help", "--bogus"]).is_err());
}

#[test]
fn the_help_lists_every_public_option_and_no_hidden_one() {
    let help = help_text();
    for option in [
        "--help",
        "--version",
        "--reads",
        "--reads-index",
        "--reference",
        "--catalog",
        "--sort-catalog-by",
        "--output-prefix",
        "--sample-id",
        "--sex",
        "--locus",
        "--region",
        "--start-with",
        "--n-loci",
        "--compress-output-files",
        "--plot-all",
        "--disable-all-plots",
        "--discover-offtarget-regions",
        "--disable-offtarget-discovery",
        "--copy-catalog-fields",
        "--skip-hom-ref",
        "--skip-missing-genotypes",
        "--output-motif-composition",
        "--output-flanking-variants",
        "--region-extension-length",
        "--min-locus-coverage",
        "--max-locus-width-in-read-lengths",
        "--aligner",
        "--analysis-mode",
        "--cache-mates",
        "--threads",
        "--log-level",
        "--disable-quality-metrics",
        "--disable-consensus-sequences",
        "--disable-compressed-readviz-output",
        "--enable-bamlet-output",
        "--genotyping-approach",
        "--max-depth",
        "--output-genotype-timing",
        "--genotype-quality-model",
        "--resume",
    ] {
        assert!(
            help.contains(&format!("{option} ")) || help.contains(&format!("{option}\n")),
            "{option}"
        );
    }
    for short_alias in ["-h,", "-v,", "-b,", "-l,", "-L,", "-s,", "-n,", "-z,"] {
        assert!(help.contains(short_alias), "{short_alias}");
    }
    assert!(!help.contains("--variant-catalog"));
    assert!(!help.contains("--dont-output-"));
    assert!(!help.contains("--internal-abort-after-loci"));
    assert!(help.contains("Basic options") && help.contains("Advanced options"));
}

#[test]
fn parse_errors_are_errors() {
    let files = InputFiles::new();
    assert!(files.error(&["--bogus"]).contains("--bogus"));
    assert!(files.error(&["--threads", "two"]).contains("two"));
    assert!(files
        .error(&["--plot-all", "--plot-all"])
        .contains("--plot-all"));
    assert!(files.error(&["--reads-index"]).contains("--reads-index"));
}

#[test]
fn positional_arguments_are_ignored_like_boost_does() {
    let files = InputFiles::new();
    // "yes" is not a value of the flag, but a positional argument
    let params = files.load(&["extra_positional_argument", "--plot-all", "yes"]);
    assert!(params.plot_all);
}

#[test]
fn exactly_one_catalog_option_is_needed_before_the_required_options() {
    assert_eq!(
        error_for(&["ExpansionHunter", "--reads", "x"]),
        "--catalog is required"
    );
    assert_eq!(
        error_for(&[
            "ExpansionHunter",
            "--catalog",
            "a",
            "--variant-catalog",
            "b"
        ]),
        "Cannot specify both --catalog and --variant-catalog"
    );
    assert_eq!(
        error_for(&["ExpansionHunter", "--catalog", "a"]),
        "the option '--output-prefix' is required but missing"
    );
    assert_eq!(
        error_for(&["ExpansionHunter", "--catalog", "a", "--output-prefix", "o"]),
        "the option '--reads' is required but missing"
    );
    assert_eq!(
        error_for(&[
            "ExpansionHunter",
            "--catalog",
            "a",
            "--output-prefix",
            "o",
            "--reads",
            "r"
        ]),
        "the option '--reference' is required but missing"
    );
}

#[test]
fn mutually_exclusive_options_are_rejected() {
    let files = InputFiles::new();
    assert_eq!(
        files.error(&["--plot-all", "--disable-all-plots"]),
        "--plot-all and --disable-all-plots are mutually exclusive"
    );
    assert_eq!(
        files.error(&[
            "--discover-offtarget-regions",
            "--disable-offtarget-discovery"
        ]),
        "--discover-offtarget-regions and --disable-offtarget-discovery are mutually exclusive"
    );
}

#[test]
fn removed_and_unknown_analysis_modes_are_rejected() {
    let files = InputFiles::new();
    assert_eq!(
        files.error(&["--analysis-mode", "low-mem-streaming"]),
        "low-mem-streaming is no longer a separate analysis mode: use '--analysis-mode optimized-streaming \
         --genotyping-approach only-full' instead"
    );
    assert_eq!(
        files.error(&["--analysis-mode", "fast"]),
        "fast is not a valid analysis mode"
    );
}

#[test]
fn streaming_mode_runs_as_optimized_streaming_with_the_full_genotyper_everywhere() {
    let files = InputFiles::new();
    let params = files.load(&[
        "--analysis-mode",
        "streaming",
        "--max-depth",
        "40",
        "--discover-offtarget-regions",
    ]);
    assert_eq!(params.analysis_mode, AnalysisMode::OptimizedStreaming);
    assert_eq!(params.genotyping_approach, GenotypingApproach::OnlyFull);
    assert_eq!(params.max_depth, 0);
    assert!(params.discover_offtarget_regions);
    assert!(!params.disable_offtarget_discovery);
    // The options C++ rejects in streaming mode are still rejected with its messages
    assert_eq!(
        files.error(&[
            "--analysis-mode",
            "streaming",
            "--genotyping-approach",
            "only-full"
        ]),
        "--genotyping-approach only applies to optimized-streaming mode, not to streaming mode"
    );
    assert!(files
        .error(&["--analysis-mode", "streaming", "--resume"])
        .starts_with("--resume only works in optimized-streaming mode, not in streaming mode"));
}

#[test]
fn genotyping_approach_is_checked() {
    let files = InputFiles::new();
    assert_eq!(
        files.error(&["--genotyping-approach", "quick"]),
        "--genotyping-approach must be set to auto, only-quick or only-full, not 'quick'"
    );
    assert_eq!(
        files.error(&["--genotyping-approach", "only-quick"]),
        "--genotyping-approach only applies to optimized-streaming mode, not to seeking mode"
    );
}

#[test]
fn resume_needs_optimized_streaming_without_a_bamlet() {
    let files = InputFiles::new();
    assert_eq!(
        files.error(&["--resume"]),
        "--resume only works in optimized-streaming mode, not in seeking mode, which writes its output only once all \
         loci have been genotyped"
    );
    assert_eq!(
        files.error(&["--resume", "--enable-bamlet-output", "--analysis-mode", "optimized-streaming"]),
        "--resume and --enable-bamlet-output cannot be used together: the bamlet is rewritten from scratch on each \
         run, so a resumed run would produce one covering only the loci it genotyped"
    );
}

#[test]
fn motif_composition_mode_is_checked() {
    let files = InputFiles::new();
    assert_eq!(
        files.error(&["--output-motif-composition", "all"]),
        "--output-motif-composition must be set to all-loci, loci-with-non-ref-motifs, loci-with-known-motifs or \
         never, not 'all'"
    );
    let params = files.load(&[
        "--output-motif-composition",
        "never",
        "--analysis-mode",
        "streaming",
    ]);
    assert_eq!(params.motif_composition_mode, MotifCompositionMode::Never);
}

#[test]
fn local_reads_need_an_index() {
    let files = InputFiles::new();
    let reads = files.path("sample.bam");
    std::fs::remove_file(files.path("sample.bam.bai")).unwrap();
    assert_eq!(files.error(&[]), format!("Could not find index of {reads}"));
    // An index that replaces the extension is found too
    std::fs::write(files.path("sample.csi"), "").unwrap();
    files.load(&[]);
    std::fs::remove_file(files.path("sample.csi")).unwrap();
    // An explicit index needs no index next to the reads, but must exist unless it is a URL
    files.load(&["--reads-index", &files.path("reference.fa")]);
    files.load(&["--reads-index", "gs://bucket/sample.bam.bai"]);
    let missing_index = files.path("missing.bai");
    assert_eq!(
        files.error(&["--reads-index", &missing_index]),
        format!("{missing_index} is not a path to an existing file")
    );
}

#[test]
fn input_files_must_exist_unless_they_are_urls() {
    let files = InputFiles::new();
    for (option, file) in [
        ("--reads", "sample.bam"),
        ("--reference", "reference.fa"),
        ("--catalog", "catalog.json"),
    ] {
        let mut args = files.args(&[]);
        let index = args.iter().position(|arg| arg == option).unwrap() + 1;
        args[index] = files.path(&format!("missing_{file}"));
        assert_eq!(
            load_program_parameters(&args).unwrap_err().to_string(),
            format!("{} is not a path to an existing file", args[index])
        );
        // URLs are not checked, except for the catalog
        args[index] = format!("gs://bucket/{file}");
        let result = load_program_parameters(&args);
        if option == "--catalog" {
            assert_eq!(
                result.unwrap_err().to_string(),
                "gs://bucket/catalog.json is not a path to an existing file"
            );
        } else {
            assert!(result.is_ok(), "{option}");
        }
    }
}

#[test]
fn optimized_streaming_needs_the_catalog_sorted_by_position() {
    let files = InputFiles::new();
    assert_eq!(
        files.error(&["--analysis-mode", "optimized-streaming", "--sort-catalog-by", "id"]),
        "--sort-catalog-by position must be specified when --analysis-mode is set to 'optimized-streaming'"
    );
    assert_eq!(
        files.error(&["--sort-catalog-by", "name"]),
        "Sort catalog by must be set to either position, id, or none"
    );
    assert_eq!(
        files.load(&["--sort-catalog-by", "none"]).sort_catalog_by,
        SortCatalogBy::None
    );
}

#[test]
fn the_output_prefix_must_be_a_valid_file_name_in_an_existing_directory() {
    let files = InputFiles::new();
    let mut args = files.args(&[]);
    let index = args
        .iter()
        .position(|arg| arg == "--output-prefix")
        .unwrap()
        + 1;
    // Boost.Filesystem v3 gives "<existing dir>/" the valid file name "."
    let existing_dir = files.path("");
    assert!(existing_dir.ends_with('/'));
    for valid_prefix in [
        "out".to_string(),
        "out.v1_A-b".to_string(),
        "/out".to_string(),
        existing_dir,
    ] {
        args[index] = valid_prefix.clone();
        assert!(load_program_parameters(&args).is_ok(), "{valid_prefix}");
    }
    for invalid_prefix in [
        files.path("out put"),
        files.path("missing_dir/"),
        files.path("missing_dir/out"),
        "o:ut".to_string(),
        "/".to_string(),
    ] {
        args[index] = invalid_prefix.clone();
        assert_eq!(
            load_program_parameters(&args).unwrap_err().to_string(),
            format!("{invalid_prefix} is not a valid output path")
        );
    }
}

#[test]
fn the_sample_id_is_checked() {
    let files = InputFiles::new();
    let long_id = "x".repeat(10001);
    assert_eq!(
        files.error(&["--sample-id", &long_id]),
        "--sample-id is 10001 characters long, more than the 10000 allowed"
    );
    files.load(&["--sample-id", &long_id[..10000]]);
    assert_eq!(
        files.error(&["--sample-id", "a b"]),
        "--sample-id 'a b' must not contain whitespace"
    );
    assert_eq!(
        files.error(&["--sample-id", "a\tb"]),
        "--sample-id 'a\tb' must not contain whitespace"
    );
}

#[test]
fn sex_aligner_and_region_are_checked() {
    let files = InputFiles::new();
    assert_eq!(
        files.error(&["--sex", "Male"]),
        "Male is not a valid sex encoding"
    );
    assert_eq!(
        files.error(&["--aligner", "path-aligner"]),
        PATH_ALIGNER_REMOVED_MESSAGE
    );
    assert_eq!(
        files.error(&["--aligner", "bwa"]),
        "bwa is not a valid aligner type"
    );
    files.load(&["--aligner", "dag-aligner"]);
    assert_eq!(
        files.error(&["--region", "chr1:x-y"]),
        "chr1:x-y is not a valid genomic region"
    );
    assert_eq!(
        files.error(&["--region", "chr1:200-100"]),
        "chr1:200-100 is not a valid genomic region"
    );
    // A contig name alone is checked when the catalog is loaded
    assert_eq!(files.load(&["--region", "chr1"]).region, "chr1");
}

#[test]
fn numeric_ranges_are_checked() {
    let files = InputFiles::new();
    for length in ["499", "1501"] {
        assert_eq!(
            files.error(&["--region-extension-length", length]),
            format!(
                "Extension length of size {length} is not supported; the range of allowed extensions is between 500 \
                 and 1500"
            )
        );
    }
    files.load(&["--region-extension-length", "1500"]);
    for multiple in ["-1", "NaN", "inf"] {
        assert_eq!(
            files.error(&[&format!("--max-locus-width-in-read-lengths={multiple}")]),
            format!(
                "--max-locus-width-in-read-lengths must be a positive number, or 0 for no limit, not {multiple}"
            )
        );
    }
    files.load(&["--max-locus-width-in-read-lengths", "0"]);
    assert_eq!(
        files.error(&["--threads", "0"]),
        "Thread count cannot be less than 1"
    );
    assert_eq!(
        files.error(&["--threads=-2"]),
        "Thread count cannot be less than 1"
    );
}

#[test]
fn the_log_level_is_checked_after_the_other_options() {
    let files = InputFiles::new();
    assert_eq!(
        files.error(&["--log-level", "verbose"]),
        "Log level must be set to either trace, debug, info, warn, or error"
    );
    assert_eq!(
        files.error(&["--log-level", "verbose", "--threads", "0"]),
        "Thread count cannot be less than 1"
    );
    assert_eq!(
        files.load(&["--log-level", "trace"]).log_level,
        LogLevel::Trace
    );
}

#[test]
fn the_default_sample_id_is_the_reads_file_stem() {
    assert_eq!(path_stem("dir/sample.final.cram"), "sample.final");
    assert_eq!(path_stem("gs://bucket/sample.bam"), "sample");
    assert_eq!(path_stem("sample"), "sample");
    assert_eq!(path_stem("dir/.."), "..");
}

#[test]
fn genotype_quality_model_is_loaded_from_the_given_file() {
    let files = InputFiles::new();
    // The embedded model's file: its version is the file name without .json.gz
    let model_path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../gqmodel/data/genotype_quality_model_from_HG002_and_CHM1_CHM13_plus50.20261221.json.gz"
    );
    let params = files.load(&["--genotype-quality-model", model_path]);
    assert_eq!(
        params
            .genotype_quality_model
            .as_deref()
            .map(GenotypeQualityModel::version),
        Some(gqmodel::EMBEDDED_MODEL_VERSION)
    );

    let missing = files.path("missing_model.json");
    assert_eq!(
        files.error(&["--genotype-quality-model", &missing]),
        format!(
            "Failed to load --genotype-quality-model '{missing}': genotype-quality model: cannot open {missing}"
        )
    );
}
