//! Tools that combine the ExpansionHunter output JSONs of many samples: `generate_multisample_tsv` ([`tsv`]),
//! `generate_multisample_qc_stats` ([`qc_stats`]) and `check_for_pathogenic_RFC1_expansions` ([`rfc1`]).
//!
//! All read the JSONs as streams ([`json`]), local or in Google Cloud Storage ([`files`], [`gcs`]). The first two put each
//! one's repeats into genomic order ([`order`]) and merge them one repeat at a time in several threads ([`merge`]), so they
//! hold no JSON in memory, and at most one chromosome's rows per thread while they sort a JSON. They can add the repeats that
//! ExpansionHunter's options left out of the JSONs ([`left_out`]). The third looks only for the RFC1 locus of each JSON, and
//! keeps the order of its members ([`value`]).

pub mod cli;
pub mod counts;
pub mod files;
pub mod gcs;
pub mod json;
pub mod left_out;
pub mod merge;
pub mod order;
pub mod qc_stats;
pub mod rfc1;
pub mod tsv;
pub mod value;

use std::process::ExitCode;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// A mistake on the command line.
    #[error("{0}")]
    Usage(String),
    /// Anything else that stops the run, such as an unreadable input.
    #[error("{0}")]
    Failed(String),
}

pub type Result<T> = std::result::Result<T, Error>;

/// Returns an [`Error::Failed`].
pub fn failed<T>(message: impl Into<String>) -> Result<T> {
    Err(Error::Failed(message.into()))
}

/// Returns a function that turns an error about a file into an [`Error::Failed`] that names the file.
pub fn failed_at<E: std::fmt::Display>(path: impl std::fmt::Display) -> impl FnOnce(E) -> Error {
    move |error| Error::Failed(format!("{path}: {error}"))
}

/// Runs a tool and returns its exit status: 0, 2 for a mistake on the command line (as clap does), or 1.
pub fn run_tool(tool: impl FnOnce() -> Result<()>) -> ExitCode {
    files::raise_open_file_limit();
    match tool() {
        Ok(()) => ExitCode::SUCCESS,
        Err(Error::Usage(message)) => {
            eprintln!("error: {message}\n\nFor more information, try '--help'.");
            ExitCode::from(2)
        }
        Err(Error::Failed(message)) => {
            eprintln!("ERROR: {message}");
            ExitCode::FAILURE
        }
    }
}
