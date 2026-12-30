//! ExpansionHunter library: catalog, read collection, genotyping, read visualization and output.
#![warn(clippy::iter_over_hash_type)]

pub mod alignment;
pub mod app;
pub mod catalog;
pub mod cli;
pub mod core;
pub mod genotype_quality;
pub mod genotyping;
pub mod hts;
pub mod locus;
pub mod modes;
pub mod output;
pub mod reviewer;
pub mod util;

/// The release version, written as Version in RunInfo (C++ `kVersionNumber`, `app/Version.hh`).
pub const VERSION_NUMBER: &str = env!("CARGO_PKG_VERSION");

/// The short SHA of the commit the program was built from, written as Commit in RunInfo (C++ `kCommitSha`).
pub const COMMIT_SHA: &str = env!("EH_GIT_COMMIT_SHA");

/// The program name and version with the build's commit, printed by `--version` and at startup (C++ `kProgramVersion`).
pub const PROGRAM_VERSION: &str = concat!(
    "ExpansionHunter v",
    env!("CARGO_PKG_VERSION"),
    " (",
    env!("EH_GIT_COMMIT_DATE"),
    ", ",
    env!("EH_GIT_COMMIT_SHA"),
    ")"
);

/// Errors reported to the user. The message of each variant is the text C++ puts in the corresponding exception.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum Error {
    /// A contig name that is in neither form (with or without "chr") in the contig list (C++ `MissingContigError`,
    /// `core/ReferenceContigInfo.hh:40-48`). Catalog loading catches it to skip a locus or drop an off-target region.
    #[error("Invalid contig name {0}")]
    MissingContig(String),
    /// A locus that can't be genotyped because its catalog record is wrong or doesn't fit the reference: its
    /// `LocusSkippedReason`, and the complete user-visible message.
    #[error("{message}")]
    UnusableLocus {
        reason: &'static str,
        message: String,
    },
    /// Any other error; the string is the complete user-visible message.
    #[error("{0}")]
    Msg(String),
    /// A BAM/CRAM read that failed (for example because the connection to a remote file dropped) rather than ending
    /// normally (C++ `htshelpers::ReadFailureError`, `core/HtsHelpers.hh:42-48`). Code that catches a locus's errors so
    /// that the run can go on must let this one through: the run stops instead of writing results from fewer reads.
    #[error("{0}")]
    ReadFailure(String),
}

impl Error {
    /// Shorthand for [`Error::Msg`].
    pub fn msg(message: impl Into<String>) -> Self {
        Error::Msg(message.into())
    }

    /// Shorthand for [`Error::UnusableLocus`].
    pub fn unusable_locus(reason: &'static str, message: impl Into<String>) -> Self {
        Error::UnusableLocus {
            reason,
            message: message.into(),
        }
    }

    /// The `LocusSkippedReason` of a locus that has no genotype because of this error.
    pub fn locus_skipped_reason(&self) -> &'static str {
        match self {
            Error::UnusableLocus { reason, .. } => reason,
            Error::MissingContig(_) => "contig_not_in_reference_fasta",
            Error::Msg(_) | Error::ReadFailure(_) => "unexpected_error_during_genotyping",
        }
    }
}

/// A graph-tools exception that reaches the user keeps its `what()` text.
impl From<graphtools::Error> for Error {
    fn from(error: graphtools::Error) -> Self {
        Error::Msg(error.message().to_owned())
    }
}

/// The crate's result type.
pub type Result<T> = std::result::Result<T, Error>;
