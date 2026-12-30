//! Reading BAM/CRAM files through htslib, and finding the loci that a read belongs to (port of `core/HtsHelpers`,
//! `sample/{HtsFileSeeker,HtsFileStreamer,MateExtractor,GenomeMask,GenomeQueryCollection,AnalyzerFinder}`).
//!
//! All read access goes through [`read_source::ReadSource`], which owns the htslib handles of one open file. The
//! readers built on it ([`seeker::HtsFileSeeker`], [`streamer::HtsFileStreamer`] and
//! [`mate_extractor::MateExtractor`]) are per thread: open one per worker. A thread that decodes CRAM 3.1 needs a large
//! stack ([`crate::core::worker_threads::large_stack_thread`]).

pub mod analyzer_finder;
pub mod genome_mask;
pub mod genome_query;
pub mod helpers;
pub mod mate_cache;
pub mod mate_extractor;
pub mod read_source;
pub mod seeker;
pub mod streamer;

#[cfg(test)]
mod tests;
