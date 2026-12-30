//! The locus finder and target mask of optimized-streaming mode (port of `sample/GenomeQueryCollection.{hh,cpp}`).

use crate::catalog::locus_description::LocusDescription;
use crate::hts::analyzer_finder::AnalyzerFinder;
use crate::hts::genome_mask::GenomeMask;

/// The loci searchable by window, and a mask of the windows for fast read screening (`GenomeQueryCollection`,
/// `sample/GenomeQueryCollection.hh:30-39`). Only the constructor from locus descriptions is ported; the one from locus
/// analyzers served the dropped streaming mode.
#[derive(Debug, Clone, Default)]
pub struct GenomeQueryCollection {
    pub analyzer_finder: AnalyzerFinder,
    pub target_region_mask: GenomeMask,
}

impl GenomeQueryCollection {
    /// Over the windows (locus plus flanks) of the loci `begin..end` of the catalog; OfftargetRegions are left out, since
    /// the in-repeat read pairs there are read through the index, apart from the streamed reads (see
    /// `modes::offtarget_read_pairs`). Port of
    /// `sample/GenomeQueryCollection.cpp:51-64, 73-83`.
    pub fn new(locus_descriptions: &[LocusDescription], begin: usize, end: usize) -> Self {
        let mut target_region_mask = GenomeMask::new();
        for locus in &locus_descriptions[begin..end] {
            target_region_mask.add_region(
                locus.locus_contig_index(),
                locus.locus_and_flanks_start(),
                locus.locus_and_flanks_end(),
            );
        }
        Self {
            analyzer_finder: AnalyzerFinder::from_locus_descriptions(
                locus_descriptions,
                begin,
                end,
            ),
            target_region_mask,
        }
    }
}
