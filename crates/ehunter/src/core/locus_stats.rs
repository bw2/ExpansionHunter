//! Read length, fragment length and depth of a locus, estimated from its graph alignments, or, for the
//! optimized-streaming quick genotyper, from its reads' linear alignments (port of `core/LocusStats.{hh,cpp}`).

use graphtools::{Graph, GraphAlignment, NodeId};
use rust_htslib::htslib::{BAM_CHARD_CLIP, BAM_CIGAR_MASK, BAM_CIGAR_SHIFT, BAM_CSOFT_CLIP};

use crate::core::common::{determine_expected_allele_count, AlleleCount, ChromType, Sex};
use crate::core::genomic_region::GenomicRegion;
use crate::core::read::{FullRead, FullReadPair};

/// Statistics of the reads at a locus (`LocusStats.hh:42-67`)
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocusStats {
    allele_count: AlleleCount,
    mean_read_len: i32,
    mean_frag_len: i32,
    depth: f64,
}

impl Default for LocusStats {
    /// One allele, no reads (`LocusStats.hh:45-52`)
    fn default() -> Self {
        Self::new(AlleleCount::One, 0, 0, 0.0)
    }
}

impl LocusStats {
    pub fn new(
        allele_count: AlleleCount,
        mean_read_len: i32,
        mean_frag_len: i32,
        depth: f64,
    ) -> Self {
        Self {
            allele_count,
            mean_read_len,
            mean_frag_len,
            depth,
        }
    }

    pub fn allele_count(&self) -> AlleleCount {
        self.allele_count
    }

    pub fn mean_read_length(&self) -> i32 {
        self.mean_read_len
    }

    pub fn mean_frag_length(&self) -> i32 {
        self.mean_frag_len
    }

    pub fn depth(&self) -> f64 {
        self.depth
    }
}

/// Count and mean of integer samples, like the C++ `boost::accumulators` set it replaces: the sum is kept in an
/// `int` (wrapping here instead of C++'s undefined overflow) and the mean is sum / count in double precision
#[derive(Debug, Clone, Copy, Default)]
struct MeanAccumulator {
    count: usize,
    sum: i32,
}

impl MeanAccumulator {
    fn add(&mut self, sample: i32) {
        self.count += 1;
        self.sum = self.sum.wrapping_add(sample);
    }

    fn mean(&self) -> f64 {
        f64::from(self.sum) / self.count as f64
    }

    /// Adds the fragment length of a pair, given each mate's start and length: from the start of the mate that ends
    /// first to the end of the other; pairs ending at the same position are skipped (`LocusStats.cpp:148-174,283-299`)
    fn add_frag_len(&mut self, read_start: i64, read_len: i64, mate_start: i64, mate_len: i64) {
        let read_end = read_start + read_len;
        let mate_end = mate_start + mate_len;
        if read_end < mate_end {
            self.add((mate_end - read_start) as i32);
        } else if mate_end < read_end {
            self.add((read_end - mate_start) as i32);
        }
    }
}

/// Mean read length (truncated), mean fragment length (truncated) and depth = mean read length * reads / start
/// positions, where start positions = the sum of both flank lengths minus the mean read length. When reads are at least
/// as long as both flanks combined there are no start positions and the depth is 0 (C++ commit 44b3607; before it the
/// depth was infinite or negative). Shared by both calculators so that Coverage means the same in both genotypers
/// (`LocusStats.cpp:111-137,301-331`).
fn estimate_stats(
    allele_count: AlleleCount,
    read_lengths: &MeanAccumulator,
    frag_lengths: &MeanAccumulator,
    flank_length_sum: i64,
) -> LocusStats {
    let read_count = read_lengths.count as i32;
    if read_count == 0 {
        return LocusStats::new(allele_count, 0, 0, 0.0);
    }

    let mean_read_length = read_lengths.mean() as i32;
    let number_of_start_positions = flank_length_sum - i64::from(mean_read_length);
    let depth = if number_of_start_positions > 0 {
        f64::from(mean_read_length) * (f64::from(read_count) / number_of_start_positions as f64)
    } else {
        0.0
    };

    let mean_frag_len = if frag_lengths.count != 0 {
        frag_lengths.mean() as i32
    } else {
        0
    };

    LocusStats::new(allele_count, mean_read_length, mean_frag_len, depth)
}

/// Collects read and fragment lengths from the alignments of a locus, assuming the first and last graph nodes are
/// the flanks (`LocusStatsCalculator`, `LocusStats.hh:71-95`)
#[derive(Debug, Clone)]
pub struct LocusStatsCalculator {
    chrom_type: ChromType,
    read_length_accumulator: MeanAccumulator,
    frag_length_accumulator: MeanAccumulator,
    left_flank_id: NodeId,
    right_flank_id: NodeId,
    left_flank_length: i32,
    right_flank_length: i32,
}

impl LocusStatsCalculator {
    /// `LocusStats.cpp:75-84`
    pub fn new(chrom_type: ChromType, graph: &Graph) -> Self {
        let left_flank_id = 0;
        let right_flank_id = graph.num_nodes() as NodeId - 1;
        Self {
            chrom_type,
            read_length_accumulator: MeanAccumulator::default(),
            frag_length_accumulator: MeanAccumulator::default(),
            left_flank_id,
            right_flank_id,
            left_flank_length: graph.node_seq(left_flank_id).len() as i32,
            right_flank_length: graph.node_seq(right_flank_id).len() as i32,
        }
    }

    /// `LocusStats.cpp:86-91`
    pub fn inspect(&mut self, read_align: &GraphAlignment, mate_align: &GraphAlignment) {
        self.record_read_len(read_align);
        self.record_read_len(mate_align);
        self.record_frag_len(read_align, mate_align);
    }

    /// `LocusStats.cpp:93`
    pub fn inspect_read(&mut self, read_align: &GraphAlignment) {
        self.record_read_len(read_align);
    }

    /// See `estimate_stats` (`LocusStats.cpp:111-137`)
    pub fn estimate(&self, sample_sex: Sex) -> LocusStats {
        estimate_stats(
            determine_expected_allele_count(self.chrom_type, sample_sex),
            &self.read_length_accumulator,
            &self.frag_length_accumulator,
            i64::from(self.left_flank_length) + i64::from(self.right_flank_length),
        )
    }

    /// Counts the read's length if its alignment starts on a flank node (`LocusStats.cpp:139-146`)
    pub fn record_read_len(&mut self, read_align: &GraphAlignment) {
        let first_node = read_align.path().get_node_id_by_index(0);
        if first_node == self.left_flank_id || first_node == self.right_flank_id {
            self.read_length_accumulator
                .add(read_align.query_length() as i32);
        }
    }

    /// Records the fragment length of a pair whose two alignments start on the same flank (`LocusStats.cpp:148-174`)
    fn record_frag_len(&mut self, read_align: &GraphAlignment, mate_align: &GraphAlignment) {
        let read_start_node = read_align.path().get_node_id_by_index(0);
        let mate_start_node = mate_align.path().get_node_id_by_index(0);
        let mates_start_on_left_flank =
            read_start_node == self.left_flank_id && mate_start_node == self.left_flank_id;
        let mates_start_on_right_flank =
            read_start_node == self.right_flank_id && mate_start_node == self.right_flank_id;

        if !mates_start_on_left_flank && !mates_start_on_right_flank {
            return;
        }

        self.frag_length_accumulator.add_frag_len(
            i64::from(read_align.path().start_position()),
            i64::from(read_align.query_length()),
            i64::from(mate_align.path().start_position()),
            i64::from(mate_align.query_length()),
        );
    }
}

/// Reference position of the read's first base: POS moved back by a leading soft clip (after any hard clip), so that a
/// read whose leading repeat bases the aligner soft-clipped starts in the repeat, as the graph aligner would place it
/// (`readStartIncludingSoftClip`, `LocusStats.cpp:43-59`).
fn read_start_including_soft_clip(read: &FullRead) -> i64 {
    let mut start = i64::from(read.s.pos);
    for &operation in &read.s.cigar {
        match operation & BAM_CIGAR_MASK {
            BAM_CHARD_CLIP => continue,
            BAM_CSOFT_CLIP => start -= i64::from(operation >> BAM_CIGAR_SHIFT),
            _ => {}
        }
        break;
    }
    start
}

/// The flank a read starts in (`LocusStatsCalculatorFromReadAlignments::Flank`, `LocusStats.hh:137-142`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Flank {
    None,
    Left,
    Right,
}

/// The read length, fragment length and depth of a locus from its reads' linear (BAM/CRAM) alignments, for the
/// optimized-streaming quick genotyper, which does no graph alignment (`LocusStatsCalculatorFromReadAlignments`,
/// `LocusStats.hh:119-167`).
///
/// It measures what [`LocusStatsCalculator`] measures, so that Coverage means the same in both genotypers: reads whose
/// first base (leading soft clip included) lies in a reference flank of `--region-extension-length` bases, with the
/// same start-position denominator. Unlike it, it counts every mapped read on the locus contig that fits in the locus
/// window, since there is no graph alignment to gate on.
#[derive(Debug, Clone)]
pub struct LocusStatsCalculatorFromReadAlignments {
    chrom_type: ChromType,
    read_length_accumulator: MeanAccumulator,
    frag_length_accumulator: MeanAccumulator,
    locus_region: GenomicRegion,
    /// The flanks, half-open and clamped to the contig: [left_flank_start, locus start) and [locus end,
    /// right_flank_end)
    left_flank_start: i64,
    right_flank_end: i64,
}

impl LocusStatsCalculatorFromReadAlignments {
    /// The flanks are `region_extension_length` bases on each side of the repeat, clamped to the start of the contig
    /// and, when `contig_length` is positive, to its end; a `contig_length` of 0 leaves the right flank unbounded
    /// (`LocusStats.cpp:177-192`).
    pub fn new(
        chrom_type: ChromType,
        locus_region: GenomicRegion,
        region_extension_length: i32,
        contig_length: i64,
    ) -> Self {
        let extension = i64::from(region_extension_length);
        let right_flank_end = locus_region.end + extension;
        Self {
            chrom_type,
            read_length_accumulator: MeanAccumulator::default(),
            frag_length_accumulator: MeanAccumulator::default(),
            locus_region,
            left_flank_start: 0.max(locus_region.start - extension),
            right_flank_end: if contig_length > 0 {
                contig_length.min(right_flank_end)
            } else {
                right_flank_end
            },
        }
    }

    /// The flank a read starts in: it must be mapped to the locus contig, fit in the locus window measured from POS
    /// (as the read-admission gates measure it), and not start inside the repeat; its flank is decided by its first
    /// base, leading soft clip included. A read whose aligned part starts at or after the repeat start while its first
    /// base is before the repeat end starts inside the repeat, however long its clip (`LocusStats.cpp:194-249`).
    fn flank_containing_read_start(&self, read: &FullRead) -> Flank {
        if !read.s.is_mapped || read.s.chrom_id != self.locus_region.contig_index {
            return Flank::None;
        }
        let first_base_position_including_soft_clip = read_start_including_soft_clip(read);
        let aligned_part_start = i64::from(read.s.pos);
        let aligned_part_start_plus_read_length =
            aligned_part_start + read.r.sequence().len() as i64;
        if aligned_part_start < self.left_flank_start
            || aligned_part_start_plus_read_length > self.right_flank_end
        {
            return Flank::None;
        }
        if aligned_part_start >= self.locus_region.start
            && first_base_position_including_soft_clip < self.locus_region.end
        {
            return Flank::None;
        }
        if first_base_position_including_soft_clip < self.locus_region.start {
            Flank::Left
        } else if self.locus_region.end <= first_base_position_including_soft_clip {
            Flank::Right
        } else {
            Flank::None
        }
    }

    /// Counts the length of each mate that starts in a flank, and the fragment length of a pair whose mates start in
    /// the same flank (`LocusStats.cpp:251-276`).
    pub fn inspect(&mut self, read_pair: &FullReadPair) {
        let read_flank = read_pair
            .first_mate
            .as_ref()
            .map_or(Flank::None, |read| self.flank_containing_read_start(read));
        let mate_flank = read_pair
            .second_mate
            .as_ref()
            .map_or(Flank::None, |mate| self.flank_containing_read_start(mate));
        if let (Some(read), true) = (&read_pair.first_mate, read_flank != Flank::None) {
            self.record_read_len(read);
        }
        if let (Some(mate), true) = (&read_pair.second_mate, mate_flank != Flank::None) {
            self.record_read_len(mate);
        }
        if let (Some(read), Some(mate)) = (&read_pair.first_mate, &read_pair.second_mate) {
            if read_flank != Flank::None && read_flank == mate_flank {
                self.record_frag_len(read, mate);
            }
        }
    }

    /// `LocusStats.cpp:278-281`
    fn record_read_len(&mut self, read: &FullRead) {
        self.read_length_accumulator
            .add(read.r.sequence().len() as i32);
    }

    /// The fragment length of a pair, both mates measured from their first bases (`LocusStats.cpp:283-299`)
    fn record_frag_len(&mut self, read: &FullRead, mate: &FullRead) {
        self.frag_length_accumulator.add_frag_len(
            read_start_including_soft_clip(read),
            read.r.sequence().len() as i64,
            read_start_including_soft_clip(mate),
            mate.r.sequence().len() as i64,
        );
    }

    /// See `estimate_stats` (`LocusStats.cpp:301-331`)
    pub fn estimate(&self, sample_sex: Sex) -> LocusStats {
        estimate_stats(
            determine_expected_allele_count(self.chrom_type, sample_sex),
            &self.read_length_accumulator,
            &self.frag_length_accumulator,
            (self.locus_region.start - self.left_flank_start)
                + (self.right_flank_end - self.locus_region.end),
        )
    }
}

#[cfg(test)]
#[path = "locus_stats_from_read_alignments_tests.rs"]
mod from_read_alignments_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
    use graphtools::test_support::make_str_graph;

    fn align(first_node_start: i32, graph_cigar: &str, graph: &Graph) -> GraphAlignment {
        decode_graph_alignment(first_node_start, graph_cigar, graph).unwrap()
    }

    // LocusStatsTest.cpp: the two LocusStatsCalculator cases and the case added by C++ commit 44b3607. The
    // LocusStatsCalculatorFromReadAlignments cases are in locus_stats_from_read_alignments_tests.rs.

    #[test]
    fn locus_stats_calculator_no_data_given_stats_not_calculated() {
        let graph = make_str_graph("TAATG", "CCG", "CCTTATTA");

        let stats_calculator = LocusStatsCalculator::new(ChromType::Autosome, &graph);

        assert_eq!(
            LocusStats::new(AlleleCount::Two, 0, 0, 0.0),
            stats_calculator.estimate(Sex::Female)
        );
    }

    #[test]
    fn locus_stats_calculator_typical_read_lengths_stats_calculated() {
        let graph = make_str_graph("TAATG", "CCG", "CCTTATTA");

        let mut stats_calculator = LocusStatsCalculator::new(ChromType::Autosome, &graph);

        let alignment_starting_on_left_flank = align(3, "0[2M]1[2M]", &graph);
        let alignment_starting_inside_repeat = align(0, "1[3M]", &graph);
        let alignment_starting_on_right_flank = align(0, "2[3M]", &graph);

        for _ in 0..29 {
            stats_calculator.record_read_len(&alignment_starting_on_left_flank);
            stats_calculator.record_read_len(&alignment_starting_inside_repeat);
            stats_calculator.record_read_len(&alignment_starting_on_right_flank);
        }
        stats_calculator.record_read_len(&alignment_starting_on_right_flank);
        stats_calculator.record_read_len(&alignment_starting_on_right_flank);

        assert_eq!(
            LocusStats::new(AlleleCount::Two, 3, 0, 18.0),
            stats_calculator.estimate(Sex::Female)
        );
    }

    #[test]
    fn locus_stats_calculator_reads_at_least_as_long_as_both_flanks_zero_depth() {
        // Flanks are 5 + 8 = 13 bases, so reads of 13 or more bases leave no start positions; depth used to come out
        // infinite (13-base reads) or negative (14-base reads)
        let graph = make_str_graph("TAATG", "CCG", "CCTTATTA");

        let mut calculator_for_13_base_reads =
            LocusStatsCalculator::new(ChromType::Autosome, &graph);
        calculator_for_13_base_reads.record_read_len(&align(0, "0[5M]1[3M]1[3M]2[2M]", &graph));
        assert_eq!(
            LocusStats::new(AlleleCount::Two, 13, 0, 0.0),
            calculator_for_13_base_reads.estimate(Sex::Female)
        );

        let mut calculator_for_14_base_reads =
            LocusStatsCalculator::new(ChromType::Autosome, &graph);
        calculator_for_14_base_reads.record_read_len(&align(0, "0[5M]1[3M]1[3M]2[3M]", &graph));
        assert_eq!(
            LocusStats::new(AlleleCount::Two, 14, 0, 0.0),
            calculator_for_14_base_reads.estimate(Sex::Female)
        );
    }

    // Rust-only tests

    #[test]
    fn fragment_lengths_come_from_pairs_starting_on_the_same_flank() {
        let graph = make_str_graph("TAATGTAATG", "CCG", "CCTTATTACC");
        let mut stats_calculator = LocusStatsCalculator::new(ChromType::X, &graph);
        // Both start on the left flank: read 0..4, mate 2..9, fragment length 9
        stats_calculator.inspect(&align(0, "0[4M]", &graph), &align(2, "0[7M]", &graph));
        // Mate starts in the repeat: lengths recorded only for the read, no fragment length
        stats_calculator.inspect(&align(1, "0[4M]", &graph), &align(0, "1[3M]", &graph));
        // Both start on the right flank: read 5..9, mate 0..6, fragment length 9
        stats_calculator.inspect(&align(5, "2[4M]", &graph), &align(0, "2[6M]", &graph));
        let stats = stats_calculator.estimate(Sex::Male);
        assert_eq!(stats.allele_count(), AlleleCount::One);
        // Read lengths 4, 7, 4, 4, 6: mean 5
        assert_eq!(stats.mean_read_length(), 5);
        assert_eq!(stats.mean_frag_length(), 9);
        // 5 reads * 5 bases / (10 + 10 - 5) start positions
        assert_eq!(stats.depth(), 5.0 * (5.0 / 15.0));
    }
}
