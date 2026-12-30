//! Where a read's original alignment places a repeat tract (port of `locus/RepeatTractEdges.hh`).

use rust_htslib::htslib::{BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CINS, BAM_CMATCH};

/// Where a read's original alignment places the repeat tract, the locus [locus_start, locus_end), in the read, and how
/// many bases of the repeat allele the read shows, built up one CIGAR operation at a time. The optimized-streaming
/// quick genotyper uses it for its size vote and consensus tract, and motif composition for assigning reads to
/// alleles, so the two always agree (`locus/RepeatTractEdges.hh:30-47`).
///
/// Three kinds of operation can place a tract edge:
/// - an aligned match (M/=/X), which puts a read base at the reference position;
/// - a whole-motif insertion exactly on the edge, which is how an aligner represents extra repeat copies it pushed
///   just outside the locus, and whose bases the allele length counts;
/// - a deletion containing the edge, where the read has no base at those positions and the current read position
///   already is the first base after (or the last base before) the deleted stretch.
///
/// A soft clip never places an edge, and neither does a skipped-reference (N) operation. The start edge uses
/// half-open containment (locus_start < operation end); the end edge is inclusive for matches. Edges are first-wins,
/// except that a whole-motif insertion on the end edge extends the end that the match right before it placed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RepeatTractEdges {
    pub locus_start: i64,
    pub locus_end: i64,
    pub motif_size: i32,
    /// Read position of the tract's first base, or -1 if no operation placed the start edge
    pub start: i32,
    /// The reference position the tract's first base stands for: locus_start, the position after a deletion that
    /// contains locus_start, or locus_start minus a whole-motif insertion on it
    pub reference_position_at_start: i64,
    /// Read position just past the tract's last base, or -1 if no operation placed the end edge
    pub end: i32,
    /// Whether the tract starts with a whole-motif insertion on the edge
    pub starts_with_edge_insertion: bool,
    /// Whether the tract ends with a whole-motif insertion on the edge
    pub ends_with_edge_insertion: bool,
    /// Aligned bases in [locus_start, locus_end) plus whole-motif insertions in
    /// [locus_start - motif_size - 1, locus_end + motif_size]
    pub allele_length: i32,
    /// Bases of those insertions before locus_start, which the tract leaves out
    pub whole_motif_inserted_bases_left_of_tract: i32,
    /// Bases of those insertions after locus_end, which the tract leaves out
    pub whole_motif_inserted_bases_right_of_tract: i32,
}

impl RepeatTractEdges {
    /// `locus/RepeatTractEdges.hh:49-54`
    pub fn new(locus_start: i64, locus_end: i64, motif_size: i32) -> Self {
        Self {
            locus_start,
            locus_end,
            motif_size,
            start: -1,
            reference_position_at_start: 0,
            end: -1,
            starts_with_edge_insertion: false,
            ends_with_edge_insertion: false,
            allele_length: 0,
            whole_motif_inserted_bases_left_of_tract: 0,
            whole_motif_inserted_bases_right_of_tract: 0,
        }
    }

    /// Takes the read's next CIGAR operation (a BAM operation code), which starts at `reference_position` and
    /// `read_position` (`locus/RepeatTractEdges.hh:56-125`).
    ///
    /// # Panics
    ///
    /// On an insertion when `motif_size` is 0 (division by zero in C++; every caller passes a motif length).
    pub fn add_operation(
        &mut self,
        operation: u32,
        length: i32,
        reference_position: i64,
        read_position: i32,
    ) {
        match operation {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                let operation_end = reference_position + i64::from(length);
                self.allele_length += 0i64.max(
                    operation_end.min(self.locus_end) - reference_position.max(self.locus_start),
                ) as i32;
                if self.start == -1
                    && reference_position <= self.locus_start
                    && self.locus_start < operation_end
                {
                    self.start = read_position + (self.locus_start - reference_position) as i32;
                    self.reference_position_at_start = self.locus_start;
                }
                if self.end == -1
                    && reference_position <= self.locus_end
                    && self.locus_end <= operation_end
                {
                    self.end = read_position + (self.locus_end - reference_position) as i32;
                }
            }
            BAM_CINS => {
                if length % self.motif_size != 0 {
                    return;
                }
                let motif_size = i64::from(self.motif_size);
                if reference_position >= self.locus_start - motif_size - 1
                    && reference_position <= self.locus_end + motif_size
                {
                    self.allele_length += length;
                    if reference_position < self.locus_start {
                        self.whole_motif_inserted_bases_left_of_tract += length;
                    } else if reference_position > self.locus_end {
                        self.whole_motif_inserted_bases_right_of_tract += length;
                    }
                }
                if self.start == -1 && reference_position == self.locus_start {
                    self.start = read_position;
                    self.reference_position_at_start = self.locus_start - i64::from(length);
                    self.starts_with_edge_insertion = true;
                }
                if reference_position == self.locus_end && self.end == read_position {
                    self.end += length;
                    self.ends_with_edge_insertion = true;
                }
            }
            BAM_CDEL => {
                let operation_end = reference_position + i64::from(length);
                if self.start == -1
                    && reference_position <= self.locus_start
                    && self.locus_start < operation_end
                {
                    self.start = read_position;
                    self.reference_position_at_start = operation_end;
                }
                if self.end == -1
                    && reference_position <= self.locus_end
                    && self.locus_end < operation_end
                {
                    self.end = read_position;
                }
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    //! The RepeatTractEdges cases of `tests/HtsLowMemStreamingHelpersTest.cpp:869-940`.

    use super::*;
    use rust_htslib::htslib::{BAM_CREF_SKIP, BAM_CSOFT_CLIP};

    /// Feeds a CIGAR, as (operation, length) pairs of an alignment starting at reference position 90, to
    /// RepeatTractEdges for the locus [100, 112) with a 3 bp motif
    fn tract_edges_of(cigar: &[(u32, i32)]) -> RepeatTractEdges {
        let mut edges = RepeatTractEdges::new(100, 112, 3);
        let mut reference_position = 90i64;
        let mut read_position = 0;
        for &(operation, length) in cigar {
            edges.add_operation(operation, length, reference_position, read_position);
            if operation == BAM_CMATCH || operation == BAM_CDEL || operation == BAM_CREF_SKIP {
                reference_position += i64::from(length);
            }
            if operation == BAM_CMATCH || operation == BAM_CINS || operation == BAM_CSOFT_CLIP {
                read_position += length;
            }
        }
        edges
    }

    #[test]
    fn match_places_both_edges_and_counts_the_bases_in_the_locus() {
        let edges = tract_edges_of(&[(BAM_CMATCH, 40)]);
        assert_eq!(10, edges.start);
        assert_eq!(100, edges.reference_position_at_start);
        assert_eq!(22, edges.end);
        assert_eq!(12, edges.allele_length);
    }

    #[test]
    fn whole_motif_insertions_on_the_edges_belong_to_the_tract() {
        // 2 units inserted on the start edge and 1 on the end edge
        let edges = tract_edges_of(&[
            (BAM_CMATCH, 10),
            (BAM_CINS, 6),
            (BAM_CMATCH, 12),
            (BAM_CINS, 3),
            (BAM_CMATCH, 10),
        ]);
        assert_eq!(10, edges.start);
        assert_eq!(94, edges.reference_position_at_start);
        assert!(edges.starts_with_edge_insertion);
        assert_eq!(31, edges.end);
        assert!(edges.ends_with_edge_insertion);
        assert_eq!(21, edges.allele_length);
        assert_eq!(0, edges.whole_motif_inserted_bases_left_of_tract);
        assert_eq!(0, edges.whole_motif_inserted_bases_right_of_tract);
    }

    #[test]
    fn whole_motif_insertion_just_outside_the_locus_counts_but_is_left_out_of_the_tract() {
        // a unit inserted 2 bases before the locus
        let edges = tract_edges_of(&[(BAM_CMATCH, 8), (BAM_CINS, 3), (BAM_CMATCH, 30)]);
        assert_eq!(13, edges.start);
        assert!(!edges.starts_with_edge_insertion);
        assert_eq!(15, edges.allele_length);
        assert_eq!(3, edges.whole_motif_inserted_bases_left_of_tract);
    }

    #[test]
    fn edge_inside_a_deletion_maps_to_the_read_position_after_it() {
        // the last 2 flank bases and the first 2 repeat bases deleted
        let edges = tract_edges_of(&[(BAM_CMATCH, 8), (BAM_CDEL, 4), (BAM_CMATCH, 30)]);
        assert_eq!(8, edges.start);
        assert_eq!(102, edges.reference_position_at_start);
        assert_eq!(18, edges.end);
        assert_eq!(10, edges.allele_length);
    }

    #[test]
    fn skipped_reference_never_places_an_edge() {
        // an N operation over the locus start, which DNA aligners don't emit
        let edges = tract_edges_of(&[(BAM_CMATCH, 8), (BAM_CREF_SKIP, 10), (BAM_CMATCH, 30)]);
        assert_eq!(-1, edges.start);
        assert_eq!(12, edges.end);
        assert_eq!(4, edges.allele_length);
    }

    #[test]
    fn non_whole_motif_insertion_neither_counts_nor_places_an_edge() {
        let edges = tract_edges_of(&[(BAM_CMATCH, 10), (BAM_CINS, 2), (BAM_CMATCH, 30)]);
        assert_eq!(12, edges.start);
        assert!(!edges.starts_with_edge_insertion);
        assert_eq!(12, edges.allele_length);
    }
}
