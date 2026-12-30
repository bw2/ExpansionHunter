//! Read pairs with their graph alignments, and their alignments to haplotype paths (port of `reviewer/Aligns.{hh,cpp}`).

use std::collections::BTreeMap;
use std::sync::Arc;

use graphtools::{Graph, GraphAlignment, Path};

use crate::core::read::Read;

/// A graph alignment shared by the placements of one read on several haplotype paths (C++ `GraphAlignPtr`).
pub type GraphAlignPtr = Arc<GraphAlignment>;

/// A read with its graph alignment (`reviewer/Aligns.hh:48-61`).
#[derive(Debug, Clone)]
pub struct ReadWithAlign {
    pub read: Read,
    pub align: GraphAlignment,
}

impl ReadWithAlign {
    /// The read's bases (`reviewer/Aligns.hh:57`).
    pub fn bases(&self) -> &str {
        self.read.sequence()
    }
}

/// A read pair: the read in the read slot (read 1 when both mates are known) and its mate (`reviewer/Aligns.hh:64-76`).
#[derive(Debug, Clone)]
pub struct Frag {
    pub read: ReadWithAlign,
    pub mate: ReadWithAlign,
    /// An in-repeat read pair laid on the repeat node without a position at the locus: an off-target pair, or an
    /// on-target pair whose reads didn't align to the locus (C++ `locus::AlignedFragment::isOfftargetIrrPair`)
    pub is_offtarget_irr_pair: bool,
}

/// Read pairs by fragment id, in fragment-id order (`reviewer/Aligns.hh:79`).
pub type FragById = BTreeMap<String, Frag>;

/// The alignment chosen for each read pair: `frag_path_aligns_by_id[frag_ids[i]][align_index_by_frag[i]]`
/// (`reviewer/Aligns.hh:82-92`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct FragAssignment {
    pub frag_ids: Vec<String>,
    pub align_index_by_frag: Vec<usize>,
}

/// A read's alignment placed on a haplotype path, with its position on that path (`reviewer/Aligns.hh:95-104`).
#[derive(Debug, Clone)]
pub struct ReadPathAlign {
    /// The haplotype path (index into the diplotype)
    pub path_index: usize,
    /// Index of the path node that the alignment's first node is placed on
    pub start_index_on_path: usize,
    /// Start of the alignment on the path
    pub begin: i32,
    /// End of the alignment's reference span on the path
    pub end: i32,
    pub align: GraphAlignPtr,
}

impl ReadPathAlign {
    /// Places `align` on `hap_path` with its first node on path node `start_index_on_path` (`reviewer/Aligns.cpp:30-42`).
    ///
    /// # Panics
    ///
    /// If `start_index_on_path` is past the path's last node (undefined behavior in C++).
    pub fn new(
        graph: &Graph,
        hap_path: &Path,
        path_index: usize,
        start_index_on_path: usize,
        align: GraphAlignPtr,
    ) -> Self {
        let prefix_len = hap_path.node_ids()[..start_index_on_path]
            .iter()
            .fold(0i32, |length, &node| {
                length.wrapping_add(graph.node_seq(node).len() as i32)
            });
        let begin = prefix_len.wrapping_add(align.path().start_position());
        let end = begin.wrapping_add(align.reference_length() as i32);
        Self {
            path_index,
            start_index_on_path,
            begin,
            end,
            align,
        }
    }
}

/// Both reads of a pair placed on the same haplotype path (`reviewer/Aligns.hh:107-118`).
#[derive(Debug, Clone)]
pub struct FragPathAlign {
    pub read_align: ReadPathAlign,
    pub mate_align: ReadPathAlign,
}

/// Each read pair's placements on the haplotype paths, by fragment id (`reviewer/Aligns.hh:121`).
pub type FragPathAlignsById = BTreeMap<String, Vec<FragPathAlign>>;

/// Whether every placement of a read pair lies on the same haplotype path; false without placements (`singlePath`,
/// `reviewer/LanePlot.cpp:62-79`; `alignsToSinglePath`, `reviewer/ConsensusSequence.cpp:66-86`;
/// `isUnambiguousFragment`, `reviewer/Metrics.cpp:359-388`, whose check that a placement has an alignment always passes
/// in the port)
pub(crate) fn aligns_to_single_path(frag_path_aligns: &[FragPathAlign]) -> bool {
    match frag_path_aligns.first() {
        None => false,
        Some(first) => frag_path_aligns.iter().all(|frag_path_align| {
            frag_path_align.read_align.path_index == first.read_align.path_index
        }),
    }
}

#[cfg(test)]
pub(crate) mod test_support {
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
    use graphtools::{Graph, NodeId};

    use crate::catalog::region_graph::test_support::region_graph;
    use crate::core::common::{AlleleCount, ChromType};
    use crate::core::count_table::CountTable;
    use crate::core::genomic_region::GenomicRegion;
    use crate::core::params::GenotyperParameters;
    use crate::core::read::{MateNumber, Read, ReadId};
    use crate::genotyping::repeat_genotype::RepeatGenotype;
    use crate::locus::locus_findings::LocusFindings;
    use crate::locus::locus_specification::LocusSpecification;
    use crate::locus::variant_findings::{GenotypeFilter, RepeatFindings, VariantFindings};
    use crate::locus::variant_specification::{VariantClassification, VariantSubtype, VariantType};

    use super::*;

    /// `decodeGraphAlignment(start, cigar, &graph)`
    pub fn align(graph: &Graph, start: i32, cigar: &str) -> GraphAlignment {
        decode_graph_alignment(start, cigar, graph).unwrap()
    }

    /// A shared [`align`]
    pub fn align_ptr(graph: &Graph, start: i32, cigar: &str) -> GraphAlignPtr {
        Arc::new(align(graph, start, cigar))
    }

    /// `Read(ReadId(fragId, mateNumber), bases, isReversed)`
    pub fn read(frag_id: &str, mate_number: MateNumber, bases: &str, is_reversed: bool) -> Read {
        Read::new(
            ReadId::new(frag_id.to_owned(), mate_number).unwrap(),
            bases.to_owned(),
            is_reversed,
        )
        .unwrap()
    }

    /// A pair of forward reads with the given bases and alignments
    pub fn frag(
        frag_id: &str,
        read_bases: &str,
        read_align: GraphAlignment,
        mate_bases: &str,
        mate_align: GraphAlignment,
    ) -> Frag {
        Frag {
            read: ReadWithAlign {
                read: read(frag_id, MateNumber::FirstMate, read_bases, false),
                align: read_align,
            },
            mate: ReadWithAlign {
                read: read(frag_id, MateNumber::SecondMate, mate_bases, false),
                align: mate_align,
            },
            is_offtarget_irr_pair: false,
        }
    }

    /// A locus over chr 0:100-200 with a CommonRepeat (id, start, node) on each given node
    pub fn locus_spec(
        locus_id: &str,
        structure: &str,
        repeats: &[(&str, i64, NodeId)],
    ) -> LocusSpecification {
        let mut spec = LocusSpecification::new(
            locus_id.to_string(),
            ChromType::Autosome,
            vec![GenomicRegion::new(0, 100, 200)],
            region_graph(structure),
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            Vec::new(),
            None,
            Vec::new(),
        );
        for &(variant_id, start, node) in repeats {
            spec.add_variant_specification(
                variant_id.to_string(),
                VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
                GenomicRegion::new(0, start, start + 1),
                vec![node],
                None,
                -1.0,
            )
            .unwrap();
        }
        spec
    }

    /// Findings with the given called allele sizes of each repeat (`makeFindings`, `ReviewerMetricsTest.cpp:66-77`)
    pub fn make_findings(allele_sizes_by_variant_id: &[(&str, &[i32])]) -> LocusFindings {
        let mut findings = LocusFindings::default();
        for &(variant_id, allele_sizes) in allele_sizes_by_variant_id {
            findings.findings_for_each_variant.insert(
                variant_id.to_string(),
                VariantFindings::Repeat(Box::new(RepeatFindings::new(
                    CountTable::new(),
                    CountTable::new(),
                    CountTable::new(),
                    AlleleCount::Two,
                    Some(RepeatGenotype::new(1, allele_sizes).unwrap()),
                    GenotypeFilter::Pass,
                ))),
            );
        }
        findings
    }
}

#[cfg(test)]
mod tests {
    use super::test_support::*;
    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::core::read::MateNumber;

    // Port of ehunter/tests/ReviewerAlignsTest.cpp

    fn hap_path(graph: &Graph, nodes: &[u32]) -> Path {
        Path::new(graph, 0, nodes, 6)
    }

    #[test]
    fn read_path_align_construction_all_fields_set_correctly() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let path = hap_path(&graph, &[0, 1, 1, 1, 2]);
        let align = align_ptr(&graph, 3, "0[3M]1[1M]1[1M]");
        let read_path_align = ReadPathAlign::new(&graph, &path, 0, 0, align);
        assert_eq!(0, read_path_align.path_index);
        assert_eq!(0, read_path_align.start_index_on_path);
        assert_eq!(5, read_path_align.align.query_length());
    }

    #[test]
    fn read_path_align_begin_end_alignment_at_first_node_correct_positions() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let path = hap_path(&graph, &[0, 1, 1, 1, 2]);
        let read_path_align =
            ReadPathAlign::new(&graph, &path, 0, 0, align_ptr(&graph, 3, "0[3M]1[1M]1[1M]"));
        assert_eq!(3, read_path_align.begin);
        assert_eq!(8, read_path_align.end);
    }

    #[test]
    fn read_path_align_begin_end_alignment_at_later_node_correct_positions() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let path = hap_path(&graph, &[0, 1, 1, 1, 2]);
        let read_path_align =
            ReadPathAlign::new(&graph, &path, 0, 1, align_ptr(&graph, 0, "1[1M]1[1M]2[4M]"));
        assert_eq!(6, read_path_align.begin);
        assert_eq!(12, read_path_align.end);
    }

    #[test]
    fn read_path_align_begin_end_alignment_at_right_flank_correct_positions() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let path = hap_path(&graph, &[0, 1, 1, 2]);
        let read_path_align =
            ReadPathAlign::new(&graph, &path, 0, 3, align_ptr(&graph, 1, "2[5M]"));
        assert_eq!(9, read_path_align.begin);
        assert_eq!(14, read_path_align.end);
    }

    #[test]
    fn frag_assignment_construction_fields_set_correctly() {
        let assignment = FragAssignment {
            frag_ids: vec!["frag1".into(), "frag2".into(), "frag3".into()],
            align_index_by_frag: vec![0, 1, 0],
        };
        assert_eq!(3, assignment.frag_ids.len());
        assert_eq!("frag1", assignment.frag_ids[0]);
        assert_eq!("frag2", assignment.frag_ids[1]);
        assert_eq!("frag3", assignment.frag_ids[2]);
        assert_eq!(vec![0, 1, 0], assignment.align_index_by_frag);
    }

    #[test]
    fn frag_assignment_construction_empty_vectors() {
        let assignment = FragAssignment::default();
        assert!(assignment.frag_ids.is_empty());
        assert!(assignment.align_index_by_frag.is_empty());
    }

    #[test]
    fn frag_path_align_construction_both_reads_on_same_path() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let path = hap_path(&graph, &[0, 1, 1, 2]);
        let read_path_align =
            ReadPathAlign::new(&graph, &path, 0, 0, align_ptr(&graph, 0, "0[6M]1[1M]"));
        let mate_path_align =
            ReadPathAlign::new(&graph, &path, 0, 1, align_ptr(&graph, 0, "1[1M]2[4M]"));
        let frag_path_align = FragPathAlign {
            read_align: read_path_align,
            mate_align: mate_path_align,
        };
        assert_eq!(0, frag_path_align.read_align.path_index);
        assert_eq!(0, frag_path_align.mate_align.path_index);
    }

    #[test]
    fn read_with_align_construction_fields_set_correctly() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let read_with_align = ReadWithAlign {
            read: read("frag1", MateNumber::FirstMate, "ATTCGA", false),
            align: align(&graph, 0, "0[6M]"),
        };
        assert_eq!("ATTCGA", read_with_align.bases());
        assert_eq!("frag1", read_with_align.read.fragment_id());
    }

    #[test]
    fn frag_construction_both_reads_stored() {
        let graph = region_graph("ATTCGA(C)*ATGTCG");
        let frag = Frag {
            read: ReadWithAlign {
                read: read("frag1", MateNumber::FirstMate, "ATTCGA", false),
                align: align(&graph, 0, "0[6M]"),
            },
            mate: ReadWithAlign {
                read: read("frag1", MateNumber::SecondMate, "ATGTCG", true),
                align: align(&graph, 0, "2[6M]"),
            },
            is_offtarget_irr_pair: false,
        };
        assert_eq!("ATTCGA", frag.read.bases());
        assert_eq!("ATGTCG", frag.mate.bases());
        assert_eq!("frag1", frag.read.read.fragment_id());
        assert_eq!("frag1", frag.mate.read.fragment_id());
    }
}
