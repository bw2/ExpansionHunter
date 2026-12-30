//! Genotypes a locus from its reads: aligns each fragment to the locus graph, feeds the aligned pairs to the analyzer of
//! each variant, keeps the unaligned in-repeat pairs for the genotype with off-target reads, genotypes the variants and
//! runs the REViewer step on the buffered fragments (port of `locus/LocusAnalyzer.{hh,cpp}`; the REViewer step,
//! `LocusAnalyzer.cpp:335-769`, is in the child module `locus_analyzer_reviewer.rs`).
//!
//! Both analysis modes give a locus its reads as a [`LocusReadSet`] (fragments in fragment-id order, read 1 first in
//! complete pairs) and genotype it with a [`LocusAnalyzer`] ([`LocusAnalyzer::process_read_set`], then
//! [`LocusAnalyzer::analyze`]), built before the reads are collected when the collector needs its in-repeat read tests.
//! Every error that the C++ analyzer throws is returned; C++ seeking mode aborts the run on these, while both modes
//! here log the error and leave the locus out.
//!
//! The in-repeat pairs of a RareRepeat's off-target regions count only toward its genotype with off-target reads, like
//! those of discovered regions; C++ adds them to the regular genotype instead (`processOfftargetMates`,
//! `locus/LocusAnalyzer.cpp:259-295`).
//!
//! The RFC1 motif analysis (`LocusAnalyzer.cpp:314-333`) runs before the REViewer step. Not ported: the genome-wide
//! depth argument of `analyze` (always none).

use graphtools::graphutils::sequence_operations::reverse_complement;
use graphtools::{Graph, NodeId, PinnedDagAligner};

use crate::core::common::Sex;
use crate::core::locus_stats::LocusStatsCalculator;
use crate::core::params::HeuristicParameters;
use crate::core::read::Read;
use crate::locus::alignment_buffer::{AlignedFragment, AlignmentBuffer};
use crate::locus::irr_pair_finder::{align_to_repeat_node, IrrPairFinder};
use crate::locus::locus_aligner::{AlignedPair, AlignedRead, LocusAligner};
use crate::locus::locus_findings::LocusFindings;
use crate::locus::locus_specification::LocusSpecification;
use crate::locus::repeat_analyzer::RepeatAnalyzer;
use crate::locus::rfc1_motif_analysis::run_rfc1_motif_analysis;
use crate::locus::small_variant_analyzer::SmallVariantAnalyzer;
use crate::locus::variant_analyzer::VariantAnalyzer;
use crate::locus::variant_specification::{VariantSubtype, VariantType};
use crate::output::bamlet_writer::BamletAlignment;
use crate::{Error, Result};

/// The REViewer outputs requested on the command line (the last four arguments of the C++ `LocusAnalyzer`
/// constructor, `locus/LocusAnalyzer.hh:67-69`). Any of them makes the analyzer keep an alignment buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReviewerOutputs {
    /// Allele quality metrics (off with `--disable-quality-metrics`)
    pub allele_quality_metrics: bool,
    /// Consensus allele sequences (off with `--disable-consensus-sequences`, unless the motif composition is on)
    pub consensus_sequences: bool,
    /// Variants in the locus flanks (`--output-flanking-variants`)
    pub flanking_variants: bool,
    /// The compact read visualization in the JSON (off with `--disable-compressed-readviz-output`)
    pub compressed_read_viz: bool,
}

impl ReviewerOutputs {
    fn any(&self) -> bool {
        self.allele_quality_metrics
            || self.consensus_sequences
            || self.flanking_variants
            || self.compressed_read_viz
    }
}

/// The run-wide settings that genotyping a locus uses (the arguments of the C++ `LocusAnalyzer` constructor and
/// `analyze` other than the locus).
#[derive(Debug, Clone, Copy)]
pub struct GenotypingSettings<'a> {
    pub sample_sex: Sex,
    pub heuristics: &'a HeuristicParameters,
    pub reviewer_outputs: ReviewerOutputs,
    /// The prefix of the read-visualization image files, which the REViewer step writes
    pub output_prefix: &'a str,
    /// Whether the analyzer keeps the aligned pairs for the bamlet (`--enable-bamlet-output`)
    pub bamlet_output: bool,
}

/// A fragment found at the locus, as the locus analyzer takes it in (`LocusAnalyzer::processMates`,
/// `locus/LocusAnalyzer.hh:75`): a read, and the mate when both are given.
#[derive(Debug, Clone)]
pub struct LocusFragment {
    pub read: Read,
    pub mate: Option<Read>,
}

/// The fragments a locus is genotyped from, in fragment-id order, with read 1 in the read slot of each complete pair.
/// A lone read keeps its own mate number.
#[derive(Debug, Clone, Default)]
pub struct LocusReadSet {
    fragments: Vec<LocusFragment>,
}

impl LocusReadSet {
    /// Puts read 1 in the read slot of each pair whose mate is read 1 and whose read is not, then sorts the fragments
    /// by fragment id (stably, so fragments with the same id keep their order). C++ seeking mode iterates its read
    /// pairs in `unordered_map` order and passes read 1 first; optimized-streaming mode iterates them in stream order
    /// and passes the read streamed last first.
    pub fn new(mut fragments: Vec<LocusFragment>) -> Self {
        for fragment in &mut fragments {
            if let Some(mate) = &mut fragment.mate {
                if mate.is_first_mate() && !fragment.read.is_first_mate() {
                    std::mem::swap(&mut fragment.read, mate);
                }
            }
        }
        fragments.sort_by(|left, right| left.read.fragment_id().cmp(right.read.fragment_id()));
        Self { fragments }
    }

    pub fn fragments(&self) -> &[LocusFragment] {
        &self.fragments
    }
}

/// An in-repeat read pair with no position at the locus, as an off-target in-repeat read pair for REViewer: both
/// reads laid on the repeat node alone (see [`align_to_repeat_node`]), each in the orientation that aligns, with read 1
/// in the read slot (`layInrepeatPairOnRepeatNode`, `locus/LocusAnalyzer.cpp:106-122`).
pub fn lay_inrepeat_pair_on_repeat_node(
    graph: &Graph,
    repeat_node: NodeId,
    read: &Read,
    mate: &Read,
) -> Result<AlignedFragment> {
    let is_mate_read1 = mate.is_first_mate() && !read.is_first_mate();
    let (read1, read2) = if is_mate_read1 {
        (mate, read)
    } else {
        (read, mate)
    };
    let align1 = align_to_repeat_node(graph, repeat_node, read1.sequence())?;
    let align2 = align_to_repeat_node(graph, repeat_node, read2.sequence())?;
    let oriented_bases = |read: &Read, is_reverse_complemented: bool| {
        if is_reverse_complemented {
            reverse_complement(read.sequence())
        } else {
            read.sequence().to_owned()
        }
    };
    Ok(AlignedFragment {
        fragment_id: read1.fragment_id().to_owned(),
        read_bases: oriented_bases(read1, align1.is_reverse_complemented),
        read_is_forward_strand: read1.is_reversed() == align1.is_reverse_complemented,
        read_alignment: align1.align,
        mate_bases: oriented_bases(read2, align2.is_reverse_complemented),
        mate_is_forward_strand: read2.is_reversed() == align2.is_reverse_complemented,
        mate_alignment: align2.align,
        is_offtarget_irr_pair: true,
    })
}

/// Genotypes one locus from the fragments given to it (`LocusAnalyzer`, `locus/LocusAnalyzer.hh:61-141`). Built for one
/// locus and used by one thread.
#[derive(Debug)]
pub struct LocusAnalyzer<'a> {
    locus_spec: &'a LocusSpecification,
    settings: GenotypingSettings<'a>,
    /// The aligned pairs kept for REViewer and the RFC1 motif analysis
    alignment_buffer: Option<AlignmentBuffer>,
    aligner: LocusAligner<'a>,
    stats_calc: LocusStatsCalculator,
    /// The in-repeat read test of the repeat that also gets a genotype with off-target reads, if the locus has one
    offtarget_irr_pair_finder: Option<IrrPairFinder>,
    /// The in-repeat read pairs that the genotype with off-target reads adds: those found in the off-target regions, and
    /// those placed at the locus whose reads did not align to it. Kept only when there is an alignment buffer, for the
    /// read visualization with off-target reads.
    offtarget_read_pairs: Vec<(Read, Read)>,
    /// One analyzer per variant, in the order of [`LocusSpecification::variant_specs`]
    variant_analyzers: Vec<VariantAnalyzer>,
    /// With bamlet output, the reads of the aligned pairs, in the order they were aligned, until the caller takes them
    bamlet_alignments: Vec<BamletAlignment>,
}

impl<'a> LocusAnalyzer<'a> {
    /// Sets up the aligner and an analyzer for each variant (`locus/LocusAnalyzer.cpp:124-190`). The alignment buffer is
    /// kept when the locus needs it (RFC1 motif analysis or a read visualization), when any REViewer output is
    /// requested, or when the locus has more than one repeat (REViewer pairs their alleles onto haplotypes).
    ///
    /// Fails, as the C++ constructor throws, if the graph's kmer indexes cannot be built, the locus has two RareRepeat
    /// variants, or a small variant's analyzer cannot be built.
    pub fn new(
        locus_spec: &'a LocusSpecification,
        settings: GenotypingSettings<'a>,
    ) -> Result<Self> {
        let num_rare_repeats = locus_spec
            .variant_specs()
            .iter()
            .filter(|variant_spec| {
                variant_spec.classification().subtype == VariantSubtype::RareRepeat
            })
            .count();
        if num_rare_repeats > 1 {
            return Err(Error::unusable_locus(
                "locus_definition_invalid_variant_type",
                format!(
                    "Region {} must not have more than one rare repeat",
                    locus_spec.locus_id()
                ),
            ));
        }

        let graph = locus_spec.region_graph();
        let needs_alignment_buffer = locus_spec.requires_alignment_buffer()
            || settings.reviewer_outputs.any()
            || has_more_than_one_repeat_variant(locus_spec);
        let mut analyzer = Self {
            locus_spec,
            settings,
            alignment_buffer: needs_alignment_buffer.then(AlignmentBuffer::new),
            aligner: LocusAligner::new(graph, settings.heuristics)?,
            stats_calc: LocusStatsCalculator::new(
                locus_spec.type_of_chrom_locus_located_on(),
                graph,
            ),
            offtarget_irr_pair_finder: None,
            offtarget_read_pairs: Vec::new(),
            variant_analyzers: Vec::new(),
            bamlet_alignments: Vec::new(),
        };

        let genotyper_params = locus_spec.genotyper_parameters();
        for (variant_index, variant_spec) in locus_spec.variant_specs().iter().enumerate() {
            let classification = variant_spec.classification();
            match classification.variant_type {
                VariantType::Repeat => {
                    let repeat_node_id = variant_spec.nodes()[0];
                    analyzer
                        .variant_analyzers
                        .push(VariantAnalyzer::Repeat(RepeatAnalyzer::new(
                            variant_spec.id().to_owned(),
                            graph,
                            repeat_node_id,
                            genotyper_params.clone(),
                        )?));
                    // Never a small variant: only a repeat can have OfftargetRegions or discovery
                    if locus_spec.offtarget_variant_index() == Some(variant_index) {
                        analyzer.offtarget_irr_pair_finder = Some(IrrPairFinder::new(
                            graph.node_seq(repeat_node_id).to_owned(),
                        ));
                    }
                }
                VariantType::SmallVariant => {
                    analyzer.variant_analyzers.push(VariantAnalyzer::Small(
                        SmallVariantAnalyzer::new(
                            variant_spec.id().to_owned(),
                            classification.subtype,
                            variant_spec.nodes().to_vec(),
                            variant_spec.optional_ref_node(),
                            genotyper_params.clone(),
                        )?,
                    ));
                }
            }
        }
        Ok(analyzer)
    }

    /// The in-repeat read test of the repeat that also gets a genotype with off-target reads
    /// ([`LocusSpecification::offtarget_variant_index`]), if the locus has one, which picks the pairs of its off-target
    /// regions (`locus/LocusAnalyzer.hh:80-89`).
    pub fn offtarget_irr_pair_finder(&self) -> Option<&IrrPairFinder> {
        self.offtarget_irr_pair_finder.as_ref()
    }

    /// The analyzer of the repeat that also gets a genotype with off-target reads, if the locus has one
    fn offtarget_repeat_analyzer(&mut self) -> Option<&mut RepeatAnalyzer> {
        match self
            .variant_analyzers
            .get_mut(self.locus_spec.offtarget_variant_index()?)?
        {
            VariantAnalyzer::Repeat(repeat_analyzer) => Some(repeat_analyzer),
            VariantAnalyzer::Small(_) => None,
        }
    }

    /// The fragments kept for REViewer, if the analyzer keeps them
    pub fn alignment_buffer(&self) -> Option<&AlignmentBuffer> {
        self.alignment_buffer.as_ref()
    }

    /// The in-repeat read pairs that the genotype with off-target reads adds (kept only with an alignment buffer)
    pub fn offtarget_read_pairs(&self) -> &[(Read, Read)] {
        &self.offtarget_read_pairs
    }

    /// With bamlet output, the reads of the pairs aligned since the last call, for the bamlet; C++ writes them as it
    /// aligns them (`LocusAligner.cpp:83-89`), so those of a locus that fails later are written too.
    pub fn take_bamlet_alignments(&mut self) -> Vec<BamletAlignment> {
        std::mem::take(&mut self.bamlet_alignments)
    }

    /// Takes in the in-repeat read pairs found in the off-target regions, if they were read, then every fragment of the
    /// read set in its order, as seeking mode does (`genotypeLocusWithSeekingModeReads`,
    /// `sample/HtsSeekingSampleAnalysis.cpp:646-662`). Optimized-streaming mode sets the off-target pairs after the reads
    /// (`sample/HtsLowMemStreamingSampleAnalysis.cpp:306-316`); that changes only the order of the pairs kept for the
    /// visualization with off-target reads, whose fragment ids differ from those of the locus's reads, since the locus's
    /// own fragments are left out of the off-target pairs.
    pub fn process_read_set(
        &mut self,
        read_set: LocusReadSet,
        offtarget_read_pairs: Option<Vec<(Read, Read)>>,
        dag_aligner: &mut PinnedDagAligner,
    ) -> Result<()> {
        if let Some(read_pairs) = offtarget_read_pairs {
            self.set_offtarget_read_pairs(read_pairs);
        }
        for fragment in read_set.fragments {
            self.process_mates(fragment.read, fragment.mate, dag_aligner)?;
        }
        Ok(())
    }

    /// Aligns a read and its mate, if both are given, to the locus graph (`processOntargetMates`,
    /// `locus/LocusAnalyzer.cpp:215-257`; the alignment buffer is filled here rather than in `LocusAligner::align`,
    /// `LocusAligner.cpp:63-81`):
    /// - a pair with neither read aligned counts only toward the genotype with off-target reads, if the locus has a
    ///   repeat that gets one and both reads are in-repeat reads of it;
    /// - a pair with both reads aligned is buffered (read 1 in the read slot) and given to every variant analyzer;
    /// - otherwise the aligned read, if any, counts only toward the locus statistics.
    ///
    /// The reads are oriented by the aligner. With bamlet output, each pair with both reads aligned is also kept for the
    /// bamlet, read then mate (`LocusAligner.cpp:83-89`).
    pub fn process_mates(
        &mut self,
        read: Read,
        mate: Option<Read>,
        dag_aligner: &mut PinnedDagAligner,
    ) -> Result<()> {
        let AlignedPair { read, mate } = self.aligner.align(read, mate, dag_aligner)?;
        let mate_alignment = mate.as_ref().and_then(|mate| mate.alignment.as_ref());
        let neither_mate_aligned = read.alignment.is_none() && mate_alignment.is_none();

        if neither_mate_aligned {
            if let Some(mate) = mate {
                // An in-repeat read pair placed at the locus fails to align to it, since its reads have no flanking
                // sequence. The regular genotype drops it, but the genotype with off-target reads counts it.
                if let Some(finder) = &self.offtarget_irr_pair_finder {
                    if finder.check(read.read.sequence(), mate.read.sequence()) {
                        if let Some(repeat_analyzer) = self.offtarget_repeat_analyzer() {
                            repeat_analyzer.add_unaligned_inrepeat_read_pair();
                        }
                        if self.alignment_buffer.is_some() {
                            self.offtarget_read_pairs.push((read.read, mate.read));
                        }
                    }
                }
            }
            // Neither read aligned, so nothing else counts it
            return Ok(());
        }

        match (&read.alignment, &mate) {
            (
                Some(read_alignment),
                Some(AlignedRead {
                    read: mate_read,
                    alignment: Some(mate_alignment),
                }),
            ) => {
                if let Some(buffer) = &mut self.alignment_buffer {
                    let is_mate_read1 = mate_read.is_first_mate() && !read.read.is_first_mate();
                    let ((read1, read1_alignment), (read2, read2_alignment)) = if is_mate_read1 {
                        ((mate_read, mate_alignment), (&read.read, read_alignment))
                    } else {
                        ((&read.read, read_alignment), (mate_read, mate_alignment))
                    };
                    buffer.insert_fragment(AlignedFragment {
                        fragment_id: read1.fragment_id().to_owned(),
                        read_bases: read1.sequence().to_owned(),
                        read_alignment: read1_alignment.clone(),
                        read_is_forward_strand: !read1.is_reversed(),
                        mate_bases: read2.sequence().to_owned(),
                        mate_alignment: read2_alignment.clone(),
                        mate_is_forward_strand: !read2.is_reversed(),
                        is_offtarget_irr_pair: false,
                    });
                }
                if self.settings.bamlet_output {
                    for (bamlet_read, other_read, alignment) in [
                        (&read.read, mate_read, read_alignment),
                        (mate_read, &read.read, mate_alignment),
                    ] {
                        self.bamlet_alignments.push(BamletAlignment {
                            fragment_name: bamlet_read.fragment_id().to_owned(),
                            query: bamlet_read.sequence().to_owned(),
                            is_first_mate: bamlet_read.is_first_mate(),
                            is_reversed: bamlet_read.is_reversed(),
                            is_mate_reversed: other_read.is_reversed(),
                            alignment: alignment.clone(),
                        });
                    }
                }
                self.stats_calc.inspect(read_alignment, mate_alignment);
                let graph = self.locus_spec.region_graph();
                for analyzer in &mut self.variant_analyzers {
                    analyzer.process_mates(graph, read_alignment, mate_alignment)?;
                }
            }
            (read_alignment, _) => {
                for alignment in read_alignment.iter().chain(mate_alignment) {
                    self.stats_calc.inspect_read(alignment);
                }
            }
        }
        Ok(())
    }

    /// Gives the analyzer of the repeat that also gets a genotype with off-target reads the number of in-repeat read
    /// pairs found in the listed or discovered off-target regions, which makes it compute that genotype, and keeps the
    /// pairs for the read visualization with off-target reads (`setDiscoveredOfftargetReadPairs`,
    /// `locus/LocusAnalyzer.cpp:773-781`). Not calling it (the off-target regions were not read) leaves the count and
    /// that genotype unset, which differs from an empty list (a count of 0).
    pub fn set_offtarget_read_pairs(&mut self, read_pairs: Vec<(Read, Read)>) {
        let count = read_pairs.len() as i32;
        if let Some(repeat_analyzer) = self.offtarget_repeat_analyzer() {
            repeat_analyzer.set_count_of_offtarget_read_pairs(count);
        }
        if self.alignment_buffer.is_some() {
            self.offtarget_read_pairs.extend(read_pairs);
        }
    }

    /// Estimates the locus statistics, genotypes each variant, and runs the analyses after genotyping: the RFC1 motif
    /// analysis, then the REViewer step, which never fails the locus (`analyze`, `locus/LocusAnalyzer.cpp:297-683`).
    /// The findings of a variant whose id repeats an earlier one are dropped, as C++'s `unordered_map::emplace` does.
    /// Fails if a variant's genotyper or the RFC1 motif analysis fails (C++ does not catch the latter's exceptions).
    pub fn analyze(mut self) -> Result<LocusFindings> {
        let mut locus_findings =
            LocusFindings::new(self.stats_calc.estimate(self.settings.sample_sex));
        for analyzer in std::mem::take(&mut self.variant_analyzers) {
            let variant_id = analyzer.variant_id().to_owned();
            let variant_findings = analyzer.analyze(&locus_findings.stats)?;
            locus_findings
                .findings_for_each_variant
                .entry(variant_id)
                .or_insert(variant_findings);
        }

        // The RFC1 motif analysis needs the genotype of the locus's repeat, which low depth leaves unset
        // (`LocusAnalyzer.cpp:314-333`)
        if self.locus_spec.use_rfc1_motif_analysis() {
            let has_genotyped_repeat = locus_findings
                .findings_for_each_variant
                .values()
                .next()
                .and_then(|findings| findings.as_repeat())
                .is_some_and(|findings| findings.genotype.is_some());
            if has_genotyped_repeat {
                let alignment_buffer = self
                    .alignment_buffer
                    .as_ref()
                    .expect("a locus with RFC1 motif analysis keeps an alignment buffer");
                run_rfc1_motif_analysis(alignment_buffer, &mut locus_findings)?;
            } else {
                log::info!(
                    "Skipping RFC1 motif analysis for locus {}: no genotype (likely low coverage)",
                    self.locus_spec.locus_id()
                );
            }
        }
        self.run_reviewer(&mut locus_findings);
        Ok(locus_findings)
    }
}

/// The reviewer workflow's path construction (`get_candidate_diplotypes`) fails if any of the locus's variants is a
/// SmallVariant (`hasSmallVariant`, `locus/LocusAnalyzer.cpp:62-70`)
fn has_small_variant(locus_spec: &LocusSpecification) -> bool {
    locus_spec
        .variant_specs()
        .iter()
        .any(|variant_spec| variant_spec.classification().variant_type == VariantType::SmallVariant)
}

/// `hasMoreThanOneRepeatVariant`, `locus/LocusAnalyzer.cpp:54-60`
fn has_more_than_one_repeat_variant(locus_spec: &LocusSpecification) -> bool {
    locus_spec
        .variant_specs()
        .iter()
        .filter(|variant_spec| variant_spec.classification().variant_type == VariantType::Repeat)
        .count()
        > 1
}

#[path = "locus_analyzer_reviewer.rs"]
mod reviewer_step;

#[cfg(test)]
mod tests {
    use graphtools::graphalign::linear_alignment_parameters::LinearAlignmentParameters;

    use super::*;
    use crate::catalog::region_graph::test_support::region_graph;
    use crate::core::common::AlleleCount;
    use crate::core::count_table::CountTable;
    use crate::core::genomic_region::GenomicRegion;
    use crate::core::params::GenotyperParameters;
    use crate::core::read::{MateNumber, ReadId};
    use crate::genotyping::repeat_genotype::RepeatGenotype;
    use crate::locus::variant_findings::{GenotypeFilter, RepeatFindings};
    use crate::locus::variant_specification::VariantClassification;

    /// The locus "region" with the structure's graph and one Repeat, "repeat", on node 1; minimal locus coverage 10
    /// (`buildStrSpec`, `LocusAnalyzerTest.cpp:40-53`)
    fn build_str_spec(structure: &str) -> LocusSpecification {
        let graph = region_graph(structure);
        let mut locus_spec = LocusSpecification::new(
            "region".to_string(),
            crate::core::common::ChromType::Autosome,
            vec![GenomicRegion::new(1, 1, 2)],
            graph,
            Vec::new(),
            GenotyperParameters::new(10.0),
            false,
            Vec::new(),
            None,
            Vec::new(),
        );
        locus_spec
            .add_variant_specification(
                "repeat".to_string(),
                VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
                GenomicRegion::new(1, 1, 2),
                vec![1],
                Some(1),
                1.0,
            )
            .unwrap();
        locus_spec
    }

    /// `HeuristicParameters heuristicParams(1000, 10, 20, true, AlignerType::DAG_ALIGNER, 4, 1, 5, 4, 1)`
    fn heuristics() -> HeuristicParameters {
        HeuristicParameters {
            kmer_len_for_alignment: 4,
            padding_length: 1,
            seed_affix_trim_length: 5,
            orientation_predictor_kmer_len: 4,
            orientation_predictor_min_kmer_count: 1,
            ..HeuristicParameters::new(1000, 10.0)
        }
    }

    /// The C++ constructor's default REViewer outputs: everything but the flanking variants
    const DEFAULT_REVIEWER_OUTPUTS: ReviewerOutputs = ReviewerOutputs {
        allele_quality_metrics: true,
        consensus_sequences: true,
        flanking_variants: false,
        compressed_read_viz: true,
    };

    fn settings(heuristics: &HeuristicParameters) -> GenotypingSettings<'_> {
        GenotypingSettings {
            sample_sex: Sex::Female,
            heuristics,
            reviewer_outputs: DEFAULT_REVIEWER_OUTPUTS,
            output_prefix: "",
            bamlet_output: false,
        }
    }

    fn dag_aligner() -> PinnedDagAligner {
        PinnedDagAligner::new(&LinearAlignmentParameters::default())
    }

    fn read(fragment_id: &str, mate_number: MateNumber, sequence: &str, is_reversed: bool) -> Read {
        Read::new(
            ReadId::new(fragment_id.to_string(), mate_number).unwrap(),
            sequence.to_string(),
            is_reversed,
        )
        .unwrap()
    }

    fn repeat_findings<'f>(
        locus_findings: &'f LocusFindings,
        variant_id: &str,
    ) -> &'f RepeatFindings {
        locus_findings.findings_for_each_variant[variant_id]
            .as_repeat()
            .unwrap()
    }

    // LocusAnalyzerTest.cpp

    #[test]
    fn creating_locus_analyzer_typical_parameters_created() {
        let locus_spec = build_str_spec("ATTCGA(C)*ATGTCG");
        let heuristics = heuristics();
        let mut analyzer = LocusAnalyzer::new(&locus_spec, settings(&heuristics)).unwrap();
        let mut dag_aligner = dag_aligner();

        let read1 = read("read1", MateNumber::FirstMate, "CGACCCATGT", true);
        let mate1 = read("read1", MateNumber::SecondMate, "GACCCATGTC", true);
        analyzer
            .process_mates(read1, Some(mate1), &mut dag_aligner)
            .unwrap();

        let read2 = read("read2", MateNumber::FirstMate, "CGACATGT", true);
        let mate2 = read("read2", MateNumber::SecondMate, "GACATGTC", true);
        analyzer
            .process_mates(read2, Some(mate2), &mut dag_aligner)
            .unwrap();

        let locus_findings = analyzer.analyze().unwrap();
        let observed = repeat_findings(&locus_findings, "repeat");

        let expected = RepeatFindings::new(
            CountTable::from(std::collections::BTreeMap::from([(1, 2), (3, 2)])),
            CountTable::new(),
            CountTable::new(),
            AlleleCount::Two,
            Some(RepeatGenotype::new(1, &[1, 3]).unwrap()),
            GenotypeFilter::Pass,
        );
        assert!(expected.has_same_core_findings(observed), "{observed:?}");
    }

    #[test]
    fn creating_locus_analyzer_locus_with_offtarget_regions_gets_an_inrepeat_read_test() {
        let mut locus_spec = build_str_spec("ATTCGA(C)*ATGTCG");
        locus_spec.set_offtarget_variant_index(Some(0));
        let heuristics = heuristics();
        let mut analyzer = LocusAnalyzer::new(&locus_spec, settings(&heuristics)).unwrap();
        assert_eq!(
            analyzer.offtarget_irr_pair_finder().unwrap().target_motif(),
            "C"
        );

        let pair_read = read("pair", MateNumber::FirstMate, "CCCCCCCCCC", false);
        let pair_mate = read("pair", MateNumber::SecondMate, "CCCCCCCCCC", true);
        analyzer.set_offtarget_read_pairs(vec![(pair_read, pair_mate); 7]);
        let locus_findings = analyzer.analyze().unwrap();
        assert_eq!(
            repeat_findings(&locus_findings, "repeat").count_of_offtarget_read_pairs,
            Some(7)
        );
    }

    #[test]
    fn creating_locus_analyzer_locus_without_offtarget_regions_has_no_inrepeat_read_test() {
        let locus_spec = build_str_spec("ATTCGA(C)*ATGTCG");
        let heuristics = heuristics();
        let analyzer = LocusAnalyzer::new(&locus_spec, settings(&heuristics)).unwrap();
        assert!(analyzer.offtarget_irr_pair_finder().is_none());
    }

    #[test]
    fn creating_locus_analyzer_inrepeat_read_pair_that_does_not_align_counts_only_at_a_locus_with_offtarget_regions(
    ) {
        // Its reads have no flanking sequence, so the pair isn't placed at the locus and the regular genotype drops it
        let heuristics = heuristics();
        let mut dag_aligner = dag_aligner();
        for use_offtarget_regions in [false, true] {
            let mut locus_spec = build_str_spec("ATTCGA(C)*ATGTCG");
            locus_spec.set_offtarget_variant_index(use_offtarget_regions.then_some(0));
            let mut analyzer = LocusAnalyzer::new(&locus_spec, settings(&heuristics)).unwrap();
            let pair_read = read("read", MateNumber::FirstMate, "CCCCCCCCCC", true);
            let pair_mate = read("read", MateNumber::SecondMate, "CCCCCCCCCC", false);
            analyzer
                .process_mates(pair_read, Some(pair_mate), &mut dag_aligner)
                .unwrap();
            if use_offtarget_regions {
                analyzer.set_offtarget_read_pairs(Vec::new());
            }
            let locus_findings = analyzer.analyze().unwrap();
            let findings = repeat_findings(&locus_findings, "repeat");
            assert_eq!(
                findings.count_of_offtarget_read_pairs,
                use_offtarget_regions.then_some(1)
            );
            assert!(findings
                .counts_of_inrepeat_reads
                .elements_with_nonzero_counts()
                .is_empty());
        }
    }

    #[test]
    fn creating_locus_analyzer_at_a_locus_with_two_repeats_only_one_of_them_counts_offtarget_read_pairs(
    ) {
        let mut locus_spec = build_str_spec("ATTCGA(C)*(AG)*ATGTCG");
        locus_spec
            .add_variant_specification(
                "repeat2".to_string(),
                VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
                GenomicRegion::new(1, 2, 3),
                vec![2],
                Some(2),
                1.0,
            )
            .unwrap();
        locus_spec.set_offtarget_variant_index(Some(1));
        let heuristics = heuristics();
        let mut dag_aligner = dag_aligner();
        let mut analyzer = LocusAnalyzer::new(&locus_spec, settings(&heuristics)).unwrap();
        assert_eq!(
            analyzer.offtarget_irr_pair_finder().unwrap().target_motif(),
            "AG"
        );

        // An in-repeat pair of each repeat placed at the locus, whose reads don't align: only the second repeat's
        // counts
        for sequence in ["CCCCCCCCCC", "AGAGAGAGAG"] {
            analyzer
                .process_mates(
                    read(sequence, MateNumber::FirstMate, sequence, true),
                    Some(read(sequence, MateNumber::SecondMate, sequence, false)),
                    &mut dag_aligner,
                )
                .unwrap();
        }
        let pair_read = read("pair", MateNumber::FirstMate, "AGAGAGAGAG", false);
        let pair_mate = read("pair", MateNumber::SecondMate, "AGAGAGAGAG", true);
        analyzer.set_offtarget_read_pairs(vec![(pair_read, pair_mate); 7]);
        let locus_findings = analyzer.analyze().unwrap();
        assert_eq!(
            repeat_findings(&locus_findings, "repeat").count_of_offtarget_read_pairs,
            None
        );
        assert_eq!(
            repeat_findings(&locus_findings, "repeat2").count_of_offtarget_read_pairs,
            Some(8)
        );
    }

    #[test]
    fn locus_with_two_repeats_gets_a_consensus_of_each_haplotype_in_the_order_of_the_phasing() {
        let left_flank = "GCTAGCATTCGAGTTACCGATTGCATACGGTCATTGCAAC";
        let right_flank = "TTGACCATAGCTTGGAACTCGTAATCCGATAGGTCATACG";
        let mut locus_spec =
            build_str_spec(&format!("{left_flank}(CAG)*CAACAG(CCG)*{right_flank}"));
        locus_spec
            .add_variant_specification(
                "repeat2".to_string(),
                VariantClassification::new(VariantType::Repeat, VariantSubtype::CommonRepeat),
                GenomicRegion::new(1, 2, 3),
                vec![3],
                Some(3),
                1.0,
            )
            .unwrap();
        // The default settings: 4 bp seeds can place CAGCAG in the first repeat
        let heuristics = HeuristicParameters::new(1000, 10.0);
        let mut dag_aligner = dag_aligner();
        // The haplotype with fewer CAG units has more CCG units, and the other one has CAGCAG between the repeats
        let haplotypes = ["CAGCAGCAACAGCCGCCGCCG", "CAGCAGCAGCAGCAGCCG"];
        for consensus_sequences in [true, false] {
            let mut settings = settings(&heuristics);
            settings.reviewer_outputs.consensus_sequences = consensus_sequences;
            let mut analyzer = LocusAnalyzer::new(&locus_spec, settings).unwrap();
            for (index, haplotype) in haplotypes.iter().cycle().take(8).enumerate() {
                let sequence = format!("{}{haplotype}{}", &left_flank[28..], &right_flank[..12]);
                let fragment_id = format!("fragment{index}");
                analyzer
                    .process_mates(
                        read(&fragment_id, MateNumber::FirstMate, &sequence, true),
                        Some(read(&fragment_id, MateNumber::SecondMate, &sequence, true)),
                        &mut dag_aligner,
                    )
                    .unwrap();
            }
            let locus_findings = analyzer.analyze().unwrap();

            let repeat_sizes: Vec<Vec<i32>> = locus_findings
                .repeat_allele_phasing
                .as_ref()
                .unwrap()
                .repeat_size_by_variant_id_on_each_haplotype
                .iter()
                .map(|repeat_sizes| repeat_sizes.values().copied().collect())
                .collect();
            assert_eq!(repeat_sizes, [[2, 3], [3, 1]]);
            if consensus_sequences {
                assert_eq!(locus_findings.haplotype_consensus_sequences, haplotypes);
                assert_eq!(
                    locus_findings.haplotype_consensus_read_support,
                    haplotypes.map(|haplotype| "8".repeat(haplotype.len()))
                );
            } else {
                assert!(locus_findings.haplotype_consensus_sequences.is_empty());
                assert!(locus_findings.haplotype_consensus_read_support.is_empty());
            }
            // The quality metrics have the short allele first, also where the first haplotype has the long one
            for (variant_id, expected_allele_sizes) in [("repeat", [2, 3]), ("repeat2", [1, 3])] {
                let findings = repeat_findings(&locus_findings, variant_id);
                assert!(findings.consensus_sequences.is_empty());
                let allele_sizes: Vec<i32> = findings
                    .allele_quality_metrics
                    .iter()
                    .flatten()
                    .map(|allele| allele.allele_size)
                    .collect();
                assert_eq!(allele_sizes, expected_allele_sizes);
            }
        }
    }

    /// Analyzes GCTAGCATTCGA(C)*ATGTCGTACGAT, a repeat that uses off-target regions, from two pairs of 20 bp reads
    /// spanning the repeat with 2 and 3 units and, if `add_long_inrepeat_read`, a pair with a read made of 20 units (its
    /// mate anchors it with 12 flank bases), which lets the genotype with off-target reads add the pairs found in the
    /// off-target regions: `num_offtarget_pairs` pairs of in-repeat reads (`analyzeLocusWithDiscoveredPairs`,
    /// `LocusAnalyzerTest.cpp:165-201`)
    fn analyze_locus_with_offtarget_pairs(
        add_long_inrepeat_read: bool,
        num_offtarget_pairs: usize,
    ) -> LocusFindings {
        let mut locus_spec = build_str_spec("GCTAGCATTCGA(C)*ATGTCGTACGAT");
        locus_spec.set_offtarget_variant_index(Some(0));
        let heuristics = heuristics();
        let mut analyzer = LocusAnalyzer::new(&locus_spec, settings(&heuristics)).unwrap();
        let mut dag_aligner = dag_aligner();

        let inrepeat_read = "C".repeat(20);
        let mut sequences_of_pairs = vec![
            ("AGCATTCGACCATGTCGTAC", "AGCATTCGACCATGTCGTAC"),
            ("GCATTCGACCCATGTCGTAC", "GCATTCGACCCATGTCGTAC"),
        ];
        if add_long_inrepeat_read {
            sequences_of_pairs.push(("GCTAGCATTCGACCCCCCCC", inrepeat_read.as_str()));
        }
        for (pair_index, (read_sequence, mate_sequence)) in
            sequences_of_pairs.into_iter().enumerate()
        {
            let fragment_id = format!("locus{pair_index}");
            analyzer
                .process_mates(
                    read(&fragment_id, MateNumber::FirstMate, read_sequence, true),
                    Some(read(
                        &fragment_id,
                        MateNumber::SecondMate,
                        mate_sequence,
                        true,
                    )),
                    &mut dag_aligner,
                )
                .unwrap();
        }

        let offtarget_pairs = (0..num_offtarget_pairs)
            .map(|pair_index| {
                let fragment_id = format!("offtarget{pair_index}");
                (
                    read(&fragment_id, MateNumber::FirstMate, &inrepeat_read, false),
                    read(&fragment_id, MateNumber::SecondMate, &"G".repeat(20), true),
                )
            })
            .collect();
        analyzer.set_offtarget_read_pairs(offtarget_pairs);
        analyzer.analyze().unwrap()
    }

    #[test]
    fn read_visualization_with_offtarget_reads_genotype_with_offtarget_reads_that_differs_gets_one()
    {
        use crate::reviewer::compressed_read_viz::tests::{
            decode_compressed_read_viz, DecodedReadViz,
        };

        let locus_findings = analyze_locus_with_offtarget_pairs(true, 20);
        let findings = repeat_findings(&locus_findings, "repeat");
        let genotype = findings.genotype.as_ref().unwrap();
        let genotype_with_offtarget_reads =
            findings.genotype_with_offtarget_reads.as_ref().unwrap();
        let long_allele_with_offtarget_reads =
            genotype_with_offtarget_reads.long_allele_size_in_units();
        assert!(
            long_allele_with_offtarget_reads > genotype.long_allele_size_in_units(),
            "{findings:?}"
        );
        let compressed_read_viz = locus_findings.compressed_read_viz.as_ref().unwrap();
        let compressed_read_viz_with_offtarget_reads = locus_findings
            .compressed_read_viz_with_offtarget_reads
            .as_ref()
            .unwrap();

        let count_offtarget_reads = |viz: &DecodedReadViz| {
            viz.panels
                .iter()
                .flat_map(|panel| &panel.reads)
                .filter(|read| read.is_offtarget)
                .count()
        };
        assert_eq!(
            count_offtarget_reads(&decode_compressed_read_viz(compressed_read_viz).unwrap()),
            0
        );

        // Both reads of each off-target pair are drawn, on the haplotypes of the genotype with off-target reads
        let viz = decode_compressed_read_viz(compressed_read_viz_with_offtarget_reads).unwrap();
        assert_eq!(count_offtarget_reads(&viz), 2 * 20);
        let repeat_units_on_each_panel = viz
            .panels
            .iter()
            .flat_map(|panel| &panel.runs)
            .filter(|run| run.node_id == 1)
            .map(|run| run.count as i32);
        assert_eq!(
            repeat_units_on_each_panel.max(),
            Some(long_allele_with_offtarget_reads)
        );
    }

    #[test]
    fn read_visualization_with_offtarget_reads_genotype_with_offtarget_reads_that_equals_the_regular_one_gets_none(
    ) {
        // Without a long in-repeat read the pairs are not added, and without pairs there is nothing to add
        for (add_long_inrepeat_read, num_offtarget_pairs) in [(false, 20), (true, 0)] {
            let locus_findings =
                analyze_locus_with_offtarget_pairs(add_long_inrepeat_read, num_offtarget_pairs);
            assert!(locus_findings.compressed_read_viz.is_some());
            assert!(
                locus_findings
                    .compressed_read_viz_with_offtarget_reads
                    .is_none(),
                "{add_long_inrepeat_read}"
            );
        }
    }

    // Rust-only tests

    #[test]
    fn a_locus_cannot_have_two_rare_repeats() {
        let heuristics = heuristics();
        let mut locus_spec = build_str_spec("ATTCGA(C)*ATGTCG");
        for variant_id in ["rare", "second_rare"] {
            assert!(LocusAnalyzer::new(&locus_spec, settings(&heuristics)).is_ok());
            locus_spec
                .add_variant_specification(
                    variant_id.to_string(),
                    VariantClassification::new(VariantType::Repeat, VariantSubtype::RareRepeat),
                    GenomicRegion::new(1, 1, 2),
                    vec![1],
                    Some(1),
                    1.0,
                )
                .unwrap();
        }
        assert_eq!(
            LocusAnalyzer::new(&locus_spec, settings(&heuristics)).unwrap_err(),
            Error::unusable_locus(
                "locus_definition_invalid_variant_type",
                "Region region must not have more than one rare repeat"
            )
        );
    }

    #[test]
    fn inrepeat_pairs_are_laid_on_the_repeat_node_with_read_1_in_the_read_slot() {
        // Read 2 is passed first
        let fragment = lay_inrepeat_pair_on_repeat_node(
            &region_graph("ATTCGA(C)*ATGTCG"),
            1,
            &read("pair", MateNumber::SecondMate, "GGGGGGGGGGGG", false),
            &read("pair", MateNumber::FirstMate, "CCCCCCCCCC", true),
        )
        .unwrap();
        assert!(fragment.is_offtarget_irr_pair);
        assert_eq!(fragment.read_bases, "CCCCCCCCCC");
        assert!(!fragment.read_is_forward_strand);
        // The mate's reverse complement aligns to the C node
        assert_eq!(fragment.mate_bases, "CCCCCCCCCCCC");
        assert!(!fragment.mate_is_forward_strand);
        assert_eq!(fragment.mate_alignment.path().node_ids(), [1; 12]);
    }

    #[test]
    fn aligned_pairs_are_buffered_with_read_1_in_the_read_slot_when_buffering_is_needed() {
        let locus_spec = build_str_spec("ATTCGA(C)*ATGTCG");
        let heuristics = heuristics();
        let mut dag_aligner = dag_aligner();
        for reviewer_outputs in [
            DEFAULT_REVIEWER_OUTPUTS,
            ReviewerOutputs {
                allele_quality_metrics: false,
                consensus_sequences: false,
                flanking_variants: false,
                compressed_read_viz: false,
            },
        ] {
            let settings = GenotypingSettings {
                reviewer_outputs,
                ..settings(&heuristics)
            };
            let mut analyzer = LocusAnalyzer::new(&locus_spec, settings).unwrap();
            // Read 2 passed first
            analyzer
                .process_mates(
                    read("read1", MateNumber::SecondMate, "GACCCATGTC", true),
                    Some(read("read1", MateNumber::FirstMate, "CGACCCATGT", false)),
                    &mut dag_aligner,
                )
                .unwrap();
            match analyzer.alignment_buffer() {
                Some(buffer) => {
                    let fragment = &buffer.fragments()["read1"];
                    assert_eq!(fragment.read_bases, "CGACCCATGT");
                    assert!(fragment.read_is_forward_strand);
                    assert_eq!(fragment.mate_bases, "GACCCATGTC");
                    assert!(!fragment.mate_is_forward_strand);
                    assert!(!fragment.is_offtarget_irr_pair);
                }
                None => assert!(!reviewer_outputs.any()),
            }
        }
    }

    #[test]
    fn read_set_has_read_1_first_in_fragment_id_order() {
        let fragment = |id: &str, mates: &[MateNumber]| LocusFragment {
            read: read(id, mates[0], "ACGT", false),
            mate: mates
                .get(1)
                .map(|&mate_number| read(id, mate_number, "ACGT", true)),
        };
        let read_set = LocusReadSet::new(vec![
            fragment("b", &[MateNumber::SecondMate, MateNumber::FirstMate]),
            fragment("a10", &[MateNumber::SecondMate]),
            fragment("a2", &[MateNumber::FirstMate, MateNumber::SecondMate]),
            fragment("B", &[MateNumber::SecondMate, MateNumber::SecondMate]),
        ]);
        let summary: Vec<(String, MateNumber, Option<MateNumber>)> = read_set
            .fragments()
            .iter()
            .map(|fragment| {
                (
                    fragment.read.fragment_id().to_string(),
                    fragment.read.mate_number(),
                    fragment.mate.as_ref().map(Read::mate_number),
                )
            })
            .collect();
        use MateNumber::{FirstMate, SecondMate};
        assert_eq!(
            summary,
            [
                ("B".to_string(), SecondMate, Some(SecondMate)),
                ("a10".to_string(), SecondMate, None),
                ("a2".to_string(), FirstMate, Some(SecondMate)),
                ("b".to_string(), FirstMate, Some(SecondMate)),
            ]
        );
        // The reads of the swapped pair keep their own orientation
        assert!(read_set.fragments()[3].read.is_reversed());
        assert!(!read_set.fragments()[3].mate.as_ref().unwrap().is_reversed());
    }
}
