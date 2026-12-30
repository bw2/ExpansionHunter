//! Deciding from a sample's RFC1 record whether its RFC1 alleles are expanded, and with which motifs. `help.txt` has an
//! overview of the rules.

use super::motifs::{
    ClassTotals, GroupSupport, MotifCounts, AAAGG, MIN_CONSENSUS_NON_REF_UNITS, MOTIF_SIZE,
    REFERENCE_MOTIF,
};
use super::Thresholds;
use crate::counts::parse_genotype;
use crate::json::has_option;
use crate::value::{format_float, round, Value};

/// STRchive's smallest pathogenic size of AAAGG repeats.
pub const AAAGG_PATHOGENIC_MIN_REPEAT_UNITS: i64 = 600;

/// Rescue heuristic for a short or missing genotype: reads from a typical short allele (about 10 units) average fewer
/// non-reference units per read than this. Intermediate-length alleles (12 units up to the expanded size threshold) can
/// also reach it, so it does not prove the allele reaches the expanded size.
const MIN_MEAN_UNITS_PER_READ_FOR_RESCUE: f64 = 12.0;
/// An allele counts as confirmed reference when its Motifs have at least this many AAAAG reads and a non-reference
/// share under the second value. The first value also keeps an expanded allele from being upgraded to two expanded
/// alleles when the short allele has that many AAAAG reads.
const MIN_REFERENCE_READS_TO_CONFIRM_REFERENCE_ALLELE: i64 = 3;
const MAX_NON_REF_SHARE_TO_CONFIRM_REFERENCE_ALLELE: f64 = 0.10;
/// The short allele of a carrier counts as non-reference from this non-reference share on.
const MIN_NON_REF_SHARE_OF_NON_REFERENCE_SHORT_ALLELE: f64 = 0.05;
/// Below this non-reference share, frequent reference/non-reference transitions mark the non-reference units as scattered
/// interruptions inside a reference expansion.
const MAX_NON_REF_SHARE_FOR_INTERRUPTION_CHECK: f64 = 0.25;
const LOW_ADJACENT_PAIR_CONTINUITY_THRESHOLD: f64 = 0.82;
const MIN_COUNT_FOR_CONTINUITY_WARNING: i64 = 20;
const MIN_EXCESS_UNITS_FOR_CONTINUITY_WARNING: i64 = 10;

// The motif genotype calls, worded like those of str-analysis' call_non_ref_motifs.py
const PATHOGENIC_PATHOGENIC: &str = "PATHOGENIC MOTIF / PATHOGENIC MOTIF";
const PATHOGENIC_UNCERTAIN: &str = "PATHOGENIC MOTIF / MOTIF OF UNCERTAIN SIGNIFICANCE";
const UNCERTAIN_UNCERTAIN: &str =
    "MOTIF OF UNCERTAIN SIGNIFICANCE / MOTIF OF UNCERTAIN SIGNIFICANCE";
const HYBRID_UNCERTAIN: &str = "MIXED REFERENCE AND NON-REFERENCE MOTIFS (UNCERTAIN SIGNIFICANCE)";
const PATHOGENIC_ALLELE: &str = "PATHOGENIC MOTIF";
const MIXED_ALLELE: &str = "MIXED PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS";
const UNCERTAIN_ALLELE: &str = "MOTIF OF UNCERTAIN SIGNIFICANCE";
/// The motif class of an allele with both kinds of motifs.
const MIXED_CLASS: &str = "mixed pathogenic and uncertain significance";

// How a call was made
const MOTIF_COMPOSITION: &str = "MotifComposition";
const OMITTED_WITHOUT_NON_REF_MOTIFS: &str = "MotifCompositionOmittedInLociWithNonRefMotifsMode";
const FALLBACK: &str = "FallbackWithoutMotifComposition";
const FALLBACK_AFTER_INSUFFICIENT_MOTIF_COMPOSITION: &str =
    "FallbackAfterInsufficientMotifComposition";
pub const UNAVAILABLE: &str = "Unavailable";

const NO_GENOTYPE_REASON: &str =
    "ExpansionHunter did not genotype the RFC1 locus (e.g. low coverage)";

/// The sections of the output that list samples.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Section {
    CandidateDiagnoses,
    BiallelicExpansionsOfUncertainSignificance,
    Carriers,
    SamplesWithoutRfc1Call,
}

impl Section {
    pub fn name(self) -> &'static str {
        match self {
            Self::CandidateDiagnoses => "CandidateDiagnoses",
            Self::BiallelicExpansionsOfUncertainSignificance => {
                "BiallelicExpansionsOfUncertainSignificance"
            }
            Self::Carriers => "Carriers",
            Self::SamplesWithoutRfc1Call => "SamplesWithoutRFC1Call",
        }
    }
}

/// The output fields of a sample, in order.
pub type Fields = Vec<(String, Value)>;

fn add_fields<const N: usize>(fields: &mut Fields, new_fields: [(&str, Value); N]) {
    fields.extend(new_fields.map(|(name, value)| (name.to_string(), value)));
}

/// What was found at a sample's RFC1 locus.
#[derive(Debug)]
pub struct Evaluation {
    /// None if there is no reportable expansion.
    pub section: Option<Section>,
    pub method: &'static str,
    pub contains_pathogenic_motif: bool,
    pub depends_on_aaagg: bool,
    pub fields: Fields,
}

impl Evaluation {
    pub fn without_reportable_expansion(method: &'static str) -> Self {
        Self {
            section: None,
            method,
            contains_pathogenic_motif: false,
            depends_on_aaagg: false,
            fields: Fields::new(),
        }
    }

    /// No complete call could be made for the reason that the fields give.
    pub fn without_call(fields: Fields) -> Self {
        Self {
            section: Some(Section::SamplesWithoutRfc1Call),
            fields,
            ..Self::without_reportable_expansion(UNAVAILABLE)
        }
    }
}

/// The motifs found on the expanded allele or alleles, for a reportable call.
struct Label {
    section: Section,
    /// None if a carrier's expanded allele has only reference motifs, which takes a --min-non-ref-share-for-carrier of 0.
    genotype_call: Option<String>,
    /// The class of the expanded allele's motifs, for the calls with one expanded non-reference allele.
    allele_class: Option<&'static str>,
    contains_pathogenic_motif: bool,
    depends_on_aaagg: bool,
}

impl Label {
    fn candidate_diagnosis(depends_on_aaagg: bool) -> Self {
        Self {
            section: Section::CandidateDiagnoses,
            genotype_call: Some(PATHOGENIC_PATHOGENIC.to_string()),
            allele_class: None,
            contains_pathogenic_motif: true,
            depends_on_aaagg,
        }
    }

    fn biallelic_uncertain(
        genotype_call: &str,
        contains_pathogenic_motif: bool,
        depends_on_aaagg: bool,
    ) -> Self {
        Self {
            section: Section::BiallelicExpansionsOfUncertainSignificance,
            genotype_call: Some(genotype_call.to_string()),
            allele_class: None,
            contains_pathogenic_motif,
            depends_on_aaagg,
        }
    }

    /// Labels the non-reference motifs of a single expanded allele. `other_allele` describes the other one.
    fn carrier(motifs: &MotifCounts, other_allele: &str, thresholds: &Thresholds) -> Self {
        let totals = motifs.class_totals();
        let non_reference = totals.non_reference;
        if non_reference == 0 {
            return Self {
                section: Section::Carriers,
                genotype_call: None,
                allele_class: Some("reference"),
                contains_pathogenic_motif: false,
                depends_on_aaagg: false,
            };
        }
        let has_pathogenic_share =
            |min_share: f64| totals.has_pathogenic_share(min_share, non_reference);
        let (allele_class, allele, min_share) = if has_pathogenic_share(thresholds.min_motif_share)
        {
            (
                "pathogenic",
                PATHOGENIC_ALLELE,
                Some(thresholds.min_motif_share),
            )
        } else if has_pathogenic_share(thresholds.min_secondary_motif_share) {
            (
                MIXED_CLASS,
                MIXED_ALLELE,
                Some(thresholds.min_secondary_motif_share),
            )
        } else {
            ("uncertain significance", UNCERTAIN_ALLELE, None)
        };
        Self {
            section: Section::Carriers,
            genotype_call: Some(format!("{other_allele} / {allele}")),
            allele_class: Some(allele_class),
            contains_pathogenic_motif: min_share.is_some(),
            depends_on_aaagg: min_share
                .is_some_and(|min_share| totals.depends_on_aaagg(min_share, non_reference)),
        }
    }
}

/// The parts of the RFC1 record that every evaluation uses.
struct Record<'a> {
    repeat: &'a Value,
    /// What ExpansionHunter wrote about each allele, in Genotype order. A homozygous genotype has one entry, unless the
    /// alleles have different consensus sequences.
    haplotypes: &'a [Value],
    genotype: Option<Vec<i64>>,
    /// The lower and upper bounds of the alleles' confidence intervals.
    confidence_intervals: Option<Vec<(i64, i64)>>,
    /// The repeat units that spanning reads show, and the number of reads.
    spanning_reads: Vec<(i64, i64)>,
    num_spanning_reads: i64,
    num_flanking_reads: i64,
    num_inrepeat_reads: i64,
    /// 0 if the record doesn't have it.
    coverage: f64,
    rounded_coverage: Value,
    /// 0 if the record doesn't have it.
    read_length: i64,
    expansion_hunter_call: Option<&'a str>,
    expansion_hunter_call_description: Option<&'a str>,
}

impl<'a> Record<'a> {
    fn new(locus: &'a Value, repeat: &'a Value) -> Self {
        let read_counts = |name: &str| parse_read_counts(repeat.get(name).as_str().unwrap_or(""));
        let total = |read_counts: &[(i64, i64)]| read_counts.iter().map(|(_, reads)| reads).sum();
        let spanning_reads = read_counts("CountsOfSpanningReads");
        let motif_analysis = repeat.get("RFC1MotifAnalysis");
        let coverage = locus.get("Coverage");
        Self {
            repeat,
            haplotypes: locus.get("Haplotypes").items(),
            genotype: parse_genotype(repeat.get("Genotype").as_str())
                .map(|sizes| sizes.into_iter().map(i64::from).collect()),
            confidence_intervals: repeat
                .get("GenotypeConfidenceInterval")
                .as_str()
                .and_then(parse_confidence_intervals),
            num_spanning_reads: total(&spanning_reads),
            num_flanking_reads: total(&read_counts("CountsOfFlankingReads")),
            num_inrepeat_reads: total(&read_counts("CountsOfInrepeatReads")),
            spanning_reads,
            coverage: coverage.as_f64().unwrap_or(0.0),
            rounded_coverage: match coverage {
                Value::Float(coverage) => round(*coverage, 2).into(),
                other => other.clone(),
            },
            read_length: locus.get("ReadLength").as_i64().unwrap_or(0),
            expansion_hunter_call: motif_analysis.get("Call").as_str(),
            expansion_hunter_call_description: motif_analysis.get("Description").as_str(),
        }
    }

    /// Whether ExpansionHunter's RFC1MotifAnalysis found one expanded pathogenic allele, or perhaps one.
    fn expansion_hunter_calls_a_carrier(&self) -> bool {
        matches!(
            self.expansion_hunter_call,
            Some("carrier" | "potential carrier")
        )
    }

    /// Whether RFC1MotifAnalysis flags a possible pathogenic expansion.
    fn expansion_hunter_call_is_not_normal(&self) -> bool {
        self.expansion_hunter_call == Some("affected") || self.expansion_hunter_calls_a_carrier()
    }

    fn expansion_hunter_call_fields(&self) -> [(&'static str, Value); 2] {
        [
            ("ExpansionHunterRFC1Call", self.expansion_hunter_call.into()),
            (
                "ExpansionHunterRFC1CallDescription",
                self.expansion_hunter_call_description.into(),
            ),
        ]
    }

    /// The output fields of a sample without a complete call.
    fn without_call_fields(&self, reason: &str) -> Fields {
        let mut fields = Fields::new();
        add_fields(
            &mut fields,
            [
                ("EvaluationMethod", UNAVAILABLE.into()),
                ("Genotype", self.repeat.get("Genotype").clone()),
                ("Reason", reason.into()),
            ],
        );
        add_fields(&mut fields, self.expansion_hunter_call_fields());
        fields
    }

    fn without_call(&self, reason: &str) -> Evaluation {
        Evaluation::without_call(self.without_call_fields(reason))
    }

    /// The first output fields of every call made for an expanded RFC1 locus.
    fn call_fields(&self, method: &str, expansion: &Expansion) -> Fields {
        let mut fields = Fields::new();
        add_fields(
            &mut fields,
            [
                ("EvaluationMethod", method.into()),
                ("Genotype", self.repeat.get("Genotype").clone()),
                (
                    "GenotypeConfidenceInterval",
                    self.repeat.get("GenotypeConfidenceInterval").clone(),
                ),
                ("ReadLength", self.read_length.into()),
                ("Coverage", self.rounded_coverage.clone()),
                ("NumSpanningReads", self.num_spanning_reads.into()),
                ("NumFlankingReads", self.num_flanking_reads.into()),
                ("NumInrepeatReads", self.num_inrepeat_reads.into()),
                ("NumExpandedAlleles", expansion.num_alleles.into()),
                ("ExpansionEvidence", expansion.evidence.clone().into()),
            ],
        );
        add_fields(&mut fields, self.expansion_hunter_call_fields());
        fields
    }
}

/// Parses ExpansionHunter's read counts, such as "(10, 16), (11, 2)" or "()", into repeat units and reads.
fn parse_read_counts(text: &str) -> Vec<(i64, i64)> {
    text.split('(')
        .filter_map(|part| {
            let (units, reads) = part.split_once(')')?.0.split_once(',')?;
            Some((units.trim().parse().ok()?, reads.trim().parse().ok()?))
        })
        .collect()
}

/// Parses confidence intervals such as "10-10/41-73" or "15-18", or returns None if they are malformed.
fn parse_confidence_intervals(text: &str) -> Option<Vec<(i64, i64)>> {
    text.split('/')
        .map(|interval| {
            let (lower, upper) = interval.split_once('-')?;
            Some((lower.trim().parse().ok()?, upper.trim().parse().ok()?))
        })
        .collect()
}

/// Checks read-count and tandem-pair support (without the coverage-normalized unit-count cutoff).
fn has_min_reads_and_tandem_pairs(support: &GroupSupport, thresholds: &Thresholds) -> bool {
    support.max_reads >= thresholds.min_non_ref_reads
        && support.tandem_pairs >= thresholds.min_non_ref_tandem_pairs
}

fn is_well_supported(
    support: &GroupSupport,
    min_units_per_coverage: f64,
    thresholds: &Thresholds,
) -> bool {
    has_min_reads_and_tandem_pairs(support, thresholds)
        && support.units_per_coverage >= min_units_per_coverage
}

/// Checks whether non-reference motifs alongside reference motifs are too weak to support a non-reference call: their share
/// is under --min-non-ref-share-for-carrier, they aren't well supported, or their share is small and they mostly alternate
/// with the reference motif (scattered interruptions in a reference expansion).
fn are_too_sparse_or_interspersed(
    non_ref_share: f64,
    non_ref_support: &GroupSupport,
    thresholds: &Thresholds,
) -> bool {
    non_ref_share < thresholds.min_non_ref_share_for_carrier
        || !is_well_supported(
            non_ref_support,
            thresholds.min_non_ref_units_per_coverage,
            thresholds,
        )
        || (non_ref_share < MAX_NON_REF_SHARE_FOR_INTERRUPTION_CHECK
            && non_ref_support
                .mixed_pair_fraction
                .is_some_and(|fraction| fraction > thresholds.max_mixed_motif_pair_fraction))
}

/// How many alleles are expanded, and why.
#[derive(Clone)]
struct Expansion {
    num_alleles: usize,
    /// The indices of the alleles sized as expanded.
    alleles: Vec<usize>,
    evidence: Vec<String>,
    /// Whether the expansion was inferred from motif counts, despite a short or missing genotype.
    is_rescued: bool,
}

impl Expansion {
    /// `motifs` has the motif counts of the locus and of the short allele, if they can be used.
    fn find(
        record: &Record,
        motifs: Option<(&MotifCounts, &MotifCounts)>,
        thresholds: &Thresholds,
    ) -> Self {
        let min_expanded_size = thresholds
            .min_expanded_allele_size
            .unwrap_or(record.read_length / MOTIF_SIZE as i64);
        let max_spanning_reads = thresholds.max_spanning_reads_for_biallelic_expansion;
        let mut alleles = Vec::new();
        let mut evidence = Vec::new();

        if let Some(sizes) = &record.genotype {
            // 1. Alleles that are sized as expanded
            alleles.extend((0..sizes.len()).filter(|&allele| sizes[allele] >= min_expanded_size));
            if !alleles.is_empty() {
                let expanded_sizes: Vec<String> = alleles
                    .iter()
                    .map(|&allele| sizes[allele].to_string())
                    .collect();
                evidence.push(format!(
                    "{} allele size(s) of at least {min_expanded_size} repeat units ({})",
                    alleles.len(),
                    expanded_sizes.join(", ")
                ));
            }

            // 2. Borderline unspanned alleles whose confidence interval reaches the expanded size
            for (allele, (size, (_, upper_bound))) in
                sizes.iter().zip(record.intervals_of_alleles()).enumerate()
            {
                if alleles.contains(&allele) || upper_bound < min_expanded_size {
                    continue;
                }
                let other_size = (sizes.len() == 2).then(|| sizes[1 - allele]);
                let num_consistent_reads =
                    record.spanning_reads_consistent_with_allele(*size, other_size);
                if num_consistent_reads <= max_spanning_reads {
                    alleles.push(allele);
                    evidence.push(format!(
                        "allele {} size {size} has confidence interval upper bound {upper_bound} >= \
                         {min_expanded_size} with only {num_consistent_reads} consistent spanning read(s)",
                        allele + 1
                    ));
                }
            }
        }

        // 3. Rescue when ExpansionHunter under-sized or failed to genotype an expanded non-reference allele
        let rescue_evidence = motifs
            .filter(|_| alleles.is_empty())
            .and_then(|(locus, _)| record.find_rescue_evidence(locus, thresholds));
        let is_rescued = rescue_evidence.is_some();
        evidence.extend(rescue_evidence);
        let mut num_alleles = if is_rescued { 1 } else { alleles.len() };

        // 4. Upgrade from 1 to 2 expanded alleles when no short allele is supported by spanning reads. That is only possible
        // with a diploid genotype, since a missing genotype comes with empty spanning read counts.
        let is_diploid = record
            .genotype
            .as_ref()
            .is_some_and(|sizes| sizes.len() == 2);
        if num_alleles == 1 && is_diploid && record.num_spanning_reads <= max_spanning_reads {
            // Guards against upgrading a low-coverage carrier whose short reference allele has a tight confidence interval
            // and strong support in its own reads
            let short_allele = match alleles[..] {
                [expanded_allele] => 1 - expanded_allele,
                _ => 0,
            };
            let short_allele_is_strongly_supported = record.num_spanning_reads >= 1
                && record
                    .confidence_intervals
                    .as_ref()
                    .is_some_and(|intervals| {
                        intervals.len() == 2 && intervals[short_allele].1 < min_expanded_size
                    })
                && motifs.is_some_and(|(_, first_allele_motifs)| {
                    first_allele_motifs.reference_reads()
                        >= MIN_REFERENCE_READS_TO_CONFIRM_REFERENCE_ALLELE
                });
            if !short_allele_is_strongly_supported {
                num_alleles = 2;
                alleles = vec![0, 1];
                evidence.push(format!(
                    "only {} spanning read(s) at the locus (<= {max_spanning_reads}), indicating no short allele was \
                     observed",
                    record.num_spanning_reads
                ));
            }
        }
        Self {
            num_alleles,
            alleles,
            evidence,
            is_rescued,
        }
    }
}

impl Record<'_> {
    /// The confidence intervals if there is one for each allele, and otherwise none.
    fn intervals_of_alleles(&self) -> impl Iterator<Item = (i64, i64)> + '_ {
        let num_alleles = self.genotype.as_ref().map_or(0, Vec::len);
        self.confidence_intervals
            .iter()
            .filter(move |intervals| intervals.len() == num_alleles)
            .flatten()
            .copied()
    }

    /// Counts the spanning reads that can come from an allele. If the other allele is at least 5 units shorter, reads more
    /// than 2 units shorter than the allele can't.
    fn spanning_reads_consistent_with_allele(&self, size: i64, other_size: Option<i64>) -> i64 {
        let can_tell_alleles_apart = other_size.is_some_and(|other_size| size >= other_size + 5);
        self.spanning_reads
            .iter()
            .filter(|(units, _)| !can_tell_alleles_apart || *units >= size - 2)
            .map(|(_, reads)| reads)
            .sum()
    }

    /// Returns the evidence for one expanded allele that ExpansionHunter under-sized or didn't genotype, if the locus's
    /// motif counts have any.
    ///
    /// ExpansionHunter leaves out the genotype only at low depth, and then also leaves the read counts empty, so the
    /// spanning read count says nothing about a short allele. A missing genotype is rescued only by reads that hold long
    /// runs of non-reference motifs.
    fn find_rescue_evidence(&self, locus: &MotifCounts, thresholds: &Thresholds) -> Option<String> {
        let has_long_reads_if_genotype_is_missing = |support: &GroupSupport| {
            self.genotype.is_some()
                || support.mean_units_per_read >= MIN_MEAN_UNITS_PER_READ_FOR_RESCUE
        };

        let non_aarrg = locus.group_support(self.coverage, |motif| {
            motif.is_non_reference() && !motif.matches_aarrg()
        });
        if is_well_supported(
            &non_aarrg,
            thresholds.min_non_aarrg_units_per_coverage_for_rescue,
            thresholds,
        ) && has_long_reads_if_genotype_is_missing(&non_aarrg)
        {
            return Some(format!(
                "substantial non-AARRG motif counts ({}: {} units, {:.2} units/coverage) despite short/missing genotype",
                non_aarrg.motifs[..non_aarrg.motifs.len().min(4)].join(", "),
                non_aarrg.total_units,
                non_aarrg.units_per_coverage
            ));
        }

        let non_ref = locus.group_support(self.coverage, |motif| motif.is_non_reference());
        // Long non-reference reads are no sign of an under-sized expansion when spanning reads support every called allele
        // size and the longest called allele already holds as many units as the reads average (an intermediate-length
        // non-reference allele that ExpansionHunter sized correctly)
        let long_reads_are_explained_by_spanned_alleles =
            self.genotype.as_ref().is_some_and(|sizes| {
                let is_spanned = |size: &i64| {
                    self.spanning_reads
                        .iter()
                        .any(|(units, reads)| units == size && *reads > 0)
                };
                sizes.iter().all(is_spanned)
                    && sizes
                        .iter()
                        .any(|&size| size as f64 >= non_ref.mean_units_per_read)
            });
        let has_expansion_signal = (self.genotype.is_some()
            && self.num_spanning_reads <= thresholds.max_spanning_reads_for_biallelic_expansion)
            || self.num_inrepeat_reads >= 2
            || (non_ref.units_per_coverage
                >= thresholds.min_short_genotype_general_rescue_units_per_coverage
                && non_ref.mean_units_per_read >= MIN_MEAN_UNITS_PER_READ_FOR_RESCUE
                && !long_reads_are_explained_by_spanned_alleles)
            || self.expansion_hunter_call_is_not_normal();
        (is_well_supported(
            &non_ref,
            thresholds.min_non_ref_units_per_coverage,
            thresholds,
        ) && has_long_reads_if_genotype_is_missing(&non_ref)
            && has_expansion_signal)
            .then(|| {
                format!(
                    "strong non-reference motif evidence ({} units, {:.2} units/coverage) with supporting expansion \
                     signals despite short/missing genotype",
                    non_ref.total_units, non_ref.units_per_coverage
                )
            })
    }
}

/// Checks each allele's own evidence for non-reference motifs, before one of two expanded alleles is called reference.
///
/// Returns true for an allele whose consensus sequence shows a non-reference stretch, false if its consensus sequence or its
/// Motifs show only reference motifs, or None if there is no such evidence.
///
/// Each allele's read-supported consensus sequence is used when ExpansionHunter wrote one per allele. A single one was
/// built from the reads of both alleles of a homozygous genotype, so it is not allele-specific. An allele's Motifs are
/// only used to confirm a reference allele: ExpansionHunter assigns reads to two expanded alleles by length, not by
/// haplotype, so they can come from reads of both haplotypes.
fn which_alleles_show_non_reference_motifs(
    haplotypes: &[Value],
    allele_motifs: [&MotifCounts; 2],
) -> [Option<bool>; 2] {
    let has_few_non_reference_units = |totals: &ClassTotals| {
        (totals.non_reference as f64)
            < MAX_NON_REF_SHARE_TO_CONFIRM_REFERENCE_ALLELE * totals.total as f64
    };
    [0, 1].map(|allele| {
        if haplotypes.len() == 2 {
            let consensus = MotifCounts::from_consensus_sequences(haplotypes, Some(allele));
            if consensus.consensus_shows_non_reference_motifs() {
                return Some(true);
            }
            // A consensus whose non-reference units fall short of a stretch confirms a reference allele only if they are
            // also rare, as for Motifs below
            let totals = consensus.class_totals();
            if totals.total >= MIN_CONSENSUS_NON_REF_UNITS && has_few_non_reference_units(&totals) {
                return Some(false);
            }
        }
        let motifs = allele_motifs[allele];
        (motifs.reference_reads() >= MIN_REFERENCE_READS_TO_CONFIRM_REFERENCE_ALLELE
            && has_few_non_reference_units(&motifs.class_totals()))
        .then_some(false)
    })
}

/// How a call was made, for its warnings.
struct Method<'a> {
    name: &'static str,
    /// The motif counts of the locus, unless the call was made without them.
    locus: Option<&'a MotifCounts>,
    is_rescued: bool,
    /// Whether the non-reference units per coverage were below the threshold.
    has_low_motif_depth: bool,
}

/// Adds the fields of a reportable call, up to its warnings.
fn add_call(
    mut fields: Fields,
    label: Label,
    reason: String,
    method: &Method,
    expansion_hunter_call: Option<&str>,
    more_warnings: Vec<String>,
) -> Evaluation {
    let mut warnings = find_warnings(&label, method, expansion_hunter_call);
    warnings.extend(more_warnings);
    add_fields(
        &mut fields,
        [
            ("CallCategory", label.section.name().into()),
            ("MotifGenotypeCall", label.genotype_call.into()),
        ],
    );
    if let Some(allele_class) = label.allele_class {
        add_fields(
            &mut fields,
            [("ExpandedAlleleMotifClass", allele_class.into())],
        );
    }
    add_fields(
        &mut fields,
        [
            (
                "ContainsPathogenicMotif",
                label.contains_pathogenic_motif.into(),
            ),
            (
                "PathogenicLabelDependsOnAAAGG",
                label.depends_on_aaagg.into(),
            ),
            ("Reason", reason.into()),
            ("Warnings", warnings.into()),
        ],
    );
    Evaluation {
        section: Some(label.section),
        method: method.name,
        contains_pathogenic_motif: label.contains_pathogenic_motif,
        depends_on_aaagg: label.depends_on_aaagg,
        fields,
    }
}

/// Returns what to keep in mind about a call.
fn find_warnings(
    label: &Label,
    method: &Method,
    expansion_hunter_call: Option<&str>,
) -> Vec<String> {
    let mut warnings = Vec::new();
    if method.name == FALLBACK {
        warnings.push(
            "Motif composition was absent; call was made using fallback RFC1MotifAnalysis / consensus sequence evidence. \
             Re-run ExpansionHunter with --output-motif-composition all-loci for complete STRchive motif detection."
                .to_string(),
        );
    } else if method.name == FALLBACK_AFTER_INSUFFICIENT_MOTIF_COMPOSITION {
        warnings.push(
            "Motif composition had insufficient read or tandem-pair support; call relies on RFC1MotifAnalysis / \
             consensus sequence evidence."
                .to_string(),
        );
    }
    if method.is_rescued {
        warnings.push(
            "Expansion was inferred from motif composition despite a short or missing ExpansionHunter genotype (common for \
             non-AARRG motifs such as ACAGG or CAGGG at an (AARRG)* locus)."
                .to_string(),
        );
    }
    if method.has_low_motif_depth {
        warnings.push(
            "Low non-reference motif depth relative to flank coverage (possible GC bias or dropout in the repeat); verify \
             orthogonally."
                .to_string(),
        );
    }
    if label.depends_on_aaagg {
        warnings.push(format!(
            "Call depends on {AAAGG}: STRchive reports {AAAGG} as pathogenic only at \
             >={AAAGG_PATHOGENIC_MIN_REPEAT_UNITS} repeat units (~100-380 units occur in unaffected controls), which \
             short reads cannot distinguish. Six-base benign AAAGGG or uncertain AAAAGG repeats can also appear as 5 bp \
             {AAAGG} units."
        ));
    }

    let is_candidate_diagnosis = label.section == Section::CandidateDiagnoses;
    if let Some(locus) = method.locus {
        // Low adjacent-pair continuity means frequent gaps (e.g. 6 bp AAAGGG/AAAAGG or uncounted motifs)
        let low_continuity_motifs: Vec<String> = locus
            .motifs
            .iter()
            .enumerate()
            .filter(|(_, motif)| {
                motif.count >= MIN_COUNT_FOR_CONTINUITY_WARNING
                    && motif.count - motif.reads >= MIN_EXCESS_UNITS_FOR_CONTINUITY_WARNING
            })
            .filter_map(|(index, motif)| {
                let continuity = locus.adjacent_pair_continuity(index)?;
                (continuity < LOW_ADJACENT_PAIR_CONTINUITY_THRESHOLD)
                    .then(|| format!("{} ({continuity:.2})", motif.motif.name))
            })
            .collect();
        if !low_continuity_motifs.is_empty() {
            warnings.push(format!(
                "Low adjacent-pair continuity for {}: suggests frequent gaps between 5 bp units (consistent with 6 bp \
                 repeats such as benign AAAGGG or uncertain AAAAGG, indels, or uncounted non-AARRG sequence).",
                low_continuity_motifs.join(", ")
            ));
        }

        let totals = locus.class_totals();
        let reference_share = totals.reference as f64 / totals.total as f64;
        let reference_reads = locus.reference_reads();
        let reference_self_pairs = locus.reference_self_pairs();
        if is_candidate_diagnosis
            && reference_share >= 0.10
            && reference_reads >= 5
            && reference_self_pairs >= 10
        {
            warnings.push(format!(
                "Non-trivial reference {REFERENCE_MOTIF} signal ({:.1}%, {reference_reads} reads, {reference_self_pairs} \
                 self-pairs) present alongside pathogenic motifs; verify biallelic status orthogonally.",
                reference_share * 100.0
            ));
        }
    }

    if let Some(call) = expansion_hunter_call
        .filter(|&call| is_candidate_diagnosis && !call.is_empty() && call != "affected")
    {
        let evidence = if method.name == MOTIF_COMPOSITION {
            "original-alignment motif counts"
        } else {
            "read-supported consensus sequences"
        };
        warnings.push(format!(
            "ExpansionHunter's built-in RFC1MotifAnalysis called '{call}' (it only treats AAGGG and ACAGG as pathogenic \
             and uses graph alignments, whereas this script uses all STRchive pathogenic motifs and {evidence})."
        ));
    }
    warnings
}

/// Evaluates a record with RFC1MotifAnalysis and the consensus sequences when the motif composition can't be used.
///
/// `expansion_from_motif_composition` is what was found with the motif counts, if the record has them, but with too
/// little read or tandem-pair support for a call. None means that they are absent.
fn evaluate_without_motif_composition(
    record: &Record,
    expansion_from_motif_composition: Option<&Expansion>,
    thresholds: &Thresholds,
) -> Evaluation {
    let (method_name, motif_composition_status) = match expansion_from_motif_composition {
        Some(_) => (
            FALLBACK_AFTER_INSUFFICIENT_MOTIF_COMPOSITION,
            "despite insufficient motif composition support",
        ),
        None => (FALLBACK, "without motif composition"),
    };
    // ExpansionHunter writes RFC1MotifAnalysis only for a genotyped locus, and a genotyped locus always has Coverage and
    // ReadLength
    if record.genotype.is_none() || record.coverage <= 0.0 || record.read_length == 0 {
        return record.without_call(
            "RFC1 record lacks Genotype, Coverage, ReadLength, or motif composition",
        );
    }

    let expansion = expansion_from_motif_composition
        .cloned()
        .unwrap_or_else(|| Expansion::find(record, None, thresholds));
    let consensus = MotifCounts::from_consensus_sequences(
        record.haplotypes,
        match expansion.alleles[..] {
            [allele] => Some(allele),
            _ => None,
        },
    );
    let totals = consensus.class_totals();
    let mut fields = record.call_fields(method_name, &expansion);
    if !consensus.is_empty() {
        let unit_counts = consensus
            .motifs
            .iter()
            .map(|motif| {
                (
                    motif.motif.name.clone(),
                    [
                        ("Count", motif.count.into()),
                        ("Class", motif.motif.class.name().into()),
                    ]
                    .into(),
                )
            })
            .collect();
        add_fields(
            &mut fields,
            [
                ("ConsensusMotifUnitCounts", Value::Object(unit_counts)),
                ("MotifClassShares", totals.shares()),
            ],
        );
    }
    let method = Method {
        name: method_name,
        locus: None,
        is_rescued: false,
        has_low_motif_depth: false,
    };
    let add_call = |fields, label, reason| {
        add_call(
            fields,
            label,
            reason,
            &method,
            record.expansion_hunter_call,
            Vec::new(),
        )
    };

    if record.expansion_hunter_call == Some("affected") {
        let description = record.expansion_hunter_call_description.unwrap_or("None");
        return add_call(
            fields,
            Label::candidate_diagnosis(false),
            format!(
                "ExpansionHunter RFC1MotifAnalysis called 'affected' ({description}) {motif_composition_status}"
            ),
        );
    }

    let shows_non_reference_motifs = consensus.consensus_shows_non_reference_motifs();
    if expansion.num_alleles == 2 && totals.total >= 10 {
        if totals.has_pathogenic_share(thresholds.min_motif_share, totals.total) {
            return add_call(
                fields,
                Label::candidate_diagnosis(
                    totals.depends_on_aaagg(thresholds.min_motif_share, totals.total),
                ),
                format!(
                    "Both alleles expanded; consensus sequences show pathogenic motif(s) ({})",
                    consensus.list_motifs(|motif| motif.is_pathogenic())
                ),
            );
        }

        let has_pathogenic =
            totals.has_pathogenic_share(thresholds.min_secondary_motif_share, totals.total);
        let no_motifs = MotifCounts::default();
        let alleles_show_non_reference_motifs =
            which_alleles_show_non_reference_motifs(record.haplotypes, [&no_motifs; 2]);
        let uncertain_call = if totals.non_reference as f64
            >= thresholds.min_motif_share * totals.total as f64
        {
            Some((
                    if has_pathogenic {
                        PATHOGENIC_UNCERTAIN
                    } else {
                        UNCERTAIN_UNCERTAIN
                    },
                    "Both alleles expanded; consensus sequences show non-reference motifs of uncertain significance"
                        .to_string(),
                ))
        } else if alleles_show_non_reference_motifs == [Some(true); 2] {
            // Pooling both alleles' consensus units can dilute the non-reference share below --min-motif-share even
            // when each allele's own consensus shows a non-reference stretch, in which case neither allele is reference
            Some((
                    HYBRID_UNCERTAIN,
                    "Both alleles expanded with reference and non-reference motifs, and the read-supported consensus \
                     sequences of both alleles contain non-reference motif stretches, so neither allele could be assigned \
                     as reference"
                        .to_string(),
                ))
        } else if !record.expansion_hunter_calls_a_carrier()
            && !alleles_show_non_reference_motifs.contains(&Some(false))
            && shows_non_reference_motifs
        {
            // Reference and non-reference motifs in a consensus pooled from both alleles (or in consensus sequences that
            // don't show which allele is reference) leave the phase unresolved, and nothing else (a consensus confirming
            // a reference allele, or a carrier call from RFC1MotifAnalysis) shows one allele is reference
            Some((
                    HYBRID_UNCERTAIN,
                    format!(
                        "Both alleles expanded; consensus sequences show reference and non-reference motif(s) ({}), but no \
                         allele-specific evidence shows which allele carries them, so neither allele could be assigned as \
                         reference",
                        consensus.list_motifs(|motif| motif.is_non_reference())
                    ),
                ))
        } else {
            None
        };
        if let Some((genotype_call, reason)) = uncertain_call {
            let depends_on_aaagg = has_pathogenic
                && totals.depends_on_aaagg(thresholds.min_secondary_motif_share, totals.total);
            return add_call(
                fields,
                Label::biallelic_uncertain(genotype_call, has_pathogenic, depends_on_aaagg),
                reason,
            );
        }
    }

    let is_carrier = record.expansion_hunter_calls_a_carrier();
    if is_carrier || (expansion.num_alleles >= 1 && shows_non_reference_motifs) {
        let mut label = Label::carrier(&consensus, "REFERENCE MOTIF", thresholds);
        // A few stray non-reference units don't relabel RFC1MotifAnalysis's carrier call
        if !shows_non_reference_motifs {
            label.allele_class = Some("pathogenic");
            label.genotype_call = Some(format!("REFERENCE MOTIF / {PATHOGENIC_ALLELE}"));
            label.contains_pathogenic_motif = true;
            label.depends_on_aaagg = false;
        } else if is_carrier && !label.contains_pathogenic_motif {
            label.allele_class = Some(MIXED_CLASS);
            label.genotype_call = Some(format!("REFERENCE MOTIF / {MIXED_ALLELE}"));
            label.contains_pathogenic_motif = true;
        }
        let reason = format!(
            "Fallback evidence {motif_composition_status} suggests carrier of an expanded allele with {} motif(s)",
            label.allele_class.unwrap_or_default()
        );
        return add_call(fields, label, reason);
    }

    // Only reached when motif composition is absent: when it is insufficient, this fallback runs only for an 'affected'
    // or carrier RFC1MotifAnalysis call, which returns above
    let mut fields = record.without_call_fields(
        "RFC1 record has no motif composition; fallback check \
         found no AAGGG/ACAGG or consensus non-reference expansion, but other STRchive motifs (e.g. CAGGG, AAAGG, or \
         non-AARRG motifs) cannot be ruled out",
    );
    add_fields(
        &mut fields,
        [
            (
                "GenotypeConfidenceInterval",
                record.repeat.get("GenotypeConfidenceInterval").clone(),
            ),
            ("ReadLength", record.read_length.into()),
            ("Coverage", record.rounded_coverage.clone()),
        ],
    );
    Evaluation::without_call(fields)
}

/// Evaluates a sample's RFC1 record: its locus, and the locus's repeat. `command_line` is ExpansionHunter's.
pub fn evaluate(
    locus: &Value,
    repeat: &Value,
    command_line: &str,
    require_motif_composition: bool,
    thresholds: &Thresholds,
) -> Evaluation {
    let record = Record::new(locus, repeat);
    let motifs_in_all_reads = locus.get("MotifsInAllReads");
    if *motifs_in_all_reads == Value::Null {
        if has_option(
            command_line,
            "--output-motif-composition loci-with-non-ref-motifs",
        ) {
            if record.genotype.is_none() {
                return record.without_call(NO_GENOTYPE_REASON);
            }
            // In this mode, leaving out the motif counts means that no motif other than the reference AAAAG was seen in
            // enough reads to be counted. RFC1MotifAnalysis is checked as a safety net.
            if !record.expansion_hunter_call_is_not_normal() {
                return Evaluation::without_reportable_expansion(OMITTED_WITHOUT_NON_REF_MOTIFS);
            }
        } else if require_motif_composition {
            return record.without_call(
                "The RFC1 record has no motif composition (run ExpansionHunter with --output-motif-composition)",
            );
        }
        return evaluate_without_motif_composition(&record, None, thresholds);
    }
    if record.coverage <= 0.0 || record.read_length == 0 {
        return record.without_call("The RFC1 locus record has no valid Coverage or ReadLength");
    }

    let motifs = Motifs {
        locus: MotifCounts::from_records(motifs_in_all_reads, locus.get("MotifPairsInAllReads")),
        alleles: [0, 1].map(|allele| {
            record
                .haplotypes
                .get(allele)
                .map_or_else(MotifCounts::default, |haplotype| {
                    MotifCounts::from_records(haplotype.get("Motifs"), haplotype.get("MotifPairs"))
                })
        }),
    };
    let expansion = Expansion::find(
        &record,
        Some((&motifs.locus, &motifs.alleles[0])),
        thresholds,
    );
    match (expansion.num_alleles, &record.genotype) {
        // Without a genotype, reads that show no expansion don't rule one out
        (0, None) => record.without_call(NO_GENOTYPE_REASON),
        (0, Some(_)) => Evaluation::without_reportable_expansion(MOTIF_COMPOSITION),
        (1, _) => evaluate_one_expanded_allele(&record, &motifs, &expansion, thresholds),
        _ => evaluate_two_expanded_alleles(&record, &motifs, &expansion, thresholds),
    }
}

/// The motif counts of a record.
struct Motifs {
    locus: MotifCounts,
    /// Those of the reads assigned to the short and the long allele. They are empty if ExpansionHunter couldn't assign
    /// reads.
    alleles: [MotifCounts; 2],
}

/// Falls back to RFC1MotifAnalysis if it made a call other than normal, and otherwise reports that there is no complete call.
fn fall_back(
    record: &Record,
    expansion: &Expansion,
    reason: &str,
    thresholds: &Thresholds,
) -> Evaluation {
    if record.expansion_hunter_call_is_not_normal() {
        evaluate_without_motif_composition(record, Some(expansion), thresholds)
    } else {
        record.without_call(reason)
    }
}

/// The first output fields of a call made with motif composition.
fn motif_composition_fields(record: &Record, expansion: &Expansion) -> Fields {
    let mut fields = record.call_fields(MOTIF_COMPOSITION, expansion);
    let longest_pure_segments: Vec<Value> = record
        .haplotypes
        .iter()
        .filter(|haplotype| *haplotype.get("LPS") != Value::Null)
        .map(|haplotype| {
            ["AlleleSize", "LPS", "LPSRange"]
                .map(|name| (name, haplotype.get(name).clone()))
                .into()
        })
        .collect();
    if !longest_pure_segments.is_empty() {
        add_fields(
            &mut fields,
            [("LongestPureSegments", Value::List(longest_pure_segments))],
        );
    }
    fields
}

fn evaluate_one_expanded_allele(
    record: &Record,
    motifs: &Motifs,
    expansion: &Expansion,
    thresholds: &Thresholds,
) -> Evaluation {
    let locus = &motifs.locus;
    let [short_allele, long_allele] = &motifs.alleles;
    let uses_long_allele =
        !long_allele.is_empty() && expansion.alleles.len() == 1 && !expansion.is_rescued;
    let (expanded_allele, motif_counts_source) = if uses_long_allele {
        (
            long_allele,
            "reads that ExpansionHunter assigned to the expanded allele",
        )
    } else {
        (locus, "all reads at the locus")
    };
    let totals = expanded_allele.class_totals();
    if totals.total == 0 {
        return fall_back(
            record,
            expansion,
            "Motif composition has 0 counted motifs for the expanded allele",
            thresholds,
        );
    }
    let short_allele_totals = short_allele.class_totals();
    let short_allele_is_non_reference = short_allele_totals.total > 0
        && short_allele_totals.non_reference as f64 / short_allele_totals.total as f64
            >= MIN_NON_REF_SHARE_OF_NON_REFERENCE_SHORT_ALLELE;

    // If the short allele has few or no non-reference motifs, the locus's non-reference reads are taken to belong to
    // the expanded allele (including shorter flanking reads that weren't assigned to it)
    let (support_motifs, support_source) = if !uses_long_allele {
        (locus, "locus")
    } else if short_allele_is_non_reference {
        (long_allele, "expanded allele")
    } else {
        (
            locus,
            "locus (the short allele has few or no non-reference motifs)",
        )
    };
    let non_ref_support =
        support_motifs.group_support(record.coverage, |motif| motif.is_non_reference());
    let non_ref_share = totals.non_reference as f64 / totals.total as f64;

    // Reject if non-reference motifs lack support or look like minor scattered interruptions in a reference expansion
    let mut has_low_motif_depth = false;
    if non_ref_share >= thresholds.min_motif_share {
        if !has_min_reads_and_tandem_pairs(&non_ref_support, thresholds) {
            return fall_back(
                record,
                expansion,
                "Expanded allele showed predominantly non-reference motifs in the motif composition, but had insufficient \
                 read or tandem-pair support for a confident call",
                thresholds,
            );
        }
        has_low_motif_depth =
            non_ref_support.units_per_coverage < thresholds.min_non_ref_units_per_coverage;
    } else if are_too_sparse_or_interspersed(non_ref_share, &non_ref_support, thresholds) {
        // Without a genotype, weak non-reference motifs don't show the locus is normal
        return if record.genotype.is_none() {
            record.without_call(NO_GENOTYPE_REASON)
        } else {
            Evaluation::without_reportable_expansion(MOTIF_COMPOSITION)
        };
    }

    // Without motif counts of the short allele, the other allele is called reference only if the locus has AAAAG reads
    let short_allele_or_locus_shows_other_allele = short_allele_totals.total > 0
        || locus.reference_reads() >= MIN_REFERENCE_READS_TO_CONFIRM_REFERENCE_ALLELE;
    let (other_allele, other_allele_description) = if record.genotype.is_none() {
        (
            "UNASSESSED ALLELE",
            "another allele that could not be assessed because ExpansionHunter did not genotype the locus",
        )
    } else if !short_allele_or_locus_shows_other_allele {
        (
            "UNASSESSED ALLELE",
            "another allele that could not be assessed (no motif counts of the short allele and no reference AAAAG reads)",
        )
    } else if short_allele_is_non_reference {
        (
            "NON-REFERENCE SHORT ALLELE",
            "one short non-reference allele",
        )
    } else {
        ("REFERENCE MOTIF", "one short reference allele")
    };
    let label = Label::carrier(expanded_allele, other_allele, thresholds);
    let reason = format!(
        "One expanded allele carrying {} motif(s) ({}) and {other_allele_description}",
        label.allele_class.unwrap_or_default(),
        expanded_allele.list_motifs(|motif| motif.is_non_reference())
    );
    let mut fields = motif_composition_fields(record, expansion);
    add_fields(
        &mut fields,
        [("MotifCountsSource", motif_counts_source.into())],
    );
    let mut evaluation = add_call(
        fields,
        label,
        reason,
        &Method {
            name: MOTIF_COMPOSITION,
            locus: Some(locus),
            is_rescued: expansion.is_rescued,
            has_low_motif_depth,
        },
        record.expansion_hunter_call,
        Vec::new(),
    );
    add_fields(
        &mut evaluation.fields,
        [
            (
                "MotifCompositionSummary",
                expanded_allele.summary(uses_long_allele.then_some(locus), record.coverage),
            ),
            ("MotifClassShares", totals.shares()),
            (
                "NonReferenceSupport",
                non_ref_support.output(support_source).into(),
            ),
        ],
    );
    evaluation
}

/// All reads come from expanded alleles, so the motif counts and pairs of the whole locus are used.
fn evaluate_two_expanded_alleles(
    record: &Record,
    motifs: &Motifs,
    expansion: &Expansion,
    thresholds: &Thresholds,
) -> Evaluation {
    let locus = &motifs.locus;
    let totals = locus.class_totals();
    if totals.total == 0 {
        return fall_back(
            record,
            expansion,
            "Motif composition has 0 counted motifs despite biallelic expansion",
            thresholds,
        );
    }
    let non_ref = locus.group_support(record.coverage, |motif| motif.is_non_reference());
    let pathogenic = locus.group_support(record.coverage, |motif| motif.is_pathogenic());

    let mut fields = motif_composition_fields(record, expansion);
    let mut support_fields = Fields::new();
    add_fields(&mut support_fields, non_ref.output("locus"));
    add_fields(
        &mut support_fields,
        [(
            "PathogenicMixedPairFraction",
            pathogenic.rounded_mixed_pair_fraction(),
        )],
    );
    add_fields(
        &mut fields,
        [
            ("MotifCountsSource", "all reads at the locus".into()),
            (
                "MotifCompositionSummary",
                locus.summary(None, record.coverage),
            ),
            ("MotifClassShares", totals.shares()),
            ("NonReferenceSupport", Value::Object(support_fields)),
        ],
    );
    let add_call = |fields, label, reason, has_low_motif_depth, more_warnings| {
        let method = Method {
            name: MOTIF_COMPOSITION,
            locus: Some(locus),
            is_rescued: expansion.is_rescued,
            has_low_motif_depth,
        };
        add_call(
            fields,
            label,
            reason,
            &method,
            record.expansion_hunter_call,
            more_warnings,
        )
    };
    let has_low_depth = |support: &GroupSupport| {
        support.units_per_coverage < thresholds.min_non_ref_units_per_coverage
    };
    let has_secondary_pathogenic_share =
        totals.has_pathogenic_share(thresholds.min_secondary_motif_share, totals.total);
    let depends_on_aaagg =
        || totals.depends_on_aaagg(thresholds.min_secondary_motif_share, totals.total);

    // Pathogenic motifs on both alleles
    if totals.has_pathogenic_share(thresholds.min_motif_share, totals.total) {
        if !has_min_reads_and_tandem_pairs(&pathogenic, thresholds) {
            return fall_back(
                record,
                expansion,
                "Both alleles expanded with predominantly pathogenic motifs in the motif composition, but had insufficient \
                 read or tandem-pair support for a confident call",
                thresholds,
            );
        }
        return add_call(
            fields,
            Label::candidate_diagnosis(
                totals.depends_on_aaagg(thresholds.min_motif_share, totals.total),
            ),
            format!(
                "Both alleles expanded with pathogenic RFC1 motif(s) ({})",
                locus.list_motifs(|motif| motif.is_pathogenic())
            ),
            has_low_depth(&pathogenic),
            Vec::new(),
        );
    }

    // Non-reference motifs on both alleles
    if totals.non_reference as f64 >= thresholds.min_motif_share * totals.total as f64 {
        if !has_min_reads_and_tandem_pairs(&non_ref, thresholds) {
            return fall_back(
                record,
                expansion,
                "Both alleles expanded with predominantly non-reference motifs in the motif composition, but had \
                 insufficient read or tandem-pair support for a confident call",
                thresholds,
            );
        }
        let uncertain_motifs = locus.list_motifs(|motif| motif.is_uncertain());
        // Pathogenic and uncertain motifs together are the uncertain result that matters most
        let (label, reason) = if has_secondary_pathogenic_share
            && has_min_reads_and_tandem_pairs(&pathogenic, thresholds)
        {
            (
                Label::biallelic_uncertain(PATHOGENIC_UNCERTAIN, true, depends_on_aaagg()),
                format!(
                    "Both alleles expanded with non-reference motifs: pathogenic motif(s) ({}) together with motif(s) of \
                     uncertain significance ({uncertain_motifs})",
                    locus.list_motifs(|motif| motif.is_pathogenic())
                ),
            )
        } else {
            (
                Label::biallelic_uncertain(UNCERTAIN_UNCERTAIN, false, false),
                format!(
                    "Both alleles expanded with non-reference motif(s) of uncertain significance ({uncertain_motifs})"
                ),
            )
        };
        return add_call(fields, label, reason, has_low_depth(&non_ref), Vec::new());
    }

    // An expansion of the reference motif on both alleles
    let non_ref_share = totals.non_reference as f64 / totals.total as f64;
    if are_too_sparse_or_interspersed(non_ref_share, &non_ref, thresholds) {
        return Evaluation::without_reportable_expansion(MOTIF_COMPOSITION);
    }

    // Substantial reference and non-reference motifs. If both alleles' own consensus sequences show non-reference
    // stretches, neither allele is reference. Otherwise, reads that rarely show both kinds of motifs next to each other mean
    // that they are on separate haplotypes, one of them reference.
    let non_ref_motifs = locus.list_motifs(|motif| motif.is_non_reference());
    let max_mixed_pair_fraction = thresholds.max_mixed_motif_pair_fraction;
    let high_mixed_pair_fraction = non_ref
        .mixed_pair_fraction
        .filter(|&fraction| fraction > max_mixed_pair_fraction);
    let alleles_show_non_reference_motifs = which_alleles_show_non_reference_motifs(
        record.haplotypes,
        [&motifs.alleles[0], &motifs.alleles[1]],
    );
    if high_mixed_pair_fraction.is_none() && alleles_show_non_reference_motifs != [Some(true); 2] {
        let label = Label::carrier(locus, "REFERENCE MOTIF", thresholds);
        let reason = format!(
            "Both alleles expanded: one expanded allele with {} non-reference motif(s) ({non_ref_motifs}) and one expanded \
             reference AAAAG allele (rarely adjacent in reads)",
            label.allele_class.unwrap_or_default()
        );
        let warnings = if alleles_show_non_reference_motifs.contains(&Some(false)) {
            Vec::new()
        } else {
            vec![
                "Which expanded allele is reference was inferred only from rare reference/non-reference motif transitions \
                 in reads, without allele-specific evidence of a reference allele; a biallelic non-reference expansion \
                 cannot be ruled out."
                    .to_string(),
            ]
        };
        return add_call(fields, label, reason, false, warnings);
    }

    let has_pathogenic = has_secondary_pathogenic_share
        && is_well_supported(
            &pathogenic,
            thresholds.min_non_ref_units_per_coverage,
            thresholds,
        );
    let reason = match high_mixed_pair_fraction {
        Some(fraction) => format!(
            "Both alleles expanded with non-reference motif(s) ({non_ref_motifs}) heavily interspersed with the reference \
             motif (mixed pair fraction {fraction:.3} > {})",
            format_float(max_mixed_pair_fraction)
        ),
        None => format!(
            "Both alleles expanded with reference and non-reference motif(s) ({non_ref_motifs}), and the read-supported \
             consensus sequences of both alleles contain non-reference motif stretches, so neither allele could be assigned \
             as reference"
        ),
    };
    add_call(
        fields,
        Label::biallelic_uncertain(
            HYBRID_UNCERTAIN,
            has_pathogenic,
            has_pathogenic && depends_on_aaagg(),
        ),
        reason,
        false,
        Vec::new(),
    )
}
