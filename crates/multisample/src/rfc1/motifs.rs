//! The motifs of RFC1 repeats: their classes in STRchive, and their counts in a sample's reads or consensus sequences.

use crate::value::{round, Value};

/// The motifs of STRchive's CANVAS_RFC1 locus in the reference orientation, from data/STRchive-loci.json in
/// https://github.com/dashnowlab/STRchive (commit 213b602, 2026-11-24, the same commit that str-analysis'
/// check_TRGT_vcf_for_pathogenic_RFC1_expansions.py uses) and https://strchive.org/loci/canvas_rfc1/
pub const REFERENCE_MOTIF: &str = "AAAAG";
pub const PATHOGENIC_MOTIFS: [&str; 4] = ["AAGGG", "ACAGG", AAAGG, "CAGGG"];
/// STRchive lists the reference motif as benign too.
pub const BENIGN_MOTIFS: [&str; 2] = [REFERENCE_MOTIF, "AAAGGG"];
pub const UNKNOWN_SIGNIFICANCE_MOTIFS: [&str; 14] = [
    "AAAAA", "AAAAC", "AACGG", "ACAAG", "AAGGT", "AGGGG", "AAGAG", "AAAAGG", "AAACG", "AACAG",
    "GAGGT", "ACGGG", "AAAAAG", "CAAGG",
];
/// The same motifs in the gene's orientation.
pub const PATHOGENIC_MOTIFS_GENE_ORIENTATION: [&str; 4] = ["CCCTT", "CCTGT", "CCTTT", "CCCTG"];
pub const BENIGN_MOTIFS_GENE_ORIENTATION: [&str; 2] = ["CTTTT", "CCCTTT"];
pub const UNKNOWN_SIGNIFICANCE_MOTIFS_GENE_ORIENTATION: [&str; 14] = [
    "TTTTT", "GTTTT", "CCGTT", "CTTGT", "ACCTT", "CCCCT", "CTCTT", "CCTTTT", "CGTTT", "CTGTT",
    "ACCTC", "CCCGT", "CTTTTT", "CCTTG",
];
/// The pathogenic motif that STRchive reports as pathogenic only from 600 repeat units on.
pub const AAAGG: &str = "AAAGG";
/// The motifs that match the catalog's RepeatUnit AARRG (R is A or G).
const MOTIFS_MATCHING_AARRG: [&str; 4] = ["AAAAG", "AAAGG", "AAGAG", "AAGGG"];

/// The length of the RFC1 locus's RepeatUnit.
pub const MOTIF_SIZE: usize = 5;
const NORMALIZE_TO_COVERAGE: f64 = 40.0;
/// Consensus sequence bases supported by fewer reads aren't trusted.
const MIN_CONSENSUS_BASE_SUPPORT: u32 = 2;
/// Consensus sequences show a non-reference stretch if they have at least this many non-reference 5 bp units, making up at
/// least this share of their units.
pub const MIN_CONSENSUS_NON_REF_UNITS: i64 = 5;
const MIN_CONSENSUS_NON_REF_SHARE: f64 = 0.15;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MotifClass {
    Reference,
    BenignNonReference,
    Pathogenic,
    UnknownSignificance,
    NotInStrchive,
}

impl MotifClass {
    pub fn name(self) -> &'static str {
        match self {
            Self::Reference => "reference",
            Self::BenignNonReference => "benign",
            Self::Pathogenic => "pathogenic",
            Self::UnknownSignificance => "unknown significance in STRchive",
            Self::NotInStrchive => "not in STRchive",
        }
    }
}

/// A motif, or any of its rotations on the same strand.
#[derive(Clone, Debug, PartialEq)]
pub struct Motif {
    /// STRchive's spelling if any rotation of the motif is in STRchive, and otherwise the alphabetically first rotation,
    /// so that a motif gets one name whichever rotation reads show.
    pub name: String,
    pub class: MotifClass,
}

impl Motif {
    pub fn new(motif: &str) -> Self {
        let first_rotation = first_rotation(motif);
        let known_motif = |motifs: &[&str]| {
            motifs
                .iter()
                .find(|motif| self::first_rotation(motif) == first_rotation)
                .map(|motif| motif.to_string())
        };
        for (class, motifs) in [
            (MotifClass::Reference, &[REFERENCE_MOTIF][..]),
            (MotifClass::Pathogenic, &PATHOGENIC_MOTIFS),
            (MotifClass::BenignNonReference, &BENIGN_MOTIFS),
            (
                MotifClass::UnknownSignificance,
                &UNKNOWN_SIGNIFICANCE_MOTIFS,
            ),
        ] {
            if let Some(name) = known_motif(motifs) {
                return Self { name, class };
            }
        }
        Self {
            name: first_rotation,
            class: MotifClass::NotInStrchive,
        }
    }

    pub fn is_non_reference(&self) -> bool {
        self.class != MotifClass::Reference
    }

    pub fn is_pathogenic(&self) -> bool {
        self.class == MotifClass::Pathogenic
    }

    pub fn is_uncertain(&self) -> bool {
        matches!(
            self.class,
            MotifClass::UnknownSignificance | MotifClass::NotInStrchive
        )
    }

    pub fn matches_aarrg(&self) -> bool {
        MOTIFS_MATCHING_AARRG.contains(&self.name.as_str())
    }
}

/// Returns the alphabetically first rotation of a motif.
fn first_rotation(motif: &str) -> String {
    (0..motif.len())
        .map(|start| format!("{}{}", &motif[start..], &motif[..start]))
        .min()
        .unwrap_or_default()
}

fn is_dna(text: &str) -> bool {
    !text.is_empty() && text.bytes().all(|base| b"ACGT".contains(&base))
}

/// How often a motif was seen, all of its rotations together.
#[derive(Debug, PartialEq)]
pub struct MotifCount {
    pub motif: Motif,
    pub count: i64,
    /// The sum of the rotations' reads: ExpansionHunter's counts have no read IDs, and taking the largest would
    /// undercount the reads whenever different ones show different rotations, inflating the mean units per read. 0 for
    /// counts from consensus sequences.
    pub reads: i64,
    /// The rotations seen, the most common first.
    observed: Vec<String>,
}

/// The motifs of a locus or an allele, and the pairs of motifs that follow each other in reads.
#[derive(Debug, Default, PartialEq)]
pub struct MotifCounts {
    /// Sorted by count, the highest first, and then by name.
    pub motifs: Vec<MotifCount>,
    /// The indices of a motif and the motif after it, and how often they were seen next to each other.
    pairs: Vec<(usize, usize, i64)>,
}

impl MotifCounts {
    /// Parses ExpansionHunter's counts of motifs, and of pairs of adjacent motifs, in all reads or in those of one
    /// allele (or null, which has no motifs).
    ///
    /// ExpansionHunter writes the pairs whenever it writes the motifs (empty if no two motifs were adjacent), so no
    /// pairs means that none were seen.
    pub fn from_records(motif_records: &Value, pair_records: &Value) -> Self {
        // Each motif with its rotations' own counts
        let mut motifs: Vec<(MotifCount, Vec<(String, i64)>)> = Vec::new();
        let mut motif_by_id: Vec<(&str, Motif)> = Vec::new();
        for (key, value) in motif_records.members() {
            let Some((id, rotation)) = key.split_once(':') else {
                continue;
            };
            let rotation = rotation.to_ascii_uppercase();
            if !is_dna(&rotation) {
                continue;
            }
            let motif = Motif::new(&rotation);
            motif_by_id.push((id, motif.clone()));
            let index = motifs
                .iter()
                .position(|(other, _)| other.motif == motif)
                .unwrap_or_else(|| {
                    let motif = MotifCount {
                        motif,
                        count: 0,
                        reads: 0,
                        observed: Vec::new(),
                    };
                    motifs.push((motif, Vec::new()));
                    motifs.len() - 1
                });
            let (motif, rotations) = &mut motifs[index];
            let count = value.get("count").as_i64().unwrap_or(0);
            motif.count += count;
            motif.reads += value.get("reads").as_i64().unwrap_or(0);
            match rotations.iter_mut().find(|(other, _)| *other == rotation) {
                Some((_, rotation_count)) => *rotation_count += count,
                None => rotations.push((rotation, count)),
            }
        }
        let mut motifs: Vec<MotifCount> = motifs
            .into_iter()
            .map(|(motif, mut rotations)| {
                rotations.sort_by_key(|(_, count)| -count);
                MotifCount {
                    observed: rotations.into_iter().map(|(name, _)| name).collect(),
                    ..motif
                }
            })
            .collect();
        motifs.sort_by_key(|motif| (-motif.count, motif.motif.name.clone()));

        let index_of_id = |id: &str| {
            let (_, motif) = motif_by_id.iter().rfind(|(other, _)| *other == id)?;
            motifs.iter().position(|other| other.motif == *motif)
        };
        let pairs = pair_records
            .members()
            .iter()
            .filter_map(|(key, value)| {
                let (first, second) = key.strip_prefix('[')?.strip_suffix(']')?.split_once("][")?;
                Some((
                    index_of_id(first)?,
                    index_of_id(second)?,
                    value.get("count").as_i64().unwrap_or(0),
                ))
            })
            .collect();
        Self { motifs, pairs }
    }

    /// Counts the 5 bp motifs of the haplotypes' consensus sequences, or of the given allele's one, using only bases
    /// that at least [`MIN_CONSENSUS_BASE_SUPPORT`] reads support. A single haplotype stands for either allele.
    pub fn from_consensus_sequences(haplotypes: &[Value], allele: Option<usize>) -> Self {
        let mut counts: Vec<(Motif, i64)> = Vec::new();
        for (index, haplotype) in haplotypes.iter().enumerate() {
            if haplotypes.len() > 1 && allele.is_some_and(|allele| allele != index) {
                continue;
            }
            let sequence = haplotype
                .get("ConsensusSequence")
                .as_str()
                .unwrap_or("")
                .to_ascii_uppercase();
            let support = haplotype
                .get("ConsensusSequenceReadSupport")
                .as_str()
                .filter(|support| support.len() == sequence.len());
            // Of the reading frames, the one with the most trusted units is used (the first one if tied)
            let mut best_units = Vec::new();
            for frame in 0..MOTIF_SIZE {
                let units: Vec<&str> = trusted_units(&sequence, support, frame).collect();
                if units.len() > best_units.len() {
                    best_units = units;
                }
            }
            for unit in best_units {
                let motif = Motif::new(unit);
                match counts.iter_mut().find(|(other, _)| *other == motif) {
                    Some((_, count)) => *count += 1,
                    None => counts.push((motif, 1)),
                }
            }
        }
        counts.sort_by_key(|(motif, count)| (-count, motif.name.clone()));
        Self {
            motifs: counts
                .into_iter()
                .map(|(motif, count)| MotifCount {
                    observed: vec![motif.name.clone()],
                    motif,
                    count,
                    reads: 0,
                })
                .collect(),
            pairs: Vec::new(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.motifs.is_empty()
    }

    fn get(&self, motif: &Motif) -> Option<&MotifCount> {
        self.motifs.iter().find(|other| other.motif == *motif)
    }

    /// The reads that show the reference motif.
    pub fn reference_reads(&self) -> i64 {
        self.motifs
            .iter()
            .find(|motif| !motif.motif.is_non_reference())
            .map_or(0, |motif| motif.reads)
    }

    /// How often the reference motif was seen next to itself.
    pub fn reference_self_pairs(&self) -> i64 {
        self.motifs
            .iter()
            .position(|motif| !motif.motif.is_non_reference())
            .map_or(0, |index| self.self_pairs(index))
    }

    fn self_pairs(&self, index: usize) -> i64 {
        self.pairs
            .iter()
            .filter(|&&(first, second, _)| first == index && second == index)
            .map(|(_, _, count)| count)
            .sum()
    }

    /// The motif's count of adjacent motifs relative to the least it can be in reads without gaps, at most 1, or None if
    /// no read has two units of it.
    ///
    /// In a gapless 5 bp repeat, c units of a motif in r reads are in at least c - r pairs. A low value means frequent gaps
    /// between the 5 bp units, such as those of 6 bp AAAGGG or AAAAGG repeats, indels or motifs that aren't counted.
    pub fn adjacent_pair_continuity(&self, index: usize) -> Option<f64> {
        let MotifCount { count, reads, .. } = self.motifs[index];
        let num_sides: i64 = self
            .pairs
            .iter()
            .map(|&(first, second, count)| {
                count * (i64::from(first == index) + i64::from(second == index))
            })
            .sum();
        (count > reads).then(|| (num_sides as f64 / 2.0 / (count - reads) as f64).min(1.0))
    }

    /// Adds up the motif counts of each class.
    pub fn class_totals(&self) -> ClassTotals {
        let mut totals = ClassTotals::default();
        for MotifCount { motif, count, .. } in &self.motifs {
            match motif.class {
                MotifClass::Pathogenic => {
                    totals.pathogenic += count;
                    if motif.name != AAAGG {
                        totals.pathogenic_excluding_aaagg += count;
                    }
                }
                MotifClass::Reference => totals.reference += count,
                MotifClass::BenignNonReference => totals.benign_non_reference += count,
                MotifClass::UnknownSignificance | MotifClass::NotInStrchive => {
                    totals.uncertain += count
                }
            }
        }
        totals.non_reference = totals.pathogenic + totals.uncertain + totals.benign_non_reference;
        totals.total = totals.non_reference + totals.reference;
        totals
    }

    /// Measures the support for the motifs that `is_in_group` selects.
    pub fn group_support(
        &self,
        coverage: f64,
        is_in_group: impl Fn(&Motif) -> bool,
    ) -> GroupSupport {
        let mut support = GroupSupport::default();
        let mut sum_reads = 0;
        for MotifCount {
            motif,
            count,
            reads,
            ..
        } in &self.motifs
        {
            if *count > 0 && is_in_group(motif) {
                support.total_units += count;
                support.max_reads = support.max_reads.max(*reads);
                support.motifs.push(motif.name.clone());
                sum_reads += reads;
            }
        }
        let mut mixed_pairs = 0;
        for &(first, second, count) in &self.pairs {
            match (
                is_in_group(&self.motifs[first].motif),
                is_in_group(&self.motifs[second].motif),
            ) {
                (true, true) => support.tandem_pairs += count,
                (false, false) => {}
                _ => mixed_pairs += count,
            }
        }
        let pairs = support.tandem_pairs + mixed_pairs;
        support.mixed_pair_fraction = (pairs > 0).then(|| mixed_pairs as f64 / pairs as f64);
        if coverage > 0.0 {
            support.units_per_coverage = support.total_units as f64 / coverage;
            support.normalized_max_reads =
                support.max_reads as f64 * NORMALIZE_TO_COVERAGE / coverage;
        }
        if sum_reads > 0 {
            support.mean_units_per_read = support.total_units as f64 / sum_reads as f64;
        }
        support
    }

    /// Lists the most common motifs that `is_in_group` selects, at most 5: "AAGGG, ACAGG".
    pub fn list_motifs(&self, is_in_group: impl Fn(&Motif) -> bool) -> String {
        self.motifs
            .iter()
            .filter(|motif| motif.count > 0 && is_in_group(&motif.motif))
            .take(5)
            .map(|motif| motif.motif.name.as_str())
            .collect::<Vec<_>>()
            .join(", ")
    }

    /// Whether counts from consensus sequences include a substantial non-reference stretch.
    pub fn consensus_shows_non_reference_motifs(&self) -> bool {
        let totals = self.class_totals();
        totals.non_reference >= MIN_CONSENSUS_NON_REF_UNITS
            && totals.non_reference as f64 >= MIN_CONSENSUS_NON_REF_SHARE * totals.total as f64
    }

    /// The MotifCompositionSummary of the output. `locus` has the counts of the whole locus if these are an allele's.
    pub fn summary(&self, locus: Option<&Self>, coverage: f64) -> Value {
        let total: i64 = self.motifs.iter().map(|motif| motif.count).sum();
        let normalized_reads =
            |reads: i64| round(reads as f64 * NORMALIZE_TO_COVERAGE / coverage, 2).into();
        let units_per_coverage = |count: i64| round(count as f64 / coverage, 2).into();
        let summarize = |(index, counts): (usize, &MotifCount)| {
            let MotifCount {
                motif,
                count,
                reads,
                observed,
            } = counts;
            let mut members: Vec<(&str, Value)> = vec![
                (
                    "STRchiveMotif",
                    (motif.class != MotifClass::NotInStrchive)
                        .then(|| motif.name.clone())
                        .into(),
                ),
                ("Class", motif.class.name().into()),
                ("MatchesAARRG", motif.matches_aarrg().into()),
                ("Count", (*count).into()),
                ("Reads", (*reads).into()),
                ("NormalizedReadsAt40x", normalized_reads(*reads)),
                ("UnitsPerCoverage", units_per_coverage(*count)),
                (
                    "Share",
                    (total > 0)
                        .then(|| round(*count as f64 / total as f64, 3))
                        .into(),
                ),
                ("SelfPairs", self.self_pairs(index).into()),
                (
                    "AdjacentPairContinuity",
                    self.adjacent_pair_continuity(index)
                        .map(|continuity| round(continuity, 3))
                        .into(),
                ),
            ];
            if *observed != [motif.name.as_str()] {
                members.push(("ObservedRotations", observed.clone().into()));
            }
            if let Some(locus) = locus.and_then(|locus| locus.get(motif)) {
                members.extend([
                    ("LocusCount", locus.count.into()),
                    ("LocusReads", locus.reads.into()),
                    ("LocusNormalizedReadsAt40x", normalized_reads(locus.reads)),
                    ("LocusUnitsPerCoverage", units_per_coverage(locus.count)),
                ]);
            }
            let members = members
                .into_iter()
                .map(|(key, value)| (key.to_string(), value))
                .collect();
            (motif.name.clone(), Value::Object(members))
        };
        Value::Object(self.motifs.iter().enumerate().map(summarize).collect())
    }
}

/// Returns the 5 bp units of a consensus sequence in a reading frame that have only trusted bases.
fn trusted_units<'a>(
    sequence: &'a str,
    support: Option<&'a str>,
    frame: usize,
) -> impl Iterator<Item = &'a str> {
    let is_trusted = |base: char| {
        base.to_digit(10)
            .is_some_and(|reads| reads >= MIN_CONSENSUS_BASE_SUPPORT)
    };
    (frame..)
        .step_by(MOTIF_SIZE)
        .map(|start| start..start + MOTIF_SIZE)
        .take_while(|unit| unit.end <= sequence.len())
        .filter(move |unit| {
            support.is_none_or(|support| {
                support
                    .get(unit.clone())
                    .is_some_and(|support| support.chars().all(is_trusted))
            })
        })
        .filter_map(|unit| sequence.get(unit))
        .filter(|unit| is_dna(unit))
}

/// Motif counts by class.
#[derive(Debug, Default, PartialEq)]
pub struct ClassTotals {
    pub pathogenic: i64,
    pathogenic_excluding_aaagg: i64,
    uncertain: i64,
    benign_non_reference: i64,
    pub reference: i64,
    pub non_reference: i64,
    pub total: i64,
}

impl ClassTotals {
    /// Whether pathogenic motifs were seen and are at least `min_share` of `denominator`.
    pub fn has_pathogenic_share(&self, min_share: f64, denominator: i64) -> bool {
        self.pathogenic > 0 && self.pathogenic as f64 >= min_share * denominator as f64
    }

    /// Whether AAAGG was seen and the other pathogenic motifs are under `min_share` of `denominator`.
    pub fn depends_on_aaagg(&self, min_share: f64, denominator: i64) -> bool {
        self.pathogenic > self.pathogenic_excluding_aaagg
            && (self.pathogenic_excluding_aaagg as f64) < min_share * denominator as f64
    }

    /// The MotifClassShares of the output.
    pub fn shares(&self) -> Value {
        let share = |count: i64| -> Value {
            (self.total > 0)
                .then(|| round(count as f64 / self.total as f64, 3))
                .into()
        };
        [
            ("pathogenic", share(self.pathogenic)),
            (
                "pathogenic_excluding_AAAGG",
                share(self.pathogenic_excluding_aaagg),
            ),
            ("uncertain", share(self.uncertain)),
            ("benign_non_reference", share(self.benign_non_reference)),
            ("reference", share(self.reference)),
            ("non_reference", share(self.non_reference)),
        ]
        .into()
    }
}

/// How well reads support a group of motifs.
#[derive(Debug, Default)]
pub struct GroupSupport {
    /// The motifs seen, the most common first.
    pub motifs: Vec<String>,
    pub total_units: i64,
    /// The most reads that any one motif has.
    pub max_reads: i64,
    normalized_max_reads: f64,
    pub units_per_coverage: f64,
    pub mean_units_per_read: f64,
    /// Pairs of motifs that are both in the group.
    pub tandem_pairs: i64,
    /// Of the pairs with a motif of the group, the fraction whose other motif isn't in it, or None without such pairs.
    pub mixed_pair_fraction: Option<f64>,
}

impl GroupSupport {
    /// The NonReferenceSupport of the output. `source` says which motif counts the support was computed from.
    pub fn output(&self, source: &str) -> [(&'static str, Value); 7] {
        [
            ("Source", source.into()),
            ("TotalUnits", self.total_units.into()),
            ("MaxMotifReads", self.max_reads.into()),
            (
                "NormalizedMaxMotifReadsAt40x",
                round(self.normalized_max_reads, 2).into(),
            ),
            ("UnitsPerCoverage", round(self.units_per_coverage, 2).into()),
            ("TandemPairs", self.tandem_pairs.into()),
            ("MixedPairFraction", self.rounded_mixed_pair_fraction()),
        ]
    }

    pub fn rounded_mixed_pair_fraction(&self) -> Value {
        self.mixed_pair_fraction
            .map(|fraction| round(fraction, 3))
            .into()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn counts(json: &str) -> MotifCounts {
        let record: Value = serde_json::from_str(json).unwrap();
        MotifCounts::from_records(record.get("Motifs"), record.get("MotifPairs"))
    }

    /// Returns each motif's name, count, reads and observed rotations.
    fn summary(counts: &MotifCounts) -> Vec<(&str, i64, i64, Vec<&str>)> {
        counts
            .motifs
            .iter()
            .map(|motif| {
                let observed = motif.observed.iter().map(String::as_str).collect();
                (
                    motif.motif.name.as_str(),
                    motif.count,
                    motif.reads,
                    observed,
                )
            })
            .collect()
    }

    #[test]
    fn every_rotation_of_a_motif_gets_its_strchive_name_and_class() {
        use MotifClass::*;
        for (name, class, matches_aarrg, rotations) in [
            (
                "AAAAG",
                Reference,
                true,
                &["AAAAG", "AAAGA", "AAGAA", "AGAAA", "GAAAA"][..],
            ),
            ("AAGGG", Pathogenic, true, &["AAGGG", "GGAAG"]),
            ("ACAGG", Pathogenic, false, &["ACAGG", "CAGGA"]),
            ("AAAGG", Pathogenic, true, &["AAAGG", "AGGAA"]),
            ("CAGGG", Pathogenic, false, &["CAGGG", "AGGGC"]),
            ("AAAGGG", BenignNonReference, false, &["AAAGGG", "GGGAAA"]),
            ("AAGAG", UnknownSignificance, true, &["AAGAG"]),
            ("ACGGG", UnknownSignificance, false, &["ACGGG"]),
            ("AACGG", UnknownSignificance, false, &["AACGG"]),
            ("GAGGT", UnknownSignificance, false, &["GTGAG"]),
            ("CAAGG", UnknownSignificance, false, &["AAGGC"]),
            ("AAAAGG", UnknownSignificance, false, &["AAAAGG"]),
            // A motif that isn't in STRchive is named by its alphabetically first rotation
            ("ATGCT", NotInStrchive, false, &["ATGCT", "TGCTA", "CTATG"]),
            // The reverse complement of AAGGG
            ("CCCTT", NotInStrchive, false, &["CCCTT"]),
        ] {
            for rotation in rotations {
                let motif = Motif::new(rotation);
                assert_eq!(
                    (motif.name.as_str(), motif.class, motif.matches_aarrg()),
                    (name, class, matches_aarrg),
                    "{rotation}"
                );
            }
        }
    }

    #[test]
    fn a_motif_that_is_not_in_strchive_is_named_by_its_first_rotation_not_its_most_common_one() {
        let counts = counts(
            r#"{"Motifs": {"1:TGCTA": {"count": 50, "reads": 5}, "2:ATGCT": {"count": 10, "reads": 2}},
                "MotifPairs": {"[1][1]": {"count": 40, "reads": 5}}}"#,
        );
        assert_eq!(summary(&counts), [("ATGCT", 60, 7, vec!["TGCTA", "ATGCT"])]);
        assert_eq!(counts.pairs, [(0, 0, 40)]);
    }

    #[test]
    fn rotations_of_a_motif_are_merged_and_their_reads_summed() {
        let counts = counts(
            r#"{"Motifs": {"1:AAAAG": {"count": 20, "reads": 2}, "2:AAGGG": {"count": 120, "reads": 10},
                           "3:GGGAA": {"count": 60, "reads": 6}},
                "MotifPairs": {"[2][2]": {"count": 100, "reads": 10}, "[3][3]": {"count": 50, "reads": 6},
                               "[1][3]": {"count": 1, "reads": 1}}}"#,
        );
        assert_eq!(
            summary(&counts),
            [
                ("AAGGG", 180, 16, vec!["AAGGG", "GGGAA"]),
                ("AAAAG", 20, 2, vec!["AAAAG"])
            ]
        );
        assert_eq!(counts.self_pairs(0), 150);
        assert_eq!(counts.pairs, [(0, 0, 100), (0, 0, 50), (1, 0, 1)]);
    }

    #[test]
    fn adjacent_pair_continuity_is_zero_without_pairs_and_unknown_without_repeated_motifs() {
        let counts = counts(
            r#"{"Motifs": {"1:AAAGG": {"count": 40, "reads": 5}, "2:AAAAG": {"count": 2, "reads": 2}},
                "MotifPairs": {}}"#,
        );
        assert_eq!(counts.adjacent_pair_continuity(0), Some(0.0));
        assert_eq!(counts.adjacent_pair_continuity(1), None);
    }
}
