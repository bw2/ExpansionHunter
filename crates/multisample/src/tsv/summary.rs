//! The totals of each repeat and their rows in the TSV.

use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::sync::Arc;

use serde::Deserialize;

use crate::counts::{parse_genotype, push_joined, push_number, Counts, Histogram};
use crate::order::{Key, Table};
use crate::{failed, Error, Result};

const BASE_COLUMNS: [&str; 10] = [
    "LocusId",
    "VariantId",
    "ReferenceRegion",
    "Motif",
    "SampleCount",
    "CalledAlleleCount",
    "AllAlleleHistogram",
    "ShortAlleleHistogram",
    "HemizygousAlleleHistogram",
    "BiallelicHistogram",
];
const OUTLIER_COLUMNS: [&str; 4] = [
    "MaxOutlierSampleIds",
    "OutlierSampleIds_AllAlleles",
    "OutlierSampleIds_ShortAlleles",
    "OutlierSampleIds_HemizygousAlleles",
];
const MOTIF_COMPOSITION_COLUMNS: [&str; 2] = ["MotifComposition", "MotifPairs"];
pub const MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN: &str = "MotifOccurrenceDistributions";
pub const ALLELE_SEQUENCES_COLUMN: &str = "AlleleSequences";

/// Which optional columns a TSV has.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Columns {
    pub outlier_sample_ids: bool,
    pub motif_composition: bool,
    /// Only there along with `motif_composition`.
    pub motif_occurrence_distributions: bool,
    pub allele_sequences: bool,
}

impl Columns {
    /// The column names, in order.
    pub fn names(self) -> Vec<&'static str> {
        let mut names = BASE_COLUMNS.to_vec();
        if self.outlier_sample_ids {
            names.extend(OUTLIER_COLUMNS);
        }
        if self.motif_composition {
            names.extend(MOTIF_COMPOSITION_COLUMNS);
            if self.motif_occurrence_distributions {
                names.push(MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN);
            }
        }
        if self.allele_sequences {
            names.push(ALLELE_SEQUENCES_COLUMN);
        }
        names
    }

    /// Returns the columns that a header line has, or None if this tool doesn't write that header.
    pub fn from_header(header: &str) -> Option<Self> {
        let has = |name| header.split('\t').any(|column| column == name);
        let columns = Self {
            outlier_sample_ids: has(OUTLIER_COLUMNS[0]),
            motif_composition: has(MOTIF_COMPOSITION_COLUMNS[0]),
            motif_occurrence_distributions: has(MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN),
            allele_sequences: has(ALLELE_SEQUENCES_COLUMN),
        };
        (columns.names().join("\t") == header).then_some(columns)
    }
}

/// What is counted for each JSON input, for the messages about the inputs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Count {
    RepeatRecords,
    WithGenotype,
    WithMotifComposition,
    WithConsensusSequences,
    WithConsensusSequencesNotMatchingGenotype,
    /// The called repeats that could have consensus sequences: those of loci with several repeats cover all of the
    /// repeats.
    WithGenotypeAtLocusWithOneRepeat,
    /// The repeats that the JSON lacks because of ExpansionHunter's options, which aren't in the other counts.
    AddedFromCatalog,
}

/// The fields used of a record under LocusResults.
#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
pub struct LocusRecord {
    #[serde(default)]
    variants: BTreeMap<String, VariantRecord>,
    #[serde(default)]
    haplotypes: Vec<HaplotypeRecord>,
    /// Which motifs the sample's reads have, such as {"1:GCG": {"count": 561, "reads": 64}}. It is empty at a locus
    /// without reads. ExpansionHunter lists only the motifs and pairs it counted at least once, and only at loci with
    /// one repeat.
    motifs_in_all_reads: Option<BTreeMap<String, MotifRecord>>,
    /// Which pairs of adjacent motifs they have, such as {"[1][1]": {"count": 398, "reads": 63}}.
    #[serde(default)]
    motif_pairs_in_all_reads: BTreeMap<String, serde::de::IgnoredAny>,
}

/// The fields used of a record under LocusResults.<locus>.Haplotypes.
#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct HaplotypeRecord {
    consensus_sequence: Option<String>,
}

/// The fields used of a record under LocusResults.<locus>.Variants.
#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct VariantRecord {
    variant_type: Option<String>,
    repeat_unit: Option<String>,
    reference_region: Option<String>,
    genotype: Option<String>,
}

#[derive(Deserialize)]
struct MotifRecord {
    count: u32,
}

/// A repeat of a JSON, with the counts that its record adds to.
pub struct RepeatOfJson {
    pub key: Key,
    pub summary: Summary,
    pub counts: Vec<Count>,
}

/// The number of alleles of each size, and the samples that have the sizes that few samples have (see
/// [`AlleleSizes::write_outliers_to`]). The samples are only kept if the TSV has the outlier columns.
#[derive(Clone, Debug, Default, PartialEq)]
struct AlleleSizes {
    histogram: Histogram,
    sample_ids: BTreeMap<u32, Vec<Arc<str>>>,
}

impl AlleleSizes {
    fn add(&mut self, size: u32, sample_id: Option<&Arc<str>>) {
        self.histogram.add(size, 1);
        if let Some(sample_id) = sample_id {
            self.sample_ids.insert(size, vec![sample_id.clone()]);
        }
    }

    /// Adds the counts and samples of other inputs. Once a size has `max_sample_ids` samples, no more are kept, since
    /// they would never be written.
    fn merge(&mut self, other: Self, max_sample_ids: usize) {
        self.histogram.add_all(&other.histogram);
        for (size, sample_ids) in other.sample_ids {
            let kept = self.sample_ids.entry(size).or_default();
            for sample_id in sample_ids {
                if kept.len() >= max_sample_ids {
                    break;
                }
                if !kept.contains(&sample_id) {
                    kept.push(sample_id);
                }
            }
        }
    }

    /// Lists the samples with the largest alleles, as "20x:sampleA,18x:sampleB".
    ///
    /// Walks the allele sizes from largest to smallest and stops at the first size that `max_sample_ids` or more samples
    /// have, or once more than `max_sample_ids` samples have been listed. When TSVs from earlier runs are combined, the
    /// samples known are only the ones that each TSV listed, and a TSV lists nothing at or below its own first common
    /// allele size, so a size that many samples share can arrive with only a few listed samples. It is recognized from
    /// the histogram, which counts every allele: the alleles of the unlisted samples number at least `max_sample_ids`.
    /// As long as each TSV was made with a `max_sample_ids` at least as large, its walk reaches at least as far down as
    /// the combined walk does, so combining TSVs lists the same samples as combining the JSONs they came from.
    fn write_outliers_to(&self, line: &mut String, max_sample_ids: usize) {
        let mut listed = 0;
        for (size, count) in self.histogram.iter().rev() {
            let mut sample_ids = self.sample_ids.get(&size).cloned().unwrap_or_default();
            // Each listed sample has at most 2 alleles of this size, so when every sample with it is listed,
            // count - sample_ids.len() <= sample_ids.len() < max_sample_ids
            if sample_ids.len() >= max_sample_ids
                || count as usize >= max_sample_ids + sample_ids.len()
            {
                break;
            }
            sample_ids.sort();
            for sample_id in sample_ids {
                if listed > 0 {
                    line.push(',');
                }
                push_number(line, size);
                line.push_str("x:");
                line.push_str(&sample_id);
                listed += 1;
            }
            if listed > max_sample_ids {
                break;
            }
        }
    }

    /// Parses what [`AlleleSizes::write_outliers_to`] writes.
    fn parse_outliers(&mut self, text: &str) -> Option<()> {
        for entry in text.split(',').filter(|entry| !entry.is_empty()) {
            let (size, sample_id) = entry.split_once("x:")?;
            self.sample_ids
                .entry(size.parse().ok()?)
                .or_default()
                .push(sample_id.into());
        }
        Some(())
    }
}

/// The number of samples in which a motif was observed, and how many samples had each number of occurrences of it.
#[derive(Clone, Debug, Default, PartialEq)]
struct MotifCounts {
    /// The motif's number in [`MotifComposition::pairs`].
    index: u32,
    samples: u32,
    occurrences: Histogram,
}

/// The number of samples in which each motif, and each motif and the motif after it, was observed. ExpansionHunter
/// numbers motifs separately in each sample, so samples are counted by motif sequence.
#[derive(Clone, Debug, Default, PartialEq)]
struct MotifComposition {
    motifs: BTreeMap<String, MotifCounts>,
    pairs: Counts<(u32, u32)>,
}

impl MotifComposition {
    /// Adds counts of a motif, and returns its number in `pairs`.
    fn add_motif(&mut self, motif: String, samples: u32, occurrences: &Histogram) -> u32 {
        let next_index = self.motifs.len() as u32;
        let counts = self.motifs.entry(motif).or_insert_with(|| MotifCounts {
            index: next_index,
            ..Default::default()
        });
        counts.samples += samples;
        counts.occurrences.add_all(occurrences);
        counts.index
    }

    /// Parses the MotifsInAllReads and MotifPairsInAllReads of a sample's locus.
    fn from_records(
        motif_records: BTreeMap<String, MotifRecord>,
        pair_records: &BTreeMap<String, serde::de::IgnoredAny>,
    ) -> Result<Self> {
        let mut composition = Self::default();
        let mut index_by_id = BTreeMap::new();
        for (key, MotifRecord { count }) in motif_records {
            let Some((id, motif)) = key.split_once(':') else {
                return failed(format!(
                    "Unexpected key in an ExpansionHunter MotifsInAllReads record: {key}"
                ));
            };
            let mut occurrences = Histogram::default();
            occurrences.add(count, 1);
            index_by_id.insert(
                id.to_string(),
                composition.add_motif(motif.to_string(), 1, &occurrences),
            );
        }
        for key in pair_records.keys() {
            let Some(pair) = parse_pair(key, &index_by_id) else {
                return failed(format!(
                    "Unexpected key in an ExpansionHunter MotifPairsInAllReads record: {key}"
                ));
            };
            composition.pairs.add(pair, 1);
        }
        Ok(composition)
    }

    fn merge(&mut self, other: Self) {
        let mut indexes = vec![0; other.motifs.len()];
        for (motif, counts) in other.motifs {
            indexes[counts.index as usize] =
                self.add_motif(motif, counts.samples, &counts.occurrences);
        }
        for ((first, second), samples) in other.pairs.iter() {
            self.pairs
                .add((indexes[first as usize], indexes[second as usize]), samples);
        }
    }

    /// The motifs by number of samples, highest first, with ties broken by sequence. The columns number them in this
    /// order, starting from 1.
    fn ordered_motifs(&self) -> Vec<(&String, &MotifCounts)> {
        let mut motifs: Vec<_> = self.motifs.iter().collect();
        motifs.sort_by_key(|(_, counts)| Reverse(counts.samples));
        motifs
    }

    /// Appends the MotifComposition and MotifPairs columns ("1:GCG:23,2:GCA:20" and "[1][1]:23,[1][2]:18") and, if
    /// wanted, MotifOccurrenceDistributions ("1:GCG:10x:5,11x:12,235x:6|2:GCA:1x:18,2x:2"), each after a tab.
    fn write_columns(&self, line: &mut String, with_occurrences: bool) {
        let motifs = self.ordered_motifs();
        let mut ids = vec![0; motifs.len()];
        line.push('\t');
        push_joined(
            line,
            ",",
            (1..).zip(&motifs),
            |line, (id, (motif, counts))| {
                ids[counts.index as usize] = id;
                push_number(line, id);
                line.push(':');
                line.push_str(motif);
                line.push(':');
                push_number(line, counts.samples);
            },
        );
        let mut pairs: Vec<((u32, u32), u32)> = self
            .pairs
            .iter()
            .map(|((a, b), samples)| ((ids[a as usize], ids[b as usize]), samples))
            .collect();
        pairs.sort_unstable();
        line.push('\t');
        push_joined(line, ",", pairs, |line, ((first, second), samples)| {
            line.push('[');
            push_number(line, first);
            line.push_str("][");
            push_number(line, second);
            line.push_str("]:");
            push_number(line, samples);
        });
        if with_occurrences {
            line.push('\t');
            push_joined(
                line,
                "|",
                (1..).zip(&motifs),
                |line, (id, (motif, counts))| {
                    push_number(line, id);
                    line.push(':');
                    line.push_str(motif);
                    line.push(':');
                    counts.occurrences.write_to(line);
                },
            );
        }
    }

    /// Parses the columns that [`MotifComposition::write_columns`] writes. The error is the column and the entry that
    /// has another format.
    fn parse_columns<'a>(
        motifs: &'a str,
        pairs: &'a str,
        occurrences: Option<&'a str>,
    ) -> std::result::Result<Self, (&'static str, &'a str)> {
        let entries =
            |text: &'a str, separator| text.split(separator).filter(|entry| !entry.is_empty());
        let mut occurrences_by_motif = BTreeMap::new();
        for entry in entries(occurrences.unwrap_or_default(), '|') {
            let mut fields = entry.splitn(3, ':').skip(1);
            let motif_and_counts = fields.next().zip(fields.next().and_then(Histogram::parse));
            let (motif, counts) =
                motif_and_counts.ok_or((MOTIF_OCCURRENCE_DISTRIBUTIONS_COLUMN, entry))?;
            occurrences_by_motif.insert(motif, counts);
        }
        let mut composition = Self::default();
        let mut index_by_id = BTreeMap::new();
        for entry in entries(motifs, ',') {
            let fields: Vec<&str> = entry.split(':').collect();
            let &[id, motif, samples] = fields.as_slice() else {
                return Err(("MotifComposition", entry));
            };
            let samples = samples.parse().map_err(|_| ("MotifComposition", entry))?;
            let occurrences = occurrences_by_motif.remove(motif).unwrap_or_default();
            index_by_id.insert(
                id.to_string(),
                composition.add_motif(motif.to_string(), samples, &occurrences),
            );
        }
        for entry in entries(pairs, ',') {
            let (pair, samples) = entry
                .split_once(':')
                .and_then(|(pair, samples)| {
                    Some((parse_pair(pair, &index_by_id)?, samples.parse().ok()?))
                })
                .ok_or(("MotifPairs", entry))?;
            composition.pairs.add(pair, samples);
        }
        Ok(composition)
    }
}

/// Looks up the two motif IDs of "[1][2]".
fn parse_pair(key: &str, index_by_id: &BTreeMap<String, u32>) -> Option<(u32, u32)> {
    let (first, second) = key.strip_prefix('[')?.strip_suffix(']')?.split_once("][")?;
    Some((*index_by_id.get(first)?, *index_by_id.get(second)?))
}

/// Totals for one repeat over some samples: one sample's record, one TSV row, or a merge of those.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Summary {
    pub sample_count: u32,
    called_allele_count: u32,
    all_alleles: AlleleSizes,
    short_alleles: AlleleSizes,
    hemizygous_alleles: AlleleSizes,
    /// The number of samples with each genotype (short allele, long allele).
    genotypes: Counts<(u32, u32)>,
    motif_composition: MotifComposition,
    /// The number of haplotypes with each consensus sequence.
    allele_sequences: BTreeMap<String, u32>,
}

/// The rows of a TSV.
pub struct TsvTable {
    /// The number of samples with the largest alleles to list in each outlier column.
    pub max_outlier_sample_ids: usize,
    pub columns: Columns,
}

impl TsvTable {
    /// Turns the repeat records of a sample's locus into summaries, in file order.
    pub fn summarize_locus(
        &self,
        locus_id: &str,
        mut locus: LocusRecord,
        sample_id: &Arc<str>,
    ) -> Result<Vec<RepeatOfJson>> {
        let is_repeat = |variant: &VariantRecord| variant.variant_type.as_deref() == Some("Repeat");
        let has_one_repeat = locus
            .variants
            .values()
            .filter(|variant| is_repeat(variant))
            .count()
            == 1;
        locus
            .variants
            .into_iter()
            .filter(|(_, variant)| is_repeat(variant))
            .map(|(variant_id, variant)| {
                let (Some(motif), Some(reference_region)) =
                    (variant.repeat_unit, variant.reference_region)
                else {
                    return failed(format!(
                        "{variant_id} in locus {locus_id} has no RepeatUnit or no ReferenceRegion"
                    ));
                };
                let key = Key::new(locus_id.to_string(), variant_id, reference_region, motif)?;
                let mut summary = Summary {
                    sample_count: 1,
                    ..Summary::default()
                };
                let mut counts = vec![Count::RepeatRecords];
                let alleles = parse_genotype(variant.genotype.as_deref());
                if let Some(alleles) = &alleles {
                    counts.push(Count::WithGenotype);
                    let sample_id = self.columns.outlier_sample_ids.then_some(sample_id);
                    summary.add_call(alleles, sample_id);
                }
                if let Some(motifs) = locus.motifs_in_all_reads.take() {
                    counts.push(Count::WithMotifComposition);
                    if self.columns.motif_composition {
                        summary.motif_composition = MotifComposition::from_records(
                            motifs,
                            &locus.motif_pairs_in_all_reads,
                        )?;
                    }
                }
                let sequences: Vec<String> = locus
                    .haplotypes
                    .iter_mut()
                    .filter(|_| has_one_repeat)
                    .filter_map(|haplotype| haplotype.consensus_sequence.take())
                    .collect();
                if !sequences.is_empty() {
                    counts.push(Count::WithConsensusSequences);
                    if let Some(alleles) =
                        alleles.as_ref().filter(|_| self.columns.allele_sequences)
                    {
                        if !summary.add_consensus_sequences(alleles, sequences) {
                            counts.push(Count::WithConsensusSequencesNotMatchingGenotype);
                        }
                    }
                }
                if summary.called_allele_count > 0 && has_one_repeat {
                    counts.push(Count::WithGenotypeAtLocusWithOneRepeat);
                }
                Ok(RepeatOfJson {
                    key,
                    summary,
                    counts,
                })
            })
            .collect()
    }

    /// The summary of a repeat that a sample's JSON lacks: its alleles, or None if it has no call.
    pub fn summarize_left_out_repeat(
        &self,
        alleles: Option<Vec<u32>>,
        sample_id: &Arc<str>,
    ) -> Summary {
        let mut summary = Summary {
            sample_count: 1,
            ..Summary::default()
        };
        if let Some(alleles) = alleles {
            let sample_id = self.columns.outlier_sample_ids.then_some(sample_id);
            summary.add_call(&alleles, sample_id);
        }
        summary
    }

    /// Parses a row of a TSV that has the given columns. Columns that this table has and the TSV doesn't stay empty. The
    /// error is the reason, for the caller to add the file to.
    pub fn parse_row_with_columns(
        &self,
        line: &str,
        columns: Columns,
    ) -> std::result::Result<(Key, Summary), String> {
        let fields: Vec<&str> = line.split('\t').collect();
        let num_columns = columns.names().len();
        if fields.len() != num_columns {
            return Err(format!(
                "has a row with {} rather than {num_columns} columns: {line}",
                fields.len()
            ));
        }
        let invalid = |column: &str| format!("has an invalid {column} in this row: {line}");
        let number = |index: usize| {
            fields[index]
                .parse()
                .map_err(|_| invalid(BASE_COLUMNS[index]))
        };
        let allele_sizes = |index: usize| {
            let histogram =
                Histogram::parse(fields[index]).ok_or_else(|| invalid(BASE_COLUMNS[index]))?;
            Ok::<_, String>(AlleleSizes {
                histogram,
                sample_ids: BTreeMap::new(),
            })
        };
        let mut summary = Summary {
            sample_count: number(4)?,
            called_allele_count: number(5)?,
            all_alleles: allele_sizes(6)?,
            short_alleles: allele_sizes(7)?,
            hemizygous_alleles: allele_sizes(8)?,
            ..Summary::default()
        };
        for entry in fields[9].split(',').filter(|entry| !entry.is_empty()) {
            let parsed = entry.split_once(':').and_then(|(genotype, count)| {
                let (short, long) = genotype.split_once('/')?;
                Some((
                    (short.parse().ok()?, long.parse().ok()?),
                    count.parse().ok()?,
                ))
            });
            let (genotype, count) = parsed.ok_or_else(|| invalid(BASE_COLUMNS[9]))?;
            summary.genotypes.add(genotype, count);
        }
        let mut optional_fields = fields[BASE_COLUMNS.len()..].iter().copied();
        let mut next_field = || {
            optional_fields
                .next()
                .expect("the number of columns was checked")
        };
        if columns.outlier_sample_ids {
            next_field();
            for (column, alleles) in OUTLIER_COLUMNS[1..].iter().zip([
                &mut summary.all_alleles,
                &mut summary.short_alleles,
                &mut summary.hemizygous_alleles,
            ]) {
                let sample_ids = next_field();
                if self.columns.outlier_sample_ids {
                    alleles
                        .parse_outliers(sample_ids)
                        .ok_or_else(|| invalid(column))?;
                }
            }
        }
        if columns.motif_composition {
            let (motifs, pairs) = (next_field(), next_field());
            let occurrences = columns.motif_occurrence_distributions.then(&mut next_field);
            if self.columns.motif_composition {
                summary.motif_composition =
                    MotifComposition::parse_columns(motifs, pairs, occurrences).map_err(|(column, entry)| {
                        let format = match column {
                            "MotifComposition" => "<motif ID>:<motif>:<number of samples>",
                            "MotifPairs" => "[<motif ID>][<motif ID>]:<number of samples>",
                            _ => "<motif ID>:<motif>:<number of occurrences>x:<number of samples>,...",
                        };
                        format!(
                            "has a {column} entry, {entry}, that isn't \"{format}\". TSVs made by earlier versions of \
                             this script, which wrote total occurrences and reads (such as \"1:GCG:561:64\") rather than \
                             numbers of samples, can't be combined with this version's. Remake it from the \
                             ExpansionHunter JSON files, or pass --skip-motif-composition-columns."
                        )
                    })?;
            }
        }
        if columns.allele_sequences {
            for entry in next_field()
                .split(',')
                .filter(|entry| !entry.is_empty() && self.columns.allele_sequences)
            {
                let parsed: Option<(&str, u32)> = entry
                    .rsplit_once(':')
                    .and_then(|(sequence, count)| Some((sequence, count.parse().ok()?)));
                let (sequence, count) = parsed.ok_or_else(|| invalid(ALLELE_SEQUENCES_COLUMN))?;
                *summary
                    .allele_sequences
                    .entry(sequence.to_string())
                    .or_default() += count;
            }
        }
        let [locus_id, variant_id, reference_region, motif] =
            std::array::from_fn(|index| fields[index].to_string());
        let key = Key::new(locus_id, variant_id, reference_region, motif)
            .map_err(|error| error.to_string())?;
        Ok((key, summary))
    }
}

impl Summary {
    /// Adds a sample's call. The sample ID is given if the TSV lists outliers.
    fn add_call(&mut self, alleles: &[u32], sample_id: Option<&Arc<str>>) {
        let shortest = *alleles.iter().min().expect("a genotype has an allele");
        let longest = *alleles.iter().max().expect("a genotype has an allele");
        self.called_allele_count = alleles.len() as u32;
        for &allele in alleles {
            self.all_alleles.add(allele, sample_id);
        }
        self.short_alleles.add(shortest, sample_id);
        if alleles.len() == 1 {
            self.hemizygous_alleles.add(shortest, sample_id);
        }
        self.genotypes.add((shortest, longest), 1);
    }

    /// Adds a call's consensus sequences as haplotype counts. ExpansionHunter writes one consensus sequence per allele,
    /// but only one for a homozygous genotype whose alleles have the same one. Returns false, and adds nothing, if the
    /// number of sequences doesn't match.
    fn add_consensus_sequences(&mut self, alleles: &[u32], mut sequences: Vec<String>) -> bool {
        if sequences.len() == 1 && matches!(alleles, [first, second] if first == second) {
            sequences.push(sequences[0].clone());
        }
        if sequences.len() != alleles.len() {
            return false;
        }
        for sequence in sequences {
            *self.allele_sequences.entry(sequence).or_default() += 1;
        }
        true
    }
}

impl Table for TsvTable {
    type Record = Summary;
    const ROW_START: &'static str = "";

    fn merge(&self, record: &mut Summary, other: Summary) {
        record.sample_count += other.sample_count;
        record.called_allele_count += other.called_allele_count;
        record
            .all_alleles
            .merge(other.all_alleles, self.max_outlier_sample_ids);
        record
            .short_alleles
            .merge(other.short_alleles, self.max_outlier_sample_ids);
        record
            .hemizygous_alleles
            .merge(other.hemizygous_alleles, self.max_outlier_sample_ids);
        record.genotypes.add_all(&other.genotypes);
        record.motif_composition.merge(other.motif_composition);
        for (sequence, count) in other.allele_sequences {
            *record.allele_sequences.entry(sequence).or_default() += count;
        }
    }

    fn write_row(&self, key: &Key, record: &Summary, line: &mut String) {
        key.write_to(line);
        line.push('\t');
        push_number(line, record.sample_count);
        line.push('\t');
        push_number(line, record.called_allele_count);
        let allele_sizes = [
            &record.all_alleles,
            &record.short_alleles,
            &record.hemizygous_alleles,
        ];
        for alleles in allele_sizes {
            line.push('\t');
            alleles.histogram.write_to(line);
        }
        line.push('\t');
        push_joined(
            line,
            ",",
            record.genotypes.iter(),
            |line, ((short, long), count)| {
                push_number(line, short);
                line.push('/');
                push_number(line, long);
                line.push(':');
                push_number(line, count);
            },
        );
        if self.columns.outlier_sample_ids {
            line.push('\t');
            line.push_str(&self.max_outlier_sample_ids.to_string());
            for alleles in allele_sizes {
                line.push('\t');
                alleles.write_outliers_to(line, self.max_outlier_sample_ids);
            }
        }
        if self.columns.motif_composition {
            record
                .motif_composition
                .write_columns(line, self.columns.motif_occurrence_distributions);
        }
        if self.columns.allele_sequences {
            // Most common first, ties by sequence
            let mut sequences: Vec<_> = record.allele_sequences.iter().collect();
            sequences.sort_by_key(|(_, count)| Reverse(**count));
            line.push('\t');
            push_joined(line, ",", sequences, |line, (sequence, count)| {
                line.push_str(sequence);
                line.push(':');
                push_number(line, *count);
            });
        }
    }

    fn parse_row(&self, line: &str) -> Result<(Key, Summary)> {
        self.parse_row_with_columns(line, self.columns)
            .map_err(|reason| Error::Failed(format!("a temporary file {reason}")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ALL_COLUMNS: Columns = Columns {
        outlier_sample_ids: true,
        motif_composition: true,
        motif_occurrence_distributions: true,
        allele_sequences: true,
    };

    #[test]
    fn headers_tell_which_columns_a_tsv_has() {
        for bits in 0..16 {
            let columns = Columns {
                outlier_sample_ids: bits & 1 > 0,
                motif_composition: bits & 2 > 0,
                motif_occurrence_distributions: bits & 6 == 6,
                allele_sequences: bits & 8 > 0,
            };
            let header = columns.names().join("\t");
            assert_eq!(Columns::from_header(&header), Some(columns));
            assert_eq!(Columns::from_header(&format!("{header}\tOther")), None);
        }
        assert_eq!(Columns::from_header("LocusId\tVariantId"), None);
    }

    #[test]
    fn rows_parse_back() {
        let table = TsvTable {
            max_outlier_sample_ids: 10,
            columns: ALL_COLUMNS,
        };
        for row in [
            "L1\tL1\tchr1:100-130\tCAG\t3\t5\t10x:3,12x:2\t10x:2,12x:1\t12x:1\t10/10:1,10/12:1,12/12:1\t10\t\
             12x:A,12x:B,10x:A,10x:C\t12x:B,10x:A,10x:C\t12x:B\t1:CAG:3,2:CAA:2,3:CCG:2\t[1][1]:3,[1][3]:1,[2][1]:2\t\
             1:CAG:10x:1,30x:2|2:CAA:4x:2|3:CCG:1x:2\tCAGCAG:3,CAA:1,CAG:1",
            "L2\tL2_a\tchrX:5-9\tGC\t2\t0\t\t\t\t\t10\t\t\t\t\t\t\t",
        ] {
            let (key, summary) = table.parse_row(row).unwrap();
            let mut line = String::new();
            table.write_row(&key, &summary, &mut line);
            assert_eq!(line, row);
        }
    }

    #[test]
    fn rows_in_another_format_are_errors() {
        let table = TsvTable {
            max_outlier_sample_ids: 10,
            columns: ALL_COLUMNS,
        };
        let columns = Columns {
            motif_composition: true,
            ..Columns::default()
        };
        let row = "L1\tL1\tchr1:100-130\tCAG\t1\t2\t10x:2\t10x:1\t\t10/10:1";
        let error = |optional: &str| {
            table
                .parse_row_with_columns(&format!("{row}\t{optional}"), columns)
                .unwrap_err()
        };
        assert!(error("1:CAG:561:64\t")
            .starts_with("has a MotifComposition entry, 1:CAG:561:64, that isn't"));
        assert!(
            error("1:CAG:3\t[1][2]:1").starts_with("has a MotifPairs entry, [1][2]:1, that isn't")
        );
        assert!(error("1:CAG:3\t[1][1]:1:2")
            .starts_with("has a MotifPairs entry, [1][1]:1:2, that isn't"));
        assert!(error("1:CAG:3").starts_with("has a row with 11 rather than 12 columns"));
        assert!(table
            .parse_row_with_columns(&row.replace("10x:2", "10:2"), Columns::default())
            .is_err());
    }

    #[test]
    fn the_outlier_walk_stops_at_common_allele_sizes() {
        let outliers = |sizes: &[(u32, u32, &[&str])], max_sample_ids| {
            let mut alleles = AlleleSizes::default();
            for (size, count, sample_ids) in sizes {
                alleles.histogram.add(*size, *count);
                alleles
                    .sample_ids
                    .insert(*size, sample_ids.iter().map(|id| Arc::from(*id)).collect());
            }
            let mut line = String::new();
            alleles.write_outliers_to(&mut line, max_sample_ids);
            line
        };
        assert_eq!(
            outliers(&[(20, 1, &["B"]), (18, 2, &["D", "A"]), (5, 3, &["C"])], 3),
            "20x:B,18x:A,18x:D,5x:C"
        );
        // 3 samples have size 18
        assert_eq!(
            outliers(
                &[(20, 1, &["B"]), (18, 3, &["D", "A", "C"]), (5, 1, &["E"])],
                3
            ),
            "20x:B"
        );
        // Most of the samples with size 18 weren't listed in the TSV they come from
        assert_eq!(
            outliers(&[(20, 1, &["B"]), (18, 90, &["D"]), (5, 1, &["E"])], 3),
            "20x:B"
        );
        // More than 2 are listed after size 18
        assert_eq!(
            outliers(
                &[
                    (20, 2, &["B"]),
                    (18, 1, &["A"]),
                    (17, 1, &["F"]),
                    (5, 1, &["E"])
                ],
                2
            ),
            "20x:B,18x:A,17x:F"
        );
    }

    #[test]
    fn motif_numbers_are_translated_when_compositions_are_merged() {
        let parse = |motifs, pairs| MotifComposition::parse_columns(motifs, pairs, None).unwrap();
        let mut composition = parse("1:CAG:3,2:CAA:1", "[1][1]:3,[1][2]:1");
        composition.merge(parse("1:CAA:4,2:CCG:2", "[1][2]:2,[2][2]:1"));
        let mut columns = String::new();
        composition.write_columns(&mut columns, false);
        assert_eq!(
            columns,
            "\t1:CAA:5,2:CAG:3,3:CCG:2\t[1][3]:2,[2][1]:1,[2][2]:3,[3][3]:1"
        );
    }

    #[test]
    fn consensus_sequences_count_if_there_is_one_per_allele() {
        let add = |alleles: &[u32], sequences: &[&str]| {
            let mut summary = Summary::default();
            let added = summary.add_consensus_sequences(
                alleles,
                sequences.iter().map(|text| text.to_string()).collect(),
            );
            (
                added,
                summary
                    .allele_sequences
                    .into_iter()
                    .map(|(sequence, count)| format!("{sequence}:{count}"))
                    .collect(),
            )
        };
        let expected = |added, sequences: &[&str]| {
            (
                added,
                sequences
                    .iter()
                    .map(|text| text.to_string())
                    .collect::<Vec<_>>(),
            )
        };
        assert_eq!(add(&[2, 2], &["CAG"]), expected(true, &["CAG:2"]));
        assert_eq!(
            add(&[2, 2], &["CAG", "CAA"]),
            expected(true, &["CAA:1", "CAG:1"])
        );
        assert_eq!(add(&[2, 3], &["CAG"]), expected(false, &[]));
        assert_eq!(add(&[2], &["CAG"]), expected(true, &["CAG:1"]));
    }
}
