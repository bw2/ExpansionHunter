//! The totals of each repeat and each sample, and their rows in the QC stats file.

use std::collections::BTreeMap;
use std::sync::Arc;

use serde::Deserialize;

use super::{SampleRow, LOCUS_ROW_START, SAMPLE_ROW_START};
use crate::counts::{format_g8, parse_genotype, push_number, Counts, Histogram};
use crate::json::Header;
use crate::left_out::LeftOut;
use crate::order::{chromosome_name, Key, Table};
use crate::{failed, Error, Result};

/// The sex check leaves out the repeats in these pseudoautosomal regions (GRCh38; 0-based start, end), where both sexes
/// have two copies.
const PSEUDOAUTOSOMAL_REGIONS_OF_X_GRCH38: [(u64, u64); 2] =
    [(10_000, 2_781_479), (155_701_382, 156_030_895)];
const PSEUDOAUTOSOMAL_REGIONS_OF_Y_GRCH38: [(u64, u64); 2] =
    [(10_000, 2_781_479), (56_887_902, 57_217_415)];
// The read-count metrics use the counts in CountsOfSpanningReads, "(size, number of reads), ...". Reads within
// MAX_STUTTER_REPEAT_UNITS of an allele's size count as its stutter, and only calls whose alleles are at most
// MAX_ALLELE_LENGTH_AS_FRACTION_OF_READ_LENGTH of the read length are used. A heterozygous call counts toward the allele
// balance if it has at least MIN_SPANNING_READS_FOR_ALLELE_BALANCE spanning reads at its two allele sizes.
const MAX_STUTTER_REPEAT_UNITS: u32 = 1;
const MAX_ALLELE_LENGTH_AS_FRACTION_OF_READ_LENGTH: f64 = 0.5;
const MIN_SPANNING_READS_FOR_ALLELE_BALANCE: u32 = 10;

/// The fields used of a record under LocusResults.
#[derive(Default, Deserialize)]
#[serde(rename_all = "PascalCase")]
pub struct LocusRecord {
    coverage: Option<f64>,
    read_length: Option<u32>,
    fragment_length: Option<u32>,
    #[serde(default)]
    variants: BTreeMap<String, VariantRecord>,
}

/// The fields used of a record under LocusResults.<locus>.Variants.
#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct VariantRecord {
    variant_type: Option<String>,
    repeat_unit: Option<String>,
    reference_region: Option<String>,
    genotype: Option<String>,
    counts_of_spanning_reads: Option<String>,
}

/// The kinds of chromosomes that the sample metrics tell apart, by name with or without "chr". Others, such as chrM and
/// unplaced or alt contigs (chrUn_*, chr1_*_random, chrX_*_alt), are left out of the autosomal, chrX and chrY totals.
#[derive(Clone, Copy, PartialEq)]
enum ChromosomeKind {
    Autosome,
    X,
    Y,
    Other,
}

impl ChromosomeKind {
    fn of(key: &Key) -> Self {
        Self::new(chromosome_name(&key.reference_region))
    }

    fn new(name: &str) -> Self {
        match name.strip_prefix("chr").unwrap_or(name) {
            "X" => Self::X,
            "Y" => Self::Y,
            number => match number.parse() {
                Ok(1..=22) if !number.starts_with(['0', '+']) => Self::Autosome,
                _ => Self::Other,
            },
        }
    }
}

/// One sample's totals over its repeat records.
pub struct SampleTotals {
    sample_id: Arc<str>,
    sex: String,
    path: String,
    left_out: LeftOut,
    /// Whether the records that the JSON lacks are added from the catalog.
    is_filled_in: bool,
    repeat_records: u32,
    genotyped_repeats: u32,
    // These two leave out a female sample's chrY repeats, and stay 0 if the JSON lacks records
    repeats_counted_in_call_rate: u32,
    genotyped_repeats_counted_in_call_rate: u32,
    called_alleles: u32,
    // The numbers of repeat records with each Coverage (rounded), ReadLength and FragmentLength of their locus
    coverages: Counts<i32>,
    read_lengths: Counts<u32>,
    fragment_lengths: Counts<u32>,
    autosomal_coverages: Counts<i32>,
    // These two are for the repeats outside the pseudoautosomal regions
    chr_x_coverages: Counts<i32>,
    chr_y_coverages: Counts<i32>,
    /// The sum of (allele size - reference size) over the called alleles.
    difference_from_reference_sum: i64,
    autosomal_diploid_genotypes: u32,
    autosomal_heterozygous_genotypes: u32,
    spanning_reads_at_homozygous_calls: u64,
    spanning_reads_disagreeing_with_homozygous_calls: u64,
    /// The sum of the longer allele's share of the spanning reads over the calls counted in the next field.
    longer_allele_read_fraction_sum: f64,
    heterozygous_calls_with_allele_balance: u32,
}

impl SampleTotals {
    pub fn new(header: &Header, path: &str, left_out: LeftOut, is_filled_in: bool) -> Self {
        Self {
            sample_id: header.sample_id.as_str().into(),
            sex: header.sex.clone(),
            path: path.to_string(),
            left_out,
            is_filled_in,
            repeat_records: 0,
            genotyped_repeats: 0,
            repeats_counted_in_call_rate: 0,
            genotyped_repeats_counted_in_call_rate: 0,
            called_alleles: 0,
            coverages: Counts::default(),
            read_lengths: Counts::default(),
            fragment_lengths: Counts::default(),
            autosomal_coverages: Counts::default(),
            chr_x_coverages: Counts::default(),
            chr_y_coverages: Counts::default(),
            difference_from_reference_sum: 0,
            autosomal_diploid_genotypes: 0,
            autosomal_heterozygous_genotypes: 0,
            spanning_reads_at_homozygous_calls: 0,
            spanning_reads_disagreeing_with_homozygous_calls: 0,
            longer_allele_read_fraction_sum: 0.0,
            heterozygous_calls_with_allele_balance: 0,
        }
    }

    /// Adds a locus's repeats to the sample's totals, and returns the sample's contribution to each repeat's totals.
    pub fn add_locus(
        &mut self,
        locus_id: &str,
        mut locus: LocusRecord,
    ) -> Result<Vec<(Key, LocusTotals)>> {
        std::mem::take(&mut locus.variants)
            .into_iter()
            .filter(|(_, variant)| variant.variant_type.as_deref() == Some("Repeat"))
            .map(|(variant_id, variant)| {
                let (Some(motif), Some(reference_region)) = (
                    variant.repeat_unit.filter(|motif| !motif.is_empty()),
                    variant.reference_region,
                ) else {
                    return failed(format!(
                        "{variant_id} in locus {locus_id} has no RepeatUnit or no ReferenceRegion"
                    ));
                };
                let key = Key::new(locus_id.to_string(), variant_id, reference_region, motif)?;
                let alleles = parse_genotype(variant.genotype.as_deref());
                Ok(self.add_repeat(key, &locus, alleles, variant.counts_of_spanning_reads))
            })
            .collect()
    }

    /// Adds a repeat that the JSON lacks, with its alleles, or None if it has no call.
    pub fn add_left_out_repeat(
        &mut self,
        key: Key,
        alleles: Option<Vec<u32>>,
    ) -> (Key, LocusTotals) {
        self.add_repeat(key, &LocusRecord::default(), alleles, None)
    }

    fn add_repeat(
        &mut self,
        key: Key,
        locus: &LocusRecord,
        alleles: Option<Vec<u32>>,
        counts_of_spanning_reads: Option<String>,
    ) -> (Key, LocusTotals) {
        let chromosome = ChromosomeKind::of(&key);
        // A female sample has no chrY, so a missing call there doesn't count against either call rate
        let counts_in_call_rate = u32::from(
            !(self.sex.eq_ignore_ascii_case("female") && chromosome == ChromosomeKind::Y)
                && (self.is_filled_in || !self.left_out.has_analyzed_repeats()),
        );
        let mut totals = LocusTotals {
            sample_count: 1,
            call_rate_sample_count: counts_in_call_rate,
            ..LocusTotals::default()
        };
        self.repeat_records += 1;
        self.repeats_counted_in_call_rate += counts_in_call_rate;
        if let Some(coverage) = locus.coverage {
            // Rounds halves to even, as Python does
            let coverage = coverage.round_ties_even() as i32;
            self.coverages.add(coverage, 1);
            if let Some(coverages) = self.sex_check_coverages(chromosome, key.start, key.end) {
                coverages.add(coverage, 1);
            }
        }
        // ExpansionHunter writes a ReadLength and FragmentLength of 0 at loci without reads
        let read_length = locus.read_length.filter(|&length| length > 0);
        if let Some(length) = read_length {
            self.read_lengths.add(length, 1);
        }
        if let Some(length) = locus.fragment_length.filter(|&length| length > 0) {
            self.fragment_lengths.add(length, 1);
        }
        let Some(alleles) = alleles else {
            return (key, totals);
        };

        totals.genotyped_sample_count = 1;
        totals.call_rate_genotyped_sample_count = counts_in_call_rate;
        self.genotyped_repeats += 1;
        self.genotyped_repeats_counted_in_call_rate += counts_in_call_rate;
        self.called_alleles += alleles.len() as u32;
        let smallest = *alleles.iter().min().expect("a genotype has an allele");
        let largest = *alleles.iter().max().expect("a genotype has an allele");
        if alleles.len() == 2 {
            let is_heterozygous = u32::from(smallest != largest);
            if !self.lacks_reference_calls() {
                totals.diploid_genotyped_sample_count = 1;
                totals.heterozygous_sample_count = is_heterozygous;
            }
            if chromosome == ChromosomeKind::Autosome {
                self.autosomal_diploid_genotypes += 1;
                self.autosomal_heterozygous_genotypes += is_heterozygous;
                if let (Some(read_length), Some(read_counts)) =
                    (read_length, &counts_of_spanning_reads)
                {
                    if f64::from(largest) * key.motif.len() as f64
                        <= MAX_ALLELE_LENGTH_AS_FRACTION_OF_READ_LENGTH * f64::from(read_length)
                    {
                        self.add_spanning_read_counts(
                            smallest,
                            largest,
                            &parse_read_counts(read_counts),
                        );
                    }
                }
            }
        }
        for &allele in &alleles {
            totals.allele_sizes.add(allele, 1);
        }
        let extreme_allele = |size| {
            Some(ExtremeAllele {
                size,
                samples: 1,
                only_sample: Some(self.sample_id.clone()),
            })
        };
        totals.largest_allele = extreme_allele(largest);
        totals.smallest_allele = extreme_allele(smallest);
        self.difference_from_reference_sum += alleles
            .iter()
            .map(|&allele| i64::from(allele) - i64::from(key.reference_size()))
            .sum::<i64>();
        (key, totals)
    }

    /// Whether the JSON lacks reference calls that aren't added from the catalog.
    fn lacks_reference_calls(&self) -> bool {
        self.left_out.reference_calls && !self.is_filled_in
    }

    /// The coverages that a repeat's Coverage counts toward in the sex check: the autosomal, chrX or chrY ones, or None
    /// for a repeat on another contig (such as chrM) or one that overlaps a pseudoautosomal region.
    fn sex_check_coverages(
        &mut self,
        chromosome: ChromosomeKind,
        start: u64,
        end: u64,
    ) -> Option<&mut Counts<i32>> {
        let (coverages, excluded_regions) = match chromosome {
            ChromosomeKind::Autosome => return Some(&mut self.autosomal_coverages),
            ChromosomeKind::X => (
                &mut self.chr_x_coverages,
                PSEUDOAUTOSOMAL_REGIONS_OF_X_GRCH38,
            ),
            ChromosomeKind::Y => (
                &mut self.chr_y_coverages,
                PSEUDOAUTOSOMAL_REGIONS_OF_Y_GRCH38,
            ),
            ChromosomeKind::Other => return None,
        };
        let is_excluded = excluded_regions
            .iter()
            .any(|&(region_start, region_end)| start < region_end && end > region_start);
        (!is_excluded).then_some(coverages)
    }

    /// Adds an autosomal two-allele call's spanning reads to the totals of FractionOfReadsDisagreeingWithHomozygousCalls
    /// (if homozygous) or MeanLongerAlleleReadFractionAtHeterozygousCalls (if heterozygous).
    fn add_spanning_read_counts(
        &mut self,
        shorter: u32,
        longer: u32,
        read_counts: &BTreeMap<u32, u32>,
    ) {
        if shorter == longer {
            for (&size, &count) in read_counts {
                self.spanning_reads_at_homozygous_calls += u64::from(count);
                if size.abs_diff(shorter) > MAX_STUTTER_REPEAT_UNITS {
                    self.spanning_reads_disagreeing_with_homozygous_calls += u64::from(count);
                }
            }
        } else if longer - shorter > MAX_STUTTER_REPEAT_UNITS {
            let reads_of = |size| read_counts.get(size).copied().unwrap_or(0);
            let (shorter_reads, longer_reads) = (reads_of(&shorter), reads_of(&longer));
            if shorter_reads + longer_reads >= MIN_SPANNING_READS_FOR_ALLELE_BALANCE {
                self.longer_allele_read_fraction_sum +=
                    f64::from(longer_reads) / f64::from(shorter_reads + longer_reads);
                self.heterozygous_calls_with_allele_balance += 1;
            }
        }
    }

    /// The row of a sample whose JSON has been read to the end.
    pub fn into_row(self) -> SampleRow {
        let number = |value: Option<f64>| value.map(format_g8).unwrap_or_default();
        let ratio = |numerator: f64, denominator: f64| {
            number((denominator != 0.0).then(|| numerator / denominator))
        };
        // An exome's autosomal median is 0, since most of a catalog's repeats have no reads in it
        let autosomal_median = self
            .autosomal_coverages
            .median()
            .filter(|&median| median != 0.0);
        let coverage_ratio = |coverages: &Counts<i32>| {
            number(
                coverages
                    .median()
                    .and_then(|median| Some(median / autosomal_median?)),
            )
        };
        let unless = |is_unknown: bool, column: String| {
            if is_unknown {
                String::new()
            } else {
                column
            }
        };
        let lacks_reference_calls = self.lacks_reference_calls();
        let columns = [
            self.sample_id.to_string(),
            self.sex,
            self.path,
            self.repeat_records.to_string(),
            self.genotyped_repeats.to_string(),
            ratio(
                self.genotyped_repeats_counted_in_call_rate.into(),
                self.repeats_counted_in_call_rate.into(),
            ),
            self.read_lengths
                .most_common()
                .map(|length| length.to_string())
                .unwrap_or_default(),
            number(self.coverages.median()),
            number(self.fragment_lengths.median()),
            coverage_ratio(&self.chr_x_coverages),
            // Without the missing calls, an XX sample's chrY repeats are just the few that get reads from elsewhere, and
            // without the reference calls, an XY sample's are mostly the ones that can't be called
            unless(
                self.left_out.missing_calls || self.left_out.reference_calls,
                coverage_ratio(&self.chr_y_coverages),
            ),
            unless(
                lacks_reference_calls,
                ratio(
                    self.difference_from_reference_sum as f64,
                    self.called_alleles.into(),
                ),
            ),
            self.autosomal_diploid_genotypes.to_string(),
            unless(
                lacks_reference_calls,
                ratio(
                    self.autosomal_heterozygous_genotypes.into(),
                    self.autosomal_diploid_genotypes.into(),
                ),
            ),
            ratio(
                self.spanning_reads_disagreeing_with_homozygous_calls as f64,
                self.spanning_reads_at_homozygous_calls as f64,
            ),
            ratio(
                self.longer_allele_read_fraction_sum,
                self.heterozygous_calls_with_allele_balance.into(),
            ),
        ];
        (
            columns[0].clone(),
            format!("{SAMPLE_ROW_START}{}", columns.join("\t")),
        )
    }
}

/// Parses the number of reads of each size out of "(10, 12), (14, 8)".
fn parse_read_counts(read_counts: &str) -> BTreeMap<u32, u32> {
    read_counts
        .split('(')
        .filter_map(|entry| {
            let (size, count) = entry.split_once(')')?.0.split_once(", ")?;
            Some((size.parse().ok()?, count.parse().ok()?))
        })
        .collect()
}

/// A repeat's largest or smallest called allele over some samples.
#[derive(Debug, PartialEq)]
struct ExtremeAllele {
    size: u32,
    /// The number of samples with an allele of that size, and the ID of that sample if there is only one.
    samples: u32,
    only_sample: Option<Arc<str>>,
}

impl ExtremeAllele {
    /// Combines the largest alleles (or with `keep_larger` false, the smallest) of the same repeat in two groups of
    /// samples, each None if the group has no call.
    fn combine(first: Option<Self>, second: Option<Self>, keep_larger: bool) -> Option<Self> {
        match (first, second) {
            (Some(first), Some(second)) if first.size == second.size => Some(Self {
                size: first.size,
                samples: first.samples + second.samples,
                only_sample: None,
            }),
            (Some(first), Some(second)) => {
                let keep_first = (first.size > second.size) == keep_larger;
                Some(if keep_first { first } else { second })
            }
            (first, second) => first.or(second),
        }
    }

    fn write_columns(allele: Option<&Self>, line: &mut String) {
        match allele {
            Some(allele) => {
                push_number(line, allele.size);
                line.push('\t');
                push_number(line, allele.samples);
                line.push('\t');
                line.push_str(allele.only_sample.as_deref().unwrap_or_default());
            }
            None => line.push_str("\t0\t"),
        }
    }

    fn parse_columns(columns: &[&str]) -> Option<Option<Self>> {
        let [size, samples, only_sample] = columns else {
            return None;
        };
        if size.is_empty() {
            return Some(None);
        }
        Some(Some(Self {
            size: size.parse().ok()?,
            samples: samples.parse().ok()?,
            only_sample: Some(*only_sample)
                .filter(|id| !id.is_empty())
                .map(Arc::from),
        }))
    }
}

/// Totals for one repeat over some samples: one sample's record, one locus row, or a merge of those.
#[derive(Default)]
pub struct LocusTotals {
    sample_count: u32,
    genotyped_sample_count: u32,
    // The previous two without the female samples at a chrY repeat, and without the samples whose JSON lacks records
    call_rate_sample_count: u32,
    call_rate_genotyped_sample_count: u32,
    allele_sizes: Histogram,
    largest_allele: Option<ExtremeAllele>,
    smallest_allele: Option<ExtremeAllele>,
    /// The samples whose call has two alleles, and of those, the ones whose two alleles differ, without the samples whose
    /// JSON lacks reference calls.
    diploid_genotyped_sample_count: u32,
    heterozygous_sample_count: u32,
}

/// The locus rows of a QC stats file.
pub struct QcTable;

impl Table for QcTable {
    type Record = LocusTotals;
    const ROW_START: &'static str = LOCUS_ROW_START;

    fn merge(&self, record: &mut LocusTotals, other: LocusTotals) {
        record.sample_count += other.sample_count;
        record.genotyped_sample_count += other.genotyped_sample_count;
        record.call_rate_sample_count += other.call_rate_sample_count;
        record.call_rate_genotyped_sample_count += other.call_rate_genotyped_sample_count;
        record.diploid_genotyped_sample_count += other.diploid_genotyped_sample_count;
        record.heterozygous_sample_count += other.heterozygous_sample_count;
        record.allele_sizes.add_all(&other.allele_sizes);
        record.largest_allele =
            ExtremeAllele::combine(record.largest_allele.take(), other.largest_allele, true);
        record.smallest_allele =
            ExtremeAllele::combine(record.smallest_allele.take(), other.smallest_allele, false);
    }

    fn write_row(&self, key: &Key, record: &LocusTotals, line: &mut String) {
        line.push_str(LOCUS_ROW_START);
        key.write_to(line);
        for count in [
            record.sample_count,
            record.genotyped_sample_count,
            record.call_rate_sample_count,
            record.call_rate_genotyped_sample_count,
        ] {
            line.push('\t');
            push_number(line, count);
        }
        line.push('\t');
        record.allele_sizes.write_to(line);
        for allele in [&record.largest_allele, &record.smallest_allele] {
            line.push('\t');
            ExtremeAllele::write_columns(allele.as_ref(), line);
        }
        for count in [
            record.diploid_genotyped_sample_count,
            record.heterozygous_sample_count,
        ] {
            line.push('\t');
            push_number(line, count);
        }
    }

    fn parse_row(&self, line: &str) -> Result<(Key, LocusTotals)> {
        parse_locus_row(line)
            .unwrap_or_else(|| failed(format!("can't parse this locus row: {line}")))
    }
}

/// Returns None if a column is missing or isn't in the format that [`QcTable::write_row`] writes.
fn parse_locus_row(line: &str) -> Option<std::result::Result<(Key, LocusTotals), Error>> {
    let columns: Vec<&str> = line.strip_prefix(LOCUS_ROW_START)?.split('\t').collect();
    let [locus_id, variant_id, reference_region, motif] =
        columns.first_chunk::<4>()?.map(String::from);
    let number = |index: usize| columns.get(index)?.parse().ok();
    let totals = LocusTotals {
        sample_count: number(4)?,
        genotyped_sample_count: number(5)?,
        call_rate_sample_count: number(6)?,
        call_rate_genotyped_sample_count: number(7)?,
        allele_sizes: Histogram::parse(columns.get(8)?)?,
        largest_allele: ExtremeAllele::parse_columns(columns.get(9..12)?)?,
        smallest_allele: ExtremeAllele::parse_columns(columns.get(12..15)?)?,
        diploid_genotyped_sample_count: number(15)?,
        heterozygous_sample_count: number(16)?,
    };
    Some(Key::new(locus_id, variant_id, reference_region, motif).map(|key| (key, totals)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extreme_alleles_are_combined() {
        let allele = |size, samples, only_sample: Option<&str>| {
            Some(ExtremeAllele {
                size,
                samples,
                only_sample: only_sample.map(Arc::from),
            })
        };
        let combine = ExtremeAllele::combine;
        assert_eq!(combine(None, None, true), None);
        assert_eq!(
            combine(allele(5, 1, Some("A")), None, true),
            allele(5, 1, Some("A"))
        );
        assert_eq!(
            combine(None, allele(5, 1, Some("A")), false),
            allele(5, 1, Some("A"))
        );
        assert_eq!(
            combine(allele(5, 1, Some("A")), allele(5, 2, None), true),
            allele(5, 3, None)
        );
        assert_eq!(
            combine(allele(5, 1, Some("A")), allele(7, 2, None), true),
            allele(7, 2, None)
        );
        assert_eq!(
            combine(allele(5, 1, Some("A")), allele(7, 2, None), false),
            allele(5, 1, Some("A"))
        );
    }

    #[test]
    fn locus_rows_parse_back() {
        for row in [
            "L\tL1\tL1\tchr1:100-130\tCAG\t4\t3\t4\t3\t10x:5,20x:1\t20\t1\tD\t10\t3\t\t3\t1",
            "L\tL2\tL2_a\tchrY:5-9\tGC\t2\t0\t1\t0\t\t\t0\t\t\t0\t\t0\t0",
        ] {
            let (key, totals) = QcTable.parse_row(row).unwrap();
            let mut line = String::new();
            QcTable.write_row(&key, &totals, &mut line);
            assert_eq!(line, row);
            assert!(QcTable.parse_row(row.rsplit_once('\t').unwrap().0).is_err());
        }
    }

    #[test]
    fn read_counts() {
        assert_eq!(
            parse_read_counts("(10, 12), (14, 8)"),
            BTreeMap::from([(10, 12), (14, 8)])
        );
        assert!(parse_read_counts("()").is_empty());
        assert!(parse_read_counts("").is_empty());
    }

    #[test]
    fn only_chr1_to_chr22_are_autosomes() {
        for name in ["chr1", "22", "chr10"] {
            assert!(
                ChromosomeKind::new(name) == ChromosomeKind::Autosome,
                "{name}"
            );
        }
        for name in [
            "chr0",
            "chr23",
            "chrM",
            "chr1_KI270706v1_random",
            "chr01",
            "",
        ] {
            assert!(ChromosomeKind::new(name) == ChromosomeKind::Other, "{name}");
        }
    }
}
