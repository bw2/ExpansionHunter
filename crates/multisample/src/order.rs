//! Putting the repeats of each input into genomic order.

use std::collections::{BTreeMap, VecDeque};
use std::fs::{self, File};
use std::hash::{DefaultHasher, Hash, Hasher};
use std::io::{BufWriter, Write};

use crate::counts::{count_with_noun, push_joined, with_commas};
use crate::files::{GzipWriter, Lines, TemporaryDirectory, TEMPORARY_FILE_COMPRESSION_LEVEL};
use crate::json::Header;
use crate::{failed, failed_at, Result};

/// How far (in bp) a repeat may come after repeats that start later on the same chromosome. ExpansionHunter's
/// optimized-streaming mode writes a locus once the reads have passed it, so a locus can come up to about a flank length
/// (1,000 bp) after loci that start later; on a full TRExplorer v2.1 catalog the largest such distance is 955 bp. The
/// buffer holds every repeat in the window, so this is about 10x the largest distance seen and no more.
const REORDER_WINDOW_BP: u64 = 10_000;

/// Sorts chromosomes as 1-22, X, Y, M, then the others by name, with or without "chr".
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Chromosome {
    Numbered(u64),
    X,
    Y,
    M,
    Mt,
    Other(String),
}

impl Chromosome {
    fn new(name: &str) -> Self {
        let has_prefix = name
            .get(..3)
            .is_some_and(|prefix| prefix.eq_ignore_ascii_case("chr"));
        let name = if has_prefix { &name[3..] } else { name };
        if let Some(number) = name.parse().ok().filter(|_| !name.starts_with('+')) {
            return Self::Numbered(number);
        }
        match name.to_ascii_uppercase().as_str() {
            "X" => Self::X,
            "Y" => Self::Y,
            "M" => Self::M,
            "MT" => Self::Mt,
            _ => Self::Other(name.to_string()),
        }
    }

    /// The chromosome's place in the standard order (chr1 to chr22, chrX, chrY, chrM), or None if it isn't in it.
    fn standard_position(&self) -> Option<u64> {
        match self {
            Self::Numbered(number @ 1..=22) => Some(*number),
            Self::X => Some(23),
            Self::Y => Some(24),
            Self::M => Some(25),
            _ => None,
        }
    }
}

/// Identifies a repeat and its definition, and sorts repeats by position. If the inputs were made with different catalogs,
/// a repeat has a key, and so a row, for each ReferenceRegion and motif that they define it with.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Key {
    pub chromosome: Chromosome,
    pub start: u64,
    pub end: u64,
    pub locus_id: String,
    pub variant_id: String,
    pub reference_region: String,
    pub motif: String,
}

impl Key {
    pub fn new(
        locus_id: String,
        variant_id: String,
        reference_region: String,
        motif: String,
    ) -> Result<Self> {
        let Some((name, start, end)) = parse_region(&reference_region) else {
            return failed(format!("{variant_id} in locus {locus_id} has an invalid ReferenceRegion: {reference_region}"));
        };
        Ok(Self {
            chromosome: Chromosome::new(name),
            start,
            end,
            locus_id,
            variant_id,
            reference_region,
            motif,
        })
    }

    /// The allele size of the repeat's reference sequence, the way ExpansionHunter's VCF REF computes it.
    pub fn reference_size(&self) -> u32 {
        (self.end.saturating_sub(self.start) / self.motif.len() as u64) as u32
    }

    /// Whether ExpansionHunter genotypes the repeat with one allele in a sample of this sex, if the repeat isn't in a
    /// pseudoautosomal region.
    pub fn has_one_allele(&self, sex: &str) -> bool {
        match chromosome_name(&self.reference_region) {
            "chrY" | "Y" => true,
            "chrX" | "X" => sex.eq_ignore_ascii_case("male"),
            _ => false,
        }
    }

    /// Appends the LocusId, VariantId, ReferenceRegion and Motif columns.
    pub fn write_to(&self, line: &mut String) {
        push_joined(
            line,
            "\t",
            [
                &self.locus_id,
                &self.variant_id,
                &self.reference_region,
                &self.motif,
            ],
            |line, text| line.push_str(text),
        );
    }
}

/// Counts the repeats whose definitions differ between inputs.
#[allow(clippy::disallowed_types)] // the sets are never iterated over
#[derive(Default)]
pub struct DefinitionCounter {
    /// Hashes of the LocusId and VariantId of every row, which take less memory than the IDs, and of the repeats with
    /// more than one row.
    repeats: std::collections::HashSet<u64>,
    repeats_with_several_rows: std::collections::HashSet<u64>,
    example: Option<String>,
}

impl DefinitionCounter {
    pub fn add_row(&mut self, key: &Key) {
        let mut hasher = DefaultHasher::new();
        (&key.locus_id, &key.variant_id).hash(&mut hasher);
        let hash = hasher.finish();
        if !self.repeats.insert(hash) {
            self.repeats_with_several_rows.insert(hash);
            self.example.get_or_insert_with(|| key.variant_id.clone());
        }
    }

    /// Prints a warning if a repeat has more than one definition.
    pub fn warn(&self) {
        if let Some(example) = &self.example {
            println!(
                "WARNING: the inputs were made with different catalogs: {} (e.g. {example}) with more than one \
                 definition (ReferenceRegion and Motif). Each definition has its own row, which counts only the samples \
                 genotyped with it.",
                count_with_noun(self.repeats_with_several_rows.len(), "repeat")
            );
        }
    }
}

pub fn parse_region(reference_region: &str) -> Option<(&str, u64, u64)> {
    let (name, interval) = reference_region.rsplit_once(':')?;
    let (start, end) = interval.split_once('-')?;
    Some((name, start.parse().ok()?, end.parse().ok()?))
}

/// Returns the chromosome name of a region such as "chr1:100-130".
pub fn chromosome_name(reference_region: &str) -> &str {
    reference_region
        .rsplit_once(':')
        .map_or(reference_region, |(name, _)| name)
}

/// What a tool does with the records it merges, each of which holds one repeat's totals over some samples.
pub trait Table: Sync {
    type Record: Send;
    /// What each row starts with, before the columns of its key ([`Key::write_to`]).
    const ROW_START: &'static str;

    /// Adds another record with the same key to a record.
    fn merge(&self, record: &mut Self::Record, other: Self::Record);

    /// Appends the record's row, without a line ending.
    fn write_row(&self, key: &Key, record: &Self::Record, line: &mut String);

    /// Parses a row written by [`Table::write_row`].
    fn parse_row(&self, line: &str) -> Result<(Key, Self::Record)>;
}

/// The repeats of an input: their keys and records, in genomic order.
pub type Repeats<'a, R> = Box<dyn Iterator<Item = Result<(Key, R)>> + 'a>;

/// Puts the repeats of a JSON, which come in file order, into genomic order.
pub fn in_genomic_order<'a, T: Table>(
    table: &'a T,
    repeats: impl Iterator<Item = Result<(Key, T::Record)>> + 'a,
    header: &Header,
    input_path: &'a str,
    temp_dir: &'a TemporaryDirectory,
) -> Result<Repeats<'a, T::Record>> {
    Ok(if header.loci_sorted_by_locus_id {
        Box::new(sort_repeats(table, repeats, input_path, temp_dir, None)?)
    } else {
        Box::new(InGenomicOrder::new(table, repeats, input_path, temp_dir))
    })
}

/// Puts the repeats of an optimized-streaming JSON back into genomic order.
///
/// ExpansionHunter's optimized-streaming mode writes the chromosomes in the order of the BAM or CRAM header, and each
/// chromosome's repeats nearly in genomic order. While each chromosome is followed by the next one in the standard order,
/// the repeats are put in order through a buffer that holds the ones of the last [`REORDER_WINDOW_BP`]. At the first
/// chromosome that isn't (such as chr10 after chr1, in a header sorted by name, or after a chromosome that the catalog
/// doesn't have), the rest is sorted with [`sort_repeats`].
struct InGenomicOrder<'a, T: Table, I> {
    table: &'a T,
    /// None once the rest has been sorted, so that the input is closed.
    repeats: Option<I>,
    input_path: &'a str,
    temp_dir: &'a TemporaryDirectory,
    buffer: VecDeque<(Key, T::Record)>,
    chromosome: Option<Chromosome>,
    largest_start: u64,
    last_key: Option<Key>,
    /// Set once the current chromosome has been read to its end; the next chromosome's first repeat waits here.
    chromosome_is_done: bool,
    next_chromosome: Option<(Key, T::Record)>,
    rest: Option<SortedRows<'a, T>>,
}

impl<'a, T: Table, I: Iterator<Item = Result<(Key, T::Record)>>> InGenomicOrder<'a, T, I> {
    fn new(
        table: &'a T,
        repeats: I,
        input_path: &'a str,
        temp_dir: &'a TemporaryDirectory,
    ) -> Self {
        Self {
            table,
            repeats: Some(repeats),
            input_path,
            temp_dir,
            buffer: VecDeque::new(),
            chromosome: None,
            largest_start: 0,
            last_key: None,
            chromosome_is_done: false,
            next_chromosome: None,
            rest: None,
        }
    }

    fn next_repeat(&mut self) -> Result<Option<(Key, T::Record)>> {
        loop {
            if let Some((key, _)) = self.buffer.front() {
                if self.chromosome_is_done || key.start + REORDER_WINDOW_BP < self.largest_start {
                    let last_key = self.last_key.get_or_insert_with(|| key.clone());
                    // reuses the memory of the previous key's strings
                    last_key.chromosome.clone_from(&key.chromosome);
                    (last_key.start, last_key.end) = (key.start, key.end);
                    last_key.locus_id.clone_from(&key.locus_id);
                    last_key.variant_id.clone_from(&key.variant_id);
                    last_key.reference_region.clone_from(&key.reference_region);
                    last_key.motif.clone_from(&key.motif);
                    return Ok(self.buffer.pop_front());
                }
            } else if self.chromosome_is_done {
                let Some((key, record)) = self.next_chromosome.take() else {
                    return self.rest.as_mut().and_then(Iterator::next).transpose();
                };
                let previous = self
                    .chromosome
                    .as_ref()
                    .map_or(Some(0), Chromosome::standard_position);
                if previous.is_some_and(|previous| {
                    key.chromosome.standard_position() == Some(previous + 1)
                }) {
                    self.chromosome = Some(key.chromosome.clone());
                    self.chromosome_is_done = false;
                    self.largest_start = key.start;
                    self.buffer.push_back((key, record));
                } else {
                    self.rest = Some(sort_repeats(
                        self.table,
                        std::iter::once(Ok((key, record)))
                            .chain(self.repeats.take().into_iter().flatten()),
                        self.input_path,
                        self.temp_dir,
                        self.last_key.as_ref(),
                    )?);
                }
                continue;
            }
            match self.repeats.as_mut().and_then(Iterator::next).transpose()? {
                None => self.chromosome_is_done = true,
                Some((key, record)) if self.chromosome.as_ref() != Some(&key.chromosome) => {
                    self.next_chromosome = Some((key, record));
                    self.chromosome_is_done = true;
                }
                Some((key, record)) => {
                    if self
                        .last_key
                        .as_ref()
                        .is_some_and(|last_key| key < *last_key)
                    {
                        return failed(format!(
                            "{} lists {} ({}) more than {} bp after repeats that start later, which \
                             optimized-streaming output isn't expected to do.",
                            self.input_path,
                            key.variant_id,
                            key.reference_region,
                            with_commas(REORDER_WINDOW_BP)
                        ));
                    }
                    self.largest_start = self.largest_start.max(key.start);
                    let index = self
                        .buffer
                        .iter()
                        .rposition(|(other, _)| *other <= key)
                        .map_or(0, |index| index + 1);
                    self.buffer.insert(index, (key, record));
                }
            }
        }
    }
}

impl<T: Table, I: Iterator<Item = Result<(Key, T::Record)>>> Iterator for InGenomicOrder<'_, T, I> {
    type Item = Result<(Key, T::Record)>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_repeat().transpose()
    }
}

/// Sorts repeats that come in any order, such as those of a seeking mode JSON (sorted by LocusId): their
/// rows are written to a temporary file per chromosome, then each chromosome's rows are sorted in memory and appended to
/// one temporary file, and that file is read back a row at a time. All of that but the reading is done on return, so a
/// merge of many inputs sorted this way holds one chromosome of one input at a time, not one per input.
///
/// `last_key` is the key of the last repeat already returned from the same input, which the others must come after.
fn sort_repeats<'a, T: Table>(
    table: &'a T,
    repeats: impl Iterator<Item = Result<(Key, T::Record)>>,
    input_path: &str,
    temp_dir: &TemporaryDirectory,
    last_key: Option<&Key>,
) -> Result<SortedRows<'a, T>> {
    let mut files = BTreeMap::new();
    let mut line = String::new();
    for repeat in repeats {
        let (key, record) = repeat?;
        line.clear();
        table.write_row(&key, &record, &mut line);
        line.push('\n');
        if !files.contains_key(&key.chromosome) {
            let path = temp_dir.new_path(".chromosome.tsv");
            let file = File::create(&path).map_err(failed_at(path.display()))?;
            files.insert(key.chromosome.clone(), (path, BufWriter::new(file)));
        }
        let (path, file) = files
            .get_mut(&key.chromosome)
            .expect("it was just inserted if it was missing");
        file.write_all(line.as_bytes())
            .map_err(failed_at(path.display()))?;
    }

    let sorted_path = temp_dir.new_path(".sorted.tsv.gz");
    let mut sorted_file = GzipWriter::create(&sorted_path, TEMPORARY_FILE_COMPRESSION_LEVEL)?;
    let mut is_first_row = true;
    for (path, mut file) in files.into_values() {
        file.flush().map_err(failed_at(path.display()))?;
        drop(file);
        let text = fs::read_to_string(&path).map_err(failed_at(path.display()))?;
        fs::remove_file(&path).map_err(failed_at(path.display()))?;
        let mut rows = text
            .split_inclusive('\n')
            .map(|row| (sort_key_within_chromosome(&row[T::ROW_START.len()..]), row))
            .collect::<Vec<_>>();
        rows.sort();
        for (_, row) in rows {
            if std::mem::take(&mut is_first_row) {
                let (key, _) = table.parse_row(row.trim_end_matches('\n'))?;
                if last_key.is_some_and(|last_key| key < *last_key) {
                    return failed(format!(
                        "{input_path} lists the repeats of {} in more than one place",
                        chromosome_name(&key.reference_region)
                    ));
                }
            }
            sorted_file.write(row)?;
        }
    }
    sorted_file.finish()?;
    SortedRows::open(table, &sorted_path)
}

/// The parts of the key of a row that starts with the columns of [`Key::write_to`], other than its chromosome, in the
/// order in which they sort keys.
pub fn sort_key_within_chromosome(row: &str) -> (u64, u64, [&str; 4]) {
    let mut columns = row.split('\t');
    let ids_region_and_motif: [&str; 4] =
        std::array::from_fn(|_| columns.next().expect("every row has these columns"));
    let (_, start, end) =
        parse_region(ids_region_and_motif[2]).expect("the row was written for a valid region");
    (start, end, ids_region_and_motif)
}

/// Reads back a temporary file of rows.
pub struct SortedRows<'a, T> {
    table: &'a T,
    lines: Lines,
}

impl<'a, T: Table> SortedRows<'a, T> {
    /// Opens the file and removes its name, so that its space is freed once it is closed.
    pub fn open(table: &'a T, path: &std::path::Path) -> Result<Self> {
        let lines = Lines::open(&path.to_string_lossy())?;
        fs::remove_file(path).map_err(failed_at(path.display()))?;
        Ok(Self { table, lines })
    }
}

impl<T: Table> Iterator for SortedRows<'_, T> {
    type Item = Result<(Key, T::Record)>;

    fn next(&mut self) -> Option<Self::Item> {
        self.lines
            .next_line()
            .transpose()
            .map(|line| self.table.parse_row(line?))
    }
}

/// Passes on the repeats of the file at `path`, and returns an error if they aren't sorted.
pub fn checking_that_keys_increase<'a, R: 'a>(
    repeats: impl Iterator<Item = Result<(Key, R)>> + 'a,
    path: &'a str,
) -> impl Iterator<Item = Result<(Key, R)>> + 'a {
    let mut previous: Option<Key> = None;
    repeats.map(move |repeat| {
        let (key, record) = repeat?;
        if let Some(previous) = previous.as_ref().filter(|&previous| key <= *previous) {
            return failed(format!(
                "{path} is not sorted: {} {} comes after {} {}",
                key.locus_id, key.variant_id, previous.locus_id, previous.variant_id
            ));
        }
        previous = Some(key.clone());
        Ok((key, record))
    })
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A table whose records are lists of numbers.
    pub struct Numbers;

    impl Table for Numbers {
        type Record = Vec<u32>;
        const ROW_START: &'static str = "R\t";

        fn merge(&self, record: &mut Vec<u32>, other: Vec<u32>) {
            record.extend(other);
        }

        fn write_row(&self, key: &Key, record: &Vec<u32>, line: &mut String) {
            line.push_str(Self::ROW_START);
            key.write_to(line);
            let numbers: Vec<String> = record.iter().map(u32::to_string).collect();
            line.push_str(&format!("\t{}", numbers.join(",")));
        }

        fn parse_row(&self, line: &str) -> Result<(Key, Vec<u32>)> {
            let columns: Vec<&str> = line.split('\t').collect();
            let numbers = columns[5]
                .split(',')
                .map(|number| number.parse().unwrap())
                .collect();
            Ok(repeat(columns[1], columns[3], numbers))
        }
    }

    pub fn key(id: &str, region: &str, motif: &str) -> Key {
        Key::new(id.into(), id.into(), region.into(), motif.into()).unwrap()
    }

    pub fn repeat(id: &str, region: &str, numbers: Vec<u32>) -> (Key, Vec<u32>) {
        (key(id, region, "CAG"), numbers)
    }

    pub fn temporary_directory(name: &str) -> TemporaryDirectory {
        TemporaryDirectory::next_to(
            &std::env::temp_dir()
                .join(format!("multisample_{name}"))
                .to_string_lossy(),
        )
        .unwrap()
    }

    /// Returns the regions in the order in which [`InGenomicOrder`] returns them.
    fn in_order(name: &str, regions: &[&str]) -> Result<Vec<String>> {
        let temp_dir = temporary_directory(name);
        let repeats = regions
            .iter()
            .map(|region| Ok(repeat(region, region, vec![1])));
        let ordered = InGenomicOrder::new(&Numbers, repeats, "input.json", &temp_dir)
            .map(|repeat| repeat.map(|(key, _)| key.reference_region))
            .collect();
        ordered
    }

    #[test]
    fn chromosomes_sort_naturally() {
        let names = [
            "chr1",
            "chr2",
            "10",
            "chr22",
            "chrX",
            "Y",
            "chrM",
            "MT",
            "GL000194.1",
            "chrUn_1",
        ];
        let chromosomes: Vec<Chromosome> = names.iter().map(|name| Chromosome::new(name)).collect();
        assert!(chromosomes.is_sorted(), "{chromosomes:?}");
        assert_eq!(Chromosome::new("chr7"), Chromosome::new("7"));
    }

    #[test]
    fn repeats_slightly_out_of_order_are_put_in_order() {
        assert_eq!(
            in_order(
                "slightly",
                &[
                    "chr1:900-910",
                    "chr1:100-130",
                    "chr1:100-120",
                    "chr1:50000-50010",
                    "chr2:5-9"
                ]
            )
            .unwrap(),
            [
                "chr1:100-120",
                "chr1:100-130",
                "chr1:900-910",
                "chr1:50000-50010",
                "chr2:5-9"
            ]
        );
    }

    #[test]
    fn chromosomes_out_of_the_standard_order_are_sorted() {
        assert_eq!(
            in_order(
                "by_name",
                &[
                    "chr1:100-130",
                    "chr10:7-9",
                    "chr10:5-9",
                    "chr2:5-9",
                    "chrX:1-2",
                    "chrM:3-4"
                ]
            )
            .unwrap(),
            [
                "chr1:100-130",
                "chr2:5-9",
                "chr10:5-9",
                "chr10:7-9",
                "chrX:1-2",
                "chrM:3-4"
            ]
        );
        assert_eq!(
            in_order("without_chr1", &["chr3:7-9", "chr2:5-9"]).unwrap(),
            ["chr2:5-9", "chr3:7-9"]
        );
        assert!(in_order("empty", &[]).unwrap().is_empty());
    }

    #[test]
    fn repeats_far_out_of_order_are_an_error() {
        let message = in_order(
            "far",
            &["chr1:20000-20010", "chr1:50000-50010", "chr1:100-130"],
        )
        .unwrap_err()
        .to_string();
        assert!(
            message
                .contains("input.json lists chr1:100-130 (chr1:100-130) more than 10,000 bp after"),
            "{message}"
        );
        let message = in_order("split", &["chr1:100-130", "chr2:5-9", "chr1:900-910"])
            .unwrap_err()
            .to_string();
        assert_eq!(
            message,
            "input.json lists the repeats of chr1 in more than one place"
        );
    }

    #[test]
    fn rows_sort_like_their_keys() {
        let mut keys = [
            key("B", "chr1:100-130", "CAG"),
            key("A", "chr1:100-130", "CAG"),
            key("A", "1:100-130", "GCA"),
            key("A", "chr1:100-130", "AGC"),
            key("A", "chr1:100-120", "CAG"),
            key("A", "chr1:20-130", "CAG"),
        ];
        keys.sort();
        let rows = keys.map(|key| {
            let mut row = String::new();
            key.write_to(&mut row);
            row + "\tother\n"
        });
        assert!(rows.is_sorted_by_key(|row| sort_key_within_chromosome(row)));
    }

    #[test]
    fn repeats_with_several_definitions_are_counted_once() {
        let mut counter = DefinitionCounter::default();
        for key in [
            key("A", "chr1:100-130", "CAG"),
            key("B", "chr1:100-130", "CAG"),
            key("A", "chr1:100-130", "GCA"),
            key("A", "chr2:5-9", "CAG"),
        ] {
            counter.add_row(&key);
        }
        assert_eq!(counter.repeats_with_several_rows.len(), 1);
        assert_eq!(counter.example.as_deref(), Some("A"));
    }

    #[test]
    fn unsorted_files_are_an_error() {
        let check = |regions: &[&str]| {
            let repeats = regions
                .iter()
                .map(|region| Ok(repeat(region, region, vec![1])));
            checking_that_keys_increase(repeats, "batch.tsv")
                .try_for_each(|repeat| repeat.map(drop))
        };
        assert!(check(&["chr1:5-9", "chr1:7-9", "chr2:1-2"]).is_ok());
        let message = check(&["chr1:7-9", "chr1:5-9"]).unwrap_err().to_string();
        assert_eq!(
            message,
            "batch.tsv is not sorted: chr1:5-9 chr1:5-9 comes after chr1:7-9 chr1:7-9"
        );
        assert!(check(&["chr1:7-9", "chr1:7-9"]).is_err());
    }
}
