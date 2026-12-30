//! The repeat records that some ExpansionHunter options leave out of its JSON output, and adding them back from the
//! catalog.

use std::collections::{BTreeMap, BTreeSet};

use serde::Deserialize;

use crate::counts::count_with_noun;
use crate::json::{elements_of_list, has_option, option_value, Header, Loci};
use crate::order::{
    chromosome_name, parse_region, sort_key_within_chromosome, Chromosome, Key, Repeats,
};
use crate::{failed, Result};

const SKIP_HOM_REF: &str = "--skip-hom-ref";
const SKIP_MISSING_GENOTYPES: &str = "--skip-missing-genotypes";
const ONLY_QUICK: &str = "--genotyping-approach only-quick";
/// ExpansionHunter's options for analyzing part of the catalog.
const SUBSET_OPTIONS: [&str; 4] = ["--locus", "--region", "--start-with", "--n-loci"];
const SHORT_SUBSET_OPTIONS: [&str; 4] = ["-l", "-L", "-s", "-n"];
/// The option for how many read lengths wide a locus can be (0: no limit), and its default.
const MAX_LOCUS_WIDTH: &str = "--max-locus-width-in-read-lengths";
const DEFAULT_MAX_LOCUS_WIDTH: f64 = 2.0;
/// The LocusSkippedReason of a locus that only the quick genotyper was tried at, and that it couldn't resolve.
const ONLY_QUICK_REASON: &str = "only_quick";
/// The symbols that a LocusStructure can have: IUPAC codes, which have to be in upper case, and the ones around them.
const LOCUS_STRUCTURE_SYMBOLS: &str = "ACGTBDHKMNSRVWY()*+?|";
pub const PASS_THE_CATALOG: &str =
    "To add them, pass the catalog that ExpansionHunter was run with as --catalog";

/// What a JSON lacks because of the options that ExpansionHunter was run with.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LeftOut {
    /// The loci whose repeats all have reference calls (--skip-hom-ref).
    pub reference_calls: bool,
    /// The loci whose repeats all lack a call (--skip-missing-genotypes).
    pub missing_calls: bool,
    /// The loci that the quick genotyper can't resolve, which are written without their repeats
    /// (--genotyping-approach only-quick).
    pub unresolved_loci: bool,
    /// The loci that weren't analyzed ([`SUBSET_OPTIONS`]).
    is_subset: bool,
}

impl LeftOut {
    pub fn new(command_line: &str) -> Self {
        Self {
            reference_calls: has_option(command_line, SKIP_HOM_REF),
            missing_calls: has_option(command_line, SKIP_MISSING_GENOTYPES),
            unresolved_loci: has_option(command_line, ONLY_QUICK),
            is_subset: SUBSET_OPTIONS
                .iter()
                .any(|option| has_option(command_line, option))
                || command_line.split_whitespace().any(|word| {
                    SHORT_SUBSET_OPTIONS
                        .iter()
                        .any(|option| word.starts_with(option))
                }),
        }
    }

    /// Whether repeats that were analyzed have no record.
    pub fn has_analyzed_repeats(self) -> bool {
        self.reference_calls || self.missing_calls || self.unresolved_loci
    }

    /// Whether a catalog repeat without a record is known to have been left out, and which kind of record it had.
    pub fn can_be_filled_in(self) -> bool {
        !self.is_subset && self.reference_calls != (self.missing_calls || self.unresolved_loci)
    }

    /// The options that leave out analyzed repeats, of the ones used.
    pub fn options(self) -> impl Iterator<Item = &'static str> {
        [
            (self.reference_calls, SKIP_HOM_REF),
            (self.missing_calls, SKIP_MISSING_GENOTYPES),
            (self.unresolved_loci, ONLY_QUICK),
        ]
        .into_iter()
        .filter_map(|(is_used, option)| is_used.then_some(option))
    }
}

/// Describes samples whose JSONs lack repeat records, such as "2 samples run with ExpansionHunter's --skip-hom-ref".
/// `samples` has a sample once for each of its JSONs.
pub fn describe(samples: &[(&str, LeftOut)]) -> String {
    let options: BTreeSet<&str> = samples
        .iter()
        .flat_map(|(_, left_out)| left_out.options())
        .collect();
    let sample_ids: BTreeSet<&str> = samples.iter().map(|(sample_id, _)| *sample_id).collect();
    format!(
        "{} run with ExpansionHunter's {}",
        count_with_noun(sample_ids.len(), "sample"),
        Vec::from_iter(options).join(" or ")
    )
}

/// Returns warnings about the samples whose JSONs lack repeat records that aren't added from a catalog. `samples` are the
/// SampleIds of the JSONs that lack any, `catalog_advice` says how to add the records ([`PASS_THE_CATALOG`]), or is None if
/// a catalog is given, and `effect` says what the lack of them does to the output, up to the samples' description.
pub fn warnings(
    samples: Vec<(&str, LeftOut)>,
    catalog_advice: Option<&str>,
    effect: &str,
) -> Vec<String> {
    let (fillable, others): (Vec<_>, Vec<_>) = samples
        .into_iter()
        .partition(|(_, left_out)| left_out.can_be_filled_in());
    let warning = |samples: Vec<(&str, LeftOut)>, advice: &str| {
        let (sample_id, _) = samples.iter().min_by_key(|(sample_id, _)| *sample_id)?;
        Some(format!(
            "{effect} {}, which leaves repeat records out (e.g. {sample_id}). {advice}.",
            describe(&samples)
        ))
    };
    [
        catalog_advice.and_then(|advice| warning(fillable, advice)),
        warning(
            others,
            "--catalog can't add the records, since the samples were run with --skip-hom-ref and an option that leaves \
             out other records, or on part of the catalog (with --locus, --region, --start-with or --n-loci)",
        ),
    ]
    .into_iter()
    .flatten()
    .collect()
}

/// The fields used of a locus in a JSON.
#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct JsonLocus {
    #[serde(default)]
    variants: BTreeMap<String, JsonVariant>,
    locus_skipped_reason: Option<String>,
}

#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct JsonVariant {
    reference_region: Option<String>,
}

impl JsonLocus {
    /// Whether its chromosome name has the "chr" prefix, or None if it doesn't tell how the others are named.
    fn has_chr_prefix(&self) -> Option<bool> {
        self.variants
            .values()
            .find_map(|variant| has_chr_prefix(variant.reference_region.as_deref()?))
    }

    /// Whether ExpansionHunter wrote the locus without its repeats for another reason than --genotyping-approach
    /// only-quick.
    fn has_failed(&self) -> bool {
        self.variants.is_empty() && self.locus_skipped_reason.as_deref() != Some(ONLY_QUICK_REASON)
    }
}

/// Works out the calls of the repeats that a JSON lacks.
struct LeftOutCalls<'a> {
    header: &'a Header,
    /// Whether they are reference calls ([`SKIP_HOM_REF`]).
    are_reference_calls: bool,
    /// The value of [`MAX_LOCUS_WIDTH`].
    max_locus_width_in_read_lengths: f64,
    /// Whether the JSON's chromosome names have the "chr" prefix, or None if it has no repeats to tell by.
    has_chr_prefix: Option<bool>,
    /// The loci that the JSON says ExpansionHunter couldn't genotype, as when the reference has Ns in their flanks.
    failed_locus_ids: BTreeSet<String>,
}

impl<'a> LeftOutCalls<'a> {
    /// Reads all of a JSON's loci.
    fn read(path: &str, header: &'a Header) -> Result<Self> {
        let mut has_chr_prefix = None;
        let mut failed_locus_ids = BTreeSet::new();
        let mut loci = Loci::<JsonLocus>::open(path)?;
        while let Some((locus_id, locus)) = loci.next_locus()? {
            has_chr_prefix = has_chr_prefix.or_else(|| locus.has_chr_prefix());
            if locus.has_failed() {
                failed_locus_ids.insert(locus_id);
            }
        }
        let max_locus_width_in_read_lengths = option_value(&header.command_line, MAX_LOCUS_WIDTH)
            .and_then(|value| value.parse().ok())
            .unwrap_or(DEFAULT_MAX_LOCUS_WIDTH);
        Ok(Self {
            header,
            are_reference_calls: has_option(&header.command_line, SKIP_HOM_REF),
            max_locus_width_in_read_lengths,
            has_chr_prefix,
            failed_locus_ids,
        })
    }

    /// The alleles of a repeat without a record in the JSON: a reference call if --skip-hom-ref left it out, or else none.
    /// Returns None if no option left it out: ExpansionHunter couldn't genotype it, or the locus is too large for the
    /// sample's reads. The loci that it skips without writing anything to the JSON can't be told apart from the left
    /// out ones: with --skip-missing-genotypes, those that it can't genotype, on contigs that the reads file lacks or
    /// too close to a contig's end.
    fn alleles_of(&self, repeat: &CatalogRepeat) -> Option<Option<Vec<u32>>> {
        let read_length = self.header.read_length;
        let max_width = self.max_locus_width_in_read_lengths * f64::from(read_length);
        let is_too_large = 2 * repeat.longest_motif_length > u64::from(read_length)
            || (max_width > 0.0 && repeat.locus_width as f64 > max_width);
        if is_too_large || self.failed_locus_ids.contains(&repeat.key.locus_id) {
            return None;
        }
        Some(self.are_reference_calls.then(|| {
            let has_one_allele =
                !repeat.is_pseudoautosomal && repeat.key.has_one_allele(&self.header.sex);
            vec![repeat.key.reference_size(); if has_one_allele { 1 } else { 2 }]
        }))
    }
}

/// The fields used of a locus in a catalog.
#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct CatalogLocus {
    locus_id: String,
    locus_structure: String,
    reference_region: OneOrMore,
    variant_id: Option<OneOrMore>,
    #[serde(default)]
    is_inside_pseudoautosomal_region: bool,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum OneOrMore {
    One(String),
    More(Vec<String>),
}

impl OneOrMore {
    fn into_vec(self) -> Vec<String> {
        match self {
            Self::One(text) => vec![text],
            Self::More(texts) => texts,
        }
    }
}

/// A repeat of a catalog.
#[derive(Debug, PartialEq)]
struct CatalogRepeat {
    key: Key,
    /// ExpansionHunter skips the locus if its reference region is more than [`MAX_LOCUS_WIDTH`] times as wide as the reads
    /// are long, or its longest motif is more than half as long as them.
    locus_width: u64,
    longest_motif_length: u64,
    is_pseudoautosomal: bool,
}

impl CatalogLocus {
    /// The locus's repeats, with the VariantIds that ExpansionHunter gives them. There are none if its LocusStructure isn't
    /// valid or the lists in its definition don't match, since ExpansionHunter doesn't genotype such a locus.
    fn into_repeats(self) -> Result<Vec<CatalogRepeat>> {
        let regions = self.reference_region.into_vec();
        let variant_ids = match self.variant_id {
            Some(variant_ids) => variant_ids.into_vec(),
            None if regions.len() == 1 => vec![self.locus_id.clone()],
            None => regions
                .iter()
                .map(|region| format!("{}_{region}", self.locus_id))
                .collect(),
        };
        // Every variant is in parentheses: (CAG)* and (CAG)+ are repeats, (CAG)? and (A|T) aren't
        let variants: Vec<(&str, bool)> = self
            .locus_structure
            .split('(')
            .skip(1)
            .filter_map(|variant| variant.split_once(')'))
            .map(|(sequence, rest)| (sequence, rest.starts_with(['*', '+'])))
            .collect();
        let intervals: Option<Vec<(&str, u64, u64)>> =
            regions.iter().map(|region| parse_region(region)).collect();
        let Some(intervals) = intervals else {
            return failed(format!(
                "Locus {} has an invalid ReferenceRegion",
                self.locus_id
            ));
        };
        if !self
            .locus_structure
            .chars()
            .all(|symbol| LOCUS_STRUCTURE_SYMBOLS.contains(symbol))
            || variants.len() != regions.len()
            || variant_ids.len() != regions.len()
            || variants.iter().any(|(sequence, _)| sequence.is_empty())
        {
            return Ok(Vec::new());
        }
        let start = intervals.iter().map(|&(_, start, _)| start).min();
        let end = intervals.iter().map(|&(_, _, end)| end).max();
        let locus_width = end.unwrap_or(0).saturating_sub(start.unwrap_or(0));
        let longest_motif_length = variants
            .iter()
            .filter(|(_, is_repeat)| *is_repeat)
            .map(|(motif, _)| motif.len() as u64)
            .max()
            .unwrap_or(0);
        variants
            .iter()
            .zip(variant_ids)
            .zip(&regions)
            .filter(|(((_, is_repeat), _), _)| *is_repeat)
            .map(|(((motif, _), variant_id), region)| {
                Ok(CatalogRepeat {
                    key: Key::new(
                        self.locus_id.clone(),
                        variant_id,
                        region.clone(),
                        motif.to_string(),
                    )?,
                    locus_width,
                    longest_motif_length,
                    is_pseudoautosomal: self.is_inside_pseudoautosomal_region,
                })
            })
            .collect()
    }
}

/// Whether the chromosome name of a region has the "chr" prefix, or None if it isn't one of the chromosomes that some
/// references name with the prefix and others without it.
fn has_chr_prefix(reference_region: &str) -> Option<bool> {
    let name = chromosome_name(reference_region);
    let short_name = name.strip_prefix("chr").unwrap_or(name);
    (matches!(short_name, "X" | "Y" | "M") || short_name.parse::<u32>().is_ok())
        .then_some(short_name.len() < name.len())
}

/// Whether the chromosome names in the JSONs have the "chr" prefix, going by the first one found, or None if there are
/// none.
fn find_chr_prefix_in_jsons<'a>(json_paths: impl Iterator<Item = &'a str>) -> Result<Option<bool>> {
    for path in json_paths {
        let mut loci = Loci::<JsonLocus>::open(path)?;
        while let Some((_, locus)) = loci.next_locus()? {
            if let Some(has_prefix) = locus.has_chr_prefix() {
                return Ok(Some(has_prefix));
            }
        }
    }
    Ok(None)
}

/// The repeats of the catalog given with --catalog, in genomic order.
pub struct Catalog {
    /// Each chromosome's rows, one per repeat, which take a fraction of the memory of a [`CatalogRepeat`]: the columns
    /// of its key, then its other fields.
    rows_by_chromosome: Vec<String>,
    /// Whether the chromosome names have the "chr" prefix in the first JSON with any repeats, which stands in for the
    /// JSONs without any.
    jsons_have_chr_prefix: Option<bool>,
}

impl Catalog {
    /// Reads the loci whose LocusId `includes` returns true for.
    pub fn read<'a>(
        path: &str,
        includes: impl Fn(&str) -> bool,
        json_paths: impl Iterator<Item = &'a str>,
    ) -> Result<Self> {
        let mut rows_by_chromosome: BTreeMap<Chromosome, String> = BTreeMap::new();
        for locus in elements_of_list::<CatalogLocus>(path)? {
            let locus = locus?;
            if !includes(&locus.locus_id) {
                continue;
            }
            for repeat in locus.into_repeats()? {
                let rows = rows_by_chromosome
                    .entry(repeat.key.chromosome.clone())
                    .or_default();
                repeat.key.write_to(rows);
                rows.push_str(&format!(
                    "\t{}\t{}\t{}\n",
                    repeat.locus_width, repeat.longest_motif_length, repeat.is_pseudoautosomal
                ));
            }
        }
        for rows in rows_by_chromosome.values_mut() {
            let mut sorted_rows: Vec<_> = rows
                .split_inclusive('\n')
                .map(|row| (sort_key_within_chromosome(row), row))
                .collect();
            sorted_rows.sort_unstable();
            let sorted_rows: Vec<_> = sorted_rows.into_iter().map(|(_, row)| row).collect();
            *rows = sorted_rows.concat();
        }
        Ok(Self {
            rows_by_chromosome: rows_by_chromosome.into_values().collect(),
            jsons_have_chr_prefix: find_chr_prefix_in_jsons(json_paths)?,
        })
    }

    /// The repeats, with the chromosome names spelled with or without the "chr" prefix if `with_chr_prefix` is given.
    fn repeats(&self, with_chr_prefix: Option<bool>) -> impl Iterator<Item = CatalogRepeat> + '_ {
        self.rows_by_chromosome
            .iter()
            .flat_map(|rows| rows.lines())
            .map(move |row| {
                let mut columns = row.split('\t');
                let mut next_column = || columns.next().expect("every row has these columns");
                let [locus_id, variant_id, mut reference_region, motif] =
                    std::array::from_fn(|_| next_column().to_string());
                match (has_chr_prefix(&reference_region), with_chr_prefix) {
                    (Some(false), Some(true)) => reference_region.insert_str(0, "chr"),
                    (Some(true), Some(false)) => reference_region.replace_range(.."chr".len(), ""),
                    _ => {}
                }
                CatalogRepeat {
                    key: Key::new(locus_id, variant_id, reference_region, motif)
                        .expect("the row was written for a valid region"),
                    locus_width: next_column().parse().expect("it was written as a number"),
                    longest_motif_length: next_column()
                        .parse()
                        .expect("it was written as a number"),
                    is_pseudoautosomal: next_column() == "true",
                }
            })
    }

    /// Adds the records that ExpansionHunter's options left out to the repeats of a sample's JSON, which are in genomic
    /// order. `make_record` makes the record of a repeat from its alleles, or from None if it had no call.
    /// ExpansionHunter accepts a catalog whose chromosome names differ from the reads file's by the "chr" prefix, and
    /// writes the reads file's names, so the repeats get the names that the JSON has.
    pub fn fill_in<'a, R: 'a>(
        &'a self,
        repeats: Repeats<'a, R>,
        input_path: &'a str,
        header: &'a Header,
        mut make_record: impl FnMut(Key, Option<Vec<u32>>) -> (Key, R) + 'a,
    ) -> Result<Repeats<'a, R>> {
        let left_out_calls = LeftOutCalls::read(input_path, header)?;
        let mut repeats = repeats.peekable();
        let with_chr_prefix = left_out_calls.has_chr_prefix.or(self.jsons_have_chr_prefix);
        let mut catalog_repeats = self.repeats(with_chr_prefix).peekable();
        Ok(Box::new(std::iter::from_fn(move || loop {
            let next_key = match repeats.peek() {
                Some(Ok((key, _))) => Some(key),
                Some(Err(_)) => return repeats.next(),
                None => None,
            };
            let Some(catalog_repeat) = catalog_repeats
                .next_if(|repeat| next_key.is_none_or(|next_key| repeat.key <= *next_key))
            else {
                let Key {
                    variant_id,
                    reference_region,
                    motif,
                    ..
                } = next_key?;
                return Some(failed(format!(
                    "{input_path} has a repeat that isn't in the --catalog: {variant_id} ({motif} at \
                     {reference_region}). Pass the catalog that ExpansionHunter was run with. If the inputs were made \
                     with several catalogs, combine the ones of each catalog first, then the resulting files."
                )));
            };
            if next_key == Some(&catalog_repeat.key) {
                return repeats.next();
            }
            if let Some(alleles) = left_out_calls.alleles_of(&catalog_repeat) {
                return Some(Ok(make_record(catalog_repeat.key, alleles)));
            }
        })))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_lines_tell_what_was_left_out() {
        let nothing = LeftOut::default();
        for (command_line, expected, can_be_filled_in) in [
            ("", nothing, false),
            ("EH --genotyping-approach auto --sex male", nothing, false),
            ("EH --skip-hom-ref-extra", nothing, false),
            (
                "EH --skip-hom -o x",
                LeftOut {
                    reference_calls: true,
                    ..nothing
                },
                true,
            ),
            (
                "EH --skip-missing-genotypes --genotyping-approach=only-quick",
                LeftOut {
                    missing_calls: true,
                    unresolved_loci: true,
                    ..nothing
                },
                true,
            ),
            (
                "EH --skip-hom-ref  --skip-missing-genotypes",
                LeftOut {
                    reference_calls: true,
                    missing_calls: true,
                    ..nothing
                },
                false,
            ),
            (
                "EH --skip-missing-genotypes --region chr1",
                LeftOut {
                    missing_calls: true,
                    is_subset: true,
                    ..nothing
                },
                false,
            ),
            (
                "EH -n 10",
                LeftOut {
                    is_subset: true,
                    ..nothing
                },
                false,
            ),
        ] {
            let left_out = LeftOut::new(command_line);
            assert_eq!(left_out, expected, "{command_line}");
            assert_eq!(
                left_out.can_be_filled_in(),
                can_be_filled_in,
                "{command_line}"
            );
        }
    }

    fn repeats_of(locus: &str) -> Result<Vec<CatalogRepeat>> {
        serde_json::from_str::<CatalogLocus>(locus)
            .unwrap()
            .into_repeats()
    }

    #[test]
    fn repeats_of_catalog_loci() {
        let repeat = |ids: [&str; 2], region: &str, motif: &str, sizes: [u64; 2], is_par| {
            let key = Key::new(ids[0].into(), ids[1].into(), region.into(), motif.into());
            CatalogRepeat {
                key: key.unwrap(),
                locus_width: sizes[0],
                longest_motif_length: sizes[1],
                is_pseudoautosomal: is_par,
            }
        };
        assert_eq!(
            repeats_of(
                r#"{"LocusId": "A", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1:100-131",
                    "VariantType": "Repeat", "IsInsidePseudoautosomalRegion": true}"#
            )
            .unwrap(),
            [repeat(["A", "A"], "chr1:100-131", "CAG", [31, 3], true)]
        );
        // The insertion isn't a repeat, but counts toward the locus's width
        assert_eq!(
            repeats_of(
                r#"{"LocusId": "B", "LocusStructure": "(CAG)*CAA(CCGCCG)+T(A)?",
                    "ReferenceRegion": ["chr1:100-103", "chr1:106-118", "chr1:119-120"]}"#
            )
            .unwrap(),
            [
                repeat(
                    ["B", "B_chr1:100-103"],
                    "chr1:100-103",
                    "CAG",
                    [20, 6],
                    false
                ),
                repeat(
                    ["B", "B_chr1:106-118"],
                    "chr1:106-118",
                    "CCGCCG",
                    [20, 6],
                    false
                )
            ]
        );
        assert_eq!(
            repeats_of(
                r#"{"LocusId": "C", "LocusStructure": "(C|G)(CAG)*", "VariantId": ["C1", "C2"],
                    "ReferenceRegion": ["chr1:99-100", "chr1:100-103"]}"#
            )
            .unwrap(),
            [repeat(["C", "C2"], "chr1:100-103", "CAG", [4, 3], false)]
        );
        // ExpansionHunter doesn't genotype these loci
        for structure in ["(CAG)*(CCG)*", "CAG", "()*", "(cag)*"] {
            let repeats = repeats_of(&format!(
                r#"{{"LocusId": "D", "LocusStructure": "{structure}", "ReferenceRegion": "chr1:100-103"}}"#
            ));
            assert_eq!(repeats.unwrap(), [], "{structure}");
        }
        let error = repeats_of(
            r#"{"LocusId": "D", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr1"}"#,
        );
        assert_eq!(
            error.unwrap_err().to_string(),
            "Locus D has an invalid ReferenceRegion"
        );
    }

    #[test]
    fn only_names_that_exist_with_and_without_the_chr_prefix_are_compared() {
        for (region, expected) in [
            ("chr1:5-9", Some(true)),
            ("22:5-9", Some(false)),
            ("chrX:5-9", Some(true)),
            ("M:5-9", Some(false)),
            ("MT:5-9", None),
            ("GL000194.1:5-9", None),
            ("chrUn_GL000194v1:5-9", None),
        ] {
            assert_eq!(has_chr_prefix(region), expected, "{region}");
        }
    }

    #[test]
    fn a_catalog_is_read_in_genomic_order() {
        let path =
            std::env::temp_dir().join(format!("multisample_catalog_{}.json", std::process::id()));
        let loci: Vec<String> = ["chr10:5-9", "chr2:7-9", "chr3:1-3", "chrX:1-3", "chr2:5-9"]
            .iter()
            .map(|region| {
                format!(
                    r#"{{"LocusId": "{region}", "LocusStructure": "(CA)*", "ReferenceRegion": "{region}"}}"#
                )
            })
            .collect();
        std::fs::write(&path, format!("[\n{}\n]\n", loci.join(",\n"))).unwrap();
        let catalog = Catalog::read(
            path.to_str().unwrap(),
            |locus_id| locus_id != "chr3:1-3",
            std::iter::empty(),
        );
        std::fs::remove_file(&path).unwrap();
        let repeats: Vec<CatalogRepeat> = catalog.unwrap().repeats(None).collect();
        assert_eq!(
            repeats
                .iter()
                .map(|repeat| repeat.key.reference_region.as_str())
                .collect::<Vec<_>>(),
            ["chr2:5-9", "chr2:7-9", "chr10:5-9", "chrX:1-3"]
        );
        assert!(repeats.is_sorted_by(|a, b| a.key < b.key));
        assert!(repeats
            .iter()
            .all(|repeat| repeat.longest_motif_length == 2 && !repeat.is_pseudoautosomal));
    }
}
