//! Reading ExpansionHunter output JSONs as streams, so that a JSON of millions of loci is never held in memory.
//!
//! ExpansionHunter writes SampleParameters, RunInfo, LocusResults and RunStats, in that order, in every mode. Its seeking
//! mode writes the loci sorted by LocusId, and its optimized-streaming mode nearly in genomic order. The output of
//! versions before 7, which has no ReadLength in RunInfo and can have another layout, isn't supported.

use std::io::Read;

use serde::de::{DeserializeOwned, IgnoredAny};
use serde::Deserialize;

use crate::files::open;
use crate::{failed, failed_at, Result};

/// Bytes read at a time. The buffer grows if a record is longer.
const BUFFER_BYTES: usize = 256 * 1024;

#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct SampleParameters {
    sample_id: String,
    sex: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct RunInfo {
    analysis_mode: String,
    command_line: String,
    /// None in the output of versions before 7.
    read_length: Option<u32>,
    #[serde(default)]
    motif_composition_enabled: bool,
}

/// The word after each use of an option in an ExpansionHunter command line, or None if the command line ends there.
/// ExpansionHunter also accepts the start of an option's name if no other option starts the same way, and "=" before the
/// value.
fn words_after<'a>(command_line: &'a str, name: &'a str) -> impl Iterator<Item = Option<&'a str>> {
    let mut words = command_line
        .split(|c: char| c == '=' || c.is_whitespace())
        .filter(|word| !word.is_empty())
        .peekable();
    std::iter::from_fn(move || loop {
        let word = words.next()?;
        if word.len() > "--".len() && name.starts_with(word) {
            return Some(words.peek().copied());
        }
    })
}

/// The value that an ExpansionHunter command line gives this option, or None if it doesn't have the option.
pub fn option_value<'a>(command_line: &'a str, name: &'a str) -> Option<&'a str> {
    words_after(command_line, name).next()?
}

/// Whether an ExpansionHunter command line has this option, written as "--name" or "--name value".
pub fn has_option(command_line: &str, option: &str) -> bool {
    let (name, value) = match option.split_once(' ') {
        Some((name, value)) => (name, Some(value)),
        None => (option, None),
    };
    words_after(command_line, name).any(|next_word| value.is_none() || next_word == value)
}

/// What a JSON says about its sample and run.
#[derive(Debug, PartialEq)]
pub struct Header {
    pub sample_id: String,
    pub sex: String,
    /// Whether ExpansionHunter's seeking mode wrote the JSON.
    pub loci_sorted_by_locus_id: bool,
    pub command_line: String,
    /// The read length that ExpansionHunter compares the sizes of the loci to.
    pub read_length: u32,
    /// Whether ExpansionHunter was run with motif composition turned on, at every locus or at some.
    pub has_motif_composition: bool,
}

impl Header {
    /// Reads the records before the loci.
    pub fn read(path: &str) -> Result<Self> {
        let mut reader = JsonReader::open(path)?;
        let mut sample_parameters: Option<SampleParameters> = None;
        let mut run_info: Option<RunInfo> = None;
        reader.enter(b'{')?;
        while let Some(key) = reader.next_key()? {
            match key.as_str() {
                "SampleParameters" => sample_parameters = Some(reader.value()?),
                "RunInfo" => run_info = Some(reader.value()?),
                "LocusResults" => break,
                _ => drop(reader.value::<IgnoredAny>()?),
            }
        }
        let (
            Some(sample_parameters),
            Some(RunInfo {
                analysis_mode,
                command_line,
                read_length: Some(read_length),
                motif_composition_enabled,
            }),
        ) = (sample_parameters, run_info)
        else {
            return failed(format!(
                "{path} doesn't have SampleParameters, and RunInfo with a ReadLength, before LocusResults, so it isn't \
                 the output of ExpansionHunter 7.0.0 or later. The output of earlier versions isn't supported."
            ));
        };
        Ok(Self {
            sample_id: sample_parameters.sample_id,
            sex: sample_parameters.sex,
            loci_sorted_by_locus_id: analysis_mode != "optimized-streaming",
            command_line,
            read_length,
            has_motif_composition: motif_composition_enabled,
        })
    }
}

/// The loci of a JSON, in file order, each parsed into `L`.
pub struct Loci<L> {
    reader: JsonReader,
    in_loci: bool,
    at_end: bool,
    locus_type: std::marker::PhantomData<L>,
}

impl<L: DeserializeOwned> Loci<L> {
    pub fn open(path: &str) -> Result<Self> {
        Self::new(JsonReader::open(path)?)
    }

    fn new(mut reader: JsonReader) -> Result<Self> {
        reader.enter(b'{')?;
        Ok(Self {
            reader,
            in_loci: false,
            at_end: false,
            locus_type: std::marker::PhantomData,
        })
    }

    /// Returns the next LocusId and its record, or None once the whole file has been read.
    pub fn next_locus(&mut self) -> Result<Option<(String, L)>> {
        while !self.at_end {
            match self.reader.next_key()? {
                Some(locus_id) if self.in_loci => {
                    return Ok(Some((locus_id, self.reader.value()?)))
                }
                None if self.in_loci => self.in_loci = false,
                None => {
                    self.reader.expect_end()?;
                    self.at_end = true;
                }
                Some(key) if key == "LocusResults" => {
                    self.reader.enter(b'{')?;
                    self.in_loci = true;
                }
                Some(_) => drop(self.reader.value::<IgnoredAny>()?),
            }
        }
        Ok(None)
    }
}

/// The repeats of a JSON, in file order: the ones `repeats_of_locus` returns for each LocusId and its record.
pub fn repeats_of_loci<L: DeserializeOwned, R>(
    path: &str,
    mut repeats_of_locus: impl FnMut(&str, L) -> Result<Vec<R>>,
) -> Result<impl Iterator<Item = Result<R>>> {
    let mut loci = Loci::open(path)?;
    let mut repeats = Vec::new().into_iter();
    let mut next_repeat = move || loop {
        if let Some(repeat) = repeats.next() {
            return Ok(Some(repeat));
        }
        let Some((locus_id, locus)) = loci.next_locus()? else {
            return Ok(None);
        };
        repeats = repeats_of_locus(&locus_id, locus)?.into_iter();
    };
    Ok(std::iter::from_fn(move || next_repeat().transpose()))
}

/// The elements of a JSON list, such as the loci of a catalog, one at a time.
pub fn elements_of_list<T: DeserializeOwned>(
    path: &str,
) -> Result<impl Iterator<Item = Result<T>>> {
    let mut reader = JsonReader::open(path)?;
    reader.enter(b'[')?;
    let mut next_element = move || {
        if reader.has_next(b']')? {
            return reader.value().map(Some);
        }
        reader.expect_end()?;
        Ok(None)
    };
    Ok(std::iter::from_fn(move || next_element().transpose()))
}

/// Reads the members of JSON objects, or the elements of lists, one at a time.
struct JsonReader {
    path: String,
    source: Box<dyn Read>,
    /// The bytes read and not yet used are `buffer[position..filled]`.
    buffer: Vec<u8>,
    position: usize,
    filled: usize,
    source_is_at_end: bool,
    /// Whether the last thing read was a value, so that a comma or the end of the object or list comes next.
    after_value: bool,
}

impl JsonReader {
    fn open(path: &str) -> Result<Self> {
        Ok(Self::new(path, open(path)?, BUFFER_BYTES))
    }

    fn new(path: &str, source: Box<dyn Read>, buffer_bytes: usize) -> Self {
        Self {
            path: path.to_string(),
            source,
            buffer: vec![0; buffer_bytes],
            position: 0,
            filled: 0,
            source_is_at_end: false,
            after_value: false,
        }
    }

    /// Fills the buffer after the unused bytes, which move to its start. The buffer doubles if they already fill it.
    fn fill(&mut self) -> Result<()> {
        self.buffer.copy_within(self.position..self.filled, 0);
        self.filled -= self.position;
        self.position = 0;
        if self.filled == self.buffer.len() {
            self.buffer.resize(2 * self.filled, 0);
        }
        while self.filled < self.buffer.len() {
            let count = self
                .source
                .read(&mut self.buffer[self.filled..])
                .map_err(failed_at(&self.path))?;
            if count == 0 {
                self.source_is_at_end = true;
                break;
            }
            self.filled += count;
        }
        Ok(())
    }

    /// Returns the next byte that isn't white space, without using it up, or None at the end of the file.
    fn peek_if_any(&mut self) -> Result<Option<u8>> {
        loop {
            while self.position < self.filled {
                let byte = self.buffer[self.position];
                if !byte.is_ascii_whitespace() {
                    return Ok(Some(byte));
                }
                self.position += 1;
            }
            if self.source_is_at_end {
                return Ok(None);
            }
            self.fill()?;
        }
    }

    /// Returns the next byte that isn't white space, without using it up.
    fn peek(&mut self) -> Result<u8> {
        match self.peek_if_any()? {
            Some(byte) => Ok(byte),
            None => failed(format!(
                "{} is incomplete: it ends in the middle of the JSON",
                self.path
            )),
        }
    }

    fn expect_end(&mut self) -> Result<()> {
        match self.peek_if_any()? {
            Some(found) => failed(format!(
                "{} isn't valid JSON: found {:?} after its end",
                self.path,
                char::from(found)
            )),
            None => Ok(()),
        }
    }

    fn expect(&mut self, expected: u8) -> Result<()> {
        let found = self.peek()?;
        if found != expected {
            return failed(format!(
                "{} isn't valid JSON: found {:?} instead of {:?}",
                self.path,
                char::from(found),
                char::from(expected)
            ));
        }
        self.position += 1;
        Ok(())
    }

    /// Enters the object or list that starts with the given bracket.
    fn enter(&mut self, bracket: u8) -> Result<()> {
        self.after_value = false;
        self.expect(bracket)
    }

    /// Returns whether the current object or list, which ends with the given bracket, has another member, which comes
    /// next. If not, leaves the object or list.
    fn has_next(&mut self, closing_bracket: u8) -> Result<bool> {
        if self.peek()? == closing_bracket {
            self.position += 1;
            self.after_value = true;
            return Ok(false);
        }
        if self.after_value {
            self.expect(b',')?;
        }
        Ok(true)
    }

    /// Returns the key of the current object's next member, whose value comes next, or None at the end of the object.
    fn next_key(&mut self) -> Result<Option<String>> {
        if !self.has_next(b'}')? {
            return Ok(None);
        }
        let key = self.value()?;
        self.expect(b':')?;
        Ok(Some(key))
    }

    /// Parses the next value.
    fn value<T: DeserializeOwned>(&mut self) -> Result<T> {
        self.peek()?;
        loop {
            let unused = &self.buffer[self.position..self.filled];
            let mut values = serde_json::Deserializer::from_slice(unused).into_iter::<T>();
            let value = values.next().expect("the buffer has more than white space");
            let end = self.position + values.byte_offset();
            match value {
                // A number at the end of the buffer may go on after it
                Ok(_) if end == self.filled && !self.source_is_at_end => {}
                Err(error) if is_at_end_of(unused, &error) && !self.source_is_at_end => {}
                Ok(value) => {
                    self.position = end;
                    self.after_value = true;
                    return Ok(value);
                }
                Err(error) if is_at_end_of(unused, &error) => {
                    return failed(format!(
                        "{} is incomplete: it ends in the middle of the JSON",
                        self.path
                    ));
                }
                Err(error) => {
                    let start = String::from_utf8_lossy(&unused[..unused.len().min(100)]);
                    return failed(format!(
                        "{}: {error} of the record that starts with {start:?}",
                        self.path
                    ));
                }
            }
            self.fill()?;
        }
    }
}

/// Whether serde_json stopped because the text ends, rather than because of something in it. It doesn't always say so: for
/// a value that it skips, such as a number that ends in "0.", it reports an invalid number.
fn is_at_end_of(text: &[u8], error: &serde_json::Error) -> bool {
    let earlier_lines = text
        .split_inclusive(|&byte| byte == b'\n')
        .take(error.line().saturating_sub(1));
    error.is_eof() || earlier_lines.map(<[u8]>::len).sum::<usize>() + error.column() >= text.len()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options_are_found_in_a_command_line() {
        let mode = "--output-motif-composition all-loci";
        for (command_line, option, expected) in [
            ("EH --output-motif-composition all-loci", mode, true),
            ("EH --output-motif-composition=all-loci -n 4", mode, true),
            ("EH --output-motif-comp  all-loci", mode, true),
            ("EH --output-motif-composition other", mode, false),
            ("EH --output-motif-composition", mode, false),
            ("EH --output-prefix all-loci", mode, false),
            ("EH --skip-hom-ref", "--skip-hom-ref", true),
            ("EH --skip-hom", "--skip-hom-ref", true),
            ("EH --skip-hom-ref-extra", "--skip-hom-ref", false),
            ("EH - --", "--skip-hom-ref", false),
            ("", "--skip-hom-ref", false),
        ] {
            assert_eq!(has_option(command_line, option), expected, "{command_line}");
        }
    }

    #[test]
    fn option_values_are_found_in_a_command_line() {
        for (command_line, expected) in [
            ("EH --max-depth 5 -n 4", Some("5")),
            ("EH -n 4 --max-dep=5", Some("5")),
            ("EH --max-depth", None),
            ("EH --max-depth-extra 5", None),
            ("", None),
        ] {
            assert_eq!(
                option_value(command_line, "--max-depth"),
                expected,
                "{command_line}"
            );
        }
    }

    /// Writes a file that is deleted when the value is dropped.
    struct TestFile(std::path::PathBuf);

    impl TestFile {
        fn new(name: &str, text: &str) -> Self {
            let path = std::env::temp_dir()
                .join(format!("multisample_json_{}_{name}", std::process::id()));
            std::fs::write(&path, text).unwrap();
            Self(path)
        }

        fn path(&self) -> &str {
            self.0.to_str().unwrap()
        }
    }

    impl Drop for TestFile {
        fn drop(&mut self) {
            std::fs::remove_file(&self.0).unwrap();
        }
    }

    const SAMPLE: &str = r#""SampleParameters": {"SampleId": "A", "Sex": "Male"}"#;
    const LOCI: &str = r#""LocusResults": {"L1": {"a": "}\"{"}, "L2": {}}"#;

    fn locus_ids(path: &str) -> Result<Vec<String>> {
        let mut loci = Loci::<IgnoredAny>::open(path)?;
        let mut ids = Vec::new();
        while let Some((id, _)) = loci.next_locus()? {
            ids.push(id);
        }
        Ok(ids)
    }

    #[test]
    fn headers_of_both_modes() {
        for (mode, more_fields, loci_sorted_by_locus_id, has_motif_composition) in [
            ("optimized-streaming", "", false, false),
            (
                "seeking",
                r#", "MotifCompositionEnabled": true"#,
                true,
                true,
            ),
        ] {
            let run_info = format!(
                r#""RunInfo": {{"AnalysisMode": "{mode}", "CommandLine": "EH -n 2", "ReadLength": 151{more_fields}}}"#
            );
            let file = TestFile::new(mode, &format!("{{{SAMPLE}, {run_info}, {LOCI}}}\n"));
            assert_eq!(
                Header::read(file.path()).unwrap(),
                Header {
                    sample_id: "A".into(),
                    sex: "Male".into(),
                    loci_sorted_by_locus_id,
                    command_line: "EH -n 2".into(),
                    read_length: 151,
                    has_motif_composition,
                },
                "{mode}"
            );
            assert_eq!(locus_ids(file.path()).unwrap(), ["L1", "L2"], "{mode}");
        }
    }

    #[test]
    fn layouts_of_versions_before_7_are_errors() {
        let run_info = r#""RunInfo": {"AnalysisMode": "seeking", "CommandLine": "EH"}"#;
        for (name, members) in [
            ("no_read_length", vec![SAMPLE, run_info, LOCI]),
            ("run_info_after_loci", vec![SAMPLE, LOCI, run_info]),
            ("sorted_keys", vec![LOCI, run_info, SAMPLE]),
            ("no_run_info", vec![LOCI, SAMPLE]),
        ] {
            let file = TestFile::new(name, &format!("{{{}}}\n", members.join(", ")));
            let message = Header::read(file.path()).unwrap_err().to_string();
            assert!(
                message.contains("isn't the output of ExpansionHunter 7.0.0 or later"),
                "{name}: {message}"
            );
        }
    }

    #[test]
    fn records_longer_than_the_buffer_and_across_its_end_are_read() {
        let loci: Vec<String> = (0..2000)
            .map(|index| {
                format!(
                    r#""L{index}": {{"text": "{}", "n": 12}}"#,
                    "x".repeat(if index == 7 { 900_000 } else { 300 })
                )
            })
            .collect();
        let file = TestFile::new(
            "long",
            &format!(
                "{{{SAMPLE}, \"LocusResults\": {{{}}}, \"n\": 1234}}",
                loci.join(",\n")
            ),
        );
        assert_eq!(locus_ids(file.path()).unwrap().len(), 2000);
    }

    #[test]
    fn a_buffer_that_ends_anywhere_in_the_text_gives_the_same_loci() {
        #[derive(Deserialize)]
        struct Locus {
            n: Option<f64>,
        }
        let text = r#"{"SampleParameters": {"SampleId": "A"}, "x": -1.5e-3, "LocusResults": {
            "L1": {"skipped": [-0.25, 1.5e+7, true, null, "\u00e9\""], "n": 12.75},
            "L2": {"n": null}, "L3": {"n": -3e2}
        }, "y": 10.25}"#;
        for buffer_bytes in 1..=text.len() + 1 {
            let mut loci = Loci::<Locus>::new(JsonReader::new(
                "a.json",
                Box::new(text.as_bytes()),
                buffer_bytes,
            ))
            .unwrap();
            let mut found = Vec::new();
            while let Some((id, locus)) = loci
                .next_locus()
                .unwrap_or_else(|error| panic!("{buffer_bytes}: {error}"))
            {
                found.push((id, locus.n));
            }
            assert_eq!(
                found,
                [
                    ("L1".into(), Some(12.75)),
                    ("L2".into(), None),
                    ("L3".into(), Some(-300.0))
                ]
            );
        }
    }

    #[test]
    fn incomplete_and_invalid_jsons_are_errors() {
        let complete = format!("{{{SAMPLE}, {LOCI}}}");
        for length in [
            0,
            1,
            20,
            complete.len() - 12,
            complete.len() - 2,
            complete.len() - 1,
        ] {
            let file = TestFile::new(&format!("cut_{length}"), &complete[..length]);
            let message = locus_ids(file.path()).unwrap_err().to_string();
            assert!(message.contains("is incomplete"), "{length}: {message}");
        }
        for (name, text) in [
            ("no_comma", r#"{"LocusResults": {"L1": {} "L2": {}}}"#),
            ("comma_first", r#"{, "LocusResults": {}}"#),
            ("comma_last", r#"{"LocusResults": {"L1": {},}}"#),
            ("list", "[1, 2]"),
            ("bad_value", r#"{"LocusResults": {"L1": nope}}"#),
            ("more_after_the_end", "{\"LocusResults\": {}}\n{}"),
        ] {
            assert!(
                locus_ids(TestFile::new(name, text).path()).is_err(),
                "{name}"
            );
        }
    }
}
