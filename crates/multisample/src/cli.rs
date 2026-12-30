//! Command line checks that the tools share.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use crate::counts::count_with_noun;
use crate::files::{check_files, file_size, has_suffix, is_gcs_path, Lines};
use crate::{failed, Error, Result};

/// An input path and its file size.
#[derive(Clone, Debug)]
pub struct InputFile {
    pub path: String,
    pub size: u64,
}

pub fn usage_error<T>(message: impl Into<String>) -> Result<T> {
    Err(Error::Usage(message.into()))
}

/// Returns the input files given on the command line followed by those listed in the --input-paths-file (one path per
/// line; blank lines and lines that start with # are skipped). It is a usage error if there are none, a path is listed
/// twice or has none of the allowed suffixes, or a file doesn't exist.
pub fn find_input_files(
    mut paths: Vec<String>,
    input_paths_file: Option<&str>,
    allowed_suffixes: &[&str],
) -> Result<Vec<InputFile>> {
    if let Some(input_paths_file) = input_paths_file {
        check_file_exists("--input-paths-file", input_paths_file)?;
        paths.extend(
            read_lines(input_paths_file)?
                .iter()
                .map(|line| line.trim().to_string()),
        );
    }
    if paths.is_empty() {
        return usage_error(
            "No inputs: pass input paths on the command line, or with --input-paths-file",
        );
    }
    if paths.iter().collect::<BTreeSet<_>>().len() < paths.len() {
        return usage_error("An input path is listed more than once");
    }
    if let Some(path) = paths
        .iter()
        .find(|path| !has_suffix(path, allowed_suffixes))
    {
        return usage_error(format!(
            "{path} must end with one of {}",
            allowed_suffixes.join(", ")
        ));
    }
    let sizes = check_files(&paths, |path| file_size(path))?;
    let missing: Vec<&String> = paths
        .iter()
        .zip(&sizes)
        .filter(|(_, size)| size.is_none())
        .map(|(path, _)| path)
        .collect();
    if let Some(path) = missing.first() {
        return usage_error(format!(
            "{} not found, e.g. {path}",
            count_with_noun(missing.len(), "input")
        ));
    }
    Ok(paths
        .into_iter()
        .zip(sizes.into_iter().flatten())
        .map(|(path, size)| InputFile { path, size })
        .collect())
}

pub fn check_file_exists(option: &str, path: &str) -> Result<()> {
    match file_size(path)? {
        Some(_) => Ok(()),
        None => usage_error(format!("{option} {path} not found")),
    }
}

/// Returns the lines of a file that aren't blank and don't start with #.
fn read_lines(path: &str) -> Result<Vec<String>> {
    let mut lines = Lines::open(path)?;
    let mut kept = Vec::new();
    while let Some(line) = lines.next_line()? {
        if !line.trim().is_empty() && !line.starts_with('#') {
            kept.push(line.to_string());
        }
    }
    Ok(kept)
}

/// Returns the IDs listed in a file: those in the `id_column` of a TSV whose header has that column, or else one per
/// line. Blank lines and lines that start with # are skipped.
pub fn read_ids_to_exclude(path: &str, id_column: &str) -> Result<BTreeSet<String>> {
    let lines = read_lines(path)?;
    let Some(column_index) = lines
        .first()
        .and_then(|line| line.split('\t').position(|column| column == id_column))
    else {
        return Ok(lines.iter().map(|line| line.trim().to_string()).collect());
    };
    lines[1..]
        .iter()
        .map(|line| match line.split('\t').nth(column_index) {
            Some(id) => Ok(id.to_string()),
            None => failed(format!("{path} has a line without a {id_column}: {line}")),
        })
        .collect()
}

/// Returns the inputs that aren't JSONs of the samples to exclude, and prints how many were left out and how many of the
/// listed samples aren't among the inputs. `sample_id` returns the SampleId of a JSON input, and None for the others.
pub fn leave_out_samples<I>(
    inputs: Vec<I>,
    samples_to_exclude: &BTreeSet<String>,
    samples_to_exclude_path: &str,
    sample_id: impl Fn(&I) -> Option<&str>,
) -> Result<Vec<I>> {
    let num_inputs = inputs.len();
    let mut missing = samples_to_exclude.clone();
    let mut kept = Vec::with_capacity(num_inputs);
    for input in inputs {
        match sample_id(&input).filter(|&sample_id| samples_to_exclude.contains(sample_id)) {
            Some(sample_id) => drop(missing.remove(sample_id)),
            None => kept.push(input),
        }
    }
    println!(
        "Leaving out {} of the {} listed in {samples_to_exclude_path}",
        count_with_noun(num_inputs - kept.len(), "JSON input"),
        count_with_noun(samples_to_exclude.len(), "sample")
    );
    if let Some(sample_id) = missing.first() {
        println!(
            "WARNING: {} listed in {samples_to_exclude_path} {} not among the inputs (e.g. {sample_id})",
            count_with_noun(missing.len(), "sample"),
            if missing.len() == 1 { "is" } else { "are" }
        );
    }
    if kept.is_empty() {
        return failed(format!(
            "Every input is a sample listed in {samples_to_exclude_path}"
        ));
    }
    Ok(kept)
}

/// Checks that no SampleId is in more than one input. `error_message` gets the SampleId and the two paths.
pub fn check_samples_are_distinct<'a>(
    sample_ids_and_paths: impl Iterator<Item = (&'a str, &'a str)>,
    error_message: impl Fn(&str, &str, &str) -> String,
) -> Result<()> {
    let mut path_by_sample_id = BTreeMap::new();
    for (sample_id, path) in sample_ids_and_paths {
        if let Some(other_path) = path_by_sample_id.insert(sample_id, path) {
            return failed(error_message(sample_id, path, other_path));
        }
    }
    Ok(())
}

/// Returns whether the output path is one of the local input paths (after resolving symbolic links).
pub fn output_would_overwrite_an_input<'a>(
    output_path: &str,
    input_paths: impl IntoIterator<Item = &'a str>,
) -> bool {
    std::fs::canonicalize(output_path).is_ok_and(|output_path| {
        input_paths.into_iter().any(|path| {
            !is_gcs_path(path) && std::fs::canonicalize(path).is_ok_and(|path| path == output_path)
        })
    })
}

/// It is a usage error if the output path or prefix given with the option is a gs:// path or its folder doesn't exist.
pub fn check_output_path(option: &str, path: &str) -> Result<()> {
    if is_gcs_path(path) {
        return usage_error(format!(
            "{option} must be a local path; copy the output to Google Cloud Storage afterwards"
        ));
    }
    let absolute = std::path::absolute(path).map_err(crate::failed_at(path))?;
    let folder = if path.ends_with('/') {
        Some(absolute.as_path())
    } else {
        absolute.parent()
    };
    match folder {
        Some(folder) if !folder.is_dir() => usage_error(format!(
            "The output folder {} doesn't exist",
            folder.display()
        )),
        _ => Ok(()),
    }
}

/// Moves the finished output into place.
pub fn move_output(from: &Path, output_path: &str) -> Result<()> {
    std::fs::rename(from, output_path).map_err(crate::failed_at(output_path))
}
