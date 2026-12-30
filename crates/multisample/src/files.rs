//! Reading local and gs:// files, gzipped or not, and writing gzipped output and temporary files.

use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;

use crate::gcs::GcsFile;
use crate::{failed_at, Result};

pub const JSON_SUFFIXES: [&str; 3] = [".json", ".json.gz", ".json.bgz"];
pub const OUTPUT_COMPRESSION_LEVEL: u32 = 6;
pub const TEMPORARY_FILE_COMPRESSION_LEVEL: u32 = 1;
/// How many files are checked, or have their headers read, at the same time. Each takes a request or a few to Google
/// Cloud Storage if it is there.
const THREADS_FOR_CHECKING_FILES: usize = 32;
/// The files that may be open for each of those threads: its connection to Google Cloud Storage takes about five.
const OPEN_FILES_PER_CHECKING_THREAD: usize = 8;

pub fn is_gcs_path(path: &str) -> bool {
    path.starts_with("gs://")
}

pub fn has_suffix(path: &str, suffixes: &[&str]) -> bool {
    suffixes.iter().any(|suffix| path.ends_with(suffix))
}

/// Returns the path without the longest of the suffixes it ends with.
pub fn strip_suffix<'a>(path: &'a str, suffixes: &[&str]) -> &'a str {
    suffixes
        .iter()
        .filter_map(|suffix| path.strip_suffix(suffix))
        .min_by_key(|stripped| stripped.len())
        .unwrap_or(path)
}

/// The part of a path after its last slash.
pub fn base_name(path: &str) -> &str {
    path.rsplit('/').next().unwrap_or(path)
}

/// Returns the size of a local or gs:// file, or None if there is no such file.
pub fn file_size(path: &str) -> Result<Option<u64>> {
    if is_gcs_path(path) {
        return Ok(GcsFile::open(path)?.map(|file| file.size()));
    }
    Ok(fs::metadata(path)
        .ok()
        .filter(fs::Metadata::is_file)
        .map(|metadata| metadata.len()))
}

/// Opens a local or gs:// file for reading, decompressing it if it ends with .gz or .bgz.
pub fn open(path: &str) -> Result<Box<dyn Read>> {
    let file: Box<dyn Read> = if is_gcs_path(path) {
        Box::new(GcsFile::open(path)?.ok_or_else(|| failed_at(path)("not found"))?)
    } else {
        Box::new(File::open(path).map_err(failed_at(path))?)
    };
    Ok(if has_suffix(path, &[".gz", ".bgz"]) {
        Box::new(MultiGzDecoder::new(BufReader::with_capacity(1 << 16, file)))
    } else {
        file
    })
}

/// Reads a text file line by line.
pub struct Lines {
    path: String,
    reader: BufReader<Box<dyn Read>>,
    line: String,
}

impl Lines {
    pub fn open(path: &str) -> Result<Self> {
        Ok(Self {
            path: path.to_string(),
            reader: BufReader::with_capacity(1 << 16, open(path)?),
            line: String::new(),
        })
    }

    pub fn path(&self) -> &str {
        &self.path
    }

    /// Returns the next line without its line ending, or None at the end of the file.
    pub fn next_line(&mut self) -> Result<Option<&str>> {
        self.line.clear();
        if self
            .reader
            .read_line(&mut self.line)
            .map_err(failed_at(&self.path))?
            == 0
        {
            return Ok(None);
        }
        let line = self.line.strip_suffix('\n').unwrap_or(&self.line);
        Ok(Some(line.strip_suffix('\r').unwrap_or(line)))
    }
}

/// Writes a gzipped file.
pub struct GzipWriter {
    path: PathBuf,
    writer: BufWriter<GzEncoder<File>>,
}

impl GzipWriter {
    pub fn create(path: &Path, compression_level: u32) -> Result<Self> {
        let file = File::create(path).map_err(failed_at(path.display()))?;
        Ok(Self {
            path: path.to_path_buf(),
            writer: BufWriter::with_capacity(
                1 << 16,
                GzEncoder::new(file, Compression::new(compression_level)),
            ),
        })
    }

    pub fn write(&mut self, text: &str) -> Result<()> {
        self.writer
            .write_all(text.as_bytes())
            .map_err(failed_at(self.path.display()))
    }

    pub fn finish(self) -> Result<()> {
        self.writer
            .into_inner()
            .map_err(io::IntoInnerError::into_error)
            .and_then(GzEncoder::finish)
            .map(drop)
            .map_err(failed_at(self.path.display()))
    }
}

/// A directory for temporary files next to an output file, deleted with its contents when dropped, or when the run is
/// interrupted.
pub struct TemporaryDirectory {
    path: PathBuf,
    files_named: AtomicUsize,
}

impl TemporaryDirectory {
    /// Creates `<output path>.tmp_<process ID>`, followed by a number if there already is one: in a container, a killed
    /// run can have left one with the same process ID.
    pub fn next_to(output_path: &str) -> Result<Self> {
        let first_path = format!("{output_path}.tmp_{}", std::process::id());
        let mut path = PathBuf::from(&first_path);
        let mut attempts = 1;
        while let Err(error) = fs::create_dir(&path) {
            if error.kind() != io::ErrorKind::AlreadyExists {
                return Err(failed_at(path.display())(error));
            }
            attempts += 1;
            path = format!("{first_path}_{attempts}").into();
        }
        delete_when_interrupted(path.clone());
        Ok(Self {
            path,
            files_named: AtomicUsize::new(0),
        })
    }

    /// Returns a path in the directory that hasn't been returned before.
    pub fn new_path(&self, suffix: &str) -> PathBuf {
        self.path.join(format!(
            "{}{suffix}",
            self.files_named.fetch_add(1, Ordering::Relaxed)
        ))
    }
}

impl Drop for TemporaryDirectory {
    fn drop(&mut self) {
        if let Err(error) = fs::remove_dir_all(&self.path) {
            eprintln!("WARNING: couldn't delete {}: {error}", self.path.display());
        }
    }
}

/// Deletes the directory if this process is interrupted (Ctrl-C), terminated or loses its terminal, before that ends it.
fn delete_when_interrupted(directory: PathBuf) {
    // SAFETY: sigemptyset initializes the set of signals, and the other calls only read or change it and `action`.
    let signals = unsafe {
        let mut signals = std::mem::zeroed();
        libc::sigemptyset(&mut signals);
        for signal in [libc::SIGINT, libc::SIGTERM, libc::SIGHUP] {
            // A process started with nohup, or in the background of a shell script, ignores some of them
            let mut action: libc::sigaction = std::mem::zeroed();
            libc::sigaction(signal, std::ptr::null(), &mut action);
            if action.sa_sigaction == libc::SIG_DFL {
                libc::sigaddset(&mut signals, signal);
            }
        }
        // The threads started later block them too, which leaves them to the one below
        libc::pthread_sigmask(libc::SIG_BLOCK, &signals, std::ptr::null_mut());
        signals
    };
    std::thread::spawn(move || {
        let mut signal = 0;
        // SAFETY: sigwait only reads the set and writes the signal.
        if unsafe { libc::sigwait(&signals, &mut signal) } != 0 {
            return;
        }
        // It takes another attempt if a thread adds a file in the meantime
        for _ in 0..10 {
            if fs::remove_dir_all(&directory).is_ok() {
                break;
            }
        }
        // SAFETY: the signal has its default effect, which is to end the process.
        unsafe {
            libc::pthread_sigmask(libc::SIG_UNBLOCK, &signals, std::ptr::null_mut());
            libc::raise(signal);
        }
        // It has no effect on the first process of a container
        std::process::exit(128 + signal);
    });
}

/// Returns the function's result for each item, in order, computed in several threads. If it fails for some items, the
/// first one's error is returned, and no more items are started after the first failure.
pub fn map_in_threads<T: Sync, R: Send>(
    items: &[T],
    threads: usize,
    function: impl Fn(&T) -> Result<R> + Sync,
) -> Result<Vec<R>> {
    let next_index = AtomicUsize::new(0);
    let results = Mutex::new(Vec::with_capacity(items.len()));
    std::thread::scope(|scope| {
        for _ in 0..threads.min(items.len()) {
            scope.spawn(|| {
                while let Some((index, item)) = {
                    let index = next_index.fetch_add(1, Ordering::Relaxed);
                    items.get(index).map(|item| (index, item))
                } {
                    let result = function(item);
                    if result.is_err() {
                        next_index.store(items.len(), Ordering::Relaxed);
                    }
                    results
                        .lock()
                        .expect("no thread panics while it holds the lock")
                        .push((index, result));
                }
            });
        }
    });
    let mut results = results
        .into_inner()
        .expect("no thread panics while it holds the lock");
    results.sort_by_key(|&(index, _)| index);
    results.into_iter().map(|(_, result)| result).collect()
}

/// Returns the function's result for each file, in order, computed in [`THREADS_FOR_CHECKING_FILES`] threads, or in fewer
/// if the limit on open files is low.
pub fn check_files<T: Sync, R: Send>(
    files: &[T],
    check: impl Fn(&T) -> Result<R> + Sync,
) -> Result<Vec<R>> {
    let threads =
        THREADS_FOR_CHECKING_FILES.min(open_file_limit() / OPEN_FILES_PER_CHECKING_THREAD);
    map_in_threads(files, threads.max(1), check)
}

/// Returns the soft limit on this process's number of open files, and the hard limit.
fn open_file_limits() -> libc::rlimit {
    let mut limits = libc::rlimit {
        rlim_cur: 256,
        rlim_max: 256,
    };
    // SAFETY: getrlimit only writes to the struct it is given. If it fails, the struct keeps the values above.
    unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut limits) };
    limits
}

/// Raises the soft limit on open files as far as the system allows.
pub fn raise_open_file_limit() {
    let limits = open_file_limits();
    // macOS rejects an unlimited value and values above kern.maxfilesperproc, so smaller ones are tried next
    for target in [limits.rlim_max, 65_536, 10_240] {
        if target == libc::RLIM_INFINITY || target <= limits.rlim_cur || target > limits.rlim_max {
            continue;
        }
        let raised = libc::rlimit {
            rlim_cur: target,
            rlim_max: limits.rlim_max,
        };
        // SAFETY: setrlimit only reads the struct it is given.
        if unsafe { libc::setrlimit(libc::RLIMIT_NOFILE, &raised) } == 0 {
            return;
        }
    }
}

/// How many files this process may have open at once.
pub fn open_file_limit() -> usize {
    usize::try_from(open_file_limits().rlim_cur).unwrap_or(usize::MAX)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::failed;

    #[test]
    fn the_longest_suffix_is_stripped() {
        assert_eq!(strip_suffix("a/b.json.gz", &[".gz", ".json.gz"]), "a/b");
        assert_eq!(strip_suffix("b.json", &JSON_SUFFIXES), "b");
        assert_eq!(strip_suffix("b.txt", &JSON_SUFFIXES), "b.txt");
    }

    #[test]
    fn results_of_threads_are_in_the_order_of_the_items() {
        let items: Vec<usize> = (0..100).collect();
        assert_eq!(
            map_in_threads(&items, 7, |item| Ok(item * 2)).unwrap(),
            items.iter().map(|item| item * 2).collect::<Vec<_>>()
        );
        assert!(map_in_threads(&[] as &[usize], 7, |item| Ok(item * 2))
            .unwrap()
            .is_empty());
    }

    #[test]
    fn the_first_error_is_returned_and_ends_the_work() {
        let items: Vec<usize> = (0..10_000).collect();
        for threads in [1, 7] {
            let calls = AtomicUsize::new(0);
            let error = map_in_threads(&items, threads, |&item| {
                calls.fetch_add(1, Ordering::Relaxed);
                if item < 5 {
                    Ok(item)
                } else {
                    failed(format!("item {item}"))
                }
            })
            .unwrap_err();
            assert_eq!(error.to_string(), "item 5");
            assert!(calls.into_inner() < items.len(), "{threads}");
        }
    }

    #[test]
    fn a_folder_left_by_a_killed_run_is_not_reused() {
        let output_path = std::env::temp_dir().join("multisample_left_by_a_killed_run");
        let output_path = output_path.to_string_lossy();
        let first = TemporaryDirectory::next_to(&output_path).unwrap();
        fs::write(first.new_path(".txt"), "left").unwrap();
        let second = TemporaryDirectory::next_to(&output_path).unwrap();
        assert_eq!(fs::read_dir(&first.path).unwrap().count(), 1);
        assert_eq!(fs::read_dir(&second.path).unwrap().count(), 0);
    }
}
