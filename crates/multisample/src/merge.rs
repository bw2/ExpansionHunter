//! Merging the repeats of many inputs, in several threads.

use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::ops::ControlFlow;
use std::sync::mpsc::{sync_channel, Receiver};

use crate::counts::with_commas;
use crate::files::{
    map_in_threads, open_file_limit, GzipWriter, TemporaryDirectory,
    TEMPORARY_FILE_COMPRESSION_LEVEL,
};
use crate::order::{Key, Repeats, SortedRows, Table};
use crate::Result;

/// The most inputs that one thread merges at once. Each costs the memory of its buffers, so larger cohorts are merged in
/// shards of at most this many inputs, and the shards' results merged after.
const MAX_INPUTS_PER_MERGE: usize = 256;
/// Open files each thread's merge needs besides its inputs (the output, and a file per chromosome of a JSON being sorted).
const OPEN_FILES_NEEDED_BESIDES_INPUTS: usize = 64;
/// Threads hand over their merged repeats in batches of this many, of which a few can wait to be taken.
const BATCH_SIZE: usize = 256;
const BATCHES_WAITING: usize = 4;

/// Merges the repeats of several inputs, each in genomic order, into one record per repeat, in genomic order.
pub struct Merged<'a, T: Table> {
    table: &'a T,
    inputs: Vec<Repeats<'a, T::Record>>,
    /// The key of each input's next repeat, and the input's index. Of the inputs with the same key, the first comes first.
    next_keys: BinaryHeap<Reverse<(Key, usize)>>,
    next_records: Vec<Option<T::Record>>,
}

impl<'a, T: Table> Merged<'a, T> {
    /// Reads the first repeat of each input.
    pub fn new(table: &'a T, inputs: Vec<Repeats<'a, T::Record>>) -> Result<Self> {
        let mut merged = Self {
            table,
            next_keys: BinaryHeap::with_capacity(inputs.len()),
            next_records: inputs.iter().map(|_| None).collect(),
            inputs,
        };
        for index in 0..merged.inputs.len() {
            merged.read_next(index)?;
        }
        Ok(merged)
    }

    fn read_next(&mut self, index: usize) -> Result<()> {
        if let Some((key, record)) = self.inputs[index].next().transpose()? {
            self.next_keys.push(Reverse((key, index)));
            self.next_records[index] = Some(record);
        }
        Ok(())
    }

    /// Takes the next repeat of the inputs, if there is one and it is the repeat with the given key (if any).
    fn take_next(&mut self, expected_key: Option<&Key>) -> Result<Option<(Key, T::Record)>> {
        if self
            .next_keys
            .peek()
            .is_none_or(|Reverse((key, _))| expected_key.is_some_and(|expected| expected != key))
        {
            return Ok(None);
        }
        let Reverse((key, index)) = self.next_keys.pop().expect("it was just seen");
        let record = self.next_records[index]
            .take()
            .expect("an input with a key has a record");
        self.read_next(index)?;
        Ok(Some((key, record)))
    }

    fn next_repeat(&mut self) -> Result<Option<(Key, T::Record)>> {
        let Some((key, mut record)) = self.take_next(None)? else {
            return Ok(None);
        };
        while let Some((_, other)) = self.take_next(Some(&key))? {
            self.table.merge(&mut record, other);
        }
        Ok(Some((key, record)))
    }
}

impl<T: Table> Iterator for Merged<'_, T> {
    type Item = Result<(Key, T::Record)>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_repeat().transpose()
    }
}

/// Returns how many threads to merge with: the number given, or fewer if the limit on open files is so low that each would
/// otherwise have room for fewer inputs than [`OPEN_FILES_NEEDED_BESIDES_INPUTS`].
pub fn limit_threads(threads: usize) -> usize {
    threads
        .min(open_file_limit() / (2 * OPEN_FILES_NEEDED_BESIDES_INPUTS))
        .max(1)
}

/// Splits the inputs into shards of similar total file size, one per thread, or more if a shard would otherwise have more
/// inputs than one merge can read at once. Each shard gets at most (number of inputs / number of shards) inputs, rounded
/// up. `size_and_path` returns an input's file size and path.
pub fn split_into_shards<I>(
    inputs: Vec<I>,
    threads: usize,
    size_and_path: impl Fn(&I) -> (u64, &str),
) -> Vec<Vec<I>> {
    let files_per_thread =
        (open_file_limit() / threads).saturating_sub(OPEN_FILES_NEEDED_BESIDES_INPUTS);
    split_into_shards_of(
        inputs,
        threads,
        files_per_thread.clamp(2, MAX_INPUTS_PER_MERGE),
        size_and_path,
    )
}

fn split_into_shards_of<I>(
    mut inputs: Vec<I>,
    threads: usize,
    max_inputs_per_merge: usize,
    size_and_path: impl Fn(&I) -> (u64, &str),
) -> Vec<Vec<I>> {
    let num_shards = threads
        .min(inputs.len())
        .max(inputs.len().div_ceil(max_inputs_per_merge));
    let max_shard_size = inputs.len().div_ceil(num_shards);
    inputs.sort_by(|a, b| {
        let ((a_size, a_path), (b_size, b_path)) = (size_and_path(a), size_and_path(b));
        (Reverse(a_size), a_path).cmp(&(Reverse(b_size), b_path))
    });
    let mut shards: Vec<(u64, Vec<I>)> = (0..num_shards).map(|_| (0, Vec::new())).collect();
    for input in inputs {
        let (total_size, shard) = shards
            .iter_mut()
            .filter(|(_, shard)| shard.len() < max_shard_size)
            .min_by_key(|(total_size, _)| *total_size)
            .expect("the shards have room for every input");
        *total_size += size_and_path(&input).0;
        shard.push(input);
    }
    shards.into_iter().map(|(_, shard)| shard).collect()
}

/// Receives a merge's repeats one by one, and says whether to go on.
pub type Receive<'a, R> = dyn FnMut(Key, R) -> Result<ControlFlow<()>> + 'a;

/// Merges the shards in up to `threads` threads, and passes the merged repeats to `write`, in genomic order.
///
/// `merge_shard` merges the inputs of one shard: it passes their repeats on in genomic order until it is told to stop,
/// and returns what the tool needs to know about them. The result has that for each shard. A shard is always read as far
/// as `merge_shard` wants, even if `write` stops earlier, so that what it returns doesn't depend on the threads' timing.
pub fn merge_shards<T: Table, I: Sync, S: Send>(
    table: &T,
    shards: &[Vec<I>],
    threads: usize,
    temp_dir: &TemporaryDirectory,
    merge_shard: impl Fn(&[I], &mut Receive<T::Record>) -> Result<S> + Sync,
    mut write: impl FnMut(Key, T::Record) -> Result<ControlFlow<()>>,
) -> Result<Vec<S>> {
    if let [shard] = shards {
        return Ok(vec![merge_shard(shard, &mut write)?]);
    }
    if shards.len() > threads {
        let merged_shards = map_in_threads(shards, threads, |shard| {
            let path = temp_dir.new_path(".shard.tsv.gz");
            let mut file = GzipWriter::create(&path, TEMPORARY_FILE_COMPRESSION_LEVEL)?;
            let mut line = String::new();
            let result = merge_shard(shard, &mut |key, record| {
                line.clear();
                table.write_row(&key, &record, &mut line);
                line.push('\n');
                file.write(&line).map(ControlFlow::Continue)
            })?;
            file.finish()?;
            Ok((path, result))
        })?;
        let (paths, results): (Vec<_>, Vec<_>) = merged_shards.into_iter().unzip();
        let mut inputs: Vec<Repeats<T::Record>> = Vec::with_capacity(paths.len());
        for path in &paths {
            inputs.push(Box::new(SortedRows::open(table, path)?));
        }
        pass_on(Merged::new(table, inputs)?, &mut write)?;
        return Ok(results);
    }

    std::thread::scope(|scope| {
        let mut receivers = Vec::with_capacity(shards.len());
        let mut workers = Vec::with_capacity(shards.len());
        for shard in shards {
            let (sender, receiver) = sync_channel(BATCHES_WAITING);
            receivers.push(receiver);
            let merge_shard = &merge_shard;
            workers.push(scope.spawn(move || {
                let mut batch = Vec::with_capacity(BATCH_SIZE);
                let result = merge_shard(shard, &mut |key, record| {
                    batch.push((key, record));
                    if batch.len() < BATCH_SIZE {
                        return Ok(ControlFlow::Continue(()));
                    }
                    let full_batch = std::mem::replace(&mut batch, Vec::with_capacity(BATCH_SIZE));
                    // The main thread stops receiving if there was an error, which it reports
                    Ok(match sender.send(Ok(full_batch)) {
                        Ok(()) => ControlFlow::Continue(()),
                        Err(_) => ControlFlow::Break(()),
                    })
                });
                match result {
                    Ok(result) => {
                        let _ = sender.send(Ok(batch));
                        Some(result)
                    }
                    Err(error) => {
                        let _ = sender.send(Err(error));
                        None
                    }
                }
            }));
        }
        // The receivers are dropped if there is an error, which stops the threads
        let receivers = receivers;
        let inputs = receivers
            .iter()
            .map(|receiver| Box::new(receive_batches(receiver)) as Repeats<T::Record>)
            .collect();
        pass_on(Merged::new(table, inputs)?, &mut write)?;
        for receiver in &receivers {
            for batch in receiver {
                batch?;
            }
        }
        Ok(workers
            .into_iter()
            .map(|worker| match worker.join() {
                Ok(result) => result.expect("a thread that failed has sent its error"),
                Err(panic) => std::panic::resume_unwind(panic),
            })
            .collect())
    })
}

/// Passes the repeats on until there are no more or it is told to stop.
pub fn pass_on<R>(
    repeats: impl Iterator<Item = Result<(Key, R)>>,
    receive: &mut Receive<R>,
) -> Result<()> {
    for repeat in repeats {
        let (key, record) = repeat?;
        if receive(key, record)?.is_break() {
            break;
        }
    }
    Ok(())
}

fn receive_batches<R>(
    receiver: &Receiver<Result<Vec<(Key, R)>>>,
) -> impl Iterator<Item = Result<(Key, R)>> + '_ {
    let mut batch = Vec::new().into_iter();
    std::iter::from_fn(move || loop {
        if let Some(repeat) = batch.next() {
            return Some(Ok(repeat));
        }
        match receiver.recv().ok()? {
            Ok(next_batch) => batch = next_batch.into_iter(),
            Err(error) => return Some(Err(error)),
        }
    })
}

/// Shows how many repeats have been written, on standard error.
pub struct Progress {
    shown: bool,
    rows: u64,
}

impl Progress {
    const ROWS_BETWEEN_UPDATES: u64 = 20_000;

    pub fn new(shown: bool) -> Self {
        Self { shown, rows: 0 }
    }

    pub fn add_row(&mut self) {
        self.rows += 1;
        if self.shown && self.rows % Self::ROWS_BETWEEN_UPDATES == 0 {
            eprint!("\rMerging: {} repeats", with_commas(self.rows));
        }
    }

    pub fn rows(&self) -> u64 {
        self.rows
    }

    pub fn finish(&self) {
        if self.shown {
            eprintln!("\rMerging: {} repeats", with_commas(self.rows));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::order::tests::{repeat, temporary_directory, Numbers};

    /// Merges inputs given as lists of positions on chr1, where input i's records hold the number i.
    fn merge(
        inputs: &[&[u64]],
        threads: usize,
        max_inputs: usize,
        max_rows: usize,
    ) -> Result<Vec<(u64, Vec<u32>)>> {
        let temp_dir = temporary_directory(&format!(
            "merge_{}_{threads}_{max_inputs}_{max_rows}",
            inputs.len()
        ));
        let inputs = inputs
            .iter()
            .enumerate()
            .map(|(index, starts)| (index as u32, *starts))
            .collect();
        let shards = split_into_shards_of(inputs, threads, max_inputs, |_| (1, ""));
        let mut rows = Vec::new();
        merge_shards(
            &Numbers,
            &shards,
            threads,
            &temp_dir,
            |shard: &[(u32, &[u64])], receive| {
                let inputs = shard
                    .iter()
                    .map(|&(index, starts)| {
                        Box::new(starts.iter().map(move |start| match start {
                            0 => crate::failed("a broken input"),
                            _ => Ok(repeat(
                                &format!("L{start}"),
                                &format!("chr1:{start}-{}", start + 1),
                                vec![index],
                            )),
                        })) as Repeats<Vec<u32>>
                    })
                    .collect();
                pass_on(Merged::new(&Numbers, inputs)?, receive)
            },
            |key, mut numbers| {
                numbers.sort_unstable();
                rows.push((key.start, numbers));
                Ok(if rows.len() == max_rows {
                    ControlFlow::Break(())
                } else {
                    ControlFlow::Continue(())
                })
            },
        )?;
        Ok(rows)
    }

    #[test]
    fn threads_and_shards_do_not_change_the_result() {
        let inputs: [&[u64]; 5] = [&[1, 5, 9], &[5, 7], &[], &[1, 5, 7, 11], &[9]];
        let expected = [
            (1, vec![0, 3]),
            (5, vec![0, 1, 3]),
            (7, vec![1, 3]),
            (9, vec![0, 4]),
            (11, vec![3]),
        ];
        for (threads, max_inputs) in [(1, 10), (2, 10), (5, 10), (9, 10), (1, 2), (2, 2)] {
            assert_eq!(
                merge(&inputs, threads, max_inputs, usize::MAX).unwrap(),
                expected,
                "{threads} {max_inputs}"
            );
            assert_eq!(
                merge(&inputs, threads, max_inputs, 2).unwrap(),
                expected[..2],
                "{threads} {max_inputs}"
            );
        }
    }

    #[test]
    fn many_batches_are_handed_over_in_order() {
        let starts: Vec<u64> = (1..5000).collect();
        let odd: Vec<u64> = starts
            .iter()
            .copied()
            .filter(|start| start % 2 == 1)
            .collect();
        for threads in [1, 2] {
            let rows = merge(&[&starts, &odd], threads, 10, usize::MAX).unwrap();
            assert_eq!(
                rows.iter().map(|(start, _)| *start).collect::<Vec<_>>(),
                starts
            );
            assert!(rows
                .iter()
                .all(|(start, numbers)| numbers.len() == 1 + (*start % 2) as usize));
        }
    }

    #[test]
    fn an_error_in_any_input_stops_the_merge() {
        let long: Vec<u64> = (1..5000).collect();
        let broken_at_the_end: Vec<u64> = (1..3000).chain([0]).collect();
        for (threads, max_inputs) in [(1, 10), (3, 10), (1, 2)] {
            for broken in [&[0][..], &broken_at_the_end] {
                let result = merge(&[&long, broken, &long], threads, max_inputs, usize::MAX);
                assert_eq!(
                    result.unwrap_err().to_string(),
                    "a broken input",
                    "{threads} {max_inputs}"
                );
            }
        }
    }

    #[test]
    fn shards_have_similar_total_sizes() {
        assert_eq!(
            split_into_shards_of(vec![1, 9, 5, 4], 2, 10, |size| (*size, "")),
            [vec![9, 1], vec![5, 4]]
        );
        assert_eq!(
            split_into_shards_of(vec![1, 9, 5, 4, 7], 1, 2, |size| (*size, "")).len(),
            3
        );
        assert_eq!(
            split_into_shards_of(vec![1, 9], 8, 10, |size| (*size, "")).len(),
            2
        );
    }
}
