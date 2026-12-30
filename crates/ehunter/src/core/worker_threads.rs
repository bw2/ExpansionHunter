//! Threads with large stacks, and a work queue that a fixed number of them share (port of `core/WorkerThreads.hh` and
//! of `runWorkQueue`, `sample/HtsLowMemStreamingSampleAnalysis.hh:47-90`).

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::thread;

use crate::{Error, Result};

/// The stack size of every thread that reads a BAM or CRAM file. htslib's CRAM 3.1 rANS decoders overflow the stack
/// that threads other than the main one get by default (512 KB on macOS for C++ threads, 2 MB for Rust threads);
/// htslib gives its own pool threads at least 3 MB for the same reason (`core/WorkerThreads.hh:34-40`).
pub const LARGE_STACK_SIZE: usize = 8 * 1024 * 1024;

/// A builder for a thread with a [`LARGE_STACK_SIZE`] stack, the counterpart of `LargeStackThread`
/// (`core/WorkerThreads.hh:34-107`). Start the thread with `spawn` or `spawn_scoped`.
pub fn large_stack_thread() -> thread::Builder {
    thread::Builder::new().stack_size(LARGE_STACK_SIZE)
}

/// Hands out the items of [`run_work_queue`] to its workers.
pub struct WorkQueue {
    next_item: AtomicUsize,
    item_count: usize,
    is_worker_failed: AtomicBool,
}

impl WorkQueue {
    /// The next unclaimed item, or `None` once every item is claimed or a worker has failed
    /// (`sample/HtsLowMemStreamingSampleAnalysis.hh:52-59`).
    pub fn claim_next(&self) -> Option<usize> {
        if self.is_worker_failed.load(Ordering::SeqCst) {
            return None;
        }
        let item = self.next_item.fetch_add(1, Ordering::Relaxed);
        (item < self.item_count).then_some(item)
    }
}

/// Runs `worker(w, queue)` for every worker index `w` below `worker_count`, each on its own large-stack thread, and
/// waits for all of them. The workers claim the items `0..item_count` from the queue in order; once a worker fails, the
/// queue hands out no more items. Returns the error of the first worker (in worker order) that failed, after logging
/// "<phase> worker <w> failed". Port of `runWorkQueue` (`sample/HtsLowMemStreamingSampleAnalysis.hh:47-90`).
///
/// If a thread can't be started, the workers already running stop claiming items and the error is returned once they
/// have finished (C++ terminates the program).
pub fn run_work_queue<F>(
    worker_count: usize,
    item_count: usize,
    phase_name: &str,
    worker: F,
) -> Result<()>
where
    F: Fn(usize, &WorkQueue) -> Result<()> + Sync,
{
    let queue = WorkQueue {
        next_item: AtomicUsize::new(0),
        item_count,
        is_worker_failed: AtomicBool::new(false),
    };
    let (results, spawn_error) = thread::scope(|scope| {
        let mut threads = Vec::with_capacity(worker_count);
        let mut spawn_error = None;
        for w in 0..worker_count {
            let (queue, worker) = (&queue, &worker);
            let spawned = large_stack_thread().spawn_scoped(scope, move || {
                let result = worker(w, queue);
                if result.is_err() {
                    queue.is_worker_failed.store(true, Ordering::SeqCst);
                }
                result
            });
            match spawned {
                Ok(thread) => threads.push(thread),
                Err(error) => {
                    queue.is_worker_failed.store(true, Ordering::SeqCst);
                    spawn_error = Some(Error::msg(format!("Failed to start a thread: {error}")));
                    break;
                }
            }
        }
        let results: Vec<Result<()>> = threads
            .into_iter()
            .map(|thread| {
                thread
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
            })
            .collect();
        (results, spawn_error)
    });
    if let Some(error) = spawn_error {
        return Err(error);
    }
    for (w, result) in results.into_iter().enumerate() {
        if let Err(error) = result {
            log::error!("{phase_name} worker {w} failed");
            return Err(error);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::time::Duration;

    use super::*;

    // WorkerThreadsTest.cpp

    const BUFFER_SIZE: usize = 4 * 1024 * 1024;
    const PAGE_SIZE: usize = 4096;

    /// Writes and reads back one byte per page of a 4 MB stack buffer: twice the 2 MB a Rust thread gets by default
    /// (8x the 512 KB of a C++ std::thread on macOS), where it crashes.
    fn use_four_megabytes_of_stack(seed: i32) -> i32 {
        let mut buffer = [0u8; BUFFER_SIZE];
        for (page, offset) in (0..BUFFER_SIZE).step_by(PAGE_SIZE).enumerate() {
            buffer[offset] = (seed + page as i32) as u8;
        }
        std::hint::black_box(&mut buffer);
        (0..BUFFER_SIZE)
            .step_by(PAGE_SIZE)
            .map(|offset| i32::from(buffer[offset]))
            .sum()
    }

    #[test]
    fn runs_a_function_that_needs_more_stack_than_a_default_thread_gets() {
        let result = large_stack_thread()
            .spawn(|| use_four_megabytes_of_stack(7))
            .unwrap()
            .join()
            .unwrap();
        // The test thread's own stack is too small to call the function here, so the sum is computed directly
        let expected: i32 = (0..BUFFER_SIZE / PAGE_SIZE)
            .map(|page| i32::from((7 + page as i32) as u8))
            .sum();
        assert_eq!(expected, result);
    }

    #[test]
    fn passes_borrowed_arguments_and_can_be_moved_in_a_vector() {
        let mut first_sum = 0;
        let mut second_sum = 0;
        let add = |sum: &mut i32, value: i32| *sum += value;
        thread::scope(|scope| {
            let mut threads = Vec::new(); // no reserve, so adding the second thread moves the first
            threads.push(
                large_stack_thread()
                    .spawn_scoped(scope, || add(&mut first_sum, 1))
                    .unwrap(),
            );
            threads.push(
                large_stack_thread()
                    .spawn_scoped(scope, || add(&mut second_sum, 2))
                    .unwrap(),
            );
            for thread in threads {
                thread.join().unwrap();
            }
        });
        assert_eq!(1, first_sum);
        assert_eq!(2, second_sum);
    }

    #[test]
    fn stops_claiming_items_once_a_worker_fails_and_returns_its_error() {
        // Worker 0 fails on its first item. Worker 1 starts claiming items only then, and spends a millisecond on each,
        // so without the failure flag it would work through all the other items.
        let item_count = 1000;
        let is_worker0_failing = AtomicBool::new(false);
        let items_done_by_worker1 = AtomicUsize::new(0);
        let result = run_work_queue(2, item_count, "Test", |w, queue| {
            if w == 0 {
                queue.claim_next();
                is_worker0_failing.store(true, Ordering::SeqCst);
                return Err(Error::msg("worker 0 failed"));
            }
            while !is_worker0_failing.load(Ordering::SeqCst) {
                thread::yield_now();
            }
            while queue.claim_next().is_some() {
                items_done_by_worker1.fetch_add(1, Ordering::SeqCst);
                thread::sleep(Duration::from_millis(1));
            }
            Ok(())
        });

        assert_eq!(result.unwrap_err().to_string(), "worker 0 failed");
        assert!(items_done_by_worker1.load(Ordering::SeqCst) < item_count - 1);
    }

    // Rust-only tests

    #[test]
    fn every_item_is_claimed_exactly_once() {
        let claims: Vec<AtomicUsize> = (0..500).map(|_| AtomicUsize::new(0)).collect();
        run_work_queue(4, claims.len(), "Test", |_, queue| {
            while let Some(item) = queue.claim_next() {
                claims[item].fetch_add(1, Ordering::Relaxed);
            }
            Ok(())
        })
        .unwrap();
        assert!(claims
            .iter()
            .all(|count| count.load(Ordering::Relaxed) == 1));
        run_work_queue(0, 10, "Test", |_, _| -> Result<()> { unreachable!() }).unwrap();
    }
}
