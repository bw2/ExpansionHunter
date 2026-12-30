//! Sequence graphs, paths and graph alignment (port of the graph-tools subset ExpansionHunter uses).
//!
//! The module layout mirrors graph-tools (`graphutils`, `graphcore`, `graphalign`). Differences from the C++ API:
//!
//! - Paths do not hold a graph pointer; every method that needs the graph takes `&Graph`.
//! - Functions that throw an exception in C++ return [`Result`]; the error message is the C++ `what()` text.
//! - An index or position out of bounds (a node index of a path, or an alignment that runs past its sequence) also
//!   throws in C++, but only a programming error causes it, so it panics here, in every build.
//! - Checks that the C++ compiles out under `NDEBUG` (path validity, node-id checks on the hot graph accessors) run
//!   only when `debug_assertions` are on, and panic too.

mod cxx;
pub mod error;
pub mod graphalign;
pub mod graphcore;
pub mod graphutils;
#[cfg(any(test, feature = "test-support"))]
pub mod test_support;

pub use error::{Error, Result};
pub use graphalign::gapped_aligner::GappedGraphAligner;
pub use graphalign::graph_alignment::GraphAlignment;
pub use graphalign::linear_alignment::Alignment;
pub use graphalign::operation::{Operation, OperationType};
pub use graphalign::pinned_dag_aligner::PinnedDagAligner;
pub use graphcore::graph::{Graph, NodeId, ReverseGraph};
pub use graphcore::path::Path;

#[cfg(test)]
pub(crate) mod test_util {
    use std::panic::{catch_unwind, AssertUnwindSafe};

    /// Stands in for gtest's `EXPECT_ANY_THROW` on code whose C++ exception is a panic in Rust
    pub(crate) fn assert_panics<R>(f: impl FnOnce() -> R) {
        assert!(
            catch_unwind(AssertUnwindSafe(f)).is_err(),
            "expected a panic"
        );
    }
}
