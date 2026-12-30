//! A binned bit mask over the genome, for fast read screening (port of `sample/GenomeMask.{hh,cpp}`).

/// Bins are 2^10 = 1,024 bases (`binPos`, `sample/GenomeMask.cpp:31-35`).
const BIN_SIZE_LOG2: u32 = 10;

/// The bin of a position. A negative position maps to a bin past any mask, as C++'s conversion to `size_t` does.
fn bin_pos(pos: i64) -> u64 {
    (pos >> BIN_SIZE_LOG2) as u64
}

/// Marks the 1 kb bins that overlap target regions (`GenomeMask`, `sample/GenomeMask.hh:30-41`).
#[derive(Debug, Clone, Default)]
pub struct GenomeMask {
    mask: Vec<Vec<bool>>,
}

impl GenomeMask {
    /// An empty mask.
    pub fn new() -> Self {
        Self::default()
    }

    /// Marks every bin from the one holding `start` to the one holding `stop` (both inclusive). A region on a negative
    /// contig index (an assertion in C++) is ignored. Port of `addRegion` (`sample/GenomeMask.cpp:49-69`).
    pub fn add_region(&mut self, contig_id: i32, start: i64, stop: i64) {
        debug_assert!(start <= stop && start >= 0 && contig_id >= 0);
        let Ok(contig_index) = usize::try_from(contig_id) else {
            return;
        };
        if contig_index >= self.mask.len() {
            self.mask.resize(contig_index + 1, Vec::new());
        }
        let contig_mask = &mut self.mask[contig_index];
        let stop_bin = bin_pos(stop);
        if stop_bin >= contig_mask.len() as u64 {
            contig_mask.resize(stop_bin as usize + 1, false);
        }
        for bin in bin_pos(start)..=stop_bin {
            contig_mask[bin as usize] = true;
        }
    }

    /// Whether the bin holding `pos` is marked; false for a negative (unplaced) contig index. Port of `query`
    /// (`sample/GenomeMask.cpp:38-47`).
    pub fn query(&self, contig_id: i32, pos: i64) -> bool {
        let Some(contig_mask) = usize::try_from(contig_id)
            .ok()
            .and_then(|contig_index| self.mask.get(contig_index))
        else {
            return false;
        };
        usize::try_from(bin_pos(pos))
            .ok()
            .and_then(|bin| contig_mask.get(bin))
            .copied()
            .unwrap_or(false)
    }
}

#[cfg(test)]
mod tests {
    use super::GenomeMask;

    // GenomeMaskTest.cpp

    const BIN_SIZE: i64 = 1 << 16;

    #[test]
    fn covered() {
        let mut mask = GenomeMask::new();
        mask.add_region(1, 10 * BIN_SIZE + 1000, 11 * BIN_SIZE + 10);
        mask.add_region(1, 10 * BIN_SIZE, 10 * BIN_SIZE + 100);

        assert!(mask.query(1, 10 * BIN_SIZE));
        assert!(mask.query(1, 10 * BIN_SIZE + 50));
        assert!(mask.query(1, 11 * BIN_SIZE + 10));
        assert!(!mask.query(1, 12 * BIN_SIZE));
        assert!(!mask.query(1, 10 * BIN_SIZE - 1));
    }

    #[test]
    fn not_covered() {
        let mut mask = GenomeMask::new();
        mask.add_region(0, 10 * BIN_SIZE, 10 * BIN_SIZE + 100);
        mask.add_region(2, 10 * BIN_SIZE + 1000, 11 * BIN_SIZE + 10);

        assert!(!mask.query(1, 10 * BIN_SIZE));
        assert!(!mask.query(3, 10 * BIN_SIZE));
        assert!(!mask.query(2, 12 * BIN_SIZE));
        assert!(!mask.query(2, 100 * BIN_SIZE));
        assert!(mask.query(0, 10 * BIN_SIZE + 50));
    }

    #[test]
    fn out_of_bounds() {
        let mut mask = GenomeMask::new();
        mask.add_region(0, 10 * BIN_SIZE, 10 * BIN_SIZE + 100);
        mask.add_region(2, 10 * BIN_SIZE + 1000, 11 * BIN_SIZE + 10);

        assert!(!mask.query(100, 10));
        assert!(!mask.query(1, 0));
    }

    // Rust-only tests

    #[test]
    fn bins_are_1_kb_and_unplaced_reads_are_never_masked() {
        let mut mask = GenomeMask::new();
        mask.add_region(0, 2048, 2048);
        assert!(!mask.query(0, 2047));
        assert!(mask.query(0, 2048));
        assert!(mask.query(0, 3071));
        assert!(!mask.query(0, 3072));
        assert!(!mask.query(-1, 2048));
        assert!(!mask.query(0, -1));
    }
}
