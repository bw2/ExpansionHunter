//! Counts of the reads consistent with a repeat allele (port of `core/ReadSupportCalculator.{hh,cpp}`). The C++ unit
//! test of this class is disabled, so it is not ported; the Rust tests below cover the three counts.

use crate::core::count_table::CountTable;

/// Read support for repeat alleles from the spanning, flanking and in-repeat read count tables
/// (`ReadSupportCalculator.hh:33-56`)
#[derive(Debug, Clone, Copy)]
pub struct ReadSupportCalculator<'a> {
    spanning_read_counts: &'a CountTable,
    flanking_read_counts: &'a CountTable,
    inrepeat_read_counts: &'a CountTable,
}

/// Total count of the sizes not longer than the allele (`countConsistentReads`, `ReadSupportCalculator.cpp:30-47`)
fn count_consistent_reads(table: &CountTable, allele_size: i32) -> i32 {
    table
        .iter()
        .filter(|&(size, _)| size <= allele_size)
        .map(|(_, count)| count)
        .sum()
}

impl<'a> ReadSupportCalculator<'a> {
    pub fn new(
        spanning_read_counts: &'a CountTable,
        flanking_read_counts: &'a CountTable,
        inrepeat_read_counts: &'a CountTable,
    ) -> Self {
        Self {
            spanning_read_counts,
            flanking_read_counts,
            inrepeat_read_counts,
        }
    }

    /// Spanning reads of exactly the allele size (`ReadSupportCalculator.cpp:51-54`)
    pub fn get_count_of_consistent_spanning_reads(&self, allele_size: i32) -> i32 {
        self.spanning_read_counts.count_of(allele_size)
    }

    /// Flanking reads not longer than the allele (`ReadSupportCalculator.cpp:56-59`)
    pub fn get_count_of_consistent_flanking_reads(&self, allele_size: i32) -> i32 {
        count_consistent_reads(self.flanking_read_counts, allele_size)
    }

    /// In-repeat reads not longer than the allele (`ReadSupportCalculator.cpp:61-64`)
    pub fn get_count_of_consistent_repeat_reads(&self, allele_size: i32) -> i32 {
        count_consistent_reads(self.inrepeat_read_counts, allele_size)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    #[test]
    fn reads_consistent_with_an_allele_are_counted() {
        let spanning = CountTable::from(BTreeMap::from([(3, 4), (5, 2)]));
        let flanking = CountTable::from(BTreeMap::from([(1, 1), (3, 2), (6, 7)]));
        let inrepeat = CountTable::from(BTreeMap::from([(10, 3)]));
        let calculator = ReadSupportCalculator::new(&spanning, &flanking, &inrepeat);

        assert_eq!(calculator.get_count_of_consistent_spanning_reads(3), 4);
        assert_eq!(calculator.get_count_of_consistent_spanning_reads(4), 0);
        assert_eq!(calculator.get_count_of_consistent_flanking_reads(3), 3);
        assert_eq!(calculator.get_count_of_consistent_flanking_reads(6), 10);
        assert_eq!(calculator.get_count_of_consistent_repeat_reads(9), 0);
        assert_eq!(calculator.get_count_of_consistent_repeat_reads(10), 3);
    }
}
