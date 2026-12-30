//! Counts of integer elements such as read sizes (port of `core/CountTable.{hh,cpp}`).

use std::collections::BTreeMap;
use std::fmt;

/// Element → count, iterated in ascending element order.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CountTable {
    elements_to_counts: BTreeMap<i32, i32>,
}

impl From<BTreeMap<i32, i32>> for CountTable {
    fn from(elements_to_counts: BTreeMap<i32, i32>) -> Self {
        Self { elements_to_counts }
    }
}

impl CountTable {
    /// An empty table.
    pub fn new() -> Self {
        Self::default()
    }

    /// The count of an element, 0 if absent (`core/CountTable.cpp:34-41`).
    pub fn count_of(&self, element: i32) -> i32 {
        self.elements_to_counts.get(&element).copied().unwrap_or(0)
    }

    /// Adds `increment` to the count of an element (`core/CountTable.cpp:52-60`; C++'s default increment is 1).
    ///
    /// # Panics
    /// If `increment` is not positive (C++ throws `std::logic_error`; every caller passes a positive count).
    pub fn increment_count_of(&mut self, element: i32, increment: i32) {
        assert!(increment > 0, "CountTables require positive increments");
        *self.elements_to_counts.entry(element).or_insert(0) += increment;
    }

    /// Sets the count of an element; a count of 0 removes it (`core/CountTable.cpp:43-50`).
    pub fn set_count_of(&mut self, element: i32, count: i32) {
        if count == 0 {
            self.elements_to_counts.remove(&element);
        } else {
            self.elements_to_counts.insert(element, count);
        }
    }

    /// The elements in the table, in ascending order (`core/CountTable.cpp:62-71`).
    pub fn elements_with_nonzero_counts(&self) -> Vec<i32> {
        self.elements_to_counts.keys().copied().collect()
    }

    /// (element, count) pairs in ascending element order.
    pub fn iter(&self) -> impl Iterator<Item = (i32, i32)> + '_ {
        self.elements_to_counts
            .iter()
            .map(|(&element, &count)| (element, count))
    }
}

impl fmt::Display for CountTable {
    /// "(element, count), (element, count)", or "()" for an empty table (`core/CountTable.cpp:83-106`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.elements_to_counts.is_empty() {
            return f.write_str("()");
        }
        for (index, (element, count)) in self.iter().enumerate() {
            if index > 0 {
                f.write_str(", ")?;
            }
            write!(f, "({element}, {count})")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // CountTableTest.cpp (TruncatingCounts is not ported: it tests collapseTopElements, which is not ported)

    #[test]
    fn typical_count_table_initialized() {
        let count_table = CountTable::from(BTreeMap::from([(1, 2), (3, 5)]));
        assert_eq!(2, count_table.count_of(1));
        assert_eq!(0, count_table.count_of(2));
        assert_eq!(5, count_table.count_of(3));
    }

    #[test]
    fn typical_operations_table_updated() {
        let mut count_table = CountTable::new();
        count_table.increment_count_of(4, 1);
        assert_eq!(1, count_table.count_of(4));

        count_table.set_count_of(4, 3);
        assert_eq!(3, count_table.count_of(4));
    }

    #[test]
    fn typical_count_table_elements_obtained() {
        let mut count_table = CountTable::from(BTreeMap::from([(1, 2), (3, 5), (7, 15)]));
        count_table.set_count_of(3, 0);
        assert_eq!(vec![1, 7], count_table.elements_with_nonzero_counts());
    }

    // Rust-only tests

    #[test]
    fn tables_are_printed_like_the_json_count_strings() {
        assert_eq!(CountTable::new().to_string(), "()");
        let count_table = CountTable::from(BTreeMap::from([(12, 3), (-1, 1)]));
        assert_eq!(count_table.to_string(), "(-1, 1), (12, 3)");
    }

    #[test]
    #[should_panic(expected = "CountTables require positive increments")]
    fn a_zero_increment_panics() {
        CountTable::new().increment_count_of(1, 0);
    }
}
