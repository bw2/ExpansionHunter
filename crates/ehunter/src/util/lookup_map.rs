//! A hash map that can be used only for lookups.
//!
//! The iteration order of a hash map is arbitrary, so it must never feed output, ordering or floating-point sums.
//! `LookupMap` wraps an FxHash map and exposes no way to iterate it. This module is the only place in the crate allowed
//! to hold a raw hash map (`crates/clippy.toml` disallows `std::collections::HashMap`).
#![allow(clippy::disallowed_types)]

use std::borrow::Borrow;
use std::hash::Hash;

use rustc_hash::FxHashMap;

/// A lookup-only hash map: get, insert, remove and membership, but no iteration.
#[derive(Debug, Clone)]
pub struct LookupMap<K, V>(FxHashMap<K, V>);

impl<K: Hash + Eq, V> Default for LookupMap<K, V> {
    fn default() -> Self {
        Self(FxHashMap::default())
    }
}

impl<K: Hash + Eq, V> LookupMap<K, V> {
    /// An empty map.
    pub fn new() -> Self {
        Self::default()
    }

    /// The value stored for `key`, if any.
    pub fn get<Q>(&self, key: &Q) -> Option<&V>
    where
        K: Borrow<Q>,
        Q: Hash + Eq + ?Sized,
    {
        self.0.get(key)
    }

    /// Stores `value` for `key`, returning the value it replaces.
    pub fn insert(&mut self, key: K, value: V) -> Option<V> {
        self.0.insert(key, value)
    }

    /// Whether the map holds a value for `key`.
    pub fn contains_key<Q>(&self, key: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: Hash + Eq + ?Sized,
    {
        self.0.contains_key(key)
    }

    /// Removes and returns the value stored for `key`.
    pub fn remove<Q>(&mut self, key: &Q) -> Option<V>
    where
        K: Borrow<Q>,
        Q: Hash + Eq + ?Sized,
    {
        self.0.remove(key)
    }

    /// Number of entries.
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Whether the map is empty.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Removes every entry.
    pub fn clear(&mut self) {
        self.0.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::LookupMap;

    #[test]
    fn lookups_insertions_and_removals() {
        let mut map: LookupMap<String, i32> = LookupMap::new();
        assert!(map.is_empty());
        assert_eq!(map.insert("chr1".to_string(), 0), None);
        assert_eq!(map.insert("chr1".to_string(), 1), Some(0));
        assert_eq!(map.get("chr1"), Some(&1));
        assert!(map.contains_key("chr1"));
        assert_eq!(map.len(), 1);
        assert_eq!(map.remove("chr1"), Some(1));
        assert!(!map.contains_key("chr1"));
        map.insert("chr2".to_string(), 3);
        map.clear();
        assert!(map.is_empty());
    }
}
