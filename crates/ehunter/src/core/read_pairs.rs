//! Reads paired up by fragment (port of `core/ReadPairs.{hh,cpp}`).

use std::collections::BTreeMap;

use crate::core::read::{FragmentId, FullRead, FullReadPair};
use crate::{Error, Result};

/// The read pairs of a locus by fragment id (`FullReadPairs`, `core/ReadPairs.hh:39-67`). C++ keeps them in an
/// `unordered_map`; here they are visited in fragment-id order (mirrored by oracle patch P1).
#[derive(Debug, Clone, Default)]
pub struct FullReadPairs {
    pairs: BTreeMap<FragmentId, FullReadPair>,
    num_reads: usize,
}

impl FullReadPairs {
    /// Adds a read to its fragment's pair, unless the pair already has a read with its mate number
    /// (`Add`, `core/ReadPairs.cpp:32-50`).
    pub fn add(&mut self, read: FullRead) {
        let pair = self
            .pairs
            .entry(read.r.fragment_id().to_owned())
            .or_default();
        let slot = if read.r.is_first_mate() {
            &mut pair.first_mate
        } else {
            &mut pair.second_mate
        };
        if slot.is_none() {
            *slot = Some(read);
            self.num_reads += 1;
        }
    }

    /// Adds the missing mate of a fragment already present. Fails if the fragment is absent or already has a read
    /// with the mate's number, which the callers' mate lookups never produce (`AddMateToExistingRead`,
    /// `core/ReadPairs.cpp:52-69`).
    pub fn add_mate_to_existing_read(&mut self, mate: FullRead) -> Result<()> {
        let pair = self.pairs.get_mut(mate.r.fragment_id());
        let slot = pair.map(|pair| {
            if mate.r.is_first_mate() {
                &mut pair.first_mate
            } else {
                &mut pair.second_mate
            }
        });
        match slot {
            Some(slot @ None) => {
                *slot = Some(mate);
                self.num_reads += 1;
                Ok(())
            }
            _ => Err(Error::msg("Unable to find read placement")),
        }
    }

    /// The number of reads in all pairs (`NumReads`)
    pub fn num_reads(&self) -> usize {
        self.num_reads
    }

    /// The pairs in fragment-id order
    pub fn pairs(&self) -> impl Iterator<Item = &FullReadPair> {
        self.pairs.values()
    }

    /// Takes the pairs out, in fragment-id order
    pub fn into_pairs(self) -> impl Iterator<Item = FullReadPair> {
        self.pairs.into_values()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::read::{LinearAlignmentStats, MateNumber, Read, ReadId};

    fn full_read(fragment_id: &str, mate_number: MateNumber, bases: &str) -> FullRead {
        FullRead {
            r: Read::new(
                ReadId::new(fragment_id.to_string(), mate_number).unwrap(),
                bases.to_string(),
                false,
            )
            .unwrap(),
            s: LinearAlignmentStats::default(),
        }
    }

    #[test]
    fn reads_are_paired_by_fragment_and_visited_in_fragment_id_order() {
        let mut read_pairs = FullReadPairs::default();
        read_pairs.add(full_read("frag2", MateNumber::SecondMate, "AC"));
        read_pairs.add(full_read("frag1", MateNumber::FirstMate, "GT"));
        read_pairs.add(full_read("frag2", MateNumber::FirstMate, "CA"));
        // A second read with the same mate number is ignored
        read_pairs.add(full_read("frag2", MateNumber::FirstMate, "TT"));
        assert_eq!(read_pairs.num_reads(), 3);

        let pairs: Vec<&FullReadPair> = read_pairs.pairs().collect();
        assert_eq!(pairs.len(), 2);
        assert!(pairs[0].first_mate.is_some() && pairs[0].second_mate.is_none());
        assert_eq!(pairs[1].first_mate.as_ref().unwrap().r.sequence(), "CA");
        assert_eq!(pairs[1].second_mate.as_ref().unwrap().r.sequence(), "AC");
    }

    #[test]
    fn a_mate_fills_only_the_empty_slot_of_an_existing_fragment() {
        let mut read_pairs = FullReadPairs::default();
        read_pairs.add(full_read("frag1", MateNumber::FirstMate, "GT"));
        read_pairs
            .add_mate_to_existing_read(full_read("frag1", MateNumber::SecondMate, "AC"))
            .unwrap();
        assert_eq!(read_pairs.num_reads(), 2);
        for mate in [
            full_read("frag1", MateNumber::SecondMate, "AC"),
            full_read("frag2", MateNumber::SecondMate, "AC"),
        ] {
            assert_eq!(
                read_pairs
                    .add_mate_to_existing_read(mate)
                    .unwrap_err()
                    .to_string(),
                "Unable to find read placement"
            );
        }
        assert_eq!(read_pairs.num_reads(), 2);
    }
}
