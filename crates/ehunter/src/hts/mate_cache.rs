//! A compact cache of reads keyed by read id, for the mates that are looked up later (port of `MateCache`,
//! `sample/MateExtractor.{hh,cpp}`).
//!
//! The table is open-addressed (linear probing over a power-of-two bucket array) and holds no hash-map type, so
//! nothing iterates in hash order: lookups only, and the shard merge walks each shard's entries in insertion order.

use crate::core::read::{FullRead, LinearAlignmentStats, MateNumber, Read, ReadId};
use crate::{Error, Result};

const EMPTY_BUCKET: u32 = u32::MAX;

const FLAG_IS_REVERSED: u8 = 1 << 0;
const FLAG_IS_PAIRED: u8 = 1 << 1;
const FLAG_IS_MAPPED: u8 = 1 << 2;
const FLAG_IS_MATE_MAPPED: u8 = 1 << 3;
const FLAG_IS_SUPPLEMENTARY: u8 = 1 << 4;
const FLAG_IS_SECONDARY: u8 = 1 << 5;
const FLAG_IS_DUPLICATE: u8 = 1 << 6;
const FLAG_IS_QC_FAIL: u8 = 1 << 7;

const META_IS_SECOND_MATE: u8 = 1 << 0;
const META_RAW_ASCII_SEQ: u8 = 1 << 1;

/// The 10 symbols the read decoder produces for standard reads, packed 4 bits each (`kDecode4Bit`,
/// `sample/MateExtractor.cpp:46`). Any other symbol stores the whole sequence as raw bytes.
const DECODE_4BIT: [u8; 10] = *b"ACGTNacgtn";

/// `encodeBase4Bit` (`sample/MateExtractor.cpp:48-64`)
fn encode_base_4bit(base: u8) -> Option<u8> {
    DECODE_4BIT
        .iter()
        .position(|&symbol| symbol == base)
        .map(|code| code as u8)
}

/// One cached read; the variable-length parts live in the cache's pools (`MateCache::Entry`,
/// `sample/MateExtractor.hh:102-118`).
#[derive(Debug, Clone, Copy)]
struct Entry {
    hash: u64,
    qname_offset: u64,
    seq_offset: u64,
    cigar_offset: u64,
    chrom_id: i32,
    pos: i32,
    mapq: i32,
    mate_chrom_id: i32,
    mate_pos: i32,
    seq_len: u32,
    qname_len: u16,
    cigar_len: u16,
    flags: u8,
    meta: u8,
}

/// Reads keyed by (fragment id, mate number), without duplicates (`MateCache`, `sample/MateExtractor.hh:62-134`).
#[derive(Debug, Default)]
pub struct MateCache {
    entries: Vec<Entry>,
    buckets: Vec<u32>,
    qname_pool: Vec<u8>,
    seq_pool: Vec<u8>,
    cigar_pool: Vec<u32>,
}

impl MateCache {
    /// An empty cache.
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of cached reads.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Whether the cache is empty.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// FNV-1a over the name and the mate number, then the Murmur3 64-bit finalizer (`computeHash`,
    /// `sample/MateExtractor.cpp:77-94`).
    fn compute_hash(qname: &[u8], is_second_mate: bool) -> u64 {
        const FNV_PRIME: u64 = 1_099_511_628_211;
        let mut hash = qname
            .iter()
            .fold(14_695_981_039_346_656_037_u64, |hash, &byte| {
                (hash ^ u64::from(byte)).wrapping_mul(FNV_PRIME)
            });
        hash ^= if is_second_mate { 2 } else { 1 };
        hash = hash.wrapping_mul(FNV_PRIME);
        hash ^= hash >> 33;
        hash = hash.wrapping_mul(0xff51_afd7_ed55_8ccd);
        hash ^= hash >> 33;
        hash = hash.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
        hash ^ (hash >> 33)
    }

    fn qname_of(&self, entry: &Entry) -> &[u8] {
        let start = entry.qname_offset as usize;
        &self.qname_pool[start..start + usize::from(entry.qname_len)]
    }

    /// `keyMatches` (`sample/MateExtractor.cpp:96-104`)
    fn key_matches(&self, entry: &Entry, qname: &[u8], is_second_mate: bool) -> bool {
        let entry_is_second = entry.meta & META_IS_SECOND_MATE != 0;
        entry_is_second == is_second_mate && self.qname_of(entry) == qname
    }

    /// Linear probe from the hash's home slot: the slot holding the matching entry, or the empty slot where it would
    /// go. Requires buckets. Port of `findSlot` (`sample/MateExtractor.cpp:106-120`).
    fn find_slot(&self, hash: u64, qname: &[u8], is_second_mate: bool) -> usize {
        let mask = self.buckets.len() - 1;
        let mut slot = hash as usize & mask;
        while self.buckets[slot] != EMPTY_BUCKET {
            let entry = &self.entries[self.buckets[slot] as usize];
            if entry.hash == hash && self.key_matches(entry, qname, is_second_mate) {
                break;
            }
            slot = (slot + 1) & mask;
        }
        slot
    }

    /// `findEntryIndex` (`sample/MateExtractor.cpp:122-131`)
    fn find_entry_index(&self, read_id: &ReadId) -> u32 {
        if self.buckets.is_empty() {
            return EMPTY_BUCKET;
        }
        let qname = read_id.fragment_id().as_bytes();
        let is_second = read_id.mate_number() == MateNumber::SecondMate;
        self.buckets[self.find_slot(Self::compute_hash(qname, is_second), qname, is_second)]
    }

    /// `decodeEntry` (`sample/MateExtractor.cpp:133-183`)
    fn decode_entry(&self, entry: &Entry) -> FullRead {
        let fragment_id = String::from_utf8_lossy(self.qname_of(entry)).into_owned();
        let mate_number = if entry.meta & META_IS_SECOND_MATE != 0 {
            MateNumber::SecondMate
        } else {
            MateNumber::FirstMate
        };

        let seq_len = entry.seq_len as usize;
        let source = &self.seq_pool[entry.seq_offset as usize..];
        let sequence: Vec<u8> = if entry.meta & META_RAW_ASCII_SEQ != 0 {
            source[..seq_len].to_vec()
        } else {
            (0..seq_len)
                .map(|index| {
                    let byte = source[index >> 1];
                    let code = if index & 1 == 0 {
                        byte & 0x0f
                    } else {
                        byte >> 4
                    };
                    DECODE_4BIT[usize::from(code)]
                })
                .collect()
        };
        // The cache stores only reads built by Read::new, so the id and sequence are not empty
        let read = Read::new(
            ReadId::new(fragment_id, mate_number).expect("cached reads have a fragment id"),
            String::from_utf8_lossy(&sequence).into_owned(),
            entry.flags & FLAG_IS_REVERSED != 0,
        )
        .expect("cached reads have a sequence");

        let cigar_start = entry.cigar_offset as usize;
        let stats = LinearAlignmentStats {
            chrom_id: entry.chrom_id,
            pos: entry.pos,
            mapq: entry.mapq,
            mate_chrom_id: entry.mate_chrom_id,
            mate_pos: entry.mate_pos,
            is_paired: entry.flags & FLAG_IS_PAIRED != 0,
            is_mapped: entry.flags & FLAG_IS_MAPPED != 0,
            is_mate_mapped: entry.flags & FLAG_IS_MATE_MAPPED != 0,
            is_supplementary_alignment: entry.flags & FLAG_IS_SUPPLEMENTARY != 0,
            is_secondary_alignment: entry.flags & FLAG_IS_SECONDARY != 0,
            is_flagged_as_duplicate: entry.flags & FLAG_IS_DUPLICATE != 0,
            is_flagged_as_failing_quality_checks: entry.flags & FLAG_IS_QC_FAIL != 0,
            cigar: self.cigar_pool[cigar_start..cigar_start + usize::from(entry.cigar_len)]
                .to_vec(),
        };
        FullRead { r: read, s: stats }
    }

    /// `rehash` (`sample/MateExtractor.cpp:185-198`)
    fn rehash(&mut self, new_bucket_count: usize) {
        self.buckets = vec![EMPTY_BUCKET; new_bucket_count];
        let mask = new_bucket_count - 1;
        for (index, entry) in self.entries.iter().enumerate() {
            let mut slot = entry.hash as usize & mask;
            while self.buckets[slot] != EMPTY_BUCKET {
                slot = (slot + 1) & mask;
            }
            self.buckets[slot] = index as u32;
        }
    }

    /// The cached read with this id, if any. Port of `tryGet` (`sample/MateExtractor.cpp:200-208`).
    pub fn try_get(&self, read_id: &ReadId) -> Option<FullRead> {
        let index = self.find_entry_index(read_id);
        (index != EMPTY_BUCKET).then(|| self.decode_entry(&self.entries[index as usize]))
    }

    /// Caches a read under its id. Returns false, leaving the cached read unchanged, if a read with that id is already
    /// cached. Fails if the fragment id is longer than 65,535 bytes or the CIGAR has more than 65,535 operations. Port
    /// of `emplace` (`sample/MateExtractor.cpp:210-309`).
    pub fn emplace(&mut self, full_read: &FullRead) -> Result<bool> {
        if (self.entries.len() + 1) * 10 >= self.buckets.len() * 7 {
            let new_bucket_count = if self.buckets.is_empty() {
                16
            } else {
                self.buckets.len() * 2
            };
            self.rehash(new_bucket_count);
        }

        let read_id = full_read.r.read_id();
        let qname = read_id.fragment_id().as_bytes();
        let qname_len = u16::try_from(qname.len())
            .map_err(|_| Error::msg("Fragment id exceeds MateCache maximum length"))?;
        let cigar_len = u16::try_from(full_read.s.cigar.len())
            .map_err(|_| Error::msg("CIGAR op count exceeds MateCache maximum length"))?;

        let is_second = read_id.mate_number() == MateNumber::SecondMate;
        let hash = Self::compute_hash(qname, is_second);
        let slot = self.find_slot(hash, qname, is_second);
        if self.buckets[slot] != EMPTY_BUCKET {
            return Ok(false);
        }

        let qname_offset = self.qname_pool.len() as u64;
        self.qname_pool.extend_from_slice(qname);

        let sequence = full_read.r.sequence().as_bytes();
        let seq_offset = self.seq_pool.len() as u64;
        let mut meta = if is_second { META_IS_SECOND_MATE } else { 0 };
        let codes: Option<Vec<u8>> = sequence
            .iter()
            .map(|&base| encode_base_4bit(base))
            .collect();
        match codes {
            Some(codes) => self.seq_pool.extend(
                codes
                    .chunks(2)
                    .map(|pair| pair[0] | (pair.get(1).copied().unwrap_or(0) << 4)),
            ),
            None => {
                meta |= META_RAW_ASCII_SEQ;
                self.seq_pool.extend_from_slice(sequence);
            }
        }

        let cigar_offset = self.cigar_pool.len() as u64;
        self.cigar_pool.extend_from_slice(&full_read.s.cigar);

        let stats = &full_read.s;
        let mut flags = 0;
        for (is_set, flag) in [
            (full_read.r.is_reversed(), FLAG_IS_REVERSED),
            (stats.is_paired, FLAG_IS_PAIRED),
            (stats.is_mapped, FLAG_IS_MAPPED),
            (stats.is_mate_mapped, FLAG_IS_MATE_MAPPED),
            (stats.is_supplementary_alignment, FLAG_IS_SUPPLEMENTARY),
            (stats.is_secondary_alignment, FLAG_IS_SECONDARY),
            (stats.is_flagged_as_duplicate, FLAG_IS_DUPLICATE),
            (stats.is_flagged_as_failing_quality_checks, FLAG_IS_QC_FAIL),
        ] {
            if is_set {
                flags |= flag;
            }
        }

        self.buckets[slot] = self.entries.len() as u32;
        self.entries.push(Entry {
            hash,
            qname_offset,
            seq_offset,
            cigar_offset,
            chrom_id: stats.chrom_id,
            pos: stats.pos,
            mapq: stats.mapq,
            mate_chrom_id: stats.mate_chrom_id,
            mate_pos: stats.mate_pos,
            seq_len: sequence.len() as u32,
            qname_len,
            cigar_len,
            flags,
            meta,
        });
        Ok(true)
    }

    /// Copies the caches that the parallel prepass built (one per contig, in contig order) into one, emptying each as
    /// soon as it has been copied. The shards are expected to hold different reads, since each primary alignment is
    /// streamed once. A read whose id is already in the merged cache (a duplicate primary alignment on another contig)
    /// is skipped with a warning, so the first in shard order is kept (C++ throws `std::logic_error`).
    /// Port of `mergeShards` (`sample/MateExtractor.cpp:311-377`).
    pub fn merge_shards(shards: &mut [MateCache]) -> MateCache {
        let total_entries: usize = shards.iter().map(|shard| shard.entries.len()).sum();
        let mut merged = MateCache::new();
        if total_entries == 0 {
            return merged;
        }
        merged.entries.reserve(total_entries);
        merged
            .qname_pool
            .reserve(shards.iter().map(|shard| shard.qname_pool.len()).sum());
        merged
            .seq_pool
            .reserve(shards.iter().map(|shard| shard.seq_pool.len()).sum());
        merged
            .cigar_pool
            .reserve(shards.iter().map(|shard| shard.cigar_pool.len()).sum());
        // The smallest power of two of at least 16 (`nextPowerOfTwo`, `sample/MateExtractor.cpp:66-74`)
        merged.buckets =
            vec![EMPTY_BUCKET; (total_entries * 10 / 7 + 1).max(16).next_power_of_two()];

        for shard in shards.iter_mut() {
            let qname_base = merged.qname_pool.len() as u64;
            let seq_base = merged.seq_pool.len() as u64;
            let cigar_base = merged.cigar_pool.len() as u64;
            merged.qname_pool.extend_from_slice(&shard.qname_pool);
            merged.seq_pool.extend_from_slice(&shard.seq_pool);
            merged.cigar_pool.extend_from_slice(&shard.cigar_pool);

            for &shard_entry in &shard.entries {
                let entry = Entry {
                    qname_offset: shard_entry.qname_offset + qname_base,
                    seq_offset: shard_entry.seq_offset + seq_base,
                    cigar_offset: shard_entry.cigar_offset + cigar_base,
                    ..shard_entry
                };
                let is_second = entry.meta & META_IS_SECOND_MATE != 0;
                let slot = merged.find_slot(entry.hash, merged.qname_of(&entry), is_second);
                if merged.buckets[slot] != EMPTY_BUCKET {
                    log::warn!(
                        "Skipping a duplicate primary alignment of read {}/{} found on two contigs by the prepass",
                        String::from_utf8_lossy(merged.qname_of(&entry)),
                        if is_second { 2 } else { 1 }
                    );
                    continue;
                }
                merged.buckets[slot] = merged.entries.len() as u32;
                merged.entries.push(entry);
            }
            // Release this shard's storage right away to bound the peak memory of the merge
            *shard = MateCache::new();
        }
        merged
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_full_read(fragment_id: &str, mate_number: MateNumber, sequence: &str) -> FullRead {
        FullRead {
            r: Read::new(
                ReadId::new(fragment_id.to_string(), mate_number).unwrap(),
                sequence.to_string(),
                false,
            )
            .unwrap(),
            s: LinearAlignmentStats::default(),
        }
    }

    fn add_to_cache(cache: &mut MateCache, read: &FullRead) {
        assert!(cache.emplace(read).unwrap());
    }

    fn read_id(fragment_id: &str, mate_number: MateNumber) -> ReadId {
        ReadId::new(fragment_id.to_string(), mate_number).unwrap()
    }

    /// FullRead's PartialEq compares only the read id and sequence, so check every field MateCache packs
    fn expect_same_full_read(actual: Option<FullRead>, expected: &FullRead) {
        let actual = actual.expect("the read is cached");
        assert_eq!(actual.r, expected.r);
        assert_eq!(actual.r.is_reversed(), expected.r.is_reversed());
        let (a, e) = (&actual.s, &expected.s);
        assert_eq!(a.chrom_id, e.chrom_id);
        assert_eq!(a.pos, e.pos);
        assert_eq!(a.mapq, e.mapq);
        assert_eq!(a.mate_chrom_id, e.mate_chrom_id);
        assert_eq!(a.mate_pos, e.mate_pos);
        assert_eq!(a.is_paired, e.is_paired);
        assert_eq!(a.is_mapped, e.is_mapped);
        assert_eq!(a.is_mate_mapped, e.is_mate_mapped);
        assert_eq!(a.is_supplementary_alignment, e.is_supplementary_alignment);
        assert_eq!(a.is_secondary_alignment, e.is_secondary_alignment);
        assert_eq!(a.is_flagged_as_duplicate, e.is_flagged_as_duplicate);
        assert_eq!(
            a.is_flagged_as_failing_quality_checks,
            e.is_flagged_as_failing_quality_checks
        );
        assert_eq!(a.cigar, e.cigar);
    }

    // MateExtractorMergeTest.cpp

    #[test]
    fn emplaced_read_is_found_by_its_id_and_duplicates_are_refused() {
        let mut cache = MateCache::new();
        let id = read_id(
            "A00123:45:HXXXXXXXX:1:1101:12345:6789",
            MateNumber::SecondMate,
        );
        let read = make_full_read(id.fragment_id(), id.mate_number(), "ACGT");
        assert!(cache.emplace(&read).unwrap());
        assert!(!cache
            .emplace(&make_full_read(id.fragment_id(), id.mate_number(), "TTTT"))
            .unwrap());
        assert!(cache.try_get(&id).is_some());
        assert_eq!(cache.try_get(&id).unwrap().r.sequence(), "ACGT");
    }

    #[test]
    fn disjoint_shards_merge_into_union() {
        let mut shards = [MateCache::new(), MateCache::new()];
        add_to_cache(
            &mut shards[0],
            &make_full_read("f1", MateNumber::FirstMate, "ACGTACGT"),
        );
        add_to_cache(
            &mut shards[0],
            &make_full_read("f2", MateNumber::SecondMate, "TTTTTTTT"),
        );
        add_to_cache(
            &mut shards[1],
            &make_full_read("f3", MateNumber::FirstMate, "GGGGGGGG"),
        );
        // Same fragment id as f1 but the other mate number: a different key
        add_to_cache(
            &mut shards[1],
            &make_full_read("f1", MateNumber::SecondMate, "CCCCCCCC"),
        );

        let frozen = MateCache::merge_shards(&mut shards);

        assert_eq!(frozen.len(), 4);
        for (fragment_id, mate_number) in [
            ("f1", MateNumber::FirstMate),
            ("f1", MateNumber::SecondMate),
            ("f2", MateNumber::SecondMate),
            ("f3", MateNumber::FirstMate),
        ] {
            assert!(frozen.try_get(&read_id(fragment_id, mate_number)).is_some());
        }
        let sequence = |fragment_id, mate_number| {
            frozen
                .try_get(&read_id(fragment_id, mate_number))
                .unwrap()
                .r
                .sequence()
                .to_string()
        };
        assert_eq!(sequence("f1", MateNumber::FirstMate), "ACGTACGT");
        assert_eq!(sequence("f1", MateNumber::SecondMate), "CCCCCCCC");
        assert_eq!(sequence("f3", MateNumber::FirstMate), "GGGGGGGG");

        // Shards are emptied after merging (storage released)
        assert_eq!(shards[0].len(), 0);
        assert_eq!(shards[1].len(), 0);
    }

    /// C++ throws std::logic_error on a key found in two shards; the port warns and keeps the read of the first shard
    #[test]
    fn duplicate_key_across_shards_keeps_the_first() {
        let mut shards = [MateCache::new(), MateCache::new()];
        add_to_cache(
            &mut shards[0],
            &make_full_read("dup", MateNumber::FirstMate, "ACGT"),
        );
        add_to_cache(
            &mut shards[1],
            &make_full_read("dup", MateNumber::FirstMate, "TGCA"),
        );
        add_to_cache(
            &mut shards[1],
            &make_full_read("other", MateNumber::FirstMate, "GGGG"),
        );

        let frozen = MateCache::merge_shards(&mut shards);

        assert_eq!(frozen.len(), 2);
        let dup = frozen
            .try_get(&read_id("dup", MateNumber::FirstMate))
            .unwrap();
        assert_eq!(dup.r.sequence(), "ACGT");
        let other = frozen
            .try_get(&read_id("other", MateNumber::FirstMate))
            .unwrap();
        assert_eq!(other.r.sequence(), "GGGG");
    }

    #[test]
    fn compact_mate_cache_preserves_all_fields_losslessly() {
        let mut shard = MateCache::new();

        // The 8 flag bits (strand plus 7 alignment flags) are numbered 0-7, and read k sets flag i iff bit k of i is
        // set, so swapping any two flags in the packing or decoding changes at least one read.

        // 4-bit packed read with odd length, mixed case (low-quality bases), N, and all alignment fields set. Flags with
        // bit 0 set: paired (1), mate mapped (3), secondary (5), QC fail (7).
        let stats1 = LinearAlignmentStats {
            chrom_id: 7,
            pos: 123_456,
            mapq: 42,
            mate_chrom_id: 19,
            mate_pos: 654_321,
            is_paired: true,
            is_mapped: false,
            is_mate_mapped: true,
            is_supplementary_alignment: false,
            is_secondary_alignment: true,
            is_flagged_as_duplicate: false,
            is_flagged_as_failing_quality_checks: true,
            cigar: vec![1600, 33, 800],
        };
        let id1 = read_id("frag_odd_len", MateNumber::SecondMate);
        let read1 = FullRead {
            r: Read::new(id1.clone(), "ACGTNacgtnA".to_string(), false).unwrap(),
            s: stats1,
        };
        add_to_cache(&mut shard, &read1);

        // An IUPAC character makes the raw-ASCII fallback. Flags with bit 1 set: mapped (2), mate mapped (3),
        // duplicate (6), QC fail (7).
        let stats2 = LinearAlignmentStats {
            chrom_id: 2,
            pos: 500,
            mapq: 60,
            is_mapped: true,
            is_mate_mapped: true,
            is_flagged_as_duplicate: true,
            is_flagged_as_failing_quality_checks: true,
            ..LinearAlignmentStats::default()
        };
        let id2 = read_id("frag_iupac", MateNumber::FirstMate);
        let read2 = FullRead {
            r: Read::new(id2.clone(), "ACGTRYSWKM=".to_string(), false).unwrap(),
            s: stats2,
        };
        add_to_cache(&mut shard, &read2);

        // Flags with bit 2 set: supplementary (4), secondary (5), duplicate (6), QC fail (7).
        let stats3 = LinearAlignmentStats {
            chrom_id: 3,
            pos: 900,
            mapq: 3,
            is_supplementary_alignment: true,
            is_secondary_alignment: true,
            is_flagged_as_duplicate: true,
            is_flagged_as_failing_quality_checks: true,
            ..LinearAlignmentStats::default()
        };
        let id3 = read_id("frag_flags", MateNumber::FirstMate);
        let read3 = FullRead {
            r: Read::new(id3.clone(), "TTGCA".to_string(), false).unwrap(),
            s: stats3,
        };
        add_to_cache(&mut shard, &read3);

        // Reversed is flag 0, so no read above sets it; this read checks that the strand round-trips.
        let id4 = read_id("frag_reversed", MateNumber::FirstMate);
        let read4 = FullRead {
            r: Read::new(id4.clone(), "GATTACA".to_string(), true).unwrap(),
            s: LinearAlignmentStats::default(),
        };
        add_to_cache(&mut shard, &read4);

        let frozen = MateCache::merge_shards(std::slice::from_mut(&mut shard));
        assert_eq!(frozen.len(), 4);
        expect_same_full_read(frozen.try_get(&id1), &read1);
        expect_same_full_read(frozen.try_get(&id2), &read2);
        expect_same_full_read(frozen.try_get(&id3), &read3);
        expect_same_full_read(frozen.try_get(&id4), &read4);
    }

    // Rust-only tests

    #[test]
    fn many_reads_survive_rehashing_and_misses_are_none() {
        let mut cache = MateCache::new();
        let reads: Vec<FullRead> = (0..1000)
            .map(|index| {
                let mate = if index % 3 == 0 {
                    MateNumber::FirstMate
                } else {
                    MateNumber::SecondMate
                };
                let mut read = make_full_read(
                    &format!("read{index}"),
                    mate,
                    &"ACGTn".repeat(1 + index % 7),
                );
                read.s.pos = index as i32;
                read
            })
            .collect();
        for read in &reads {
            add_to_cache(&mut cache, read);
        }
        assert_eq!(cache.len(), 1000);
        for read in &reads {
            expect_same_full_read(cache.try_get(read.r.read_id()), read);
        }
        assert!(cache
            .try_get(&read_id("read1", MateNumber::FirstMate))
            .is_none());
        assert!(MateCache::new()
            .try_get(&read_id("read1", MateNumber::FirstMate))
            .is_none());
        assert!(MateCache::merge_shards(&mut []).is_empty());
    }

    #[test]
    fn overlong_cigars_are_refused() {
        let mut cache = MateCache::new();
        let mut read = make_full_read("frag", MateNumber::FirstMate, "ACGT");
        read.s.cigar = vec![16; 65_536];
        assert_eq!(
            cache.emplace(&read).unwrap_err().to_string(),
            "CIGAR op count exceeds MateCache maximum length"
        );
        read.s.cigar.truncate(65_535);
        assert!(cache.emplace(&read).unwrap());
    }
}
