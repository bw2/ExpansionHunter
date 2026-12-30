//! Two-bit kmer encoding (port of graph-tools `KmerEncoding.hh`).

use crate::error::{Error, Result};

pub type KmerKey = u32;

/// Packs a kmer into a [`KmerKey`], two bits per base. Bases other than C, G and T encode as A (port of graph-tools
/// `KmerEncoding.hh:30-127`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TwoBitKmerEncoder {
    kmer_length: usize,
}

/// Code of each byte: uppercase A, C, G and T map to 0-3, every other byte to 4. The low two bits are the C++
/// `BaseToIndex` table (C, G and T map to 1, 2 and 3, everything else to 0).
const NUCLEOTIDE_CODES: [u8; 256] = {
    let mut codes = [4; 256];
    codes[b'A' as usize] = 0;
    codes[b'C' as usize] = 1;
    codes[b'G' as usize] = 2;
    codes[b'T' as usize] = 3;
    codes
};

impl TwoBitKmerEncoder {
    /// Port of graph-tools `KmerEncoding.hh:34-44`
    pub fn new(kmer_length: usize) -> Result<Self> {
        let max_key_bit_count = 8 * std::mem::size_of::<KmerKey>();
        if max_key_bit_count < kmer_length.wrapping_mul(2) {
            return Err(Error::new(format!(
                "Can't support kmer size of {kmer_length} with a {max_key_bit_count}bit key type."
            )));
        }
        Ok(Self { kmer_length })
    }

    /// Port of graph-tools `KmerEncoding.hh:46-61`
    pub fn encode(&self, kmer: &str) -> Result<KmerKey> {
        if kmer.len() != self.kmer_length {
            return Err(Error::new(format!(
                "kmer size ({}) does not match expected size ({}), for kmer '{kmer}'.",
                kmer.len(),
                self.kmer_length
            )));
        }
        Ok(kmer.bytes().fold(0, |kmer_key, base| {
            (kmer_key << 2) | KmerKey::from(NUCLEOTIDE_CODES[usize::from(base)] & 3)
        }))
    }

    /// Single-pass validate-and-encode: `None` if the kmer has the wrong length or contains a base other than
    /// uppercase A, C, G or T (port of graph-tools `KmerEncoding.hh:63-86`). Branch-free over the bases: an invalid
    /// base sets bit 2 of `invalid_bits`.
    pub fn try_encode(&self, kmer: &str) -> Option<KmerKey> {
        if kmer.len() != self.kmer_length {
            return None;
        }
        let mut invalid_bits = 0;
        let kmer_key = kmer.bytes().fold(0, |kmer_key, base| {
            let code = NUCLEOTIDE_CODES[usize::from(base)];
            invalid_bits |= code;
            (kmer_key << 2) | KmerKey::from(code & 3)
        });
        (invalid_bits & 4 == 0).then_some(kmer_key)
    }

    /// Port of graph-tools `KmerEncoding.hh:88-97`
    pub fn decode(&self, kmer_key: KmerKey) -> String {
        const BASES: [u8; 4] = *b"ACGT";
        let mut kmer = vec![b'N'; self.kmer_length];
        let mut remaining_key = kmer_key;
        for base in kmer.iter_mut().rev() {
            *base = BASES[(remaining_key & 0x3) as usize];
            remaining_key >>= 2;
        }
        String::from_utf8(kmer).expect("decoded kmers are ASCII")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Port of graph-tools tests/KmerEncodingTest.cpp

    #[test]
    fn two_bit_kmer_encoder_1_two_bit_kmer_encoder() {
        let ke = TwoBitKmerEncoder::new(4).unwrap();

        assert_eq!(ke.decode(ke.encode("TAAG").unwrap()), "TAAG");
        assert_eq!(ke.decode(ke.encode("CTAA").unwrap()), "CTAA");

        assert_eq!(ke.encode(&ke.decode(12)).unwrap(), 12);
        assert_eq!(ke.encode(&ke.decode(0)).unwrap(), 0);
    }

    // Not in the C++ suite: non-ACGT bases, length checks and the key-size limit

    #[test]
    fn non_acgt_bases_encode_as_a_and_are_rejected_by_try_encode() {
        let ke = TwoBitKmerEncoder::new(4).unwrap();
        assert_eq!(ke.encode("NAAG").unwrap(), ke.encode("AAAG").unwrap());
        assert_eq!(ke.encode("aAAG").unwrap(), ke.encode("AAAG").unwrap());
        assert_eq!(None, ke.try_encode("NAAG"));
        assert_eq!(None, ke.try_encode("aAAG"));
        assert_eq!(ke.encode("TAAG").ok(), ke.try_encode("TAAG"));
        assert!(ke.encode("TAA").is_err());
        assert_eq!(None, ke.try_encode("TAAGA"));
        assert!(TwoBitKmerEncoder::new(16).is_ok());
        assert!(TwoBitKmerEncoder::new(17).is_err());
    }
}
