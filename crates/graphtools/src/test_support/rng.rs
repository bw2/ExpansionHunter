//! The random number generator of the parity examples and the randomized tests, and the seed formula and number formats
//! that the parity examples share with the C++ harnesses (`tests/compare_with_cpp/parity/parity_common.hh`)

use std::num::ParseIntError;

/// splitmix64. The draws are those of the C++ harnesses' `Rng` (`tests/compare_with_cpp/parity/parity_common.hh`) and
/// must stay the same draw for draw, so that a seed gives the same inputs on both sides.
pub struct Rng(pub u64);

impl Rng {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform integer in [lo, hi]; an empty range is a caller bug
    pub fn integer(&mut self, lo: i64, hi: i64) -> i64 {
        assert!(hi >= lo, "empty range [{lo}, {hi}]");
        lo + (self.next_u64() % (hi - lo + 1) as u64) as i64
    }

    pub fn int32(&mut self, lo: i64, hi: i64) -> i32 {
        self.integer(lo, hi) as i32
    }

    /// Uniform in [0, 1), with 53 random bits
    pub fn unif(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / 9007199254740992.0
    }

    /// True with probability `percent` / 100, drawn as an integer
    pub fn percent(&mut self, percent: i64) -> bool {
        self.integer(1, 100) <= percent
    }

    pub fn pick(&mut self, alphabet: &[u8]) -> u8 {
        alphabet[self.integer(0, alphabet.len() as i64 - 1) as usize]
    }
}

/// The seed of case (or locus) number `index` of a run with seed `seed` (`caseSeed`)
pub fn case_seed(seed: u64, index: u64) -> u64 {
    seed.wrapping_mul(1000003).wrapping_add(index)
}

/// `powerOfTen`
pub fn power_of_ten(exponent: i64) -> f64 {
    format!("1e{exponent}").parse().expect("valid float")
}

/// The bits of a double as 16 hex digits (`hexBits`)
pub fn hex_bits(value: f64) -> String {
    format!("{:016x}", value.to_bits())
}

/// The double that [`hex_bits`] wrote (`fromHexBits`)
pub fn from_hex_bits(text: &str) -> Result<f64, ParseIntError> {
    Ok(f64::from_bits(u64::from_str_radix(text, 16)?))
}
