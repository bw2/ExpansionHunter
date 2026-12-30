//! The random numbers REViewer draws: `std::mt19937` and libstdc++'s `std::uniform_int_distribution<int>`.
//!
//! REViewer's random choices (`Origin.cpp:49`, `FragLenFilter.cpp:102`) decide read placement, and through it the
//! CompressedReadViz and REViewer-derived metrics. The C++ standard does not specify `uniform_int_distribution`'s
//! algorithm, so the oracle (patch P7) and this port both use libstdc++'s on every platform.

use crate::{Error, Result};

const STATE_SIZE: usize = 624;
const SHIFT_SIZE: usize = 397;
const MATRIX_A: u32 = 0x9908_b0df;
const UPPER_MASK: u32 = 0x8000_0000;
const LOWER_MASK: u32 = 0x7fff_ffff;

/// The 32-bit Mersenne Twister with the parameters of `std::mt19937`.
#[derive(Debug, Clone)]
pub struct Mt19937 {
    state: [u32; STATE_SIZE],
    index: usize,
}

impl Mt19937 {
    /// Seeds the engine like `std::mt19937(seed)`.
    pub fn new(seed: u32) -> Self {
        let mut state = [0u32; STATE_SIZE];
        state[0] = seed;
        for index in 1..STATE_SIZE {
            let previous = state[index - 1];
            state[index] = 1_812_433_253u32
                .wrapping_mul(previous ^ (previous >> 30))
                .wrapping_add(index as u32);
        }
        Self {
            state,
            index: STATE_SIZE,
        }
    }

    /// The next 32-bit output (`std::mt19937::operator()`).
    pub fn next_u32(&mut self) -> u32 {
        if self.index >= STATE_SIZE {
            self.twist();
        }
        let mut value = self.state[self.index];
        self.index += 1;
        value ^= value >> 11;
        value ^= (value << 7) & 0x9d2c_5680;
        value ^= (value << 15) & 0xefc6_0000;
        value ^ (value >> 18)
    }

    fn twist(&mut self) {
        for index in 0..STATE_SIZE {
            let bits = (self.state[index] & UPPER_MASK)
                | (self.state[(index + 1) % STATE_SIZE] & LOWER_MASK);
            let mixed = if bits & 1 == 0 {
                bits >> 1
            } else {
                (bits >> 1) ^ MATRIX_A
            };
            self.state[index] = self.state[(index + SHIFT_SIZE) % STATE_SIZE] ^ mixed;
        }
        self.index = 0;
    }
}

/// An integer drawn uniformly from `[lo, hi]` exactly as libstdc++'s `std::uniform_int_distribution<int>(lo, hi)(rng)`
/// draws it from a 32-bit engine: Lemire's multiply-and-reject method, which takes a number from the engine even when
/// `lo == hi` (oracle patch P7, `reviewer/PortableUniformInt.hh`). Fails on an empty range (`hi < lo`), where the
/// distribution is undefined.
pub fn uniform_int(rng: &mut Mt19937, lo: i32, hi: i32) -> Result<i32> {
    if hi < lo {
        return Err(Error::msg(format!(
            "Cannot draw a random integer from the empty range [{lo}, {hi}]"
        )));
    }
    let range = (hi as u32).wrapping_sub(lo as u32).wrapping_add(1);
    let mut product = u64::from(rng.next_u32()) * u64::from(range);
    let mut low = product as u32;
    if low < range {
        let threshold = range.wrapping_neg() % range;
        while low < threshold {
            product = u64::from(rng.next_u32()) * u64::from(range);
            low = product as u32;
        }
    }
    Ok(lo.wrapping_add((product >> 32) as i32))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mt19937_matches_the_standard_check_value() {
        // The C++ standard ([rand.predef]) requires the 10000th output of a default-seeded mt19937 to be 4123659995
        let mut rng = Mt19937::new(5489);
        let values: Vec<u32> = (0..10_000).map(|_| rng.next_u32()).collect();
        assert_eq!(3_499_211_612, values[0]);
        assert_eq!(4_123_659_995, values[9_999]);
    }

    #[test]
    fn uniform_int_draws_even_from_a_single_value_range() {
        let mut rng = Mt19937::new(14345);
        let mut reference = Mt19937::new(14345);
        assert_eq!(Ok(3), uniform_int(&mut rng, 3, 3));
        reference.next_u32();
        assert_eq!(reference.next_u32(), rng.next_u32());
    }

    #[test]
    fn uniform_int_takes_the_high_half_of_the_product() {
        let mut rng = Mt19937::new(1);
        let mut reference = Mt19937::new(1);
        for _ in 0..1000 {
            let value = uniform_int(&mut rng, -5, 10).unwrap();
            // A range of 16 divides 2^32, so no draw is rejected
            let expected = -5 + ((u64::from(reference.next_u32()) * 16) >> 32) as i32;
            assert_eq!(expected, value);
        }
    }

    #[test]
    fn uniform_int_rejects_an_empty_range() {
        let mut rng = Mt19937::new(1);
        assert!(uniform_int(&mut rng, 0, -1).is_err());
    }
}
