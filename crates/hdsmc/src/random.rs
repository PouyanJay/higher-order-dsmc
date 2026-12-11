//! Random numbers that are the same on every platform.
//!
//! The generator is xoshiro256++ of Blackman and Vigna, seeded through
//! SplitMix64. It is written out here, and uses whole numbers only, so that a
//! seed gives the same stream on a laptop and in a browser. What is drawn
//! from the stream uses only the arithmetic that [`crate::math`] allows.

use crate::math;
use crate::vector::Vector;

/// A stream of random numbers, fixed by its seed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Rng {
    state: [u64; 4],
}

impl Rng {
    /// The stream of the given seed.
    pub fn new(seed: u64) -> Self {
        let mut split_mix = seed;
        let mut state = [0; 4];
        for word in &mut state {
            *word = split_mix_64(&mut split_mix);
        }
        Self { state }
    }

    /// The stream that starts from the given state of the generator. The
    /// state must not be all zeros.
    pub fn from_state(state: [u64; 4]) -> Self {
        assert!(
            state != [0; 4],
            "the state of the generator cannot be all zeros"
        );
        Self { state }
    }

    /// The next 64 random bits.
    pub fn next_u64(&mut self) -> u64 {
        let s = &mut self.state;
        let result = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        result
    }

    /// A number uniform in `[0, 1)`.
    pub fn uniform(&mut self) -> f64 {
        const TWO_TO_MINUS_53: f64 = 1.0 / (1u64 << 53) as f64;
        (self.next_u64() >> 11) as f64 * TWO_TO_MINUS_53
    }

    /// A whole number uniform in `0, 1, ..., bound - 1`, without bias
    /// (Lemire's method).
    ///
    /// # Panics
    ///
    /// If `bound` is zero.
    pub fn below(&mut self, bound: u64) -> u64 {
        assert!(bound > 0, "there is no whole number below zero to draw");
        let mut product = u128::from(self.next_u64()) * u128::from(bound);
        if (product as u64) < bound {
            let threshold = bound.wrapping_neg() % bound;
            while (product as u64) < threshold {
                product = u128::from(self.next_u64()) * u128::from(bound);
            }
        }
        (product >> 64) as u64
    }

    /// A direction uniform on the sphere, as a vector of length one
    /// (Marsaglia's method, which needs no more than a square root).
    pub fn direction(&mut self) -> Vector {
        loop {
            let u = 2.0 * self.uniform() - 1.0;
            let v = 2.0 * self.uniform() - 1.0;
            let s = u * u + v * v;
            if s < 1.0 {
                let factor = 2.0 * (1.0 - s).sqrt();
                return [factor * u, factor * v, 1.0 - 2.0 * s];
            }
        }
    }

    /// A number from the normal distribution of mean zero and variance one
    /// (the polar method).
    pub fn normal(&mut self) -> f64 {
        loop {
            let u = 2.0 * self.uniform() - 1.0;
            let v = 2.0 * self.uniform() - 1.0;
            let s = u * u + v * v;
            if s > 0.0 && s < 1.0 {
                return u * (-2.0 * math::ln(s) / s).sqrt();
            }
        }
    }
}

/// One step of SplitMix64, which spreads a seed over the state of the
/// generator.
fn split_mix_64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}
