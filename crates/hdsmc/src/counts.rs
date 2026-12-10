//! The counts: the collisions of each round, from the shares of the groups.
//!
//! In a cell of `N` particles the collisions are made in rounds `k = 1` to
//! `m`, and round `k` makes the group `f_k`. Each collision of round `k`
//! takes two particles out of the groups below it and puts both into group
//! `k`. The counts are those that leave every group `k` with `N a_k`
//! particles at the end of the step, Eq. (29).
//!
//! These are the counts of the article, and what the rounds make on
//! average. Eq. (29) takes every round to draw on the groups below it in
//! the proportions of the average, and in one step of one cell the draws
//! are not the average: the step itself sets the collisions of each round
//! from the draws that it has made, as [`crate::rounds`] describes.

use std::error::Error;
use std::fmt;

/// A share this close below zero is taken as zero. At the longest step the
/// share of the group `m - 1` is zero, and rounding may leave it on either
/// side.
const ROUNDING: f64 = 1e-12;

/// A share of a group is negative: the step is too long for the method.
#[derive(Debug, Clone, PartialEq)]
pub struct NegativeShare {
    /// The group whose share is negative.
    pub group: usize,
    /// Its share.
    pub share: f64,
}

impl fmt::Display for NegativeShare {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "the share of group {} is {}, which is negative: the step is too long for this order",
            self.group, self.share
        )
    }
}

impl Error for NegativeShare {}

/// The collisions of each round in a cell of `particles` particles, Eq. (29),
/// as real numbers. Round `k` is at index `k - 1`.
///
/// `shares` are the shares of the groups `f_0, ..., f_m`. Working down from
/// the last round,
///
/// `N_cm = N a_m / 2`, `N_ck = (N a_k + Σ_{l>k} (2 / l) N_cl) / 2`
///
/// since a collision of round `l` takes, on average, `2 / l` particles out of
/// any one group below it.
pub fn collisions_per_round(particles: usize, shares: &[f64]) -> Result<Vec<f64>, NegativeShare> {
    let mut counts = vec![0.0; shares.len().saturating_sub(1)];
    fill_collisions_per_round(particles, shares, &mut counts)?;
    Ok(counts)
}

/// As [`collisions_per_round`], written into `counts`, which must hold one
/// number for each round: one fewer than there are shares.
pub fn fill_collisions_per_round(
    particles: usize,
    shares: &[f64],
    counts: &mut [f64],
) -> Result<(), NegativeShare> {
    assert_eq!(counts.len() + 1, shares.len().max(1));

    if let Some((group, &share)) = shares.iter().enumerate().find(|&(_, &s)| s < -ROUNDING) {
        return Err(NegativeShare { group, share });
    }

    let n = particles as f64;

    // The particles that the rounds above `k` take out of group `k`:
    // `Σ_{l>k} (2 / l) N_cl`.
    let mut taken_by_higher_rounds = 0.0;
    for k in (1..=counts.len()).rev() {
        let count = 0.5 * (n * shares[k].max(0.0) + taken_by_higher_rounds);
        counts[k - 1] = count;
        taken_by_higher_rounds += 2.0 / k as f64 * count;
    }

    Ok(())
}

/// Rounds a count to a whole number at random, so that it is right on
/// average: up with a probability equal to its fractional part, and down
/// otherwise. `uniform` is a random number uniform in `[0, 1)`.
pub fn round_at_random(count: f64, uniform: f64) -> usize {
    debug_assert!(count >= 0.0, "a count cannot be negative");
    debug_assert!((0.0..1.0).contains(&uniform));

    let whole = count.floor();
    whole as usize + usize::from(uniform < count - whole)
}
