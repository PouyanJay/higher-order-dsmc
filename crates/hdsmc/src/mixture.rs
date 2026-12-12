//! The bounds of the collision rate in a mixture.
//!
//! In a mixture each pair of gases has its own bound of the collision
//! rate, `K_st ≥ (σ_T c_r)_max` of the gases `s` and `t`. A pair of the
//! gases `s` and `t` is selected in proportion to `K_st` and put to the
//! acceptance test `α < σ_T c_r / K_st`, so a particle of the gas `s`
//! meets another, in a collision or a dummy one, at the rate
//!
//! ```text
//! μ_s = n Σ_t x_t K_st,
//! ```
//!
//! with `n` the number density of all the gases together and `x_t` the
//! share of the gas `t` among the particles of the cell.
//!
//! H-DSMC sorts the particles of a step into groups by the collisions that
//! they carry, and takes all of them to meet others at one rate, `μ`
//! (Section 3 of the build plan). In a mixture that holds when the rate is
//! the same for every gas: then the mixture is one gas whose particles
//! carry the name of their gas, every group has the gases in the shares of
//! the cell, and the probabilities and the counts of the method are those
//! of one gas, with `ζ = μ Δt`. So the bounds are **levelled**: the gas
//! that meets others most often sets `μ`, and each other gas is given
//! dummy collisions among its own particles to make up the difference,
//!
//! ```text
//! K_ss = (σ_T c_r)_max,ss + (μ - μ_s) / (n x_s).
//! ```
//!
//! That is the least `μ` that bounds of this kind allow. If it leaves one
//! bound more than twice the mean one (a gas of few particles that meets
//! others seldom), the largest of the bounds is taken for every pair
//! instead: one bound for the mixture, which is levelled as it stands.
//!
//! The baselines take the bounds as they are: Bird's scheme and Nanbu's
//! have no groups, and need no common rate. They select a pair in
//! proportion to the bound of its two gases, and so does H-DSMC: what the
//! levelling adds is the pairs that H-DSMC selects beyond theirs.

use crate::gas::GasModel;
use crate::vector::Vector;

/// The bounds of every pair of gases in one cell.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Bounds {
    gases: usize,
    /// `between[first * gases + second]`.
    between: Vec<f64>,
    /// The share of each gas among the particles of the cell.
    shares: Vec<f64>,
    /// The particles of each gas.
    counts: Vec<usize>,
}

/// Bounds that are levelled: every gas meets others at the same rate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Levelled {
    /// `Σ_t x_t K_st`, the same for every gas `s` of the cell: the bound
    /// that sets the collision fraction, `ζ = n × mean × Δt`.
    pub mean: f64,
    /// The largest bound of a pair of gases that the cell has.
    pub largest: f64,
}

impl Bounds {
    /// The bounds of the pairs of gases of a cell as the gas model gives
    /// them, each times `margin`, and the shares of the gases.
    ///
    /// # Panics
    ///
    /// If a particle is of a gas that the model does not have.
    pub fn fill<G: GasModel + ?Sized>(
        &mut self,
        gas: &G,
        velocities: &[Vector],
        gases_of: &[u8],
        margin: f64,
    ) {
        self.gases = gas.gases();
        self.counts.clear();
        self.counts.resize(self.gases, 0);
        for &of in gases_of {
            assert!(
                (of as usize) < self.gases,
                "a particle is of a gas that the model does not have"
            );
            self.counts[of as usize] += 1;
        }
        let particles = gases_of.len().max(1) as f64;
        self.shares.clear();
        self.shares
            .extend(self.counts.iter().map(|&count| count as f64 / particles));
        gas.bounds_between(velocities, gases_of, &mut self.between);
        assert_eq!(
            self.between.len(),
            self.gases * self.gases,
            "the model gives a bound for each pair of gases"
        );
        for bound in &mut self.between {
            *bound *= margin;
        }
    }

    /// The bounds of given pairs and shares, for the checks.
    pub fn of(between: Vec<f64>, counts: Vec<usize>) -> Self {
        let gases = counts.len();
        assert_eq!(between.len(), gases * gases);
        let particles = counts.iter().sum::<usize>().max(1) as f64;
        Self {
            gases,
            between,
            shares: counts
                .iter()
                .map(|&count| count as f64 / particles)
                .collect(),
            counts,
        }
    }

    /// The number of gases.
    pub fn gases(&self) -> usize {
        self.gases
    }

    /// The bound of a pair of the gases `first` and `second`.
    pub fn between(&self, first: usize, second: usize) -> f64 {
        self.between[first * self.gases + second]
    }

    /// The share of each gas among the particles of the cell.
    pub fn shares(&self) -> &[f64] {
        &self.shares
    }

    /// The particles of each gas.
    pub fn counts(&self) -> &[usize] {
        &self.counts
    }

    /// `Σ_t x_t K_st`: the rate at which a particle of the gas `gas` meets
    /// others, over the number density.
    pub fn rate_of(&self, gas: usize) -> f64 {
        (0..self.gases)
            .map(|other| self.shares[other] * self.between(gas, other))
            .sum()
    }

    /// The largest of [`Bounds::rate_of`] over the gases of the cell.
    pub fn largest_rate(&self) -> f64 {
        self.present()
            .map(|gas| self.rate_of(gas))
            .fold(0.0, f64::max)
    }

    /// The gases that the cell has particles of.
    fn present(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.gases).filter(|&gas| self.counts[gas] > 0)
    }

    /// The largest bound of a pair of gases that the cell has.
    pub fn largest(&self) -> f64 {
        let mut largest: f64 = 0.0;
        for first in self.present() {
            for second in self.present() {
                largest = largest.max(self.between(first, second));
            }
        }
        largest
    }

    /// Levels the bounds, so that every gas of the cell meets others at
    /// the same rate. With `one_bound` the largest bound is taken for
    /// every pair; without it, each gas is given dummy collisions among
    /// its own particles, unless that leaves a bound more than twice the
    /// mean one.
    pub fn level(&mut self, one_bound: bool) -> Levelled {
        let largest = self.largest();
        if !one_bound {
            let mean = self.largest_rate();
            let own: Vec<(usize, f64)> = self
                .present()
                .map(|gas| {
                    let more = (mean - self.rate_of(gas)) / self.shares[gas];
                    (gas, self.between(gas, gas) + more.max(0.0))
                })
                .collect();
            let largest = own
                .iter()
                .fold(largest, |largest, &(_, own)| largest.max(own));
            if largest <= 2.0 * mean {
                for (gas, own) in own {
                    self.between[gas * self.gases + gas] = own;
                }
                return Levelled { mean, largest };
            }
        }
        for first in 0..self.gases {
            for second in 0..self.gases {
                self.between[first * self.gases + second] = largest;
            }
        }
        Levelled {
            mean: largest,
            largest,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * a.abs().max(b.abs()).max(1.0)
    }

    #[test]
    fn levelled_bounds_give_every_gas_the_same_rate() {
        // Argon and helium, more or less: the two unlike meet most often.
        for counts in [vec![50, 50], vec![90, 10], vec![3, 97], vec![1, 99]] {
            let mut bounds = Bounds::of(vec![3.9, 5.5, 5.5, 3.8], counts.clone());
            let before = bounds.clone();
            let levelled = bounds.level(false);
            assert!(close(levelled.mean, before.largest_rate()), "{counts:?}");
            for gas in 0..2 {
                assert!(close(bounds.rate_of(gas), levelled.mean), "{counts:?}");
                // No bound is lowered, and that of the unlike is kept.
                for other in 0..2 {
                    assert!(bounds.between(gas, other) >= before.between(gas, other));
                }
            }
            assert!(close(bounds.between(0, 1), 5.5));
            assert!(levelled.largest <= 2.0 * levelled.mean);
        }
    }

    #[test]
    fn a_gas_of_few_particles_that_meets_others_seldom_is_given_the_largest_bound() {
        // The unlike meet seldom: the few particles of the second gas
        // would need a bound of their own far above the others.
        let mut bounds = Bounds::of(vec![4.0, 1.0, 1.0, 1.0], vec![98, 2]);
        let levelled = bounds.level(false);
        assert!(close(levelled.mean, 4.0));
        assert!(close(levelled.largest, 4.0));
        for first in 0..2 {
            for second in 0..2 {
                assert!(close(bounds.between(first, second), 4.0));
            }
        }
    }

    #[test]
    fn one_bound_is_the_largest_of_the_cell() {
        let mut bounds = Bounds::of(vec![3.9, 5.5, 5.5, 3.8], vec![50, 50]);
        let levelled = bounds.level(true);
        assert!(close(levelled.mean, 5.5) && close(levelled.largest, 5.5));
        // A gas that the cell has no particle of does not count.
        let mut bounds = Bounds::of(vec![3.9, 5.5, 5.5, 3.8], vec![40, 0]);
        let levelled = bounds.level(false);
        assert!(close(levelled.mean, 3.9) && close(levelled.largest, 3.9));
        assert!(close(bounds.between(0, 0), 3.9));
    }

    #[test]
    fn gases_that_are_alike_are_levelled_as_they_stand() {
        let mut bounds = Bounds::of(vec![2.5; 4], vec![30, 70]);
        let levelled = bounds.level(false);
        assert!(close(levelled.mean, 2.5) && close(levelled.largest, 2.5));
        for first in 0..2 {
            for second in 0..2 {
                assert!(close(bounds.between(first, second), 2.5));
            }
        }
    }
}
