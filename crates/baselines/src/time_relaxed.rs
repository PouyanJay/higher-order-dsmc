//! The time relaxed Monte Carlo method of Pareschi and Russo.
//!
//! The nearest relative of H-DSMC, and a third baseline beside Bird's
//! scheme and Nanbu's (the build plan, Section 10, step 9). It is not in
//! the article.
//!
//! # The scheme
//!
//! The collision equation of one cell has a solution as a sum, the Wild
//! sum: with `τ = 1 - e^{-ζ}`,
//!
//! ```text
//! f(t + Δt) = (1 - τ) Σ_k τ^k f_k,      f_0 = f(t),
//! f_{k+1} = 1/(k+1) Σ_{h ≤ k} P(f_h, f_{k-h}),
//! ```
//!
//! where `P(g, h)` is what one collision of a particle of `g` with one of
//! `h` leaves, dummy collisions among them. The weights `(1 - τ) τ^k` are
//! the exact weights of Eq. (24) of the article. The time relaxed scheme
//! of the order `m` keeps the terms up to `f_m` and puts a gas in
//! equilibrium, the Maxwellian `M` of the cell, in the place of all the
//! rest:
//!
//! ```text
//! f(t + Δt) = (1 - τ) Σ_{k ≤ m} τ^k f_k + τ^{m+1} M.
//! ```
//!
//! So a share `1 - τ = e^{-ζ}` of the particles is left as it is, a share
//! `(1 - τ) τ^k` is given the velocities of `f_k`, and a share `τ^{m+1}`
//! is given velocities drawn from the gas in equilibrium. The scheme
//! takes a step of any length: at a long step nearly every particle is
//! replaced, and the step costs a draw for each and next to no collisions.
//!
//! # How it is made
//!
//! - **The numbers.** The particles of the cell are shared out among
//!   `f_0, ..., f_m` and the gas in equilibrium one after another, each
//!   number rounded up or down at random so that it is right on average.
//! - **A particle of `f_n`** is what a collision leaves of a particle of
//!   `f_k` and one of `f_{n-k-1}`, with `k` as likely to be any of
//!   `0, ..., n-1`. Both particles that the collision leaves are of
//!   `f_n`: each ends the step so, or goes on into a collision of a
//!   higher order. So the collisions are laid out from the highest order
//!   down, each order making the particles that end the step in it and
//!   the ones that the orders above ask of it, and are made from the
//!   first order up, each taking its two particles at random from those
//!   that the lower orders have made, and a particle of `f_0` from the
//!   particles of the cell not yet touched. For the first order this is
//!   Nanbu's step on a share of the cell; for the second, half of the
//!   particles of `f_2` collide among themselves and then each with one
//!   of the other half.
//! - **No two of one family.** The two particles of a collision are to
//!   be drawn apart from each other. Two that have a collision of this
//!   step in common, their own or one of those they come of, are not:
//!   the two that one collision left, made to collide again, are one
//!   collision and not two. So each particle is taken from those that
//!   are no kin of the other. Where there is none, in a cell too small
//!   for its trees, the pair is made all the same and counted, as
//!   H-DSMC counts its partners that had met.
//! - **The gas in equilibrium.** The particles to be replaced are given
//!   velocities drawn from a normal distribution, moved and stretched so
//!   that together they have the momentum and the energy that the same
//!   particles had. That is a draw from the gas in equilibrium of that
//!   momentum and energy, and the step keeps both to rounding.
//!
//!   It has a price in a cell of few particles. The mean velocity of
//!   the particles replaced is kept, and it carries one part in `n` of
//!   the stress of `n` particles taken at random: so of the stress of a
//!   cell of `N` particles one part in `N` is kept in every step that
//!   replaces any, which the scheme would have taken away, and one
//!   particle alone is not replaced at all. In a cell of a million that
//!   is nothing. In a cell of 500 at a step of a tenth of a collision
//!   time it is 4% of the viscosity (Test 17 of the tests crate, and a
//!   check of this crate). The other schemes change the velocities two
//!   particles at a time and have nothing like it.
//!
//! The pairs of the trees are put to the acceptance test as those of
//! every other scheme are, and counted: a pair that the test turns down
//! is a dummy collision, and its two particles go on as they are.
//!
//! # Where it is from
//!
//! L. Pareschi and G. Russo, "Time relaxed Monte Carlo methods for the
//! Boltzmann equation", SIAM J. Sci. Comput. 23, 1253 (2001), as it is
//! set out in two later texts that were read for this: the lecture of
//! L. Pareschi, "Monte Carlo methods for integro-differential
//! equations" (Malaga, 2010), which has the scheme, its weights and the
//! steps of the first and the second order, and S. Trazzi, L. Pareschi
//! and B. Wennberg, "Adaptive and recursive time relaxed Monte Carlo
//! methods for rarefied gas dynamics", SIAM J. Sci. Comput. 31, 1379
//! (2009), whose Algorithms 4.2 and 4.3 are the sharing out and the
//! trees above, for any order. The paper of 2001 itself could not be
//! opened. The 2009 paper says of the weights `(1 - τ) τ^k` and
//! `τ^{m+1}` that they are "the simplest possible choice"; if the paper
//! of 2001 has others, they are not here.
//!
//! Three things are this code's and not theirs. Their listing keeps
//! the particle that a collision leaves over and hands it to the next
//! collision that asks for one of its order, whichever that is: here a
//! collision is not given two particles of one family, without which
//! the third order leaves the wrong share of a stress (a check of this
//! crate). Where a number of particles of `f_n` is odd, a coin says
//! whether one pair more is made, and the particles left as they are
//! make up the difference: their listing makes the pair always. And the
//! gas in equilibrium is drawn by moving and stretching normal numbers,
//! where they name the method of Pullin: the two draw from the same
//! distribution, and any draw that keeps the momentum of the cell
//! exactly and changes no other particle keeps the mean velocity of
//! the particles replaced, as this one does.
//!
//! It is for one gas. Neither text has a mixture.

use hdsmc::gas::GasModel;
use hdsmc::math;
use hdsmc::mixture::Bounds;
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report, StepError};
use hdsmc::vector::{Vector, add, dot, scale, sub};

use crate::pairs::{begin, checked_margin, collide_two};

/// The time relaxed Monte Carlo method of the given order: see the
/// [module](self).
///
/// It keeps nothing for a cell from one step to the next: the numbers of
/// a step are rounded at random.
#[derive(Debug, Clone)]
pub struct TimeRelaxed {
    order: usize,
    bound_margin: f64,
    /// Never filled: the scheme is for one gas.
    bounds: Bounds,
    /// What follows is kept only to save the making of it.
    ///
    /// The particles of the cell at hand, by their place in it, in the
    /// order in which they are drawn.
    drawn: Vec<u32>,
    /// For each particle, another of its family, or itself.
    kin: Vec<u32>,
    /// For each order, the `k` of each of its collisions.
    laid_out: Vec<Vec<u8>>,
    /// For each order, the particles that its collisions have left and
    /// that no collision above has taken yet.
    made: Vec<Vec<u32>>,
    /// The normal numbers of the particles that are replaced.
    normals: Vec<Vector>,
}

impl TimeRelaxed {
    /// The highest order that is taken.
    pub const HIGHEST_ORDER: usize = 64;

    /// The time relaxed method of the order `order`, with the bound as
    /// the gas model gives it.
    ///
    /// # Panics
    ///
    /// If `order` is not between 1 and [`Self::HIGHEST_ORDER`].
    pub fn of_order(order: usize) -> Self {
        assert!(
            (1..=Self::HIGHEST_ORDER).contains(&order),
            "the order must be between 1 and {}",
            Self::HIGHEST_ORDER
        );
        Self {
            order,
            bound_margin: 1.0,
            bounds: Bounds::default(),
            drawn: Vec::new(),
            kin: Vec::new(),
            laid_out: vec![Vec::new(); order + 1],
            made: vec![Vec::new(); order + 1],
            normals: Vec::new(),
        }
    }

    /// Multiplies the bound that the gas model gives by `margin`, which is 1
    /// unless set here.
    ///
    /// # Panics
    ///
    /// If `margin` is below 1 or not finite.
    pub fn with_bound_margin(mut self, margin: f64) -> Self {
        self.bound_margin = checked_margin(margin);
        self
    }

    /// The order of the scheme.
    pub fn order(&self) -> usize {
        self.order
    }

    /// The shares of the particles that a step of the collision fraction
    /// `zeta` gives to `f_0, ..., f_m`, and last to the gas in
    /// equilibrium: `(1 - τ) τ^k`, and `τ^{m+1}`, with `τ = 1 - e^{-ζ}`.
    pub fn shares(&self, zeta: f64) -> Vec<f64> {
        let collided = -math::exp_m1(-zeta);
        let mut shares = Vec::with_capacity(self.order + 2);
        let mut power = 1.0;
        for _ in 0..=self.order {
            shares.push((1.0 - collided) * power);
            power *= collided;
        }
        shares.push(power);
        shares
    }

    /// The pairs that a step of the collision fraction `zeta` puts to the
    /// acceptance test, for each particle of the cell, on average.
    ///
    /// A collision of the order `n` (one that leaves two particles of
    /// `f_n`) takes a particle of `f_k` and one of `f_{n-k-1}`, so each
    /// lower order is asked for `2/n` particles by it, on average. The
    /// two particles that a collision leaves either end the step or go
    /// on into a collision of a higher order, so the collisions `c_k` of
    /// the order `k` follow from the top down:
    ///
    /// ```text
    /// 2 c_k = A_k N + Σ_{n > k} (2/n) c_n.
    /// ```
    ///
    /// For the first order that is `A_1 / 2` for each particle, for the
    /// second `A_1 / 2 + 3 A_2 / 4`, and for the third
    /// `A_1 / 2 + 3 A_2 / 4 + 11 A_3 / 12`.
    pub fn pairs_for_each_particle(&self, zeta: f64) -> f64 {
        let shares = self.shares(zeta);
        let mut collisions = vec![0.0; self.order + 1];
        for k in (1..=self.order).rev() {
            let asked_from_above: f64 = (k + 1..=self.order)
                .map(|n| 2.0 * collisions[n] / n as f64)
                .sum();
            collisions[k] = 0.5 * (shares[k] + asked_from_above);
        }
        collisions.iter().sum()
    }
}

/// `x` rounded to the whole number below it or above it at random, so
/// that it is `x` on average.
fn rounded_at_random(x: f64, rng: &mut Rng) -> usize {
    let below = x.floor();
    let more = usize::from(rng.uniform() < x - below);
    below as usize + more
}

/// How often a particle that is no kin of the other is drawn for before
/// all of them are looked through.
const DRAWS_FOR_NO_KIN: usize = 8;

/// The particles of a cell as the collisions of a step take them: the
/// ones not yet touched, the ones that the collisions of each order have
/// left, and the families.
struct Taken<'a> {
    /// The particles, by their place in the cell: those from `next` on
    /// are not yet touched.
    drawn: &'a mut [u32],
    next: usize,
    kin: &'a mut [u32],
    made: &'a mut [Vec<u32>],
}

impl Taken<'_> {
    /// The particles that are not yet touched.
    fn not_yet_touched(&self) -> usize {
        self.drawn.len() - self.next
    }

    /// A particle of the cell as it is, `f_0`: any of those not yet
    /// touched, each as likely. Nothing, if there is none.
    fn fresh(&mut self, rng: &mut Rng) -> Option<u32> {
        let at = self.next;
        if at == self.drawn.len() {
            return None;
        }
        let from = at + rng.below((self.drawn.len() - at) as u64) as usize;
        self.drawn.swap(at, from);
        self.next += 1;
        Some(self.drawn[at])
    }

    /// The one particle that stands for the family of `particle`.
    fn family(&mut self, mut particle: u32) -> u32 {
        while self.kin[particle as usize] != particle {
            let next = self.kin[particle as usize];
            self.kin[particle as usize] = self.kin[next as usize];
            particle = next;
        }
        particle
    }

    /// Makes one family of those of the two particles.
    fn join(&mut self, first: u32, second: u32) {
        let (first, second) = (self.family(first), self.family(second));
        self.kin[first as usize] = second;
    }

    /// A particle of `f_k`: any of those that the collisions of the order
    /// `k` have left, each as likely. Nothing, if there is none.
    fn one_of(&mut self, k: usize, rng: &mut Rng) -> Option<u32> {
        if k == 0 {
            return self.fresh(rng);
        }
        let count = self.made[k].len();
        if count == 0 {
            return None;
        }
        let at = rng.below(count as u64) as usize;
        Some(self.made[k].swap_remove(at))
    }

    /// A particle of `f_k` that is no kin of `other`, if there is one,
    /// and else any, counted in the report.
    fn one_apart_from(
        &mut self,
        k: usize,
        other: u32,
        rng: &mut Rng,
        report: &mut Report,
    ) -> Option<u32> {
        if k == 0 {
            // A particle not yet touched is of no family but its own.
            return self.fresh(rng);
        }
        let count = self.made[k].len();
        if count == 0 {
            return None;
        }
        let family = self.family(other);
        for _ in 0..DRAWS_FOR_NO_KIN {
            let at = rng.below(count as u64) as usize;
            let particle = self.made[k][at];
            if self.family(particle) != family {
                return Some(self.made[k].swap_remove(at));
            }
        }
        for at in 0..count {
            let particle = self.made[k][at];
            if self.family(particle) != family {
                return Some(self.made[k].swap_remove(at));
            }
        }
        report.kin_paired += 1;
        let at = rng.below(count as u64) as usize;
        Some(self.made[k].swap_remove(at))
    }
}

impl CollisionStep for TimeRelaxed {
    /// The scheme keeps nothing for a cell.
    type Memory = ();

    fn collide<G: GasModel + ?Sized>(
        &mut self,
        cell: Cell<'_>,
        _memory: &mut (),
        time_step: f64,
        gas: &G,
        rng: &mut Rng,
    ) -> Result<Report, StepError> {
        assert!(
            gas.gases() == 1,
            "the time relaxed method is built for one gas"
        );
        assert!(
            u32::try_from(cell.velocities.len()).is_ok(),
            "a cell holds 2^32 - 1 particles at most"
        );
        let mut report = begin(
            &cell,
            time_step,
            gas,
            self.bound_margin,
            f64::INFINITY,
            &mut self.bounds,
        )?;
        let velocities = cell.velocities;
        let particles = velocities.len();
        if particles < 2 || report.collision_fraction == 0.0 {
            return Ok(report);
        }

        // The numbers: of the particles not yet given a place, the share
        // that the next term has of the weight not yet given. Those of
        // `f_0` are left as they are, and need no number of their own:
        // they are what the trees and the gas in equilibrium leave.
        let shares = self.shares(report.collision_fraction);
        let mut due = [0_usize; Self::HIGHEST_ORDER + 1];
        let (mut left, mut weight) = (particles, 1.0_f64);
        for (k, &share) in shares[..=self.order].iter().enumerate() {
            let of_these = if weight > 0.0 {
                rounded_at_random(share * left as f64 / weight, rng).min(left)
            } else {
                0
            };
            if k > 0 {
                due[k] = of_these;
            }
            left -= of_these;
            weight -= share;
        }
        let to_replace = left;

        // The collisions are laid out from the highest order down: each
        // order makes the particles that end the step in it and the ones
        // that the collisions above ask of it, two to a collision. An odd
        // number is made even by a coin, one particle more or one fewer
        // to end the step in the order, unless none is to end in it.
        let mut asked = [0_usize; Self::HIGHEST_ORDER + 1];
        for n in (1..=self.order).rev() {
            let needed = due[n] + asked[n];
            let one_more = needed % 2 == 1 && (due[n] == 0 || rng.uniform() < 0.5);
            let collisions = needed / 2 + usize::from(one_more);
            self.laid_out[n].clear();
            for _ in 0..collisions {
                let k = rng.below(n as u64) as usize;
                self.laid_out[n].push(k as u8);
                asked[k] += 1;
                asked[n - 1 - k] += 1;
            }
        }

        // And made from the first order up.
        self.drawn.clear();
        self.drawn.extend(0..particles as u32);
        self.kin.clear();
        self.kin.extend(0..particles as u32);
        for made in &mut self.made {
            made.clear();
        }
        let mut taken = Taken {
            drawn: &mut self.drawn,
            next: 0,
            kin: &mut self.kin,
            made: &mut self.made,
        };
        for n in 1..=self.order {
            for &k in &self.laid_out[n] {
                let (k, other) = (k as usize, n - 1 - k as usize);
                let pair = taken.one_of(k, rng).and_then(|first| {
                    match taken.one_apart_from(other, first, rng, &mut report) {
                        Some(second) => Some((first, second)),
                        None => {
                            // The cell has no particle for the pair.
                            if k > 0 {
                                taken.made[k].push(first);
                            }
                            None
                        }
                    }
                });
                let Some((first, second)) = pair else {
                    report.collisions_not_made += 1;
                    continue;
                };
                let (a, b) = (first as usize, second as usize);
                let met = collide_two(velocities[a], velocities[b], gas, rng, &mut report);
                if let Some((of_first, of_second)) = met {
                    velocities[a] = of_first;
                    velocities[b] = of_second;
                }
                taken.join(first, second);
                taken.made[n].push(first);
                taken.made[n].push(second);
            }
        }

        // The gas in equilibrium, for as many of the rest as are due it:
        // any of them, each as likely. The others are left as they are.
        let replaced = to_replace.min(taken.not_yet_touched());
        let first = taken.next;
        for _ in 0..replaced {
            taken.fresh(rng);
        }
        let these = &taken.drawn[first..first + replaced];
        report.replaced = replace(velocities, these, &mut self.normals, rng);
        Ok(report)
    }
}

/// Gives the particles `these` velocities drawn from the gas in
/// equilibrium that has their momentum and their energy, and says how
/// many were given one. Fewer than two are left as they are, and so are
/// particles that all have one velocity: there is no other draw.
fn replace(
    velocities: &mut [Vector],
    these: &[u32],
    normals: &mut Vec<Vector>,
    rng: &mut Rng,
) -> usize {
    let count = these.len();
    if count < 2 {
        return 0;
    }
    let n = count as f64;
    let mut mean = [0.0; 3];
    for &particle in these {
        mean = add(mean, velocities[particle as usize]);
    }
    mean = scale(mean, 1.0 / n);
    let energy: f64 = these
        .iter()
        .map(|&particle| {
            let about = sub(velocities[particle as usize], mean);
            dot(about, about)
        })
        .sum();

    normals.clear();
    let mut mean_of_the_normals = [0.0; 3];
    for _ in 0..count {
        let normal = [rng.normal(), rng.normal(), rng.normal()];
        mean_of_the_normals = add(mean_of_the_normals, normal);
        normals.push(normal);
    }
    mean_of_the_normals = scale(mean_of_the_normals, 1.0 / n);
    let energy_of_the_normals: f64 = normals
        .iter()
        .map(|&normal| {
            let about = sub(normal, mean_of_the_normals);
            dot(about, about)
        })
        .sum();
    if energy_of_the_normals <= 0.0 || energy <= 0.0 {
        return 0;
    }
    let stretch = (energy / energy_of_the_normals).sqrt();
    for (&particle, &normal) in these.iter().zip(normals.iter()) {
        velocities[particle as usize] = add(mean, scale(sub(normal, mean_of_the_normals), stretch));
    }
    count
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_shares_are_the_exact_weights_and_what_is_left() {
        for order in [1, 2, 3, 7] {
            for zeta in [0.05, 0.5, 1.0, 5.0] {
                let shares = TimeRelaxed::of_order(order).shares(zeta);
                assert_eq!(shares.len(), order + 2);
                let collided = 1.0 - (-zeta).exp();
                for (k, share) in shares[..=order].iter().enumerate() {
                    let exact = (-zeta).exp() * collided.powi(k as i32);
                    assert!((share - exact).abs() < 1e-14);
                }
                assert!((shares[order + 1] - collided.powi(order as i32 + 1)).abs() < 1e-14);
                assert!((shares.iter().sum::<f64>() - 1.0).abs() < 1e-13);
            }
        }
    }

    #[test]
    fn a_number_is_rounded_to_itself_on_average() {
        let mut rng = Rng::new(5);
        let draws = 200_000;
        let sum: usize = (0..draws).map(|_| rounded_at_random(2.3, &mut rng)).sum();
        assert!((sum as f64 / draws as f64 - 2.3).abs() < 0.005);
        assert_eq!(rounded_at_random(4.0, &mut rng), 4);
        assert_eq!(rounded_at_random(0.0, &mut rng), 0);
    }

    #[test]
    fn the_particles_replaced_keep_their_momentum_and_energy() {
        let mut rng = Rng::new(9);
        let mut velocities: Vec<Vector> = (0..50)
            .map(|i| [i as f64 * 0.1, 1.0 - i as f64 * 0.05, (i % 7) as f64])
            .collect();
        let before = velocities.clone();
        let these: Vec<u32> = (0..50).filter(|i| i % 3 != 0).collect();
        let sums = |velocities: &[Vector]| {
            these
                .iter()
                .fold(([0.0; 3], 0.0), |(momentum, energy), &i| {
                    let v = velocities[i as usize];
                    (add(momentum, v), energy + dot(v, v))
                })
        };
        let (momentum, energy) = sums(&velocities);
        let replaced = replace(&mut velocities, &these, &mut Vec::new(), &mut rng);
        assert_eq!(replaced, these.len());
        let (momentum_after, energy_after) = sums(&velocities);
        for axis in 0..3 {
            assert!((momentum[axis] - momentum_after[axis]).abs() < 1e-10);
        }
        assert!((energy - energy_after).abs() < 1e-9 * energy);
        // The others are as they were, and the ones replaced are not.
        for i in 0..50 {
            assert_eq!(velocities[i] == before[i], i % 3 == 0);
        }
    }

    #[test]
    fn one_particle_is_not_replaced_and_particles_at_one_velocity_stay() {
        let mut rng = Rng::new(9);
        let mut velocities: Vec<Vector> = vec![[1.0, 2.0, 3.0]; 4];
        assert_eq!(replace(&mut velocities, &[2], &mut Vec::new(), &mut rng), 0);
        assert_eq!(
            replace(&mut velocities, &[0, 1, 2, 3], &mut Vec::new(), &mut rng),
            0
        );
        assert_eq!(velocities, vec![[1.0, 2.0, 3.0]; 4]);
    }
}
