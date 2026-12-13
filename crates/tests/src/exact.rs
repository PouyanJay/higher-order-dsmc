//! The exact answers that the tests are measured against.
//!
//! Temperature and number density are one throughout, and the thermal
//! speed is `√(kT/m)`, which is then one too. Every function of the
//! standard library whose last bit a platform may round its own way is
//! taken from one implementation here, as in the solver, so that an exact
//! answer is the same number in a browser as on a laptop.

use std::f64::consts::PI;

use hdsmc::charged::Turn;
use hdsmc::math::exp;
use hdsmc::probabilities::{Probabilities, Series};

/// `Σ_{k ≤ order} x^k / k!`, the Taylor polynomial of `e^x`.
pub fn series_of_the_exponential(x: f64, order: usize) -> f64 {
    let mut term = 1.0;
    let mut sum = 1.0;
    for k in 1..=order {
        term *= x / k as f64;
        sum += term;
    }
    sum
}

/// What one step of the time relaxed scheme of the order `order` leaves
/// of a quantity that is linear in the distribution and relaxes `rate`
/// times as fast as the particles collide, at the collision fraction
/// `zeta`.
///
/// A collision of a particle of `g` with one of `h` leaves `1 - rate` of
/// the mean of the quantity in the two, so the terms of the Wild sum
/// have the coefficients of `(1 - τ)^{-(1 - rate)}` of it,
/// `c_k = c_{k-1} (k - rate) / k`, and the gas in equilibrium that
/// stands for the terms above the order has none:
///
/// ```text
/// (1 - τ) Σ_{k ≤ m} c_k τ^k,      τ = 1 - e^{-ζ}.
/// ```
///
/// With every term it is `(1 - τ)^{rate} = e^{-rate ζ}`, the exact
/// relaxation. A stress of Maxwell molecules that scatter evenly has the
/// rate 1/2, a heat flux and the fourth moment of the speed 1/3, and the
/// share of the particles that have not collided 1.
pub fn left_by_the_time_relaxed_scheme(order: usize, zeta: f64, rate: f64) -> f64 {
    let collided = -hdsmc::math::exp_m1(-zeta);
    let (mut coefficient, mut power, mut sum) = (1.0, 1.0, 1.0);
    for k in 1..=order {
        coefficient *= (k as f64 - rate) / k as f64;
        power *= collided;
        sum += coefficient * power;
    }
    (1.0 - collided) * sum
}

/// What the particles that one step of the time relaxed scheme replaces
/// keep of a flux of momentum, as a share of that of their cell, in a
/// cell of `particles` particles.
///
/// The particles replaced are given new velocities that have, together,
/// the momentum that the same particles had: without that the step would
/// not keep the momentum of the cell. So what their mean velocity
/// carries of the stress is not replaced. Of `n` particles taken at
/// random from a cell, each with the velocity `c` about that of the gas
/// there, the mean velocity `c̄` has
///
/// ```text
/// ⟨n c̄_x c̄_y⟩ = (1/n) ⟨Σ c_x c_y⟩,
/// ```
///
/// one part in `n` of their stress. The `n` particles have `n/N` of the
/// stress of a cell of `N`, and so keep `1/N` of it, whatever `n` is;
/// one particle alone is not replaced at all, and keeps the `1/N` that
/// is in it. The number replaced is `N τ^{m+1}` rounded up or down at
/// random, with `τ = 1 - e^{-ζ}`: at least one where that is one or
/// more, and one with the chance `N τ^{m+1}` where it is less. So the
/// share kept is the smaller of
///
/// ```text
/// 1/N      and      τ^{m+1}.
/// ```
///
/// It is added to what the scheme leaves of a stress
/// ([`left_by_the_time_relaxed_scheme`]). The stress here is that about
/// the velocity of the gas, which is what carries momentum from cell to
/// cell: about the mean velocity of the particles of the one cell, a
/// cell that is replaced whole has no stress left. In a cell of a million
/// particles it is nothing. In a cell of 500 it is 0.002 in a step, which
/// at a short step is not small beside the share of the stress that the
/// step is to take away: the viscosity is higher by 2/(N ζ) of itself or
/// so for Maxwell molecules, 4% at a tenth of a collision time.
///
/// `particles` is taken to be the number of every cell at every step.
/// Where `N τ^{m+1}` is near one, the scatter of the particles of a cell
/// lowers what is kept a little: a cell that holds fewer than the mean
/// has a shorter step of its own and replaces less than one particle.
/// In cells of 125 at a tenth of a collision time the first order keeps
/// 0.0076 so, and not 0.0080.
pub fn kept_by_the_particles_replaced(order: usize, zeta: f64, particles: f64) -> f64 {
    let collided = -hdsmc::math::exp_m1(-zeta);
    power(collided, order + 1).min(1.0 / particles)
}

/// `base` to a whole power, by multiplying.
pub fn power(base: f64, exponent: usize) -> f64 {
    (0..exponent).fold(1.0, |product, _| product * base)
}

/// The rate at which a particle of the speed `speed` collides in a gas of
/// hard spheres at rest in equilibrium at unit temperature, of the number
/// density `number_density` and the cross section `cross_section`:
///
/// `1/τ_b = (n σ_T / β) [e^{-x²}/√π + (x + 1/(2x)) erf(x)]`
///
/// with `x = β c` and `β = √(m/2kT)`.
pub fn collision_rate_among_hard_spheres(
    speed: f64,
    number_density: f64,
    cross_section: f64,
) -> f64 {
    let beta = 0.5_f64.sqrt();
    let x = beta * speed;
    number_density * cross_section / beta * (exp(-x * x) / PI.sqrt() + (x + 0.5 / x) * libm::erf(x))
}

/// The BKW solution: the exact relaxation of Maxwell molecules found by
/// Bobylev and by Krook and Wu,
///
/// `f = e^{-v²/2K} / (2πK)^{3/2} [(5K - 3)/2K + (1 - K)/2K² v²]`
///
/// with `K(t) = 1 - (1 - K₀) e^{-t/6}`, time in mean collision times.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bkw {
    /// `K` at the start. At 3/5, the least that it can be, no particle is
    /// at rest.
    pub k_at_the_start: f64,
}

impl Bkw {
    /// The BKW solution that starts as far from equilibrium as it can.
    pub fn from_the_farthest() -> Self {
        Self {
            k_at_the_start: 0.6,
        }
    }

    /// `K` at the time `t`.
    pub fn k(&self, time: f64) -> f64 {
        1.0 - (1.0 - self.k_at_the_start) * exp(-time / 6.0)
    }

    /// The fourth moment of the speed, `⟨v⁴⟩ = 15 K (2 - K)`.
    pub fn fourth_moment(&self, time: f64) -> f64 {
        let k = self.k(time);
        15.0 * k * (2.0 - k)
    }

    /// The share of the particles that are faster than `speed`.
    pub fn share_beyond(&self, speed: f64, time: f64) -> f64 {
        let k = self.k(time);
        let u = speed / k.sqrt();
        let bell = (2.0 / PI).sqrt() * exp(-0.5 * u * u);
        share_of_a_maxwellian_beyond(u) + (1.0 - k) / (2.0 * k) * bell * u * u * u
    }

    /// The share of the particles that are faster than `speed`, as a
    /// series in the time: the numbers `F_0, ..., F_order` of
    /// `F(t) = Σ_k F_k t^k`, about the start.
    ///
    /// One step of the method of order `m` makes the series of the
    /// distribution in the step up to `ζ^m`, so it gives
    /// `Σ_{k ≤ m} F_k ζ^k` of fast particles: [`Bkw::share_beyond_by_order`].
    pub fn series_of_the_share_beyond(&self, speed: f64, order: usize) -> Vec<f64> {
        let terms = order + 1;
        // K(t) = 1 - (1 - K₀) e^{-t/6}.
        let mut k = vec![0.0; terms];
        let mut term = -(1.0 - self.k_at_the_start);
        k[0] = self.k_at_the_start;
        for (j, k) in k.iter_mut().enumerate().skip(1) {
            term *= -1.0 / (6.0 * j as f64);
            *k = term;
        }
        // u = speed / √K, and the bell e^{-u²/2}.
        let u: Vec<f64> = series::power(&k, -0.5).iter().map(|c| c * speed).collect();
        let half_square: Vec<f64> = series::times(&u, &u).iter().map(|c| -0.5 * c).collect();
        let bell = series::exponential(&half_square);
        // erfc(u/√2), from its rate of change: -√(2/π) e^{-u²/2} u'.
        let mut erfc = vec![0.0; terms];
        erfc[0] = libm::erfc(u[0] / 2.0_f64.sqrt());
        for n in 1..terms {
            let sum: f64 = (1..=n).map(|j| j as f64 * u[j] * bell[n - j]).sum();
            erfc[n] = -(2.0 / PI).sqrt() * sum / n as f64;
        }
        // (1 - K) / 2K.
        let one_less_k: Vec<f64> = k
            .iter()
            .enumerate()
            .map(|(j, k)| if j == 0 { 1.0 - k } else { -k })
            .collect();
        let weight: Vec<f64> = series::times(&one_less_k, &series::power(&k, -1.0))
            .iter()
            .map(|c| 0.5 * c)
            .collect();
        let cube = series::times(&u, &series::times(&u, &u));
        let first = series::times(&u, &bell);
        let second = series::times(&weight, &series::times(&cube, &bell));
        (0..terms)
            .map(|n| erfc[n] + (2.0 / PI).sqrt() * (first[n] + second[n]))
            .collect()
    }

    /// The share of the particles faster than `speed` that one step of the
    /// collision fraction `zeta` gives, taken by the method of the order
    /// `order` from the start of the solution.
    pub fn share_beyond_by_order(&self, speed: f64, zeta: f64, order: usize) -> f64 {
        self.series_of_the_share_beyond(speed, order)
            .iter()
            .rev()
            .fold(0.0, |sum, coefficient| sum * zeta + coefficient)
    }
}

/// Sums in powers of the time, cut off after a given power: each is the
/// list of its numbers, lowest power first, and all in one calculation are
/// as long as each other.
mod series {
    use hdsmc::math::{exp, pow};

    /// The product of two series.
    pub fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
        (0..a.len())
            .map(|n| (0..=n).map(|j| a[j] * b[n - j]).sum())
            .collect()
    }

    /// A series to the power `exponent`. Its first number must be positive.
    pub fn power(a: &[f64], exponent: f64) -> Vec<f64> {
        let mut result = vec![0.0; a.len()];
        result[0] = pow(a[0], exponent);
        for n in 1..a.len() {
            let sum: f64 = (1..=n)
                .map(|j| (j as f64 * exponent - (n - j) as f64) * a[j] * result[n - j])
                .sum();
            result[n] = sum / (n as f64 * a[0]);
        }
        result
    }

    /// `e` to the power of a series.
    pub fn exponential(a: &[f64]) -> Vec<f64> {
        let mut result = vec![0.0; a.len()];
        result[0] = exp(a[0]);
        for n in 1..a.len() {
            let sum: f64 = (1..=n).map(|j| j as f64 * a[j] * result[n - j]).sum();
            result[n] = sum / n as f64;
        }
        result
    }
}

/// The share of the particles of a gas in equilibrium at unit temperature
/// that are faster than `speed`.
pub fn share_of_a_maxwellian_beyond(speed: f64) -> f64 {
    libm::erfc(speed / 2.0_f64.sqrt()) + (2.0 / PI).sqrt() * speed * exp(-0.5 * speed * speed)
}

/// What the particles of the group `j` hold of a quantity that is linear
/// in the distribution and relaxes `rate` times as fast as the particles
/// collide, as a share of what the gas held before the step:
/// `c_j = c_{j-1} (j - rate) / j`, with `c_0 = 1`.
///
/// A collision of a particle of `g` with one of `h` leaves `1 - rate` of
/// the mean of the quantity in the two, and the group `j + 1` is made of
/// the groups `l` and `j - l` for every `l` alike, so
/// `c_{j+1} = (1 - rate) (c_0 + ... + c_j) / (j + 1)`, which is the same.
/// At the rate 1/2 it is [`anisotropy_of_group`].
pub fn held_by_group(j: usize, rate: f64) -> f64 {
    (1..=j).fold(1.0, |product, i| product * (i as f64 - rate) / i as f64)
}

/// What one step of H-DSMC of the order `order` leaves of such a
/// quantity, added up over the groups with the probabilities of the
/// solver: `Σ_j a_j(ζ) c_j`.
///
/// It is `Σ_{k ≤ m} (-rate ζ)^k / k!`, Eq. (34), since the step is the
/// series of the solution in the step. Here it is not taken from that
/// formula but from the table that the collision step itself reads, so
/// that the table is what is checked.
pub fn left_by_the_groups(order: usize, zeta: f64, rate: f64) -> f64 {
    Series::new(order)
        .shares(zeta)
        .iter()
        .enumerate()
        .map(|(j, share)| share * held_by_group(j, rate))
        .sum()
}

/// `B_m`, the constant of the bound of one step: a step of H-DSMC of the
/// order `m` is off by `B_m ζ^{m+1}` at the most in total variation, for
/// any gas whose collision rate has a bound (error-bound.md, Theorem 1).
///
/// `B_m = b_{m+1} / (m+1)!`, with `b_0 = 1` and
/// `b_{n+1} = b_n + Σ_k C(n, k) b_k b_{n-k}`: the derivatives at nothing
/// of `1 / (2 e^{-s} - 1)`, which bound those of any solution of the
/// collision equation. `B_1 = 3`, `B_2 = 13/3`, `B_3 = 25/4`.
pub fn bound_of_one_step(order: usize) -> f64 {
    // `scaled[n]` is `b_n / n!`, for which the recursion has no
    // binomials: `(n + 1) s_{n+1} = s_n + Σ_k s_k s_{n-k}`.
    let mut scaled = vec![1.0];
    for n in 0..=order {
        let products: f64 = (0..=n).map(|k| scaled[k] * scaled[n - k]).sum();
        scaled.push((scaled[n] + products) / (n + 1) as f64);
    }
    scaled[order + 1]
}

/// `E_m(ζ)`, the most that one step of H-DSMC of the order `order` is
/// off in total variation: `Σ_{j ≤ m} |w_j - a_j| + (1 - e^{-ζ})^{m+1}`,
/// with `a_j` the probabilities of the step and `w_j = e^{-ζ} (1 -
/// e^{-ζ})^j` the exact weights (error-bound.md, Section 3).
///
/// The error of a step is `Σ_j (w_j - a_j) f_j`, and every group `f_j`
/// is a distribution. It is `B_m ζ^{m+1}` to the first term in the step
/// and never more ([`bound_of_one_step`]).
pub fn off_at_the_most_in_one_step(order: usize, zeta: f64) -> f64 {
    let collided = -hdsmc::math::exp_m1(-zeta);
    let mut weight = 1.0 - collided;
    let mut off = 0.0;
    for share in Series::new(order).shares(zeta) {
        off += (weight - share).abs();
        weight *= collided;
    }
    off + power(collided, order + 1)
}

/// The moments of the speed of a gas with no direction, each over what
/// it is in equilibrium: `z_n = ⟨v^{2n}⟩ / ⟨v^{2n}⟩_eq`, for `n` from
/// nothing up. `z_0` and `z_1` are one: the particles and their energy.
///
/// For Maxwell molecules that scatter evenly they obey the equations of
/// Krook and Wu, `dz_n/dt = -z_n + Σ_k z_k z_{n-k} / (n + 1)`, time in
/// mean collision times: a collision of a particle of `g` with one of
/// `h` gives the moments [`Moments::of_a_collision`].
pub struct Moments;

impl Moments {
    /// The moments of the exact solution of Bobylev and of Krook and Wu
    /// with the parameter `k`: `z_n = k^{n-1} (n - (n - 1) k)`, up to
    /// `z_highest`.
    pub fn of_bkw(k: f64, highest: usize) -> Vec<f64> {
        (0..=highest)
            .map(|n| match n {
                0 => 1.0,
                n => power(k, n - 1) * (n as f64 - (n - 1) as f64 * k),
            })
            .collect()
    }

    /// The moments of the particles that the collisions of a particle of
    /// `g` with one of `h` leave: `Σ_k g_k h_{n-k} / (n + 1)`.
    pub fn of_a_collision(g: &[f64], h: &[f64]) -> Vec<f64> {
        (0..g.len())
            .map(|n| (0..=n).map(|k| g[k] * h[n - k]).sum::<f64>() / (n + 1) as f64)
            .collect()
    }

    /// The moments of the gas after one step of H-DSMC of the order
    /// `order`: those of the groups, each made of the groups below it,
    /// added up with the probabilities of the solver.
    pub fn after_a_step(moments: &[f64], order: usize, zeta: f64) -> Vec<f64> {
        let mut groups = vec![moments.to_vec()];
        for j in 0..order {
            let mut next = vec![0.0; moments.len()];
            for l in 0..=j {
                let made = Self::of_a_collision(&groups[l], &groups[j - l]);
                for (sum, moment) in next.iter_mut().zip(made) {
                    *sum += moment / (j + 1) as f64;
                }
            }
            groups.push(next);
        }
        let shares = Series::new(order).shares(zeta);
        (0..moments.len())
            .map(|n| shares.iter().zip(&groups).map(|(a, f)| a * f[n]).sum())
            .collect()
    }
}

/// `C(2j, j) / 4^j`: the anisotropy of the particles of the group `j`, as a
/// share of that of the gas before the step, Eq. (31).
pub fn anisotropy_of_group(j: usize) -> f64 {
    (1..=j).fold(1.0, |product, i| {
        product * (2 * i - 1) as f64 / (2 * i) as f64
    })
}

/// Charged particles of one kind at rest, hotter along one axis than
/// across it: each component of a velocity is normal, with the
/// temperature of its axis. What the pairs of such a gas carry of its
/// stress, for the formulas of Test 19 (`charged-particles.md`).
///
/// The stress here is the difference of the temperatures, `T_x - (T_y +
/// T_z) / 2`. A pair of the relative velocity `g` carries of it
/// `S(g) = g² (3 μ² - 1) / 2`, where `μ` is the cosine of the angle of `g` with the
/// hot axis, and a collision that leaves `λ` of that takes `(1 - λ) S(g) /
/// 4` from the stress of the gas for each particle of the pair.
#[derive(Debug, Clone)]
pub struct HotterAlongOneAxis {
    /// The relative speeds at which the sums are taken.
    speeds: Vec<f64>,
    /// At each, the mean of `S(g)` over the pairs of that relative speed,
    /// times their share of the pairs.
    carried: Vec<f64>,
    /// The difference of the temperatures.
    difference: f64,
}

impl HotterAlongOneAxis {
    /// The gas of the temperatures `along` its hot axis and `across` it.
    ///
    /// # Panics
    ///
    /// If the temperatures are not positive, or are the same.
    pub fn new(along: f64, across: f64) -> Self {
        assert!(
            along > 0.0 && across > 0.0 && along != across,
            "the temperatures must be positive, and not the same"
        );
        // The relative velocity of a pair is normal, with twice the
        // temperature of each axis: its density at the speed g and the
        // cosine μ is e^(-g² q(μ)), over (4π)^(3/2) sqrt(T_x T_y²).
        let q = |cosine: f64| {
            cosine * cosine / (4.0 * along) + (1.0 - cosine * cosine) / (4.0 * across)
        };
        let norm = 2.0 * PI / ((4.0 * PI).powf(1.5) * (along * across * across).sqrt());
        // The speeds are closer together near zero, where the slow pairs
        // are, the ones that a collision turns the most.
        const SPEEDS: usize = 4000;
        const COSINES: usize = 2000;
        let reach = 14.0 * along.max(across).sqrt();
        let mut speeds = Vec::with_capacity(SPEEDS);
        let mut carried = Vec::with_capacity(SPEEDS);
        for point in 0..SPEEDS {
            let u = (point as f64 + 0.5) / SPEEDS as f64;
            let g = reach * u * u;
            let width = 2.0 * reach * u / SPEEDS as f64;
            // Simpson's rule over the cosine.
            let mut sum = 0.0;
            for at in 0..=COSINES {
                let cosine = 2.0 * at as f64 / COSINES as f64 - 1.0;
                let weight = if at == 0 || at == COSINES {
                    1.0
                } else if at % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                sum += weight * 0.5 * (3.0 * cosine * cosine - 1.0) * exp(-g * g * q(cosine));
            }
            let over_the_cosine = sum * 2.0 / (3.0 * COSINES as f64);
            speeds.push(g);
            carried.push(norm * width * g * g * g * g * over_the_cosine);
        }
        Self {
            speeds,
            carried,
            difference: along - across,
        }
    }

    /// The mean over the pairs of `S(g)` times `of(g)`.
    fn mean_of_the_stress_times(&self, of: impl Fn(f64) -> f64) -> f64 {
        self.speeds
            .iter()
            .zip(&self.carried)
            .map(|(&g, carried)| carried * of(g))
            .sum()
    }

    /// The mean over the pairs of what a pair carries of the stress:
    /// twice the difference of the temperatures, if the sums are right.
    pub fn carried_by_a_pair(&self) -> f64 {
        self.mean_of_the_stress_times(|_| 1.0)
    }

    /// The rate at which the difference of the temperatures of the plasma
    /// falls at the start, as a share of it, where the particles deflect
    /// with the strength `Γ`: `(3 Γ / 4) ⟨S(g) / g³⟩` over the difference.
    pub fn rate_of_the_plasma(&self, strength: f64) -> f64 {
        0.75 * strength * self.mean_of_the_stress_times(|g| 1.0 / (g * g * g)) / self.difference
    }

    /// The same rate of the gas of the time `ε`, whose pairs are kept
    /// together for that time and turned once by the law `turn`.
    pub fn rate_of_the_gas(&self, turn: Turn, strength: f64, time: f64) -> f64 {
        let taken = self.mean_of_the_stress_times(|g| {
            1.0 - turn.leaves_of_the_stress(strength * time / (g * g * g))
        });
        taken / (4.0 * time * self.difference)
    }

    /// What is left of the difference of the temperatures when every
    /// particle has been in one pair for the time `ε`: one step of the
    /// schemes of Takizuka and Abe and of Nanbu.
    pub fn left_by_one_pairing(&self, turn: Turn, strength: f64, time: f64) -> f64 {
        1.0 - time * self.rate_of_the_gas(turn, strength, time)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tolerance: f64) -> bool {
        (a - b).abs() <= tolerance
    }

    #[test]
    fn the_series_is_that_of_the_exponential() {
        assert_eq!(series_of_the_exponential(-0.3, 1), 0.7);
        assert!(close(series_of_the_exponential(-0.3, 2), 0.745, 1e-15));
        assert!(close(
            series_of_the_exponential(-0.3, 30),
            (-0.3_f64).exp(),
            1e-15
        ));
        assert_eq!(power(1.5, 0), 1.0);
        assert_eq!(power(1.5, 3), 3.375);
    }

    #[test]
    fn the_time_relaxed_scheme_leaves_the_terms_of_its_order() {
        // The first order leaves (1 - τ)(1 + τ/2) of a stress, and the
        // second 3τ²/8 more of it.
        let collided = 1.0 - (-0.5_f64).exp();
        let first = (1.0 - collided) * (1.0 + 0.5 * collided);
        assert!(close(
            left_by_the_time_relaxed_scheme(1, 0.5, 0.5),
            first,
            1e-15
        ));
        assert!(close(
            left_by_the_time_relaxed_scheme(2, 0.5, 0.5),
            first + (1.0 - collided) * 0.375 * collided * collided,
            1e-15
        ));
        // Of the particles that have not collided it leaves e^{-ζ}, at
        // any order.
        for order in [1, 4] {
            assert!(close(
                left_by_the_time_relaxed_scheme(order, 1.3, 1.0),
                (-1.3_f64).exp(),
                1e-15
            ));
        }
        // With every term it is the exact relaxation, and a step of
        // nothing leaves all.
        for (zeta, rate) in [(0.3, 0.5), (2.0, 1.0 / 3.0), (4.0, 0.5)] {
            assert!(close(
                left_by_the_time_relaxed_scheme(3000, zeta, rate),
                (-rate * zeta).exp(),
                1e-9
            ));
        }
        assert_eq!(left_by_the_time_relaxed_scheme(2, 0.0, 0.5), 1.0);
    }

    #[test]
    fn the_particles_replaced_keep_a_part_in_as_many_as_the_cell_has() {
        // One part in N where a step replaces a particle or more of the
        // cell, and all of the share that is to be replaced where it
        // replaces less than one.
        let collided = 1.0 - (-0.1_f64).exp();
        assert_eq!(kept_by_the_particles_replaced(1, 0.1, 500.0), 1.0 / 500.0);
        assert!(close(
            kept_by_the_particles_replaced(2, 0.1, 500.0),
            collided.powi(3),
            1e-15
        ));
        assert_eq!(kept_by_the_particles_replaced(1, 5.0, 1e6), 1e-6);
        assert_eq!(kept_by_the_particles_replaced(3, 0.0, 500.0), 0.0);
    }

    #[test]
    fn the_mean_rate_of_hard_spheres_is_that_of_kinetic_theory() {
        // The rate of a particle of the speed c, taken over the speeds of
        // a gas in equilibrium, must come out as √2 n σ_T c̄, with
        // c̄ = √(8/π) the mean speed.
        let steps = 200_000;
        let width = 12.0 / steps as f64;
        let mut mean = 0.0;
        for i in 0..steps {
            let c = (i as f64 + 0.5) * width;
            let share = (2.0 / PI).sqrt() * c * c * (-0.5 * c * c).exp() * width;
            mean += share * collision_rate_among_hard_spheres(c, 1.0, 1.0);
        }
        let expected = 2.0_f64.sqrt() * (8.0 / PI).sqrt();
        assert!(close(mean, expected, 1e-8), "{mean} and {expected}");

        // A particle far faster than the gas sweeps through it at its own
        // speed, and one at rest is met at the mean speed of the gas.
        assert!(close(
            collision_rate_among_hard_spheres(1e3, 2.0, 3.0) / (2.0 * 3.0 * 1e3),
            1.0,
            1e-5
        ));
        assert!(close(
            collision_rate_among_hard_spheres(1e-6, 1.0, 1.0),
            (8.0 / PI).sqrt(),
            1e-9
        ));
    }

    #[test]
    fn the_bkw_solution_goes_from_its_start_to_equilibrium() {
        let bkw = Bkw::from_the_farthest();
        assert_eq!(bkw.k(0.0), 0.6);
        assert!(close(bkw.fourth_moment(0.0), 12.6, 1e-12));
        assert!(close(bkw.fourth_moment(1e3), 15.0, 1e-12));
        assert!(close(bkw.k(6.0), 1.0 - 0.4 / std::f64::consts::E, 1e-15));

        // The share beyond a speed, against the sum of the distribution.
        for (time, speed) in [(0.0, 3.5), (0.0, 1.0), (2.0, 3.5), (5.0, 0.3), (50.0, 2.0)] {
            let k = bkw.k(time);
            let steps = 400_000;
            let width = 40.0 / steps as f64;
            let mut beyond = 0.0;
            let mut all = 0.0;
            for i in 0..steps {
                let v = (i as f64 + 0.5) * width;
                let density = 4.0 * PI * v * v * (-v * v / (2.0 * k)).exp()
                    / (2.0 * PI * k).powf(1.5)
                    * ((5.0 * k - 3.0) / (2.0 * k) + (1.0 - k) / (2.0 * k * k) * v * v)
                    * width;
                all += density;
                if v > speed {
                    beyond += density;
                }
            }
            assert!(close(all, 1.0, 1e-9));
            assert!(
                close(bkw.share_beyond(speed, time), beyond, 2e-6),
                "{} and {beyond}",
                bkw.share_beyond(speed, time)
            );
        }
        assert!(close(bkw.share_beyond(3.5, 0.0), 1.0436e-3, 1e-7));
        assert!(close(share_of_a_maxwellian_beyond(3.5), 6.574e-3, 1e-6));
        assert_eq!(share_of_a_maxwellian_beyond(0.0), 1.0);
    }

    #[test]
    fn the_series_of_the_fast_particles_is_that_of_the_solution() {
        let bkw = Bkw::from_the_farthest();

        // Taken far enough, the series is the solution itself.
        for (speed, time) in [(3.5, 0.5), (3.5, 1.0), (1.0, 0.7), (2.0, 0.3)] {
            let by_series = bkw.share_beyond_by_order(speed, time, 40);
            let exact = bkw.share_beyond(speed, time);
            assert!(
                close(by_series / exact, 1.0, 1e-12),
                "{by_series} and {exact}"
            );
        }
        assert_eq!(
            bkw.share_beyond_by_order(3.5, 0.3, 0),
            bkw.share_beyond(3.5, 0.0)
        );

        // Its first numbers, against the slopes of the solution at the
        // start, taken by differences.
        let series = bkw.series_of_the_share_beyond(3.5, 3);
        let at = |time: f64| bkw.share_beyond(3.5, time);
        let h = 1e-3;
        let slope = (at(h) - at(-h)) / (2.0 * h);
        let curvature = (at(h) - 2.0 * at(0.0) + at(-h)) / (h * h);
        assert!(close(series[1] / slope, 1.0, 1e-6), "{} {slope}", series[1]);
        assert!(close(2.0 * series[2] / curvature, 1.0, 1e-5));
        assert!(close(series[0], 1.0436e-3, 1e-7));
        assert!(close(series[1], 7.7462e-4, 1e-8));
        assert!(close(series[2], 1.0260e-4, 1e-8));
        assert!(close(series[3], -2.9350e-5, 1e-8));

        // The first order gives too few fast particles after a step, and
        // each order after it is nearer.
        let exact = at(0.5);
        let off: Vec<f64> = (1..=3)
            .map(|order| (bkw.share_beyond_by_order(3.5, 0.5, order) - exact).abs())
            .collect();
        assert!(bkw.share_beyond_by_order(3.5, 0.5, 1) < exact);
        assert!(off.windows(2).all(|pair| pair[1] < pair[0]), "{off:?}");
    }

    #[test]
    fn a_group_holds_of_a_quantity_what_its_collisions_leave() {
        // At the rate 1/2 it is the anisotropy of Eq. (31), and at the
        // rate 1 nothing: a particle that has collided is not of the
        // beam.
        for j in 0..6 {
            assert_eq!(held_by_group(j, 0.5), anisotropy_of_group(j));
            assert_eq!(held_by_group(j, 1.0), if j == 0 { 1.0 } else { 0.0 });
        }
        // And it is what the groups below it leave after one collision
        // more: c_{j+1} = (1 - rate) (c_0 + ... + c_j) / (j + 1).
        for rate in [1.0 / 3.0, 0.5, 0.8] {
            let mut below = 0.0;
            for j in 0..8 {
                below += held_by_group(j, rate);
                let made = (1.0 - rate) * below / (j + 1) as f64;
                assert!(close(held_by_group(j + 1, rate), made, 1e-15));
            }
        }
    }

    #[test]
    fn the_groups_leave_the_series_of_the_exponential() {
        // Eq. (34), from the table that the collision step reads.
        for order in 1..=5 {
            for zeta in [0.05, 0.2, 2.0 / (order + 1) as f64] {
                for rate in [1.0, 0.5, 1.0 / 3.0] {
                    let series = series_of_the_exponential(-rate * zeta, order);
                    let left = left_by_the_groups(order, zeta, rate);
                    assert!(close(left, series, 1e-14), "{order} {zeta} {rate}");
                }
            }
        }
    }

    #[test]
    fn the_constant_of_the_bound_is_that_of_the_note() {
        let expected = [3.0, 13.0 / 3.0, 25.0 / 4.0, 541.0 / 60.0, 4683.0 / 360.0];
        for (order, &constant) in (1..).zip(&expected) {
            assert!(close(bound_of_one_step(order), constant, 1e-13));
        }
    }

    #[test]
    fn one_step_is_never_off_by_more_than_its_bound() {
        for order in 1..=5 {
            let bound = bound_of_one_step(order);
            let longest = 2.0 / (order + 1) as f64;
            let mut last = 0.0;
            for halving in 0..6 {
                let zeta = longest / (1 << halving) as f64;
                let off = off_at_the_most_in_one_step(order, zeta);
                let over = off / (bound * power(zeta, order + 1));
                // Under the bound, and nearer to it the shorter the step:
                // the bound is the first term of the error in the step.
                assert!(over < 1.0 && over > last, "{order} {zeta} {over}");
                last = over;
            }
            assert!(last > 0.94, "{order} {last}");
        }
        // The first order at its longest step: e^{-1} against nothing,
        // 1 - e^{-1} of the first group short, and what collides twice.
        let (none, once) = ((-1.0_f64).exp(), 1.0 - (-1.0_f64).exp());
        let off = none + (1.0 - none * once) + once * once;
        assert!(close(off_at_the_most_in_one_step(1, 1.0), off, 1e-15));
    }

    #[test]
    fn the_moments_of_the_exact_solution_obey_krook_and_wu() {
        // dz_n/dt = -z_n + Σ_k z_k z_{n-k} / (n + 1), with K(t) of the
        // solution of Bobylev and of Krook and Wu.
        let bkw = Bkw::from_the_farthest();
        let at = |time: f64| Moments::of_bkw(bkw.k(time), 6);
        for time in [0.0, 0.7, 3.0] {
            let h = 1e-4;
            let (before, now, after) = (at(time - h), at(time), at(time + h));
            let gained = Moments::of_a_collision(&now, &now);
            for n in 0..=6 {
                let rate = (after[n] - before[n]) / (2.0 * h);
                assert!(close(rate, gained[n] - now[n], 1e-8), "{n} at {time}");
            }
            assert_eq!((now[0], now[1]), (1.0, 1.0));
        }
        // In equilibrium every moment is one, and a collision keeps it.
        let rest = Moments::of_bkw(1.0, 6);
        assert_eq!(rest, vec![1.0; 7]);
        for moment in Moments::after_a_step(&rest, 4, 0.4) {
            assert!(close(moment, 1.0, 1e-14));
        }
    }

    #[test]
    fn a_step_on_the_moments_is_of_its_order() {
        // One step of the order m is off by the term ζ^{m+1} of the
        // series of every moment, and the time 2 by ζ^m: at half the
        // step, 2^{m+1} and 2^m times less.
        let bkw = Bkw::from_the_farthest();
        let start = Moments::of_bkw(bkw.k_at_the_start, 6);
        let off = |order: usize, steps: usize, n: usize| {
            let zeta = 2.0 / steps as f64;
            let mut moments = start.clone();
            let mut of_one_step = 0.0;
            for step in 0..steps {
                moments = Moments::after_a_step(&moments, order, zeta);
                if step == 0 {
                    of_one_step = moments[n] - Moments::of_bkw(bkw.k(zeta), 6)[n];
                }
            }
            (of_one_step, moments[n] - Moments::of_bkw(bkw.k(2.0), 6)[n])
        };
        for order in 1..=4 {
            // The sixth moment is linear, and the eighth is not.
            for n in [3, 4] {
                let (one, at_the_time) = off(order, 16 * (order + 1), n);
                let (half, half_at_the_time) = off(order, 32 * (order + 1), n);
                let slope = (one / half).ln() / 2.0_f64.ln();
                assert!(close(slope, (order + 1) as f64, 0.1), "{order} {n} {slope}");
                let slope = (at_the_time / half_at_the_time).ln() / 2.0_f64.ln();
                assert!(close(slope, order as f64, 0.1), "{order} {n} {slope}");
            }
            // The first two moments are the particles and their energy:
            // a step keeps them.
            let kept = Moments::after_a_step(&start, order, 0.3);
            assert!(close(kept[0], 1.0, 1e-15) && close(kept[1], 1.0, 1e-15));
            // And the fourth moment is linear, at the rate 1/3: the step
            // leaves the series of the exponential of what it is off.
            let left = (kept[2] - 1.0) / (start[2] - 1.0);
            assert!(close(left, series_of_the_exponential(-0.1, order), 1e-14));
        }
    }

    #[test]
    fn the_groups_have_the_anisotropy_of_eq_31() {
        let expected = [1.0, 0.5, 0.375, 0.3125, 35.0 / 128.0];
        for (j, &share) in expected.iter().enumerate() {
            assert_eq!(anisotropy_of_group(j), share);
        }
    }

    /// The rate of Kogan's formula for a gas of two temperatures, as the
    /// plasma formulary of the Naval Research Laboratory writes it, in
    /// the units of this crate.
    fn rate_by_the_closed_form(strength: f64, along: f64, across: f64) -> f64 {
        let a = across / along - 1.0;
        let root = a.abs().sqrt();
        let of_the_angle = if a > 0.0 {
            root.atan() / root
        } else {
            root.atanh() / root
        };
        3.0 * strength / (8.0 * PI.sqrt() * along.powf(1.5)) * (-3.0 + (a + 3.0) * of_the_angle)
            / (a * a)
    }

    #[test]
    fn the_pairs_of_a_gas_hotter_along_one_axis_carry_twice_its_stress() {
        for (along, across) in [(1.4, 0.8), (2.2, 0.4), (0.7, 1.15)] {
            let gas = HotterAlongOneAxis::new(along, across);
            let carried = gas.carried_by_a_pair();
            assert!(
                (carried - 2.0 * (along - across)).abs() < 1e-7,
                "{along}, {across}: the pairs carry {carried}"
            );
        }
    }

    #[test]
    fn the_rate_of_the_plasma_is_that_of_the_closed_form() {
        let strength = 10.0 * PI.sqrt();
        for (along, across) in [(1.4, 0.8), (2.2, 0.4), (0.7, 1.15), (1.002, 0.999)] {
            let rate = HotterAlongOneAxis::new(along, across).rate_of_the_plasma(strength);
            let wanted = rate_by_the_closed_form(strength, along, across);
            assert!(
                (rate - wanted).abs() < 1e-6 * wanted,
                "{along}, {across}: {rate}, and the closed form has {wanted}"
            );
        }
        // A small difference at the temperature one falls at the rate one:
        // it is what the unit of time of Test 19 is.
        let rate = HotterAlongOneAxis::new(1.002, 0.999).rate_of_the_plasma(strength);
        assert!((rate - 1.0).abs() < 2e-3, "{rate}");
    }

    #[test]
    fn the_gas_of_a_time_tends_to_the_plasma_as_the_time_goes_to_nothing() {
        let strength = 10.0 * PI.sqrt();
        let gas = HotterAlongOneAxis::new(1.4, 0.8);
        let plasma = gas.rate_of_the_plasma(strength);
        let under =
            |turn: Turn, time: f64| 1.0 - gas.rate_of_the_gas(turn, strength, time) / plasma;
        let laws = [
            Turn::TakizukaAbe,
            Turn::Nanbu,
            Turn::OneAngle,
            Turn::ForTheStress,
        ];
        // Every law is under the plasma, each less than the one before it.
        for time in [0.1, 0.0125] {
            let mut last = 1.0;
            for law in laws {
                let now = under(law, time);
                assert!(now > 0.0 && now < last, "{law:?} at {time}: {now}");
                last = now;
            }
        }
        // And nearer as the time is halved: by a half in the end for the
        // first three, which is the first order, and by more for the one
        // made for the stress, whose error is of the slow pairs alone.
        let slope = |turn: Turn| (under(turn, 1.0 / 2560.0) / under(turn, 1.0 / 5120.0)).log2();
        for law in [Turn::TakizukaAbe, Turn::Nanbu, Turn::OneAngle] {
            let slope = slope(law);
            assert!((0.8..1.0).contains(&slope), "{law:?}: {slope}");
        }
        let slope = slope(Turn::ForTheStress);
        assert!((slope - 4.0 / 3.0).abs() < 0.05, "{slope}");
    }
}
