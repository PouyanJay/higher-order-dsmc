//! The exact answers that the tests are measured against.
//!
//! Temperature and number density are one throughout, and the thermal
//! speed is `√(kT/m)`, which is then one too. Every function of the
//! standard library whose last bit a platform may round its own way is
//! taken from one implementation here, as in the solver, so that an exact
//! answer is the same number in a browser as on a laptop.

use std::f64::consts::PI;

use hdsmc::math::exp;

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

/// `C(2j, j) / 4^j`: the anisotropy of the particles of the group `j`, as a
/// share of that of the gas before the step, Eq. (31).
pub fn anisotropy_of_group(j: usize) -> f64 {
    (1..=j).fold(1.0, |product, i| {
        product * (2 * i - 1) as f64 / (2 * i) as f64
    })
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
    fn the_groups_have_the_anisotropy_of_eq_31() {
        let expected = [1.0, 0.5, 0.375, 0.3125, 35.0 / 128.0];
        for (j, &share) in expected.iter().enumerate() {
            assert_eq!(anisotropy_of_group(j), share);
        }
    }
}
