//! What the checks share: gases to start from, and the moments to measure.

#![allow(dead_code)]

use hdsmc::random::Rng;
use hdsmc::vector::{Vector, dot, scale, sub};

#[track_caller]
pub fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} is not within {tolerance} of {expected}"
    );
}

/// A gas at rest in which the temperature along each axis is the one given,
/// a temperature being the mean square of a component of the velocity.
pub fn gas_at_rest(particles: usize, temperatures: [f64; 3], rng: &mut Rng) -> Vec<Vector> {
    let widths = temperatures.map(f64::sqrt);
    (0..particles)
        .map(|_| {
            [
                widths[0] * rng.normal(),
                widths[1] * rng.normal(),
                widths[2] * rng.normal(),
            ]
        })
        .collect()
}

/// A gas at rest with a heat flux along x: two streams of equal weight
/// that move against each other, one colder than the other.
pub fn gas_with_a_heat_flux(particles: usize, rng: &mut Rng) -> Vec<Vector> {
    let mut velocities = gas_at_rest(particles / 2, [0.5; 3], rng);
    velocities.extend(gas_at_rest(particles - particles / 2, [1.5; 3], rng));
    for (i, velocity) in velocities.iter_mut().enumerate() {
        velocity[0] += if i < particles / 2 { 1.0 } else { -1.0 };
    }
    velocities
}

/// A gas distributed as the BKW solution at the parameter `k`,
///
/// `f = e^{-v²/2K} / (2πK)^{3/2} [(5K - 3) / 2K + (1 - K) / 2K² v²]`
///
/// which is a mixture: a share `(5K - 3) / 2K` of a Maxwellian of
/// temperature `K`, and the rest of the density `v² e^{-v²/2K}`, whose speed
/// is the length of five normal numbers of variance `K`.
pub fn bkw_gas(particles: usize, k: f64, rng: &mut Rng) -> Vec<Vector> {
    let share_of_the_maxwellian = (5.0 * k - 3.0) / (2.0 * k);
    assert!(share_of_the_maxwellian >= 0.0);
    let width = k.sqrt();
    (0..particles)
        .map(|_| {
            if rng.uniform() < share_of_the_maxwellian {
                [
                    width * rng.normal(),
                    width * rng.normal(),
                    width * rng.normal(),
                ]
            } else {
                let squares: f64 = (0..5).map(|_| rng.normal().powi(2)).sum();
                scale(rng.direction(), width * squares.sqrt())
            }
        })
        .collect()
}

/// The sum of the velocities: the momentum, for particles of unit mass.
pub fn momentum(velocities: &[Vector]) -> Vector {
    let mut sum = [0.0; 3];
    for velocity in velocities {
        for axis in 0..3 {
            sum[axis] += velocity[axis];
        }
    }
    sum
}

/// The sum of the squares of the velocities: twice the energy, for particles
/// of unit mass.
pub fn energy(velocities: &[Vector]) -> f64 {
    velocities
        .iter()
        .map(|&velocity| dot(velocity, velocity))
        .sum()
}

pub fn mean_velocity(velocities: &[Vector]) -> Vector {
    momentum(velocities).map(|sum| sum / velocities.len() as f64)
}

/// The mean of a function of the velocity of a particle relative to the
/// gas as a whole.
pub fn mean_of(velocities: &[Vector], of: impl Fn(Vector) -> f64) -> f64 {
    let mean = mean_velocity(velocities);
    velocities
        .iter()
        .map(|&velocity| of(sub(velocity, mean)))
        .sum::<f64>()
        / velocities.len() as f64
}

/// The temperature along each axis.
pub fn temperatures(velocities: &[Vector]) -> [f64; 3] {
    [0, 1, 2].map(|axis| mean_of(velocities, |c| c[axis] * c[axis]))
}

/// The anisotropy of Section 2.9, `T_x - (T_y + T_z) / 2`.
pub fn anisotropy(velocities: &[Vector]) -> f64 {
    let [x, y, z] = temperatures(velocities);
    x - 0.5 * (y + z)
}

/// The heat flux along x, `<c_x c²> / 2`.
pub fn heat_flux(velocities: &[Vector]) -> f64 {
    0.5 * mean_of(velocities, |c| c[0] * dot(c, c))
}

/// The fourth moment of the speed, `<c⁴>`.
pub fn fourth_moment(velocities: &[Vector]) -> f64 {
    mean_of(velocities, |c| dot(c, c) * dot(c, c))
}

/// The mean of the samples, and the standard error of that mean.
pub fn mean_and_error(samples: &[f64]) -> (f64, f64) {
    let n = samples.len() as f64;
    let mean = samples.iter().sum::<f64>() / n;
    let variance = samples.iter().map(|s| (s - mean) * (s - mean)).sum::<f64>() / (n - 1.0);
    (mean, (variance / n).sqrt())
}

/// The Taylor polynomial of order `order` of `e^x`.
pub fn series_of_the_exponential(x: f64, order: usize) -> f64 {
    let mut term = 1.0;
    let mut sum = 1.0;
    for k in 1..=order {
        term *= x / k as f64;
        sum += term;
    }
    sum
}

/// Checks a measurement against a prediction: the mean of the runs must be
/// within four standard errors of it, and the standard error must be below
/// `resolution`, so that the check can tell the prediction from its
/// neighbours.
#[track_caller]
pub fn assert_measured(samples: &[f64], predicted: f64, resolution: f64) {
    let (mean, error) = mean_and_error(samples);
    assert!(
        error <= resolution,
        "the scatter {error} is too large to resolve {resolution}"
    );
    assert!(
        (mean - predicted).abs() <= 4.0 * error,
        "measured {mean} ± {error}, predicted {predicted}"
    );
}

/// Checks that a measurement rules a prediction out: the mean of the runs
/// must be more than four standard errors away from it.
#[track_caller]
pub fn assert_ruled_out(samples: &[f64], other: f64) {
    let (mean, error) = mean_and_error(samples);
    assert!(
        (mean - other).abs() > 4.0 * error,
        "measured {mean} ± {error}, which does not rule out {other}"
    );
}
