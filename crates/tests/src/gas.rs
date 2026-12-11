//! The gases that the tests start from, and what is measured in them.
//!
//! Temperature is the mean square of a component of the velocity, and is
//! one in a gas at rest in equilibrium: the thermal speed `√(kT/m)` is one.

use hdsmc::random::Rng;
use hdsmc::vector::{Vector, dot, scale, sub};

/// A gas whose temperature along each axis is the one given.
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

/// A gas distributed as the BKW solution at the parameter `k`, which is a
/// mixture: a share `(5K - 3) / 2K` of a Maxwellian of temperature `K`, and
/// the rest of the density `v² e^{-v²/2K}`, whose speed is the length of
/// five normal numbers of variance `K`.
pub fn bkw_gas(particles: usize, k: f64, rng: &mut Rng) -> Vec<Vector> {
    let share_of_the_maxwellian = (5.0 * k - 3.0) / (2.0 * k);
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
                let squares: f64 = (0..5)
                    .map(|_| {
                        let normal = rng.normal();
                        normal * normal
                    })
                    .sum();
                scale(rng.direction(), width * squares.sqrt())
            }
        })
        .collect()
}

/// The mean velocity.
pub fn mean_velocity(velocities: &[Vector]) -> Vector {
    let mut sum = [0.0; 3];
    for velocity in velocities {
        for axis in 0..3 {
            sum[axis] += velocity[axis];
        }
    }
    sum.map(|sum| sum / velocities.len() as f64)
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

/// Brings a gas to rest and to unit temperature exactly: the mean velocity
/// is taken off every particle, and the velocities are scaled so that the
/// mean of their squares is three.
///
/// A sample of a gas is at rest and at its temperature only to within its
/// scatter. A collision step keeps the momentum and the energy of its cell
/// to rounding, so a gas that starts exactly there stays there, and the
/// exact answers, which are for a gas at rest at unit temperature, are the
/// answers for this one.
pub fn bring_to_rest_at_unit_temperature(velocities: &mut [Vector]) {
    let mean = mean_velocity(velocities);
    for velocity in velocities.iter_mut() {
        *velocity = sub(*velocity, mean);
    }
    let mean_square = velocities.iter().map(|&v| dot(v, v)).sum::<f64>() / velocities.len() as f64;
    let factor = (3.0 / mean_square).sqrt();
    for velocity in velocities.iter_mut() {
        *velocity = scale(*velocity, factor);
    }
}

/// The anisotropy of Section 2.9, `T_x - (T_y + T_z) / 2`.
pub fn anisotropy(velocities: &[Vector]) -> f64 {
    mean_of(velocities, |c| {
        c[0] * c[0] - 0.5 * (c[1] * c[1] + c[2] * c[2])
    })
}

/// The heat flux along x, `⟨c_x c²⟩ / 2`.
pub fn heat_flux(velocities: &[Vector]) -> f64 {
    0.5 * mean_of(velocities, |c| c[0] * dot(c, c))
}

/// The fourth moment of the speed, `⟨c⁴⟩`.
pub fn fourth_moment(velocities: &[Vector]) -> f64 {
    mean_of(velocities, |c| dot(c, c) * dot(c, c))
}

/// The fourth moment of the speed that the gas has once it is in
/// equilibrium with the energy it has now: `(5/3) ⟨c²⟩²`.
pub fn fourth_moment_in_equilibrium(velocities: &[Vector]) -> f64 {
    let second = mean_of(velocities, |c| dot(c, c));
    5.0 / 3.0 * second * second
}

/// The share of the particles that are faster than `speed`, relative to
/// the gas as a whole.
pub fn share_beyond(velocities: &[Vector], speed: f64) -> f64 {
    let mean = mean_velocity(velocities);
    let beyond = velocities
        .iter()
        .filter(|&&velocity| {
            let c = sub(velocity, mean);
            dot(c, c) > speed * speed
        })
        .count();
    beyond as f64 / velocities.len() as f64
}

/// [`fourth_moment`] and [`share_beyond`] together, in one pass over the
/// particles.
pub fn fourth_moment_and_share_beyond(velocities: &[Vector], speed: f64) -> (f64, f64) {
    let mean = mean_velocity(velocities);
    let mut fourth = 0.0;
    let mut beyond = 0_usize;
    for &velocity in velocities {
        let c = sub(velocity, mean);
        let square = dot(c, c);
        fourth += square * square;
        if square > speed * speed {
            beyond += 1;
        }
    }
    let particles = velocities.len() as f64;
    (fourth / particles, beyond as f64 / particles)
}

/// The share of the first `beam` particles whose velocity is still the one
/// they have in `start`: the particles of a beam that have not yet
/// collided.
///
/// A collision gives its two particles new velocities, unless they had the
/// same velocity to the last digit: such a pair is left as it was, and is
/// not told from a pair that never met.
pub fn share_not_yet_collided(velocities: &[Vector], start: &[Vector], beam: usize) -> f64 {
    let left = velocities[..beam]
        .iter()
        .zip(&start[..beam])
        .filter(|(now, at_the_start)| now == at_the_start)
        .count();
    left as f64 / beam as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_gas_is_brought_to_rest_at_unit_temperature() {
        let mut rng = Rng::new(3);
        let mut gas = gas_with_a_heat_flux(5_001, &mut rng);
        gas.extend(gas_at_rest(999, [3.0, 0.2, 1.0], &mut rng));
        bring_to_rest_at_unit_temperature(&mut gas);
        let mean = mean_velocity(&gas);
        assert!(mean.iter().all(|component| component.abs() < 1e-14));
        assert!((mean_of(&gas, |c| dot(c, c)) - 3.0).abs() < 1e-12);
        assert!((fourth_moment_in_equilibrium(&gas) - 15.0).abs() < 1e-10);
    }

    #[test]
    fn the_gases_start_as_they_are_meant_to() {
        let mut rng = Rng::new(5);
        let particles = 400_000;

        let hotter_along_x = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
        assert!((anisotropy(&hotter_along_x) - 1.8).abs() < 0.02);

        // Two streams at ±1 along x, of temperature 1/2 and 3/2: the heat
        // flux is ⟨c_x c²⟩/2 = [(1 + 5/2) - (1 + 15/2)] / 4.
        let with_a_heat_flux = gas_with_a_heat_flux(particles, &mut rng);
        assert!((heat_flux(&with_a_heat_flux) + 1.25).abs() < 0.03);
        assert!(mean_velocity(&with_a_heat_flux)[0].abs() < 0.01);

        // The BKW solution at K = 0.6: unit temperature, a fourth moment
        // of 15 K (2 - K), and its own share of fast particles.
        let far = bkw_gas(particles, 0.6, &mut rng);
        assert!((mean_of(&far, |c| dot(c, c)) - 3.0).abs() < 0.01);
        assert!((fourth_moment(&far) - 12.6).abs() < 0.05);
        let fast = crate::exact::Bkw::from_the_farthest().share_beyond(2.5, 0.0);
        assert!((share_beyond(&far, 2.5) - fast).abs() < 4.0 * (fast / particles as f64).sqrt());
        let (fourth, beyond) = fourth_moment_and_share_beyond(&far, 2.5);
        assert_eq!(fourth, fourth_moment(&far));
        assert_eq!(beyond, share_beyond(&far, 2.5));
    }

    #[test]
    fn a_particle_has_not_collided_while_it_has_its_first_velocity() {
        let start = vec![[1.0, 0.0, 0.0]; 4];
        let mut now = start.clone();
        assert_eq!(share_not_yet_collided(&now, &start, 4), 1.0);
        now[1][2] = 1e-300;
        now[3] = [0.0; 3];
        assert_eq!(share_not_yet_collided(&now, &start, 4), 0.5);
        assert_eq!(share_not_yet_collided(&now, &start, 2), 0.5);
        assert_eq!(share_not_yet_collided(&now, &start, 1), 1.0);
    }
}
