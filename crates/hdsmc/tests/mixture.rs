//! The checks on H-DSMC for a mixture of gases (Section 3 of the build
//! plan, "The method for a mixture"): it is the method of one gas when the
//! gases are alike, it keeps what a collision keeps, every group of a step
//! has the gases in the shares of the cell, and the drift between two
//! gases of Maxwell molecules, and the difference of their temperatures,
//! decay in one step as the series of the order says.

use hdsmc::HDsmc;
use hdsmc::gas::{HardSpheres, MaxwellMolecules, Mixture};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep};
use hdsmc::vector::Vector;

/// A cell of two gases: `counts` particles of each, of the temperatures
/// `temperatures` and with the drifts `drifts` along the first axis.
fn two_gases(
    counts: [usize; 2],
    masses: [f64; 2],
    temperatures: [f64; 2],
    drifts: [f64; 2],
    rng: &mut Rng,
) -> (Vec<Vector>, Vec<u8>) {
    let mut velocities = Vec::new();
    let mut gases = Vec::new();
    for gas in 0..2 {
        let spread = (temperatures[gas] / masses[gas]).sqrt();
        for _ in 0..counts[gas] {
            velocities.push([
                drifts[gas] + spread * rng.normal(),
                spread * rng.normal(),
                spread * rng.normal(),
            ]);
            gases.push(gas as u8);
        }
    }
    (velocities, gases)
}

/// A cell of unit number density.
fn cell<'a>(velocities: &'a mut [Vector], gases: &'a [u8]) -> Cell<'a> {
    let volume = velocities.len() as f64;
    Cell::new(velocities, volume, 1.0).of_gases(gases)
}

/// The mean velocity along the first axis and the temperature of each gas.
fn drifts_and_temperatures(
    velocities: &[Vector],
    gases: &[u8],
    masses: [f64; 2],
) -> ([f64; 2], [f64; 2]) {
    let mut count = [0.0; 2];
    let mut sum = [[0.0; 3]; 2];
    let mut squares = [0.0; 2];
    for (velocity, &gas) in velocities.iter().zip(gases) {
        let gas = gas as usize;
        count[gas] += 1.0;
        for axis in 0..3 {
            sum[gas][axis] += velocity[axis];
            squares[gas] += velocity[axis] * velocity[axis];
        }
    }
    let mut drifts = [0.0; 2];
    let mut temperatures = [0.0; 2];
    for gas in 0..2 {
        let mean = sum[gas].map(|sum| sum / count[gas]);
        drifts[gas] = mean[0];
        let about_the_mean =
            squares[gas] / count[gas] - mean.iter().map(|mean| mean * mean).sum::<f64>();
        temperatures[gas] = masses[gas] * about_the_mean / 3.0;
    }
    (drifts, temperatures)
}

/// The momentum and the energy of the cell, with the masses of the gases.
fn momentum_and_energy(velocities: &[Vector], gases: &[u8], masses: [f64; 2]) -> (Vector, f64) {
    let mut momentum = [0.0; 3];
    let mut energy = 0.0;
    for (velocity, &gas) in velocities.iter().zip(gases) {
        let mass = masses[gas as usize];
        for axis in 0..3 {
            momentum[axis] += mass * velocity[axis];
            energy += 0.5 * mass * velocity[axis] * velocity[axis];
        }
    }
    (momentum, energy)
}

/// The mean of the numbers and the error of that mean.
fn mean_and_error(of: &[f64]) -> (f64, f64) {
    let count = of.len() as f64;
    let mean = of.iter().sum::<f64>() / count;
    let spread = of.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (count - 1.0);
    (mean, (spread / count).sqrt())
}

/// The first `order + 1` terms of the series of `e^{-x}`: what one step of
/// the order `order` leaves of a quantity that decays at the rate `x` in a
/// step.
fn series(order: usize, x: f64) -> f64 {
    let mut term = 1.0;
    let mut sum = 1.0;
    for k in 1..=order {
        term *= -x / k as f64;
        sum += term;
    }
    sum
}

/// Maxwell molecules of two gases, with the collision rates `rates` of two
/// of the first gas, one of each, and two of the second.
fn maxwell(masses: [f64; 2], rates: [f64; 3]) -> Mixture<MaxwellMolecules> {
    Mixture::of_two(
        masses,
        [
            MaxwellMolecules::new(rates[0]),
            MaxwellMolecules::new(rates[2]),
        ],
        MaxwellMolecules::new(rates[1]),
    )
}

/// Hard spheres of two gases, with the cross sections `cross_sections` of
/// two of the first gas, one of each, and two of the second.
fn hard_spheres(masses: [f64; 2], cross_sections: [f64; 3]) -> Mixture<HardSpheres> {
    Mixture::of_two(
        masses,
        [
            HardSpheres::new(cross_sections[0]),
            HardSpheres::new(cross_sections[2]),
        ],
        HardSpheres::new(cross_sections[1]),
    )
}

#[test]
fn two_gases_that_are_alike_are_one_gas_to_the_last_digit() {
    // Maxwell molecules of one mass and one collision rate, under two
    // names: the step of the mixture is that of the one gas.
    for order in 1..=4 {
        let mut rng = Rng::new(7);
        let (mut mixed, gases) =
            two_gases([300, 700], [1.0, 1.0], [1.0, 1.0], [0.5, -0.2], &mut rng);
        let mut alone = mixed.clone();
        let time_step = 0.9 * 2.0 / (order as f64 + 1.0);

        let mixture = maxwell([1.0, 1.0], [1.0, 1.0, 1.0]);
        let mut step = HDsmc::of_order(order);
        let mut memory = Default::default();
        let mut of_the_mixture = Rng::new(11);
        let mut step_alone = HDsmc::of_order(order);
        let mut memory_alone = Default::default();
        let mut of_the_gas = Rng::new(11);
        for _ in 0..5 {
            let a = step
                .collide(
                    cell(&mut mixed, &gases),
                    &mut memory,
                    time_step,
                    &mixture,
                    &mut of_the_mixture,
                )
                .unwrap();
            let volume = alone.len() as f64;
            let b = step_alone
                .collide(
                    Cell::new(&mut alone, volume, 1.0),
                    &mut memory_alone,
                    time_step,
                    &MaxwellMolecules::new(1.0),
                    &mut of_the_gas,
                )
                .unwrap();
            assert_eq!(a, b);
            assert_eq!(mixed, alone);
        }
    }
}

#[test]
fn a_step_keeps_the_momentum_and_the_energy_of_the_mixture() {
    let masses = [9.98, 1.0];
    let mixture = hard_spheres(masses, [1.4, 1.0, 0.7]);
    for one_bound in [false, true] {
        let mut rng = Rng::new(3);
        let (mut velocities, gases) =
            two_gases([400, 600], masses, [1.5, 0.6], [0.3, -0.4], &mut rng);
        let before = momentum_and_energy(&velocities, &gases, masses);
        let mut step = HDsmc::of_order(3).with_one_bound(one_bound);
        let mut memory = Default::default();
        let mut collisions = 0;
        for _ in 0..20 {
            let report = step
                .collide(
                    cell(&mut velocities, &gases),
                    &mut memory,
                    0.02,
                    &mixture,
                    &mut rng,
                )
                .unwrap();
            collisions += report.collisions - report.dummy_collisions;
        }
        assert!(collisions > 100, "{collisions}");
        let after = momentum_and_energy(&velocities, &gases, masses);
        for axis in 0..3 {
            assert!((after.0[axis] - before.0[axis]).abs() < 1e-9, "{one_bound}");
        }
        assert!((after.1 - before.1).abs() < 1e-9 * before.1, "{one_bound}");
    }
}

#[test]
fn every_group_of_a_step_has_the_gases_in_the_shares_of_the_cell() {
    // The two unlike meet most often, so the bounds have to be levelled:
    // without that the gas that meets others more often would crowd the
    // higher groups.
    let masses = [9.98, 1.0];
    let mixture = maxwell(masses, [0.2, 1.0, 0.4]);
    let counts = [120_000, 280_000];
    let share = counts[0] as f64 / (counts[0] + counts[1]) as f64;
    for one_bound in [false, true] {
        let mut rng = Rng::new(21);
        let (mut velocities, gases) = two_gases(counts, masses, [1.0, 1.0], [0.0, 0.0], &mut rng);
        let mut step = HDsmc::of_order(3).with_one_bound(one_bound);
        let mut memory = Default::default();
        let report = step
            .collide(
                cell(&mut velocities, &gases),
                &mut memory,
                0.45,
                &mixture,
                &mut rng,
            )
            .unwrap();
        if one_bound {
            assert!((report.collision_fraction - 0.45).abs() < 1e-12);
        } else {
            // 0.3 × 0.2 + 0.7 × 1.0 for the first gas, 0.3 × 1.0 +
            // 0.7 × 0.4 for the second: the first sets the rate.
            assert!((report.collision_fraction - 0.45 * 0.76).abs() < 1e-12);
        }
        let mut of_the_first = [0.0; 4];
        let mut of_all = [0.0; 4];
        for (&group, &gas) in step.groups().iter().zip(&gases) {
            of_all[group as usize] += 1.0;
            if gas == 0 {
                of_the_first[group as usize] += 1.0;
            }
        }
        for group in 0..4 {
            assert!(of_all[group] > 400.0, "{group}: {}", of_all[group]);
            let measured = of_the_first[group] / of_all[group];
            let scatter = (share * (1.0 - share) / of_all[group]).sqrt();
            assert!(
                (measured - share).abs() < 4.5 * scatter,
                "group {group}, one bound {one_bound}: {measured} against {share} ± {scatter}"
            );
        }
    }
}

#[test]
fn the_drift_between_two_gases_decays_in_a_step_as_the_series_of_the_order() {
    // Two cold gases of Maxwell molecules that drift through one another:
    // the drift decays at the rate κ₁₂ n (x₁ m₁ + x₂ m₂) / (m₁ + m₂).
    let masses = [9.98, 1.0];
    let rates = [0.2, 1.0, 0.2];
    let mixture = maxwell(masses, rates);
    let counts = [150_000, 350_000];
    let (first, second) = (0.3, 0.7);
    let time_step = 0.65;
    let x =
        rates[1] * (first * masses[0] + second * masses[1]) / (masses[0] + masses[1]) * time_step;
    for one_bound in [false, true] {
        for order in 1..=3 {
            if one_bound && time_step > 2.0 / (order as f64 + 1.0) {
                // With one bound the collision fraction is the time step.
                continue;
            }
            let mut left = Vec::new();
            for run in 0..12 {
                let mut rng = Rng::new(100 + run);
                // At rest as a whole.
                let drifts = [0.7, -0.7 * first * masses[0] / (second * masses[1])];
                let (mut velocities, gases) =
                    two_gases(counts, masses, [0.0, 0.0], drifts, &mut rng);
                let mut step = HDsmc::of_order(order).with_one_bound(one_bound);
                let mut memory = Default::default();
                step.collide(
                    cell(&mut velocities, &gases),
                    &mut memory,
                    time_step,
                    &mixture,
                    &mut rng,
                )
                .unwrap();
                let (after, _) = drifts_and_temperatures(&velocities, &gases, masses);
                left.push((after[0] - after[1]) / (drifts[0] - drifts[1]));
            }
            let (mean, error) = mean_and_error(&left);
            let expected = series(order, x);
            assert!(
                (mean - expected).abs() < 4.5 * error,
                "order {order}, one bound {one_bound}: {mean} ± {error} against {expected}"
            );
            // The orders are told apart: the next order is elsewhere.
            if order < 3 {
                assert!((mean - series(order + 1, x)).abs() > 4.5 * error);
            }
        }
    }
}

#[test]
fn the_temperatures_of_two_gases_come_together_in_a_step_as_the_series_of_the_order() {
    // Two gases of Maxwell molecules at rest, one hotter: the difference
    // of their temperatures decays at the rate 2 κ₁₂ n m₁ m₂ / (m₁ + m₂)².
    let masses = [2.0, 1.0];
    let rates = [0.2, 1.0, 0.2];
    let mixture = maxwell(masses, rates);
    let counts = [150_000, 350_000];
    let time_step = 0.65;
    let x = 2.0 * rates[1] * masses[0] * masses[1]
        / ((masses[0] + masses[1]) * (masses[0] + masses[1]))
        * time_step;
    for order in 1..=3 {
        let mut left = Vec::new();
        for run in 0..12 {
            let mut rng = Rng::new(200 + run);
            let (mut velocities, gases) =
                two_gases(counts, masses, [2.0, 0.5], [0.0, 0.0], &mut rng);
            let (_, before) = drifts_and_temperatures(&velocities, &gases, masses);
            let mut step = HDsmc::of_order(order);
            let mut memory = Default::default();
            step.collide(
                cell(&mut velocities, &gases),
                &mut memory,
                time_step,
                &mixture,
                &mut rng,
            )
            .unwrap();
            let (_, after) = drifts_and_temperatures(&velocities, &gases, masses);
            left.push((after[0] - after[1]) / (before[0] - before[1]));
        }
        let (mean, error) = mean_and_error(&left);
        let expected = series(order, x);
        assert!(
            (mean - expected).abs() < 4.5 * error,
            "order {order}: {mean} ± {error} against {expected}"
        );
        if order < 3 {
            assert!((mean - series(order + 1, x)).abs() > 4.5 * error);
        }
    }
}

#[test]
fn a_mixture_in_equilibrium_stays_there_and_one_that_is_not_comes_to_it() {
    // Hard spheres: the pairs are put to the acceptance test, each with
    // the bound of its two gases.
    let masses = [9.98, 1.0];
    let mixture = hard_spheres(masses, [1.4, 1.0, 0.7]);
    let counts = [20_000, 30_000];
    for one_bound in [false, true] {
        // In equilibrium: the two gases keep their temperature.
        let mut rng = Rng::new(31);
        let (mut velocities, gases) = two_gases(counts, masses, [1.0, 1.0], [0.0, 0.0], &mut rng);
        let mut step = HDsmc::of_order(2).with_one_bound(one_bound);
        let mut memory = Default::default();
        for _ in 0..200 {
            step.collide(
                cell(&mut velocities, &gases),
                &mut memory,
                0.02,
                &mixture,
                &mut rng,
            )
            .unwrap();
        }
        let (_, temperatures) = drifts_and_temperatures(&velocities, &gases, masses);
        // The scatter of the temperature of N particles is √(2 / 3N).
        for gas in 0..2 {
            let scatter = (2.0 / (3.0 * counts[gas] as f64)).sqrt();
            assert!(
                (temperatures[gas] - 1.0).abs() < 5.0 * scatter,
                "one bound {one_bound}: {temperatures:?}"
            );
        }

        // Out of it: a hot gas that drifts through a cold one. They end
        // at rest with each other and at one temperature.
        let (mut velocities, gases) = two_gases(counts, masses, [2.0, 0.4], [0.5, -0.5], &mut rng);
        let before = momentum_and_energy(&velocities, &gases, masses);
        for _ in 0..3000 {
            step.collide(
                cell(&mut velocities, &gases),
                &mut memory,
                0.02,
                &mixture,
                &mut rng,
            )
            .unwrap();
        }
        let (drifts, temperatures) = drifts_and_temperatures(&velocities, &gases, masses);
        assert!((drifts[0] - drifts[1]).abs() < 0.03, "{drifts:?}");
        assert!(
            (temperatures[0] - temperatures[1]).abs() < 0.03 * temperatures[0],
            "one bound {one_bound}: {temperatures:?}"
        );
        let after = momentum_and_energy(&velocities, &gases, masses);
        assert!((after.1 - before.1).abs() < 1e-9 * before.1);
    }
}

#[test]
fn each_pair_with_its_own_bound_and_one_bound_for_all_give_the_same_gas() {
    // Hard spheres that drift through one another, for some steps: the
    // drift that is left is the same with either bounds, and the step
    // with the bounds of the pairs has the smaller collision fraction.
    let masses = [9.98, 1.0];
    let mixture = hard_spheres(masses, [1.4, 1.0, 0.7]);
    let counts = [100_000, 100_000];
    let mut left = [Vec::new(), Vec::new()];
    let mut fractions = [0.0; 2];
    for (which, one_bound) in [false, true].into_iter().enumerate() {
        for run in 0..8 {
            let mut rng = Rng::new(300 + run);
            let drifts = [0.2, -0.2 * masses[0] / masses[1]];
            let (mut velocities, gases) = two_gases(counts, masses, [1.0, 1.0], drifts, &mut rng);
            let mut step = HDsmc::of_order(3).with_one_bound(one_bound);
            let mut memory = Default::default();
            for _ in 0..10 {
                let report = step
                    .collide(
                        cell(&mut velocities, &gases),
                        &mut memory,
                        0.01,
                        &mixture,
                        &mut rng,
                    )
                    .unwrap();
                fractions[which] = report.collision_fraction;
            }
            let (after, _) = drifts_and_temperatures(&velocities, &gases, masses);
            left[which].push((after[0] - after[1]) / (drifts[0] - drifts[1]));
        }
    }
    let (own, error_of_own) = mean_and_error(&left[0]);
    let (one, error_of_one) = mean_and_error(&left[1]);
    assert!(own < 0.95, "the drift decays: {own}");
    assert!(
        (own - one).abs() < 4.5 * error_of_own.hypot(error_of_one),
        "{own} ± {error_of_own} against {one} ± {error_of_one}"
    );
    assert!(fractions[0] < fractions[1], "{fractions:?}");
}
