//! The checks on the time relaxed Monte Carlo method: that it keeps the
//! momentum and the energy of a cell, that one step leaves of a stress
//! and of the fourth moment what the scheme of its order is to leave,
//! that it makes the collisions and replaces the particles that its
//! shares say, what it does at a very long step, and what the particles
//! that it replaces keep in a cell of few.
//!
//! Time is counted in mean collision times: the collision rate and the
//! number density are both one, so that the collision fraction is the time
//! step itself.

#![allow(dead_code)]

#[path = "../../hdsmc/tests/common/mod.rs"]
mod common;

use baselines::TimeRelaxed;
use common::{
    anisotropy, assert_close, assert_measured, assert_ruled_out, bkw_gas, energy, fourth_moment,
    gas_at_rest, gas_with_a_heat_flux, heat_flux, mean_of, momentum,
};
use hdsmc::gas::{HardSpheres, MaxwellMolecules, Mixture};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report};
use hdsmc::vector::{Vector, dot};

/// One step of the collision fraction `zeta` in a cell of Maxwell
/// molecules.
fn one_step(order: usize, velocities: &mut [Vector], zeta: f64, rng: &mut Rng) -> Report {
    let gas = MaxwellMolecules::new(1.0);
    let volume = velocities.len() as f64;
    TimeRelaxed::of_order(order)
        .collide(Cell::new(velocities, volume, 1.0), &mut (), zeta, &gas, rng)
        .unwrap()
}

/// What one step of the time relaxed scheme of the order `order` leaves
/// of a quantity that every collision of two particles turns into
/// `(1 - rate)` times the mean of the two: the terms up to `order` of
/// `(1 - τ) (1 - τ)^{-(1 - rate)}`, the rest being a gas in equilibrium,
/// which has none of it.
fn left_by_the_scheme(order: usize, zeta: f64, rate: f64) -> f64 {
    let collided = 1.0 - (-zeta).exp();
    let (mut coefficient, mut power, mut sum) = (1.0, 1.0, 1.0);
    for k in 1..=order {
        coefficient *= (k as f64 - rate) / k as f64;
        power *= collided;
        sum += coefficient * power;
    }
    (1.0 - collided) * sum
}

#[test]
fn the_formula_of_the_check_is_the_exact_relaxation_when_no_term_is_left_out() {
    for (zeta, rate) in [(0.3, 0.5), (1.0, 0.5), (2.0, 1.0 / 3.0)] {
        assert_close(
            left_by_the_scheme(400, zeta, rate),
            (-rate * zeta).exp(),
            1e-9,
        );
    }
    // The first order leaves (1 - τ)(1 + τ/2) of a stress.
    let collided = 1.0 - (-0.5_f64).exp();
    assert_close(
        left_by_the_scheme(1, 0.5, 0.5),
        (1.0 - collided) * (1.0 + 0.5 * collided),
        1e-15,
    );
}

#[test]
fn a_step_keeps_the_momentum_and_the_energy() {
    let spheres = HardSpheres::new(1.0);
    let molecules = MaxwellMolecules::new(1.0);
    let mut rng = Rng::new(21);
    for order in [1, 2, 3, 6] {
        for zeta in [0.05, 0.5, 2.0, 8.0] {
            for particles in [2, 3, 7, 40, 5000] {
                let mut velocities = gas_with_a_heat_flux(particles, &mut rng);
                let (momentum_before, energy_before) = (momentum(&velocities), energy(&velocities));
                let mut step = TimeRelaxed::of_order(order);
                for hard in [false, true] {
                    let cell = Cell::new(&mut velocities, particles as f64, 1.0);
                    let report = if hard {
                        step.collide(cell, &mut (), zeta, &spheres, &mut rng)
                    } else {
                        step.collide(cell, &mut (), zeta, &molecules, &mut rng)
                    }
                    .unwrap();
                    assert!(report.replaced <= particles);
                    assert!(report.dummy_collisions <= report.collisions);
                }
                let momentum_after = momentum(&velocities);
                for axis in 0..3 {
                    assert_close(
                        momentum_after[axis],
                        momentum_before[axis],
                        1e-9 * particles as f64,
                    );
                }
                assert_close(energy(&velocities), energy_before, 1e-9 * energy_before);
            }
        }
    }
}

#[test]
fn one_step_leaves_of_a_stress_what_the_scheme_of_its_order_leaves() {
    // The anisotropy of Maxwell molecules that scatter evenly is halved
    // by a collision: its rate is a half.
    let particles = 40_000;
    for (order, zeta, runs) in [
        (1, 0.3, 30),
        (1, 1.0, 30),
        (2, 0.5, 30),
        (2, 1.5, 30),
        (3, 1.0, 30),
        (3, 3.0, 30),
        (5, 2.0, 30),
    ] {
        let mut rng = Rng::new(100 + order as u64);
        let left: Vec<f64> = (0..runs)
            .map(|_| {
                let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
                let before = anisotropy(&velocities);
                one_step(order, &mut velocities, zeta, &mut rng);
                anisotropy(&velocities) / before
            })
            .collect();
        let predicted = left_by_the_scheme(order, zeta, 0.5);
        assert_measured(&left, predicted, 1.5e-3);
        // It is not the exact relaxation, and not the scheme of the next
        // order: the trees have the shapes of their order.
        assert_ruled_out(&left, (-0.5 * zeta).exp());
        assert_ruled_out(&left, left_by_the_scheme(order + 1, zeta, 0.5));
    }
}

#[test]
fn one_step_leaves_of_the_fourth_moment_what_the_scheme_of_its_order_leaves() {
    // The distance of the fourth moment of the speed from the 15 of a
    // gas in equilibrium falls at a third of the collision rate.
    let particles = 200_000;
    let k = 0.6;
    for (order, zeta) in [(1, 0.5), (2, 1.0), (3, 2.0)] {
        let mut rng = Rng::new(300 + order as u64);
        let left: Vec<f64> = (0..24)
            .map(|_| {
                let mut velocities = bkw_gas(particles, k, &mut rng);
                let temperature = mean_of(&velocities, |c| dot(c, c)) / 3.0;
                let before = fourth_moment(&velocities) / (temperature * temperature) - 15.0;
                one_step(order, &mut velocities, zeta, &mut rng);
                (fourth_moment(&velocities) / (temperature * temperature) - 15.0) / before
            })
            .collect();
        assert_measured(&left, left_by_the_scheme(order, zeta, 1.0 / 3.0), 4e-3);
        assert_ruled_out(&left, (-zeta / 3.0).exp());
    }
}

#[test]
fn a_step_makes_the_collisions_and_replaces_the_particles_of_its_shares() {
    let particles = 20_000;
    for order in [1, 2, 3, 4, 6] {
        for zeta in [0.2, 1.0, 3.0] {
            let step = TimeRelaxed::of_order(order);
            let shares = step.shares(zeta);
            let mut rng = Rng::new(40 + order as u64);
            let steps = 60;
            let (mut pairs, mut replaced) = (Vec::new(), Vec::new());
            for _ in 0..steps {
                let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
                let report = one_step(order, &mut velocities, zeta, &mut rng);
                assert_eq!(report.dummy_collisions, 0);
                assert_eq!(report.collisions_not_made, 0);
                // No collision was given two particles of one family.
                assert_eq!(report.kin_paired, 0);
                pairs.push(report.collisions as f64 / particles as f64);
                replaced.push(report.replaced as f64 / particles as f64);
            }
            // Fewer than two are not replaced: there is no other draw.
            if shares[order + 1] * particles as f64 > 20.0 {
                assert_measured(&replaced, shares[order + 1], 2e-4);
            }
            assert_measured(&pairs, step.pairs_for_each_particle(zeta), 2e-4);
        }
    }
    // The first three orders, written out.
    let zeta = 0.7;
    let of = |order: usize| TimeRelaxed::of_order(order).pairs_for_each_particle(zeta);
    let a = TimeRelaxed::of_order(3).shares(zeta);
    assert_close(of(1), a[1] / 2.0, 1e-15);
    assert_close(of(2), a[1] / 2.0 + 3.0 * a[2] / 4.0, 1e-15);
    assert_close(
        of(3),
        a[1] / 2.0 + 3.0 * a[2] / 4.0 + 11.0 * a[3] / 12.0,
        1e-15,
    );
}

#[test]
fn the_particles_of_a_step_are_shared_out_as_the_weights_say() {
    // Who is touched: a particle that is neither in a tree nor replaced
    // has the velocity it had. With Maxwell molecules every pair of a
    // tree collides, so the share left as it is is e^{-ζ}.
    let particles = 20_000;
    for (order, zeta) in [(1, 0.4), (2, 1.0), (4, 2.5)] {
        let mut rng = Rng::new(60 + order as u64);
        let unchanged: Vec<f64> = (0..60)
            .map(|_| {
                let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
                let before = velocities.clone();
                one_step(order, &mut velocities, zeta, &mut rng);
                let same = velocities
                    .iter()
                    .zip(&before)
                    .filter(|(after, before)| after == before)
                    .count();
                same as f64 / particles as f64
            })
            .collect();
        assert_measured(&unchanged, (-zeta).exp(), 3e-4);
    }
}

#[test]
fn a_very_long_step_leaves_a_gas_in_equilibrium_and_makes_next_to_no_collisions() {
    let particles = 100_000;
    let mut rng = Rng::new(77);
    for order in [1, 2, 3] {
        let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
        let report = one_step(order, &mut velocities, 20.0, &mut rng);
        assert_eq!(report.replaced, particles);
        assert_eq!(report.collisions, 0);
        // The noise of 100 000 particles, and no more.
        assert_close(anisotropy(&velocities), 0.0, 0.02);
        assert_close(fourth_moment(&velocities), 15.0, 0.3);
        assert_close(heat_flux(&velocities), 0.0, 0.03);
    }
}

#[test]
fn the_particles_replaced_keep_the_stress_of_their_mean_velocity() {
    // The particles replaced keep their momentum together, and so the
    // part of a stress that their mean velocity carries: one part in n
    // of that of n particles. A step of twenty collision times replaces
    // every particle of a cell, and here a cell has few.
    //
    // The stress is counted about the velocity of the gas, which is at
    // rest, and not about the mean velocity of the few particles of a
    // cell as `anisotropy` counts it: about that mean the particles
    // replaced have no stress left at all.
    let stress = |velocities: &[Vector]| -> f64 {
        velocities
            .iter()
            .map(|c| c[0] * c[0] - 0.5 * (c[1] * c[1] + c[2] * c[2]))
            .sum()
    };
    for (particles, cells) in [(2, 80_000), (8, 20_000), (50, 4_000)] {
        let mut rng = Rng::new(900 + particles as u64);
        let left: Vec<f64> = (0..12)
            .map(|_| {
                let (mut before, mut after, mut about_their_mean) = (0.0, 0.0, 0.0);
                for _ in 0..cells {
                    let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
                    before += stress(&velocities);
                    let report = one_step(1, &mut velocities, 20.0, &mut rng);
                    assert_eq!(report.replaced, particles);
                    after += stress(&velocities);
                    about_their_mean += particles as f64 * anisotropy(&velocities);
                }
                // About their own mean velocity nothing is left.
                assert_close(about_their_mean / before, 0.0, 0.03);
                after / before
            })
            .collect();
        assert_measured(&left, 1.0 / particles as f64, 2e-3);
        assert_ruled_out(&left, 0.0);
    }
}

#[test]
fn a_gas_in_equilibrium_stays_in_equilibrium() {
    // Many steps, each of which replaces a large share of the gas by
    // particles drawn to the momentum and the energy of the ones they
    // replace: the distribution of the speeds is not bent by it.
    let particles = 40_000;
    let mut rng = Rng::new(88);
    for (order, zeta) in [(1, 1.0), (2, 3.0)] {
        let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
        let energy_before = energy(&velocities);
        let (mut fourth, mut sixth) = (Vec::new(), Vec::new());
        for step in 0..400 {
            one_step(order, &mut velocities, zeta, &mut rng);
            if step >= 20 && step % 4 == 0 {
                fourth.push(fourth_moment(&velocities));
                sixth.push(mean_of(&velocities, |c| dot(c, c).powi(3)));
            }
        }
        assert_close(energy(&velocities), energy_before, 1e-8 * energy_before);
        // 15 and 105 for a gas at the temperature one, which this one
        // has to within a hundredth.
        let temperature = energy_before / (3.0 * particles as f64);
        let mean = |samples: &[f64]| samples.iter().sum::<f64>() / samples.len() as f64;
        assert_close(mean(&fourth) / temperature.powi(2), 15.0, 0.05);
        assert_close(mean(&sixth) / temperature.powi(3), 105.0, 1.0);
    }
}

#[test]
fn a_high_order_at_a_short_step_has_the_exact_relaxation() {
    // With the terms up to the twentieth at ζ = 0.5, what is put in
    // equilibrium is 3 in a thousand million of the gas.
    let particles = 40_000;
    let zeta = 0.5;
    let mut rng = Rng::new(99);
    let left: Vec<f64> = (0..40)
        .map(|_| {
            let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
            let before = anisotropy(&velocities);
            let report = one_step(20, &mut velocities, zeta, &mut rng);
            assert_eq!(report.replaced, 0);
            anisotropy(&velocities) / before
        })
        .collect();
    assert_measured(&left, (-0.5 * zeta).exp(), 1.5e-3);
}

#[test]
fn a_seed_gives_the_same_step() {
    let step = |seed: u64| {
        let mut rng = Rng::new(seed);
        let mut velocities = gas_at_rest(3000, [2.2, 0.4, 0.4], &mut rng);
        let reports: Vec<Report> = (0..5)
            .map(|_| one_step(3, &mut velocities, 1.2, &mut rng))
            .collect();
        (velocities, reports)
    };
    assert!(step(4) == step(4));
    assert!(step(4) != step(5));
}

#[test]
fn hard_spheres_have_dummy_collisions_and_a_step_of_nothing_changes_nothing() {
    let gas = HardSpheres::new(1.0);
    let mut rng = Rng::new(31);
    let mut velocities = gas_at_rest(20_000, [1.0; 3], &mut rng);
    let mut step = TimeRelaxed::of_order(2);
    let report = step
        .collide(
            Cell::new(&mut velocities, 20_000.0, 1.0),
            &mut (),
            0.02,
            &gas,
            &mut rng,
        )
        .unwrap();
    assert!(report.dummy_collisions > 0 && report.dummy_collisions < report.collisions);
    assert!(report.collision_fraction > 0.0);

    let before = velocities.clone();
    let report = step
        .collide(
            Cell::new(&mut velocities, 20_000.0, 1.0),
            &mut (),
            0.0,
            &gas,
            &mut rng,
        )
        .unwrap();
    assert_eq!((report.collisions, report.replaced), (0, 0));
    assert!(velocities == before);
}

#[test]
#[should_panic(expected = "built for one gas")]
fn a_mixture_is_not_taken() {
    let mixture = Mixture::of_two(
        [1.5, 0.5],
        [MaxwellMolecules::new(0.8), MaxwellMolecules::new(1.2)],
        MaxwellMolecules::new(1.0),
    );
    let mut rng = Rng::new(1);
    let mut velocities = gas_at_rest(100, [1.0; 3], &mut rng);
    let names = vec![0_u8; 100];
    let _ = TimeRelaxed::of_order(1).collide(
        Cell::new(&mut velocities, 100.0, 1.0).of_gases(&names),
        &mut (),
        0.3,
        &mixture,
        &mut rng,
    );
}

#[test]
#[should_panic(expected = "the order must be between 1 and 64")]
fn the_order_nought_is_not_a_scheme() {
    let _ = TimeRelaxed::of_order(0);
}
