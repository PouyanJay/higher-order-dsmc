//! The checks on one cell of Maxwell molecules, Section 8 of the build
//! plan: the collision equation is solved exactly there. Bird's scheme
//! must follow the exact answer at a step of any length, and Nanbu's the
//! answer of the first order.
//!
//! Time is counted in mean collision times: the collision rate and the
//! number density are both one, so that the collision fraction is the time
//! step itself.

#[path = "../../hdsmc/tests/common/mod.rs"]
mod common;

use baselines::{Bird, Nanbu, Remainder};
use common::{
    anisotropy, assert_close, assert_measured, assert_ruled_out, bkw_gas, fourth_moment,
    gas_at_rest, gas_with_a_heat_flux, heat_flux, mean_and_error, mean_of,
};
use hdsmc::gas::MaxwellMolecules;
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep};
use hdsmc::vector::Vector;

/// A baseline: a collision step that keeps the part of a pair left over.
trait Baseline: CollisionStep<Memory = Remainder> + Clone {}
impl<S: CollisionStep<Memory = Remainder> + Clone> Baseline for S {}

/// Takes `steps` steps of the given collision fraction in a new cell, and
/// returns the pairs of each.
fn relax<S: Baseline>(
    step: &S,
    velocities: &mut [Vector],
    zeta: f64,
    steps: usize,
    rng: &mut Rng,
) -> Vec<usize> {
    let gas = MaxwellMolecules::new(1.0);
    let mut step = step.clone();
    let mut memory = Remainder::default();
    let volume = velocities.len() as f64;
    (0..steps)
        .map(|_| {
            let report = step
                .collide(
                    Cell::new(velocities, volume, 1.0),
                    &mut memory,
                    zeta,
                    &gas,
                    rng,
                )
                .unwrap();
            assert_eq!(report.dummy_collisions, 0);
            report.collisions
        })
        .collect()
}

/// The share of the particles that no pair of `steps` steps has selected.
fn not_yet_collided<S: Baseline>(step: &S, zeta: f64, steps: usize, seed: u64) -> f64 {
    let particles = 200_000;
    let mut rng = Rng::new(seed);
    let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
    let before = velocities.clone();
    relax(step, &mut velocities, zeta, steps, &mut rng);
    // A particle that has collided has another velocity, and does not come
    // back to the one it had.
    let untouched = velocities
        .iter()
        .zip(&before)
        .filter(|(after, before)| after == before)
        .count();
    untouched as f64 / particles as f64
}

/// Four standard deviations of a share measured on 200 000 particles.
fn scatter_of_a_share(share: f64) -> f64 {
    4.0 * (share * (1.0 - share) / 200_000.0).sqrt()
}

#[test]
fn nanbus_scheme_leaves_one_less_the_collision_fraction_not_yet_collided_each_step() {
    // A share ζ of the particles is selected in a step, and none twice. At
    // ζ = 0.5 that leaves 0.5ⁿ after n steps.
    for (zeta, steps) in [(0.5, 1), (0.5, 5), (0.3, 5), (0.1, 20)] {
        let share = not_yet_collided(&Nanbu::new(), zeta, steps, 100);
        let predicted = (1.0 - zeta).powi(steps as i32);
        eprintln!("ζ = {zeta}, {steps} steps: {share:.5}, predicted {predicted:.5}");
        assert_close(share, predicted, scatter_of_a_share(predicted));
        // That is not the e^{-t} of the collision equation.
        let exact = (-zeta * steps as f64).exp();
        assert!((share - exact).abs() > scatter_of_a_share(exact));
    }
    // At the longest step every particle is selected.
    assert_eq!(not_yet_collided(&Nanbu::new(), 1.0, 1, 101), 0.0);
}

#[test]
fn birds_scheme_leaves_the_exponential_not_yet_collided_at_any_step() {
    // The share of particles that have not yet collided decays as e^{-t},
    // whatever the step.
    for (zeta, steps) in [(0.1, 20), (0.5, 4), (1.0, 2), (2.0, 1), (5.0, 1)] {
        let share = not_yet_collided(&Bird::new(), zeta, steps, 110 + steps as u64);
        let predicted = (-zeta * steps as f64).exp();
        eprintln!("ζ = {zeta}, {steps} steps: {share:.5}, predicted {predicted:.5}");
        assert_close(share, predicted, scatter_of_a_share(predicted));
    }
}

/// The share of the anisotropy that is left after `steps` steps, in each of
/// 24 runs.
fn anisotropy_left<S: Baseline>(step: &S, zeta: f64, steps: usize, seed: u64) -> Vec<f64> {
    (0..24)
        .map(|run| {
            let mut rng = Rng::new(seed + run);
            let mut velocities = gas_at_rest(400_000, [2.2, 0.4, 0.4], &mut rng);
            let before = anisotropy(&velocities);
            relax(step, &mut velocities, zeta, steps, &mut rng);
            anisotropy(&velocities) / before
        })
        .collect()
}

#[test]
fn one_step_of_nanbus_scheme_leaves_the_anisotropy_of_the_first_order() {
    // A particle that has collided once has half the anisotropy, and a
    // share ζ of them has: one step leaves 1 - ζ/2. The collision equation
    // leaves e^{-ζ/2}.
    for zeta in [0.3, 0.5, 1.0] {
        let left = anisotropy_left(&Nanbu::new(), zeta, 1, 1000);
        let (mean, error) = mean_and_error(&left);
        let predicted = 1.0 - zeta / 2.0;
        let exact = (-zeta / 2.0_f64).exp();
        eprintln!(
            "ζ = {zeta}: measured {mean:.6} ± {error:.6}, predicted {predicted:.6}, exact {exact:.6}"
        );
        assert_measured(&left, predicted, 5e-4);
        assert_ruled_out(&left, exact);
    }
}

#[test]
fn one_step_of_birds_scheme_leaves_the_exact_anisotropy_at_any_step() {
    for zeta in [0.5, 1.0, 2.0] {
        let left = anisotropy_left(&Bird::new(), zeta, 1, 2000);
        let (mean, error) = mean_and_error(&left);
        let exact = (-zeta / 2.0_f64).exp();
        eprintln!("ζ = {zeta}: measured {mean:.6} ± {error:.6}, exact {exact:.6}");
        assert_measured(&left, exact, 6e-4);
        // Neither the first order nor the second.
        assert_ruled_out(&left, 1.0 - zeta / 2.0);
        assert_ruled_out(&left, 1.0 - zeta / 2.0 + zeta * zeta / 8.0);
    }
}

#[test]
fn many_steps_relax_the_anisotropy_as_each_scheme_predicts() {
    // Over two mean collision times. Nanbu's scheme at ζ = 0.5 leaves
    // 0.75ⁿ, and Bird's e^{-t/2} at ζ = 0.5, 1 and 2.
    let left = anisotropy_left(&Nanbu::new(), 0.5, 8, 3000);
    let (mean, error) = mean_and_error(&left);
    eprintln!("Nanbu, 8 steps of 0.5: {mean:.5} ± {error:.5}, predicted 0.10011");
    assert_measured(&left, 0.75_f64.powi(8), 1e-3);

    let exact = (-2.0_f64).exp();
    for (zeta, steps) in [(0.5, 8), (1.0, 4), (2.0, 2)] {
        let left = anisotropy_left(&Bird::new(), zeta, steps, 4000 + 100 * steps as u64);
        let (mean, error) = mean_and_error(&left);
        eprintln!("Bird, {steps} steps of {zeta}: {mean:.5} ± {error:.5}, exact {exact:.5}");
        assert_measured(&left, exact, 1e-3);
        assert_ruled_out(&left, 0.75_f64.powi(8));
    }
}

#[test]
fn one_step_leaves_the_heat_flux_that_each_scheme_predicts() {
    // The heat flux of Maxwell molecules decays as e^{-t/3}, and a particle
    // that has collided once has two thirds of it.
    fn left<S: Baseline>(step: &S, zeta: f64, seed: u64) -> Vec<f64> {
        (0..32)
            .map(|run| {
                let mut rng = Rng::new(seed + run);
                let mut velocities = gas_with_a_heat_flux(400_000, &mut rng);
                let before = heat_flux(&velocities);
                relax(step, &mut velocities, zeta, 1, &mut rng);
                heat_flux(&velocities) / before
            })
            .collect()
    }

    let nanbu = left(&Nanbu::new(), 0.5, 5000);
    let (mean, error) = mean_and_error(&nanbu);
    eprintln!("Nanbu, ζ = 0.5: {mean:.5} ± {error:.5}, predicted 0.83333");
    assert_measured(&nanbu, 1.0 - 0.5 / 3.0, 6e-4);
    assert_ruled_out(&nanbu, (-0.5_f64 / 3.0).exp());

    for zeta in [0.5, 2.0] {
        let bird = left(&Bird::new(), zeta, 6000);
        let (mean, error) = mean_and_error(&bird);
        let exact = (-zeta / 3.0_f64).exp();
        eprintln!("Bird, ζ = {zeta}: {mean:.5} ± {error:.5}, exact {exact:.5}");
        assert_measured(&bird, exact, 8e-4);
        assert_ruled_out(&bird, 1.0 - zeta / 3.0);
    }
}

#[test]
fn the_fourth_moment_follows_the_bkw_solution() {
    // The BKW solution with K(t) = 1 - e^{-t/6}, started where K = 3/5.
    // Its fourth moment is 15 K (2 - K): the distance from 15 decays as
    // e^{-t/3}. Bird's scheme follows it at any step, and each step of
    // Nanbu's leaves 1 - ζ/3 of the distance. Two mean collision times.
    let k_at_the_start: f64 = 0.6;
    let distance_at_the_start = 15.0 * (1.0 - k_at_the_start).powi(2);

    fn after<S: Baseline>(step: &S, zeta: f64, steps: usize, seed: u64) -> Vec<f64> {
        (0..16)
            .map(|run| {
                let mut rng = Rng::new(seed + run);
                let mut velocities = bkw_gas(1_000_000, 0.6, &mut rng);
                relax(step, &mut velocities, zeta, steps, &mut rng);
                fourth_moment(&velocities)
            })
            .collect()
    }

    let exact = 15.0 - distance_at_the_start * (-2.0_f64 / 3.0).exp();
    let first_order = 15.0 - distance_at_the_start * (1.0 - 0.5 / 3.0_f64).powi(4);

    let nanbu = after(&Nanbu::new(), 0.5, 4, 7000);
    let (mean, error) = mean_and_error(&nanbu);
    eprintln!("Nanbu, 4 steps of 0.5: {mean:.4} ± {error:.4}, predicted {first_order:.4}");
    assert_measured(&nanbu, first_order, 2e-2);
    assert_ruled_out(&nanbu, exact);

    for (zeta, steps) in [(0.5, 4), (2.0, 1)] {
        let bird = after(&Bird::new(), zeta, steps, 8000 + 100 * steps as u64);
        let (mean, error) = mean_and_error(&bird);
        eprintln!("Bird, {steps} steps of {zeta}: {mean:.4} ± {error:.4}, BKW {exact:.4}");
        assert_measured(&bird, exact, 2e-2);
        assert_ruled_out(&bird, first_order);
    }
}

#[test]
fn a_gas_in_equilibrium_stays_as_it_is() {
    fn check<S: Baseline>(step: &S, zeta: f64) {
        let mut rng = Rng::new(9000);
        let mut velocities = gas_at_rest(1_000_000, [1.0; 3], &mut rng);
        relax(step, &mut velocities, zeta, 20, &mut rng);

        // The scatter of each moment over a million particles.
        assert_close(anisotropy(&velocities), 0.0, 4.0 * (3.0_f64 / 1e6).sqrt());
        assert_close(
            fourth_moment(&velocities),
            15.0,
            4.0 * (720.0_f64 / 1e6).sqrt(),
        );
        let sixth = mean_of(&velocities, |c| {
            (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).powi(3)
        });
        assert_close(sixth, 105.0, 4.0 * (124_740.0_f64 / 1e6).sqrt());
    }
    check(&Nanbu::new(), 0.9);
    check(&Bird::new(), 0.9);
    check(&Bird::new(), 3.0);
}

/// In many cells of a few particles: the anisotropy after `steps` steps,
/// less what the pairs of the cell are to leave of the anisotropy before
/// them, as `left_by` gives it from the pairs of each step.
fn off_in_small_cells<S: Baseline>(
    step: &S,
    particles: usize,
    zeta: f64,
    steps: usize,
    left_by: impl Fn(&[usize]) -> f64,
    seed: u64,
) -> (Vec<f64>, f64) {
    let mut rng = Rng::new(seed);
    let cells = 400_000;
    let mut before_in_all = 0.0;
    let off = (0..cells)
        .map(|_| {
            let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
            let before = anisotropy(&velocities);
            before_in_all += before;
            let pairs = relax(step, &mut velocities, zeta, steps, &mut rng);
            anisotropy(&velocities) - before * left_by(&pairs)
        })
        .collect();
    (off, before_in_all / cells as f64)
}

#[test]
fn in_a_cell_of_a_few_particles_each_pair_of_birds_scheme_leaves_its_share() {
    // The momentum of a cell is kept, so the anisotropy about the mean
    // velocity of the cell is what its collisions relax. A pair picked
    // from all N particles leaves 1 - 1/(N - 1) of it on average: that is
    // exact for Maxwell molecules, in a cell of any size and at a step of
    // any length. (In a cell of many it is the 1 - 1/N of e^{-t/2}.)
    for (particles, zeta, steps) in [
        (2, 0.5, 4),
        (3, 1.0, 2),
        (5, 0.5, 4),
        (10, 0.1, 40),
        (10, 2.0, 2),
        (20, 0.5, 8),
    ] {
        let each = 1.0 - 1.0 / (particles as f64 - 1.0);
        let (off, before) = off_in_small_cells(
            &Bird::new(),
            particles,
            zeta,
            steps,
            |pairs| each.powi(pairs.iter().sum::<usize>() as i32),
            10_000 + (particles * steps) as u64,
        );
        let (mean, error) = mean_and_error(&off);
        eprintln!(
            "{particles} particles, {steps} steps of {zeta}: off by {:+.5} ± {:.5} of the anisotropy",
            mean / before,
            error / before
        );
        assert!(mean.abs() <= 4.0 * error);
        assert!(error / before <= 3e-3);
    }
}

#[test]
fn in_a_cell_of_a_few_particles_each_step_of_nanbus_scheme_leaves_its_share() {
    // The k pairs of a step are of particles as the step found them, and
    // each is as likely to be any two of the cell: the step leaves
    // 1 - k/(N - 1) of the anisotropy about the mean velocity of the cell.
    for (particles, zeta, steps) in [
        (2, 0.5, 4),
        (3, 0.6, 3),
        (5, 0.8, 2),
        (10, 0.1, 40),
        (10, 1.0, 2),
        (20, 0.5, 8),
    ] {
        let (off, before) = off_in_small_cells(
            &Nanbu::new(),
            particles,
            zeta,
            steps,
            |pairs| {
                pairs
                    .iter()
                    .map(|&k| 1.0 - k as f64 / (particles as f64 - 1.0))
                    .product()
            },
            11_000 + (particles * steps) as u64,
        );
        let (mean, error) = mean_and_error(&off);
        eprintln!(
            "{particles} particles, {steps} steps of {zeta}: off by {:+.5} ± {:.5} of the anisotropy",
            mean / before,
            error / before
        );
        assert!(mean.abs() <= 4.0 * error);
        assert!(error / before <= 3e-3);
    }
}
