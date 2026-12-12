//! The checks on Bird's scheme with its pairs sorted into batches: that
//! it is Bird's scheme, at a step of any length, and that a seed gives
//! the same gas on any number of processors.
//!
//! Time is counted in mean collision times: the collision rate and the
//! number density are both one, so that the collision fraction is the time
//! step itself.

#![allow(dead_code)]

#[path = "../../hdsmc/tests/common/mod.rs"]
mod common;

use baselines::{Bird, BirdInBatches, Remainder};
use common::{
    anisotropy, assert_close, assert_measured, assert_ruled_out, energy, gas_at_rest, momentum,
};
use hdsmc::gas::{HardSpheres, MaxwellMolecules, Mixture};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report};
use hdsmc::vector::Vector;

/// Takes `steps` steps of the collision fraction `zeta` in the cell, and
/// returns the report of each.
fn take_steps(
    step: &mut BirdInBatches,
    velocities: &mut [Vector],
    memory: &mut Remainder,
    zeta: f64,
    steps: usize,
    rng: &mut Rng,
) -> Vec<Report> {
    let gas = MaxwellMolecules::new(1.0);
    let volume = velocities.len() as f64;
    (0..steps)
        .map(|_| {
            step.collide(Cell::new(velocities, volume, 1.0), memory, zeta, &gas, rng)
                .unwrap()
        })
        .collect()
}

#[test]
fn a_seed_gives_the_same_gas_on_any_number_of_processors() {
    for (particles, run, zeta) in [(3000, 40, 0.3), (3000, 7, 2.5), (40_000, 4096, 0.5)] {
        let gas_on = |processors: usize| {
            let mut rng = Rng::new(11);
            let mut velocities = gas_at_rest(particles, [2.2, 0.4, 0.4], &mut rng);
            let mut step = BirdInBatches::new()
                .on(processors)
                .from_cells_of(2)
                .in_runs_of(run)
                .checked();
            let mut memory = Remainder::default();
            let reports = take_steps(&mut step, &mut velocities, &mut memory, zeta, 4, &mut rng);
            assert!(step.was_in_batches());
            assert_eq!(step.processors(), processors);
            (
                velocities,
                memory,
                reports,
                step.batches().to_vec(),
                rng.next_u64(),
            )
        };
        let on_one = gas_on(1);
        for processors in [2, 3, 7] {
            assert!(on_one == gas_on(processors), "on {processors} processors");
        }
        // The pairs of the last step are those of its batches.
        assert_eq!(
            on_one.3.iter().sum::<usize>(),
            on_one.2.last().unwrap().collisions
        );
    }
}

#[test]
fn a_small_cell_and_a_mixture_are_left_to_birds_scheme_as_it_is() {
    let gas = MaxwellMolecules::new(1.0);
    let mut start = Rng::new(3);
    let cell = gas_at_rest(5000, [1.0, 1.0, 1.0], &mut start);
    let mut in_batches = BirdInBatches::new().on(4);
    let mut one_by_one = Bird::new();
    let (mut a, mut b) = (cell.clone(), cell.clone());
    let (mut kept_a, mut kept_b) = (Remainder::default(), Remainder::default());
    let (mut rng_a, mut rng_b) = (Rng::new(8), Rng::new(8));
    for _ in 0..3 {
        let of_a = in_batches
            .collide(
                Cell::new(&mut a, 5000.0, 1.0),
                &mut kept_a,
                0.3,
                &gas,
                &mut rng_a,
            )
            .unwrap();
        let of_b = one_by_one
            .collide(
                Cell::new(&mut b, 5000.0, 1.0),
                &mut kept_b,
                0.3,
                &gas,
                &mut rng_b,
            )
            .unwrap();
        assert!(!in_batches.was_in_batches() && in_batches.batches().is_empty());
        assert_eq!(of_a, of_b);
    }
    assert!(a == b && kept_a == kept_b && a != cell);

    // A mixture, in a cell large enough to be sorted were it one gas.
    let mixture = Mixture::of_two(
        [1.5, 0.5],
        [MaxwellMolecules::new(0.8), MaxwellMolecules::new(1.2)],
        MaxwellMolecules::new(1.0),
    );
    let cell = gas_at_rest(40_000, [1.0, 1.0, 1.0], &mut start);
    let names: Vec<u8> = (0..cell.len())
        .map(|particle| (particle % 3 == 0) as u8)
        .collect();
    let (mut a, mut b) = (cell.clone(), cell.clone());
    let of_a = in_batches
        .collide(
            Cell::new(&mut a, 40_000.0, 1.0).of_gases(&names),
            &mut kept_a,
            0.3,
            &mixture,
            &mut rng_a,
        )
        .unwrap();
    let of_b = one_by_one
        .collide(
            Cell::new(&mut b, 40_000.0, 1.0).of_gases(&names),
            &mut kept_b,
            0.3,
            &mixture,
            &mut rng_b,
        )
        .unwrap();
    assert!(!in_batches.was_in_batches());
    assert_eq!(of_a, of_b);
    assert!(a == b && a != cell);
}

#[test]
fn the_collisions_keep_the_momentum_and_the_energy_of_the_cell() {
    let mut rng = Rng::new(21);
    let mut velocities = gas_at_rest(60_000, [2.0, 0.7, 0.3], &mut rng);
    let (before, energy_before) = (momentum(&velocities), energy(&velocities));
    let mut step = BirdInBatches::new().on(4).checked();
    let mut memory = Remainder::default();
    let reports = take_steps(&mut step, &mut velocities, &mut memory, 1.5, 6, &mut rng);
    // N ζ / 2 pairs a step, and none a dummy with Maxwell molecules.
    for report in &reports {
        assert!(report.collisions.abs_diff(45_000) <= 1);
        assert_eq!(report.dummy_collisions, 0);
    }
    let after = momentum(&velocities);
    for axis in 0..3 {
        assert_close(after[axis], before[axis], 1e-9);
    }
    assert_close(energy(&velocities) / energy_before, 1.0, 1e-12);
}

#[test]
fn the_batches_are_as_many_and_as_large_as_the_drawing_of_the_pairs_makes_them() {
    // A pair is of the first batch if no earlier pair holds either of its
    // particles: of the pair j of N ζ / 2, with the probability
    // (1 - 2/N)^{2j}, which on average is (1 - e^{-2ζ}) / 2ζ of them.
    let particles = 200_000;
    let mut rng = Rng::new(2);
    let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
    for zeta in [0.1_f64, 0.3, 1.0] {
        let mut step = BirdInBatches::new().on(3).checked();
        let mut memory = Remainder::default();
        take_steps(&mut step, &mut velocities, &mut memory, zeta, 1, &mut rng);
        let batches = step.batches();
        let pairs: usize = batches.iter().sum();
        let first = batches[0] as f64 / pairs as f64;
        assert_close(first, (1.0 - (-2.0 * zeta).exp()) / (2.0 * zeta), 0.01);
        // Each batch is smaller than the one before it, and there are a
        // handful of them.
        assert!(batches.windows(2).all(|two| two[1] < two[0]), "{batches:?}");
        assert!((3..=16).contains(&batches.len()), "{batches:?}");
    }
}

#[test]
fn the_anisotropy_relaxes_as_it_does_exactly_at_a_step_of_any_length() {
    // With Maxwell molecules the anisotropy of the temperature falls by
    // e^{-t/2}, and Bird's scheme has it so at any step: at a step of 2 a
    // scheme of the second order would leave 1 - 1 + 1/2 and one of the
    // third 1 - 1 + 1/2 - 1/6.
    for (zeta, steps) in [(0.5, 4), (2.0, 1), (3.0, 1)] {
        let left: Vec<f64> = (0..24)
            .map(|run| {
                let mut rng = Rng::new(100 + run);
                let mut velocities = gas_at_rest(100_000, [2.2, 0.4, 0.4], &mut rng);
                let before = anisotropy(&velocities);
                let mut step = BirdInBatches::new().on(2).in_runs_of(1000);
                let mut memory = Remainder::default();
                take_steps(
                    &mut step,
                    &mut velocities,
                    &mut memory,
                    zeta,
                    steps,
                    &mut rng,
                );
                assert!(step.was_in_batches());
                anisotropy(&velocities) / before
            })
            .collect();
        let time = zeta * steps as f64;
        assert_measured(&left, (-time / 2.0).exp(), 0.004);
        if zeta >= 2.0 {
            let x = time / 2.0;
            assert_ruled_out(&left, 1.0 - x + x * x / 2.0);
            assert_ruled_out(&left, 1.0 - x + x * x / 2.0 - x * x * x / 6.0);
        }
    }
}

#[test]
fn a_gas_of_hard_spheres_has_its_dummy_collisions_and_keeps_its_energy() {
    let gas = HardSpheres::new(1.0);
    let mut rng = Rng::new(9);
    let mut velocities = gas_at_rest(50_000, [1.0; 3], &mut rng);
    let energy_before = energy(&velocities);
    let mut step = BirdInBatches::new().on(3).checked();
    let mut memory = Remainder::default();
    // A step that selects about half the particles.
    let bound = hdsmc::gas::GasModel::bound(&gas, &velocities);
    let report = step
        .collide(
            Cell::new(&mut velocities, 50_000.0, 1.0),
            &mut memory,
            0.5 / bound,
            &gas,
            &mut rng,
        )
        .unwrap();
    assert!(step.was_in_batches());
    assert!(report.collisions.abs_diff(12_500) <= 1);
    // Most pairs of hard spheres fail the test against the largest rate
    // of the cell.
    let dummies = report.dummy_collisions as f64 / report.collisions as f64;
    assert!((0.5..0.95).contains(&dummies), "{dummies}");
    assert_close(energy(&velocities) / energy_before, 1.0, 1e-12);
}
