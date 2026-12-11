//! The checks on the two baselines as collision steps: what each selects,
//! what it keeps, what it refuses and what it reports.

#[path = "../../hdsmc/tests/common/mod.rs"]
mod common;

use baselines::{Bird, Nanbu, Remainder};
use common::{assert_close, energy, gas_at_rest, momentum};
use hdsmc::gas::{GasModel, HardSpheres, MaxwellMolecules, VariableHardSpheres};
use hdsmc::random::Rng;
use hdsmc::step::{Cell, CollisionStep, Report, StepError};
use hdsmc::vector::{Vector, add, norm, sub};

/// A baseline: a collision step that keeps the part of a pair left over.
trait Baseline: CollisionStep<Memory = Remainder> + Clone {}
impl<S: CollisionStep<Memory = Remainder> + Clone> Baseline for S {}

/// Maxwell molecules of unit collision rate. In a cell of unit number
/// density the collision fraction is then the time step itself.
fn maxwell() -> MaxwellMolecules {
    MaxwellMolecules::new(1.0)
}

/// A cell of unit number density.
fn cell(velocities: &mut [Vector]) -> Cell<'_> {
    let volume = velocities.len().max(1) as f64;
    Cell::new(velocities, volume, 1.0)
}

/// One step of a new cell of unit number density.
fn one_step<S: Baseline, G: GasModel + ?Sized>(
    step: &mut S,
    velocities: &mut [Vector],
    time_step: f64,
    gas: &G,
    rng: &mut Rng,
) -> Report {
    step.collide(
        cell(velocities),
        &mut Remainder::default(),
        time_step,
        gas,
        rng,
    )
    .unwrap()
}

/// The particles whose velocity is not what it was.
fn changed(velocities: &[Vector], before: &[Vector]) -> Vec<usize> {
    (0..velocities.len())
        .filter(|&i| velocities[i] != before[i])
        .collect()
}

/// A gas whose pairs never pass the acceptance test.
struct NeverCollides;

impl GasModel for NeverCollides {
    fn collision_rate(&self, _relative_speed: f64) -> f64 {
        0.0
    }

    fn bound(&self, _velocities: &[Vector]) -> f64 {
        1.0
    }
}

#[test]
fn the_collision_fraction_is_computed_from_the_cell_the_gas_and_the_time_step() {
    fn check<S: Baseline>(step: S, with_margin: S) {
        let gas = HardSpheres::new(2.0);
        let mut rng = Rng::new(1);
        let mut velocities = gas_at_rest(50, [1.0; 3], &mut rng);
        // 50 particles that stand for 8 molecules each, in a volume of 4.
        let number_density = 100.0;
        let time_step = 1e-4;

        for (mut step, margin) in [(step, 1.0), (with_margin, 1.5)] {
            let bound = gas.bound(&velocities);
            let report = step
                .collide(
                    Cell::new(&mut velocities, 4.0, 8.0),
                    &mut Remainder::default(),
                    time_step,
                    &gas,
                    &mut rng,
                )
                .unwrap();
            assert_eq!(report.bound, margin * bound);
            assert_eq!(
                report.collision_fraction,
                number_density * (margin * bound) * time_step
            );
        }
    }
    check(Nanbu::new(), Nanbu::new().with_bound_margin(1.5));
    check(Bird::new(), Bird::new().with_bound_margin(1.5));
}

#[test]
fn every_step_selects_half_the_collision_fraction_of_pairs_for_each_particle() {
    // Eq. (33): N ζ / 2 pairs a step. Over the steps of a cell whose
    // particles come and go and whose step changes, the pairs selected are
    // what was due to within the one pair that a cell has left over.
    fn check<S: Baseline>(mut step: S, longest: f64) {
        let gas = maxwell();
        let mut rng = Rng::new(2);
        let mut all = gas_at_rest(60, [1.0; 3], &mut rng);
        let mut memory = Remainder::default();
        let (mut due, mut selected) = (0.0, 0);
        for _ in 0..5000 {
            let particles = 10 + rng.below(51) as usize;
            // Short of the longest step, so that the cell has particles for
            // every pair: a cell of an odd number can pair all but one.
            let zeta = 0.9 * longest * rng.uniform();
            let velocities = &mut all[..particles];
            let report = step
                .collide(cell(velocities), &mut memory, zeta, &gas, &mut rng)
                .unwrap();
            assert_eq!(report.collisions_not_made, 0);
            assert_eq!(report.dummy_collisions, 0);
            due += 0.5 * particles as f64 * report.collision_fraction;
            selected += report.collisions;
            let part = memory.part().unwrap();
            assert!((0.0..1.0).contains(&part));
            assert!((selected as f64 - due).abs() < 1.0 + 1e-9);
        }
        assert!(selected > 10_000);
    }
    check(Nanbu::new(), 1.0);
    check(Bird::new(), 4.0);
}

#[test]
fn in_nanbus_scheme_no_particle_is_in_two_pairs() {
    let gas = maxwell();
    for zeta in [0.1, 0.5, 0.9, 1.0] {
        let mut rng = Rng::new(3);
        let mut velocities = gas_at_rest(1000, [1.0; 3], &mut rng);
        let before = velocities.clone();
        let report = one_step(&mut Nanbu::new(), &mut velocities, zeta, &gas, &mut rng);

        // Every pair of Maxwell molecules collides, and a particle that has
        // collided has another velocity: two for each pair, so none twice.
        assert_eq!(report.collisions, (500.0 * zeta).round() as usize);
        assert_eq!(
            changed(&velocities, &before).len(),
            2 * report.collisions,
            "ζ = {zeta}"
        );
    }
}

#[test]
fn in_birds_scheme_a_particle_may_be_picked_again() {
    let gas = maxwell();
    let mut rng = Rng::new(4);
    let mut velocities = gas_at_rest(1000, [1.0; 3], &mut rng);
    let before = velocities.clone();
    let report = one_step(&mut Bird::new(), &mut velocities, 2.0, &gas, &mut rng);

    // A thousand pairs among a thousand particles: were none picked twice,
    // none would be left as it was.
    assert_eq!(report.collisions, 1000);
    let changed = changed(&velocities, &before).len();
    // e^{-2} of them are left on average, 135, give or take 11.
    assert!((1000 - changed).abs_diff(135) < 44, "{changed} changed");
}

#[test]
fn every_two_particles_are_as_likely_to_be_a_pair() {
    // Five particles and one pair a step: each of the ten pairs is to be
    // selected as often as any other.
    fn check<S: Baseline>(mut step: S) {
        let gas = maxwell();
        let mut rng = Rng::new(5);
        let start: Vec<Vector> = (0..5).map(|i| [i as f64, 1.0, -1.0]).collect();
        let mut memory = Remainder::default();
        let mut times = [[0usize; 5]; 5];
        let steps = 200_000;
        let mut pairs = 0;
        for _ in 0..steps {
            let mut velocities = start.clone();
            let report = step
                .collide(cell(&mut velocities), &mut memory, 0.4, &gas, &mut rng)
                .unwrap();
            // 5 × 0.4 / 2 is one pair, give or take the rounding of it.
            if report.collisions == 1 {
                let changed = changed(&velocities, &start);
                assert_eq!(changed.len(), 2);
                times[changed[0]][changed[1]] += 1;
                pairs += 1;
            }
        }
        assert!(pairs > steps - 10);
        let expected = pairs as f64 / 10.0;
        let scatter = (expected * 0.9).sqrt();
        for (first, row) in times.iter().enumerate() {
            for &count in &row[first + 1..] {
                assert_close(count as f64, expected, 4.5 * scatter);
            }
        }
    }
    check(Nanbu::new());
    check(Bird::new());
}

#[test]
fn nanbus_scheme_pairs_the_particles_in_every_way_as_often() {
    // Five particles and two pairs a step. One particle is left out, each
    // as often, and the other four are paired in one of three ways, each as
    // often: fifteen outcomes in all.
    let gas = maxwell();
    let mut rng = Rng::new(6);
    let start: Vec<Vector> = (0..5).map(|i| [(1 << i) as f64, 1.0, -1.0]).collect();
    let mut step = Nanbu::new();
    let mut memory = Remainder::default();
    let mut times = std::collections::BTreeMap::new();
    let steps = 300_000;
    let mut twos = 0;
    for _ in 0..steps {
        let mut velocities = start.clone();
        let report = step
            .collide(cell(&mut velocities), &mut memory, 0.8, &gas, &mut rng)
            .unwrap();
        if report.collisions != 2 {
            continue;
        }
        twos += 1;
        let changed = changed(&velocities, &start);
        assert_eq!(changed.len(), 4);
        // The partner of the first of the four is the one with which it
        // keeps the sum of their velocities.
        let first = changed[0];
        let partner = changed[1..]
            .iter()
            .copied()
            .find(|&other| {
                let kept = sub(
                    add(velocities[first], velocities[other]),
                    add(start[first], start[other]),
                );
                norm(kept) < 1e-9
            })
            .unwrap();
        let left_out = (0..5).find(|i| !changed.contains(i)).unwrap();
        *times.entry((left_out, partner)).or_insert(0usize) += 1;
    }
    assert!(twos > steps - 10);
    assert_eq!(times.len(), 15);
    let expected = twos as f64 / 15.0;
    let scatter = (expected * 14.0 / 15.0).sqrt();
    for (&outcome, &count) in &times {
        assert!(
            (count as f64 - expected).abs() < 4.5 * scatter,
            "{outcome:?} came {count} times, {expected} expected"
        );
    }
}

#[test]
fn momentum_and_energy_are_kept_to_rounding() {
    fn check<S: Baseline>(step: S, zetas: &[f64]) {
        let models: [(&str, &dyn GasModel); 4] = [
            ("Maxwell molecules", &maxwell()),
            ("hard spheres", &HardSpheres::new(1.0)),
            (
                "variable hard spheres",
                &VariableHardSpheres::new(1.0, 1.0, 0.74),
            ),
            ("no collisions", &NeverCollides),
        ];
        for (name, gas) in models {
            for &zeta in zetas {
                let mut rng = Rng::new(7);
                let mut velocities = gas_at_rest(2000, [2.2, 0.4, 0.4], &mut rng);
                for velocity in &mut velocities {
                    velocity[0] += 3.0;
                }
                let momentum_before = momentum(&velocities);
                let energy_before = energy(&velocities);

                let mut step = step.clone();
                let mut memory = Remainder::default();
                let mut collisions = 0;
                for _ in 0..25 {
                    let time_step = zeta / gas.bound(&velocities);
                    let report = step
                        .collide(cell(&mut velocities), &mut memory, time_step, gas, &mut rng)
                        .unwrap();
                    collisions += report.collisions;
                }
                assert!((collisions as f64 - 25_000.0 * zeta).abs() < 1.0 + 1e-6);

                let momentum_after = momentum(&velocities);
                for axis in 0..3 {
                    assert!(
                        (momentum_after[axis] - momentum_before[axis]).abs() < 1e-9,
                        "{name}, ζ = {zeta}: momentum along {axis} went from {} to {}",
                        momentum_before[axis],
                        momentum_after[axis]
                    );
                }
                let energy_after = energy(&velocities);
                assert!(
                    (energy_after / energy_before - 1.0).abs() < 1e-12,
                    "{name}, ζ = {zeta}: energy went from {energy_before} to {energy_after}"
                );
            }
        }
    }
    check(Nanbu::new(), &[0.5, 1.0]);
    check(Bird::new(), &[0.5, 3.0]);
}

#[test]
fn a_pair_that_is_turned_down_keeps_its_velocities_and_counts_as_a_collision() {
    fn check<S: Baseline>(mut step: S) {
        let mut rng = Rng::new(8);
        let mut velocities = gas_at_rest(1000, [1.0; 3], &mut rng);
        let before = velocities.clone();
        // n = 1 and a bound of 1, so the collision fraction is the time
        // step.
        let report = one_step(&mut step, &mut velocities, 0.3, &NeverCollides, &mut rng);
        assert_eq!(velocities, before);
        assert_eq!(report.collisions, 150);
        assert_eq!(report.dummy_collisions, 150);
    }
    check(Nanbu::new());
    check(Bird::new());
}

#[test]
fn a_pair_above_the_bound_collides_and_is_counted() {
    /// A gas whose bound is half the rate of every pair.
    struct BoundTooLow;

    impl GasModel for BoundTooLow {
        fn collision_rate(&self, _relative_speed: f64) -> f64 {
            2.0
        }

        fn bound(&self, _velocities: &[Vector]) -> f64 {
            1.0
        }
    }

    fn check<S: Baseline>(mut step: S) {
        let mut rng = Rng::new(9);
        let mut velocities = gas_at_rest(1000, [2.2, 0.4, 0.4], &mut rng);
        let before = velocities.clone();
        let report = one_step(&mut step, &mut velocities, 0.3, &BoundTooLow, &mut rng);
        assert_eq!(report.collisions, 150);
        assert_eq!(report.above_the_bound, 150);
        assert_eq!(report.dummy_collisions, 0);
        assert!(changed(&velocities, &before).len() > 250);
        assert_close(energy(&velocities) / energy(&before), 1.0, 1e-13);
    }
    check(Nanbu::new());
    check(Bird::new());
}

#[test]
fn with_a_margin_of_the_bound_the_real_collisions_are_as_many() {
    // Twice the bound: twice the collision fraction and twice the pairs,
    // half of them turned down.
    fn check<S: Baseline>(mut step: S) {
        let gas = maxwell();
        let mut rng = Rng::new(10);
        let mut velocities = gas_at_rest(100_000, [1.0; 3], &mut rng);
        let report = one_step(&mut step, &mut velocities, 0.3, &gas, &mut rng);
        assert_eq!(report.collision_fraction, 0.6);
        assert_eq!(report.collisions, 30_000);
        // 15 000, give or take the 87 of that many coins.
        assert_close(report.dummy_collisions as f64, 15_000.0, 4.0 * 87.0);
        assert_eq!(report.above_the_bound, 0);
    }
    check(Nanbu::new().with_bound_margin(2.0));
    check(Bird::new().with_bound_margin(2.0));
}

#[test]
#[should_panic(expected = "the margin of the bound must be at least 1")]
fn a_margin_below_one_is_refused_by_nanbus_scheme() {
    let _ = Nanbu::new().with_bound_margin(0.9);
}

#[test]
#[should_panic(expected = "the margin of the bound must be at least 1")]
fn a_margin_below_one_is_refused_by_birds_scheme() {
    let _ = Bird::new().with_bound_margin(f64::NAN);
}

#[test]
fn nanbus_scheme_refuses_a_step_longer_than_one_and_leaves_the_cell_as_it_was() {
    let gas = maxwell();
    let mut rng = Rng::new(11);
    let mut velocities = gas_at_rest(100, [1.0; 3], &mut rng);
    let mut step = Nanbu::new();
    assert_eq!(Nanbu::LONGEST_STEP, 1.0);

    // A new cell, and one that has taken a step.
    let mut used = Remainder::default();
    step.collide(cell(&mut velocities), &mut used, 0.33, &gas, &mut rng)
        .unwrap();
    assert!(used.part().is_some());

    for mut memory in [Remainder::default(), used] {
        let before = velocities.clone();
        let memory_before = memory.clone();
        let rng_before = rng.clone();
        let refused = step
            .collide(cell(&mut velocities), &mut memory, 1.001, &gas, &mut rng)
            .unwrap_err();
        assert_eq!(
            refused,
            StepError::StepTooLong {
                collision_fraction: 1.001,
                longest_step: 1.0,
            }
        );
        assert_eq!(velocities, before);
        assert_eq!(memory, memory_before);
        assert_eq!(rng, rng_before);

        // The longest step itself is taken, and every particle selected.
        let report = step
            .collide(cell(&mut velocities), &mut memory, 1.0, &gas, &mut rng)
            .unwrap();
        assert_eq!(report.collisions, 50);
        assert_eq!(changed(&velocities, &before).len(), 100);
    }
}

#[test]
fn birds_scheme_takes_a_step_of_any_length() {
    let gas = maxwell();
    let mut rng = Rng::new(12);
    let mut velocities = gas_at_rest(100, [1.0; 3], &mut rng);
    let report = one_step(&mut Bird::new(), &mut velocities, 50.0, &gas, &mut rng);
    assert_eq!(report.collision_fraction, 50.0);
    assert_eq!(report.collisions, 2500);
}

#[test]
fn a_collision_fraction_that_is_not_a_number_is_refused() {
    fn check<S: Baseline>(mut step: S) {
        let gas = maxwell();
        let mut rng = Rng::new(13);
        let mut velocities = gas_at_rest(100, [1.0; 3], &mut rng);
        let before = velocities.clone();
        for time_step in [f64::NAN, -0.1, f64::INFINITY, f64::NEG_INFINITY] {
            let mut memory = Remainder::default();
            let refused = step
                .collide(
                    cell(&mut velocities),
                    &mut memory,
                    time_step,
                    &gas,
                    &mut rng,
                )
                .unwrap_err();
            assert!(matches!(refused, StepError::NotANumber { .. }));
            assert_eq!(velocities, before);
            assert_eq!(memory, Remainder::default());
        }
    }
    check(Nanbu::new());
    check(Bird::new());
}

#[test]
fn a_cell_of_a_few_particles_is_handled() {
    fn check<S: Baseline>(mut step: S) {
        let gas = maxwell();
        let mut rng = Rng::new(14);

        // No particle, and one: no pair, and nothing is kept.
        for particles in [0, 1] {
            let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
            let before = velocities.clone();
            let mut memory = Remainder::default();
            let report = step
                .collide(cell(&mut velocities), &mut memory, 0.7, &gas, &mut rng)
                .unwrap();
            assert_eq!(report.collisions, 0);
            // The number density of a cell follows from its particles.
            assert_eq!(report.collision_fraction, 0.7 * particles as f64);
            assert_eq!(velocities, before);
            assert_eq!(memory, Remainder::default());
        }

        // A step of no length: the same.
        let mut velocities = gas_at_rest(10, [1.0; 3], &mut rng);
        let mut memory = Remainder::default();
        let report = step
            .collide(cell(&mut velocities), &mut memory, 0.0, &gas, &mut rng)
            .unwrap();
        assert_eq!(report.collisions, 0);
        assert_eq!(memory, Remainder::default());

        // Two particles and three: the pairs of the steps are what is due.
        for particles in [2, 3] {
            let mut velocities = gas_at_rest(particles, [1.0; 3], &mut rng);
            let mut memory = Remainder::default();
            let mut selected = 0;
            for _ in 0..1000 {
                let before = velocities.clone();
                let report = step
                    .collide(cell(&mut velocities), &mut memory, 0.5, &gas, &mut rng)
                    .unwrap();
                assert_eq!(report.collisions_not_made, 0);
                assert_eq!(
                    changed(&velocities, &before).len(),
                    2 * report.collisions.min(1)
                );
                selected += report.collisions;
            }
            assert!((selected as f64 - 250.0 * particles as f64).abs() < 1.0);
        }
    }
    check(Nanbu::new());
    check(Bird::new());
}

#[test]
fn nanbus_scheme_counts_the_pairs_that_a_cell_has_no_particles_for() {
    // Three particles at the longest step: a pair and a half is due at
    // every step, and the cell has particles for one. What it cannot make
    // is counted, and is not owed to the next step.
    let gas = maxwell();
    let mut rng = Rng::new(15);
    let mut velocities = gas_at_rest(3, [1.0; 3], &mut rng);
    let mut step = Nanbu::new();
    let mut memory = Remainder::default();
    let mut not_made = 0;
    for _ in 0..1000 {
        let report = step
            .collide(cell(&mut velocities), &mut memory, 1.0, &gas, &mut rng)
            .unwrap();
        assert_eq!(report.collisions, 1);
        not_made += report.collisions_not_made;
    }
    assert_eq!(not_made, 500);

    // Bird's scheme has the particles for any number of pairs.
    let mut memory = Remainder::default();
    let report = Bird::new()
        .collide(cell(&mut velocities), &mut memory, 5.0, &gas, &mut rng)
        .unwrap();
    assert!(report.collisions >= 7);
    assert_eq!(report.collisions_not_made, 0);
}

#[test]
fn the_step_keeps_nothing_of_one_cell_for_another() {
    fn check<S: Baseline>(new: S) {
        let gas = HardSpheres::new(1.0);
        let mut rng = Rng::new(16);
        let start = gas_at_rest(200, [1.5, 0.8, 0.8], &mut rng);
        let time_step = 0.6 / gas.bound(&start);

        let take = |step: &mut S| {
            let mut rng = Rng::new(17);
            let mut velocities = start.clone();
            let mut memory = Remainder::default();
            let report = step
                .collide(
                    cell(&mut velocities),
                    &mut memory,
                    time_step,
                    &gas,
                    &mut rng,
                )
                .unwrap();
            (velocities, memory, report)
        };

        // A step that has done nothing yet, and one that has taken a larger
        // cell and a smaller one before this one.
        let fresh = take(&mut new.clone());
        let mut used = new.clone();
        for particles in [500, 30] {
            let mut other = gas_at_rest(particles, [1.0; 3], &mut rng);
            one_step(&mut used, &mut other, 0.01, &gas, &mut rng);
        }
        assert_eq!(take(&mut used), fresh);
    }
    check(Nanbu::new());
    check(Bird::new());
}

/// A run of each scheme with every collision model, boiled down to one
/// number: every bit of every velocity and the counts of every step go
/// into it.
fn fingerprint_of_a_run(seed: u64) -> u64 {
    struct Fnv(u64);

    impl Fnv {
        fn feed(&mut self, bits: u64) {
            for byte in bits.to_le_bytes() {
                self.0 = (self.0 ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3);
            }
        }

        fn feed_report(&mut self, report: &Report) {
            for count in [
                report.collisions,
                report.dummy_collisions,
                report.above_the_bound,
                report.collisions_not_made,
            ] {
                self.feed(count as u64);
            }
            self.feed(report.collision_fraction.to_bits());
        }
    }

    let models: [&dyn GasModel; 3] = [
        &maxwell(),
        &HardSpheres::new(1.0),
        &VariableHardSpheres::new(1.0, 1.0, 0.74),
    ];
    let mut hash = Fnv(0xcbf2_9ce4_8422_2325);
    for (index, gas) in models.into_iter().enumerate() {
        let mut rng = Rng::new(seed + index as u64);
        let mut velocities = gas_at_rest(2000, [2.2, 0.4, 0.4], &mut rng);
        let (mut nanbu, mut bird) = (Nanbu::new(), Bird::new().with_bound_margin(1.25));
        let (mut nanbu_memory, mut bird_memory) = (Remainder::default(), Remainder::default());
        for _ in 0..5 {
            let time_step = 0.43 / gas.bound(&velocities);
            let report = nanbu
                .collide(
                    cell(&mut velocities),
                    &mut nanbu_memory,
                    time_step,
                    gas,
                    &mut rng,
                )
                .unwrap();
            hash.feed_report(&report);

            let time_step = 1.7 / gas.bound(&velocities);
            let report = bird
                .collide(
                    cell(&mut velocities),
                    &mut bird_memory,
                    time_step,
                    gas,
                    &mut rng,
                )
                .unwrap();
            hash.feed_report(&report);
        }
        for memory in [&nanbu_memory, &bird_memory] {
            hash.feed(memory.part().unwrap().to_bits());
        }
        for velocity in &velocities {
            for component in velocity {
                hash.feed(component.to_bits());
            }
        }
    }

    // Cells of a few particles, whose number changes from step to step.
    let gas = HardSpheres::new(1.0);
    let mut rng = Rng::new(seed + 6);
    let mut velocities = gas_at_rest(40, [1.5, 0.8, 0.8], &mut rng);
    let (mut nanbu, mut bird) = (Nanbu::new(), Bird::new());
    let (mut nanbu_memory, mut bird_memory) = (Remainder::default(), Remainder::default());
    for _ in 0..300 {
        let particles = 2 + rng.below(39) as usize;
        let velocities = &mut velocities[..particles];
        let time_step = 1.0 / gas.bound(velocities);
        let report = nanbu
            .collide(
                cell(velocities),
                &mut nanbu_memory,
                time_step,
                &gas,
                &mut rng,
            )
            .unwrap();
        hash.feed_report(&report);
        let time_step = 2.5 / gas.bound(velocities);
        let report = bird
            .collide(
                cell(velocities),
                &mut bird_memory,
                time_step,
                &gas,
                &mut rng,
            )
            .unwrap();
        hash.feed_report(&report);
    }
    for velocity in &velocities {
        for component in velocity {
            hash.feed(component.to_bits());
        }
    }
    hash.0
}

#[test]
fn the_same_seed_gives_the_same_result() {
    assert_eq!(fingerprint_of_a_run(1), fingerprint_of_a_run(1));
    assert_ne!(fingerprint_of_a_run(1), fingerprint_of_a_run(2));
}

#[test]
fn a_seed_gives_the_stored_result_on_every_platform() {
    // This number was stored when the baselines were written. It must come
    // out the same, to the last bit, wherever the checks are run: on
    // another machine, another system, or in a browser. It changes only
    // when a scheme or the order of its random draws is changed on
    // purpose, and is then to be stored anew.
    assert_eq!(
        fingerprint_of_a_run(2024),
        STORED_FINGERPRINT,
        "{:#018x}",
        fingerprint_of_a_run(2024)
    );
}

const STORED_FINGERPRINT: u64 = 0x2d3c_dc9b_eee5_9970;
